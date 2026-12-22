//! Uses the terms of a name one after the other, and gives the finished molecule.

use std::collections::BTreeSet;

use super::descriptors::{Chirality, Sides, axial};
use super::faces::Face;
use super::output::configurations;
use super::reach;
use super::ring_sides::{KnownPairs, Outcome, RingWord};
use super::survey::Survey;
use super::terms::{Terms, written};
use crate::assembly::output::{Numbering, molecule};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Configuration};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{Molecule, StereoGroup, Turn};
use crate::options::Radicals;
use crate::reading::{Doubt, Refusal};
use crate::sugars::prefixes;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::{Certainty, CisTrans, FaceSide, Handed, StereoTerm};

/// Places the configurations and gives the finished molecule. The fragments have to be joined and
/// still apart, as [`crate::assembly::join`] leaves them.
///
/// The end of `StructureBuilder.buildFragment`
pub(crate) fn finish(
    draft: &mut Draft,
    radicals: Radicals,
    budget: &mut Budget,
) -> Result<Molecule, Refusal> {
    place_terms(draft, budget)?;
    let shop = &draft.workshop;
    let numbering = Numbering::new(shop);
    let placed = configurations(shop, |atom| numbering.place(atom))?;
    molecule(shop, &numbering, placed, radicals)
}

/// `StructureBuilder.processStereochemistry`. The order of the lists is that of
/// `StereochemistryHandler.applyStereochemicalElements`.
fn place_terms(draft: &mut Draft, budget: &mut Budget) -> Result<(), Refusal> {
    let terms = Terms::of(&draft.tree, budget)?;
    if terms.is_empty() && !has_configurations(&draft.workshop) {
        return Ok(());
    }
    let beside_chirality = words_beside_chirality(&draft.tree, &terms.unplaced);
    let survey = Survey::new(&mut draft.workshop, budget)?;
    let mut placing = Placing {
        draft,
        survey,
        racemic: None,
        relative: None,
        beside_chirality,
    };
    for term in &terms.placed {
        placing.use_term(*term, budget)?;
    }
    let open = &mut placing.survey.open_centres;
    let settled = prefixes::apply(placing.draft, &terms.sugar_prefixes, open, budget)?;
    open.retain(|atom| !settled.contains(atom));
    for term in &terms.unplaced {
        placing.use_term(*term, budget)?;
    }
    if let [_, second, ..] = terms.whole[..] {
        let second = written(placing.draft, second);
        let reason = format!("{second} as a second term for the whole compound");
        return Err(Refusal::NotCovered(reason));
    }
    for term in &terms.whole {
        placing.use_term(*term, budget)?;
    }
    placing.survey.remove_redundant(&mut placing.draft.workshop);
    placing.doubt_assumed();
    Ok(())
}

/// The parts of a name with `R` or `S` and one word such as `cis`. A second word is not about the
/// same two atoms, so such parts are not here.
fn words_beside_chirality(tree: &Tree, terms: &[NodeId]) -> BTreeSet<NodeId> {
    let is_chirality =
        |node: &NodeId| matches!(tree.part(*node), Part::Stereo(StereoTerm::Chiral { .. }));
    let is_word = |node: &NodeId| matches!(tree.part(*node), Part::Stereo(StereoTerm::CisTrans(_)));
    let is_beside = |term: &NodeId| {
        let beside = tree.parent(*term).map(|parent| tree.children(parent));
        beside.is_some_and(|beside| {
            let words = beside.iter().filter(|part| is_word(part));
            beside.iter().any(is_chirality) && words.count() == 1
        })
    };
    terms.iter().copied().filter(is_beside).collect()
}

fn has_configurations(shop: &Workshop) -> bool {
    shop.fragments().any(|fragment| {
        let fragment = shop.fragment(fragment);
        let mut atoms = fragment.atoms().iter().map(|atom| shop.atom(*atom));
        atoms.any(|atom| {
            let mut bonds = atom.bonds().iter().map(|bond| shop.bond(*bond));
            atom.configuration.is_some() || bonds.any(|bond| bond.configuration.is_some())
        })
    })
}

/// The structure while its configurations are placed.
pub(super) struct Placing<'draft> {
    pub(super) draft: &'draft mut Draft,
    pub(super) survey: Survey,
    /// The group of every `(RS)` and of `rac`. One name describes one racemate, so all of them
    /// share it, as in OPSIN. A `DL` has a group of its own.
    racemic: Option<u16>,
    /// The group of every `(R*)` and of `rel`.
    relative: Option<u16>,
    /// The words `cis` and `trans` that share their part of the name with `R` or `S`.
    beside_chirality: BTreeSet<NodeId>,
}

impl Placing<'_> {
    /// Finds the atom or bond of a term, sets its configuration and takes the term out of the tree.
    /// `StereochemistryHandler.matchStereochemistryToAtomsAndBonds`
    fn use_term(&mut self, term: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
        budget.spend(1)?;
        let Part::Stereo(meaning) = self.draft.tree.part(term) else {
            return Ok(());
        };
        let position = match &self.draft.tree.node(term).locants[..] {
            [] => None,
            [one] => Some(one.clone()),
            _ => return Err(self.not_covered(term, "with several positions")),
        };
        let position = position.as_ref();
        match *meaning {
            StereoTerm::Chiral { symbol, certainty } => {
                let group = self.group(certainty);
                self.chirality(term, position, Chirality { symbol, group }, budget)?;
            }
            StereoTerm::DoubleBond(symbol) => {
                self.sides(term, position, Sides::Symbol(symbol), budget)?;
            }
            StereoTerm::OpenDoubleBond => {
                self.sides(term, position, Sides::Open, budget)?;
                self.leave_out(term);
            }
            StereoTerm::CisTrans(word) => self.cis_or_trans(term, position, word, budget)?,
            StereoTerm::Face(side) => self.face(term, position, side, budget)?,
            StereoTerm::Handed(handed) => self.handed(term, handed, budget)?,
            StereoTerm::Racemic if position.is_none() => {
                let group = self.group(Certainty::Racemic);
                self.whole_compound(term, group, budget)?;
            }
            StereoTerm::Relative if position.is_none() => {
                let group = self.group(Certainty::Relative);
                self.whole_compound(term, group, budget)?;
            }
            StereoTerm::OpticalRotation => self.leave_rotation_out(term),
            StereoTerm::Axial { symbol, .. } => return Err(axial(symbol)),
            StereoTerm::Bridge(_) => {
                return Err(self.not_covered(term, "for the side of a bridge"));
            }
            // `r-1,t-2` keeps its letters, because no rule reads it.
            StereoTerm::Written(_) => {
                return Err(self.not_covered(term, "as a configuration"));
            }
            StereoTerm::Racemic | StereoTerm::Relative | StereoTerm::SugarPrefix(_) => {
                return Err(self.not_covered(term, "with a position"));
            }
        }
        self.draft.tree.detach(term);
        Ok(())
    }

    /// Names the groups whose configuration comes from a table alone. OPSIN takes it as said.
    fn doubt_assumed(&mut self) {
        let shop = &self.draft.workshop;
        let survey = &self.survey;
        let is_assumed = |atom: &AtomId| {
            let atom = shop.atom(*atom).configuration;
            atom.is_some_and(|configuration| configuration.group == StereoGroup::Absolute)
        };
        let has_assumed_bond = |atom: &AtomId| {
            let mut bonds = shop.atom(*atom).bonds().iter();
            bonds.any(|bond| {
                survey.open_double_bonds.contains(bond) && shop.bond(*bond).configuration.is_some()
            })
        };
        let assumed = self.draft.assumed.iter().filter(|atom| {
            shop.holds(**atom)
                && (survey.open_centres.contains(*atom) && is_assumed(atom)
                    || has_assumed_bond(atom))
        });
        let fragments: BTreeSet<_> = assumed.map(|atom| shop.atom(*atom).fragment()).collect();
        let groups = fragments
            .into_iter()
            .map(|fragment| self.draft.title_of(fragment).to_owned());
        let doubts: BTreeSet<_> = groups.map(Doubt::ConfigurationAssumed).collect();
        self.draft.doubts.extend(doubts);
    }

    fn not_covered(&self, term: NodeId, how: &str) -> Refusal {
        Refusal::NotCovered(format!("{} {how}", written(self.draft, term)))
    }

    /// The refusal for a term that is about nothing. OPSIN refuses the name too, unless its caller
    /// asks for a warning.
    fn fits_nothing(&self, term: NodeId) -> Refusal {
        let term = written(self.draft, term);
        Refusal::Contradiction(format!("the term {term} fits no atom or bond"))
    }

    fn group(&mut self, certainty: Certainty) -> StereoGroup {
        let mut shared =
            |number: &mut Option<u16>| *number.get_or_insert_with(|| self.draft.new_mirror_group());
        match certainty {
            Certainty::Absolute => StereoGroup::Absolute,
            Certainty::Racemic => StereoGroup::Racemic(shared(&mut self.racemic)),
            Certainty::Relative => StereoGroup::Relative(shared(&mut self.relative)),
        }
    }

    /// `StereochemistryHandler.assignStereoCentre`
    fn chirality(
        &mut self,
        term: NodeId,
        position: Option<&Locant>,
        wanted: Chirality,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut fragments = reach::near(self.draft, term);
        fragments.extend(reach::in_words_behind(self.draft, term));
        for fragment in fragments {
            budget.spend(1)?;
            let shop = &mut self.draft.workshop;
            let place = (fragment, position);
            if self.survey.set_chirality(shop, place, wanted, budget)? {
                return Ok(());
            }
        }
        if position.is_none() {
            let reason = "without a stereocentre. It may be about an axis";
            return Err(self.not_covered(term, reason));
        }
        Err(self.fits_nothing(term))
    }

    /// `StereochemistryHandler.assignStereoBond`
    fn sides(
        &mut self,
        term: NodeId,
        position: Option<&Locant>,
        wanted: Sides,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if self.try_sides(term, position, wanted, budget)? {
            Ok(())
        } else {
            Err(self.fits_nothing(term))
        }
    }

    fn try_sides(
        &mut self,
        term: NodeId,
        position: Option<&Locant>,
        wanted: Sides,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let mut fragments = reach::near(self.draft, term);
        fragments.extend(reach::in_compounds_beside(self.draft, term));
        for fragment in fragments {
            budget.spend(1)?;
            let shop = &mut self.draft.workshop;
            let place = (fragment, position);
            if self.survey.set_sides(shop, place, wanted, budget)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// A ring first, then a double bond, then a ring whose configurations are known already.
    fn cis_or_trans(
        &mut self,
        term: NodeId,
        position: Option<&Locant>,
        word: CisTrans,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let is_alone = position.is_none();
        // In `cis-(1S,3R)-` both terms are about the same two atoms, and not about a later ring.
        // OPSIN looks for a pair without configurations first.
        let known = if self.is_beside_chirality(term) {
            KnownPairs::Check
        } else {
            KnownPairs::Skip
        };
        if is_alone && self.ring_sides(term, word, known, budget)? {
            return Ok(());
        }
        if self.try_sides(term, position, Sides::Word(word), budget)? {
            // `cis-[(1S)-3-buta-1,3-dienylcyclopentyl] (1R,3R)-...`: the word may also repeat what
            // `R` and `S` say about a ring.
            if is_alone && self.has_known_pair_behind(term) {
                let term = written(self.draft, term);
                let reason = format!("{term} may be about a double bond or about a ring");
                self.draft.doubt(reason);
            }
            return Ok(());
        }
        if is_alone && self.ring_sides(term, word, KnownPairs::Check, budget)? {
            return Ok(());
        }
        // `trans-(1R,2S)-1-azido-1,2-dimethylcyclopropane`: the atoms have their configurations,
        // and the word does not say which of two neighbours it counts from.
        if is_alone && self.is_beside_chirality(term) {
            let term = written(self.draft, term);
            self.draft.doubts.push(Doubt::StereoLeftOut(term));
            return Ok(());
        }
        Err(self.fits_nothing(term))
    }

    /// Whether a later word has a ring with two configured atoms that `cis` could compare.
    fn has_known_pair_behind(&self, term: NodeId) -> bool {
        let shop = &self.draft.workshop;
        let mut fragments = reach::in_words_behind(self.draft, term).into_iter();
        fragments.any(|fragment| {
            let pair = self.survey.ring_pair_atoms(shop, fragment);
            pair.is_some_and(|pair| {
                let mut atoms = pair.iter().map(|atom| shop.atom(*atom));
                atoms.all(|atom| atom.configuration.is_some())
            })
        })
    }

    /// Whether `R` or `S` stood in the same part of the name. These terms are used first and leave
    /// the tree, so the count comes from before.
    fn is_beside_chirality(&self, term: NodeId) -> bool {
        self.beside_chirality.contains(&term)
    }

    /// `StereochemistryHandler.assignCisTransOnRing`
    fn ring_sides(
        &mut self,
        term: NodeId,
        word: CisTrans,
        known: KnownPairs,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let mut fragments = reach::near(self.draft, term);
        fragments.extend(reach::in_words_behind(self.draft, term));
        let group = StereoGroup::Relative(self.draft.new_mirror_group());
        let wanted = RingWord { word, known, group };
        for fragment in fragments {
            budget.spend(1)?;
            let shop = &mut self.draft.workshop;
            match self.survey.set_ring_sides(shop, fragment, wanted, budget)? {
                Outcome::NotHere => {}
                Outcome::Done => return Ok(true),
                Outcome::Unsure(doubt) => {
                    self.draft.doubts.push(doubt);
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// `StereochemistryHandler.assignAlphaBetaXiStereochem`
    fn face(
        &mut self,
        term: NodeId,
        position: Option<&Locant>,
        side: FaceSide,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let Some(position) = position else {
            return Err(self.not_covered(term, "without a position"));
        };
        let tree = &self.draft.tree;
        let holder = tree.parent(term);
        let holder = holder.filter(|holder| *tree.part(*holder) == Part::Substituent);
        let substituent = holder.and_then(|holder| tree.group_in(holder));
        let substituent = substituent.and_then(|group| self.draft.fragment(group));
        for fragment in reach::near(self.draft, term) {
            budget.spend(1)?;
            let group = self.draft.group_of(fragment);
            let group = group.and_then(|group| self.draft.tree.part(group).group());
            let face = Face {
                side,
                order: group.map_or(&[], |group| group.face_order.as_slice()),
                substituent,
            };
            let shop = &mut self.draft.workshop;
            if self.survey.set_face(shop, (fragment, position), face)? {
                if side == FaceSide::Xi {
                    self.leave_out(term);
                }
                return Ok(());
            }
        }
        Err(self.fits_nothing(term))
    }

    /// The group beside the term first, then the others.
    /// `StereochemistryHandler.assignDlStereochem`
    fn handed(&mut self, term: NodeId, handed: Handed, budget: &mut Budget) -> Result<(), Refusal> {
        let tree = &self.draft.tree;
        let is_term = |node: &NodeId| matches!(tree.part(*node), Part::Stereo(_));
        let next = tree.siblings_after(term).find(|node| !is_term(node));
        let next = next.filter(|node| matches!(tree.part(*node), Part::Group(_)));
        let next = next.and_then(|group| self.draft.fragment(group));
        let fragments = next.into_iter().chain(reach::near(self.draft, term));
        let mut found = Vec::new();
        for fragment in fragments {
            budget.spend(1)?;
            found = self.survey.handed_centres(&self.draft.workshop, fragment);
            if !found.is_empty() {
                break;
            }
        }
        let centre = match found[..] {
            [] => return Err(self.fits_nothing(term)),
            [only] => only,
            _ => return Err(self.not_covered(term, "for more than one centre")),
        };
        let (turn, group) = match handed {
            Handed::D | Handed::DSerine => (Turn::Clockwise, StereoGroup::Absolute),
            Handed::L | Handed::LSerine => (Turn::Anticlockwise, StereoGroup::Absolute),
            Handed::Dl => {
                let number = self.draft.new_mirror_group();
                (Turn::Clockwise, StereoGroup::Racemic(number))
            }
            Handed::DGlyceraldehyde | Handed::LGlyceraldehyde => {
                return Err(self.not_covered(term, "for a compound that is no sugar"));
            }
        };
        let configuration = Configuration {
            neighbours: centre.neighbours,
            turn,
            group,
        };
        let shop = &mut self.draft.workshop;
        self.survey.set_handed(shop, centre.atom, configuration);
        Ok(())
    }

    /// Notes a term that the structure cannot show. After `xi` or `EZ` it looks like the one of a
    /// name that says nothing.
    fn leave_out(&mut self, term: NodeId) {
        let term = written(self.draft, term);
        self.draft.doubts.push(Doubt::StereoLeftOut(term));
    }

    /// A direction of rotation says nothing about the structure. `(+/-)` was read as `rac`, which
    /// stands in front of it then, so nothing is left out.
    fn leave_rotation_out(&mut self, term: NodeId) {
        let tree = &self.draft.tree;
        let is_racemic = tree.previous_sibling(term).is_some_and(|before| {
            *tree.part(before) == Part::Stereo(StereoTerm::Racemic)
                && tree.node(before).text == tree.node(term).text
        });
        if !is_racemic {
            self.leave_out(term);
        }
    }
}
