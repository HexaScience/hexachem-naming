//! `ethyl chloride`, `phosphoryl trichloride`, `carbon tetrachloride` and `acetyl cyanide`.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence_table::{stable_valences, usual_valence};
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::functions::FunctionalGroupKind;
use crate::tree::groups::{GroupKind, Labels};
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

/// What `chloride` or `dichloride` stands for.
#[derive(Debug)]
struct Halides {
    fragments: Vec<FragmentId>,
    /// The number that the name gives.
    written: Option<usize>,
}

/// The metals whose hydrides of aluminium and boron have one more hydrogen than the name says.
const ALKALI_METALS: [&str; 5] = ["Li", "Na", "K", "Rb", "Cs"];

impl Draft {
    /// Draws the group of a functional word as often as its multiplier says.
    fn draw_halides(&mut self, word: NodeId, budget: &mut Budget) -> Result<Halides, Refusal> {
        let written = self.take_multiplier_of(word)?;
        if !self.take_locants_of(word)?.is_empty() {
            let letters = self.letters(word);
            return Err(refused(format!(
                "the positions of \"{letters}\" have no use"
            )));
        }
        let (_, group) = self.functional_group(word)?;
        let first = self.draw(&group.structure, &Labels::None, budget)?;
        if group.kind == FunctionalGroupKind::MonovalentStandalone {
            // The anion of `cyanide` becomes neutral.
            let atom = self.binding_atom(first)?;
            self.workshop.atom_mut(atom).add_charge(1, 1);
        }
        let mut fragments = vec![first];
        self.add_copies_of(first, written.unwrap_or(1), &mut fragments, budget)?;
        Ok(Halides { fragments, written })
    }

    /// Copies a fragment until the list has this many.
    fn add_copies_of(
        &mut self,
        fragment: FragmentId,
        count: usize,
        list: &mut Vec<FragmentId>,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        while list.len() < count {
            list.push(self.workshop.copy_fragment(fragment, 0, budget)?);
        }
        Ok(())
    }

    fn draw_all_halides(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<Halides, Refusal> {
        let mut all = Halides {
            fragments: Vec::new(),
            written: None,
        };
        for word in words {
            let mut halides = self.draw_halides(*word, budget)?;
            all.fragments.append(&mut halides.fragments);
            if halides.written == Some(1) || all.written.is_none() {
                all.written = halides.written;
            }
        }
        Ok(all)
    }

    /// `StructureBuilder.buildMonovalentFunctionalGroup`
    pub(super) fn join_monovalent(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let first = self.word_at(words, 0)?;
        let parent = self.join_word(first, budget)?;
        // `ylidene` is read as `diyl`.
        self.split_ends(&parent);
        let words = words.get(1..).unwrap_or_default();
        let mut halides = self.draw_all_halides(words, budget)?.fragments;
        let ends = parent.ends(&self.workshop).len();
        if let [only] = *halides {
            // `isophthaloyl chloride`
            self.add_copies_of(only, ends, &mut halides, budget)?;
        }
        if halides.len() != ends {
            let letters = self.letters(first);
            let count = halides.len();
            let reason = format!("{count} groups do not fit the {ends} open ends of \"{letters}\"");
            return Err(refused(reason));
        }
        for halide in halides {
            let from = self.binding_atom(halide)?;
            let to = self.take_end(&parent, 0, budget)?;
            self.workshop
                .absorb_with_bond(from, to, BondOrder::Single)?;
        }
        Ok(())
    }

    /// `StructureBuilder.buildAcidHalideOrPseudoHalide`
    pub(super) fn join_acid_halide(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let acid = self.word_at(words, 0)?;
        self.expect_kind(acid, WordKind::Full)?;
        let results = self.join_word(acid, budget)?;
        let words = words.get(1..).unwrap_or_default();
        let halides = self.draw_all_halides(words, budget)?;
        let is_one = halides.written == Some(1);
        let mut halides = halides.fragments;
        let charge = results.charge(&self.workshop);
        if charge > 0 {
            return self.leave_as_salt(acid, charge, &halides);
        }
        let sites = results.acid_sites(&self.workshop);
        if let [only] = *halides
            && !is_one
        {
            // `phosphoric chloride`
            self.add_copies_of(only, sites.len(), &mut halides, budget)?;
        }
        let fits = halides.len() == sites.len() || is_one && halides.len() < sites.len();
        if sites.is_empty() || !fits {
            let letters = self.letters(acid);
            let [count, sites] = [halides.len(), sites.len()];
            let reason =
                format!("{count} groups do not fit the {sites} acid sites of \"{letters}\"");
            return Err(refused(reason));
        }
        // Chromium trichloride is `chromic chloride`, and chromyl chloride comes from chromic acid.
        let is_metal = |site: &AtomId| {
            let mut around = self.workshop.neighbours(*site);
            around.any(|center| {
                let element = self.workshop.atom(center).element.known();
                element.is_some_and(|element| usual_valence(element).is_none())
            })
        };
        if sites.iter().any(is_metal) {
            let letters = self.letters(acid);
            self.doubt(format!("{letters} as a metal or its acid"));
        }
        for (halide, site) in halides.into_iter().zip(sites).rev() {
            if self.workshop.atom(site).element != Element::OXYGEN {
                let letters = self.letters(acid);
                let reason = format!("the acid site of \"{letters}\" is no oxygen to replace");
                return Err(refused(reason));
            }
            let parent = self.workshop.atom(site).fragment();
            let atom = self.binding_atom(halide)?;
            self.workshop.drop_acid_site(site);
            self.workshop.take_place_of(atom, site)?;
            self.workshop.absorb(halide, parent)?;
        }
        Ok(())
    }

    /// `1-methylpyridin-1-ium-3-carboxylic acid iodide`: the iodide goes with the charge that the
    /// name gives. OPSIN makes the acyl iodide, which would need another anion.
    fn leave_as_salt(
        &mut self,
        acid: NodeId,
        charge: i32,
        halides: &[FragmentId],
    ) -> Result<(), Refusal> {
        if usize::try_from(charge) != Ok(halides.len()) {
            let letters = self.letters(acid);
            let count = halides.len();
            let reason = format!("{count} anions do not fit the charge {charge} of \"{letters}\"");
            return Err(refused(reason));
        }
        for halide in halides {
            let atom = self.binding_atom(*halide)?;
            self.workshop.atom_mut(atom).add_charge(-1, -1);
        }
        Ok(())
    }

    /// `StructureBuilder.buildAdditionCompound`
    pub(super) fn join_addition_compound(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let first = self.word_at(words, 0)?;
        self.expect_kind(first, WordKind::Full)?;
        self.join_parts(first, budget)?;
        let element = self.main_group_of(first)?;
        let parent = self.fragment_of(element)?;
        let center = self.workshop.fragment(parent).first_atom();
        let center = center.ok_or_else(|| refused("an element has no atom"))?;
        let words = words.get(1..).unwrap_or_default();
        let mut halides = self.draw_all_halides(words, budget)?;
        if let ([_], None, [only]) = (words, halides.written, halides.fragments.as_slice()) {
            // `silicon chloride`
            let count = self.usual_halides(element, center);
            self.add_copies_of(*only, count, &mut halides.fragments, budget)?;
        }
        let mut halides = halides.fragments;
        let charge = self.workshop.atom(center).charge;
        if charge > 0 {
            let count = i8::try_from(halides.len()).ok();
            let left = count.and_then(|count| charge.checked_sub(count));
            let left = left.ok_or_else(|| refused("an element has too many halides"))?;
            self.workshop.atom_mut(center).charge = left;
        }
        self.complete_hydride(first, center, &mut halides, budget)?;
        let count = i32::try_from(halides.len()).unwrap_or(i32::MAX);
        let limit = self.workshop.valence_limit(center);
        if limit.is_some_and(|limit| count > limit) {
            let letters = self.letters(first);
            return Err(refused(format!("\"{letters}\" cannot bind {count} groups")));
        }
        for halide in halides.into_iter().rev() {
            let from = self.binding_atom(halide)?;
            self.workshop
                .absorb_with_bond(from, center, BondOrder::Single)?;
        }
        Ok(())
    }

    /// How many halides an element has when the name does not say it.
    fn usual_halides(&self, group: NodeId, center: AtomId) -> usize {
        let atom = self.workshop.atom(center);
        let used = self.workshop.bond_sum(center);
        if atom.charge > 0 {
            return usize::from(atom.charge.unsigned_abs());
        }
        let common = || {
            let oxidation = self.tree.part(group).group()?.oxidation.as_ref()?;
            oxidation.common.first().copied()
        };
        let stable = || {
            let element = atom.element.known()?;
            let valences = stable_valences(element, atom.charge)?;
            valences.first().copied()
        };
        let valence = atom.oxidation.or_else(common).or_else(stable);
        let free = valence.map_or(1, i32::from) - used;
        usize::try_from(free).unwrap_or(0).max(1)
    }

    /// The hydrides of aluminium and boron are anions with four hydrogens, as in
    /// `lithium aluminium hydride`. `StructureBuilder.applyAluminiumHydrideSpecialCase`
    fn complete_hydride(
        &mut self,
        word: NodeId,
        center: AtomId,
        hydrides: &mut Vec<FragmentId>,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atom = self.workshop.atom(center);
        let is_center = atom.element == Element::ALUMINIUM || atom.element == Element::BORON;
        if !is_center || atom.charge != 0 {
            return Ok(());
        }
        for hydride in hydrides.iter() {
            let atom = self.binding_atom(*hydride)?;
            if self.workshop.atom(atom).element != Element::HYDROGEN {
                return Ok(());
            }
        }
        if let [first, _, _] = *hydrides.as_slice() {
            if !self.follows_alkali_metal(word) {
                return Ok(());
            }
            self.add_copies_of(first, 4, hydrides, budget)?;
        }
        if hydrides.len() == 4 {
            self.workshop.atom_mut(center).charge = -1;
        }
        Ok(())
    }

    /// Whether the words before are nothing but `lithium` or the like.
    fn follows_alkali_metal(&self, word: NodeId) -> bool {
        let tree = &self.tree;
        let only_child = |node: NodeId| {
            let [child] = *tree.children(node) else {
                return None;
            };
            Some(child)
        };
        let metal = || {
            let words = tree.previous_sibling(tree.parent(word)?)?;
            let word = only_child(words)?;
            let root = only_child(word).filter(|node| *tree.part(*node) == Part::Root)?;
            let group = only_child(root)?;
            let is_element = tree
                .part(group)
                .group()
                .is_some_and(|group| group.kind == GroupKind::ElementaryAtom);
            let fragment = self.fragment(group).filter(|_| is_element)?;
            let atom = self.workshop.fragment(fragment).first_atom()?;
            self.workshop.atom(atom).element.known()
        };
        metal().is_some_and(|metal| ALKALI_METALS.contains(&metal.symbol()))
    }

    /// The atom of a halide that binds.
    fn binding_atom(&self, fragment: FragmentId) -> Result<AtomId, Refusal> {
        let atom = self.workshop.fragment(fragment).entry_or_first();
        atom.ok_or_else(|| refused("a functional word has no atom"))
    }
}

impl Results {
    /// Refuses an open end that is not a single one.
    pub(super) fn expect_single(&self, draft: &Draft, index: usize) -> Result<(), Refusal> {
        let (place, end) = self.end(&draft.workshop, index)?;
        if end.order == BondOrder::Single {
            return Ok(());
        }
        let title = draft.title_of(place.fragment);
        Err(refused(format!("\"{title}\" cannot make a single bond")))
    }
}
