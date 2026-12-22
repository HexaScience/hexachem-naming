//! Joins the suffixes to their group.

use super::acids::{elements_in, make_acidic};
use super::charge::{ChargeChange, Choice, charge_likely_atom};
use super::closing::close_ring;
use super::isotopes::apply_isotopes;
use super::make::NO_POSITION;
use super::parts::{doubt, fragment_of, group_at, refused, steps_of, suffix_at, title};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::{AtomId, AtomMark};
use crate::fragment::fragments::{EndOrigin, FragmentId, OpenEnd};
use crate::fragment::substitution::Demand;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::SuffixShape;
use crate::vocabulary::lookup::Vocabulary;
use crate::vocabulary::suffix_rules::{AddedGroup, SuffixStep};

/// Joins the fragments of the suffixes to the group, and makes the open ends and the charges.
///
/// The suffixes stay in the tree without a fragment. A suffix without a position gets the best
/// atom, with a doubt when others are as good. `SuffixApplier.resolveSuffixes`
pub(crate) fn attach_suffixes(
    draft: &mut Draft,
    group: NodeId,
    suffixes: &[NodeId],
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let fragment = fragment_of(draft, group)?;
    draft.suffixes_mut(group)?.clear();
    // This undoes the multiplication of suffixes: `diol` looks for two places at once.
    let mut kinds: Vec<(SuffixName, Vec<NodeId>)> = Vec::new();
    for suffix in suffixes {
        budget.spend(1)?;
        let name = suffix_at(draft, *suffix)?.name;
        if let Some((_, same)) = kinds.iter_mut().find(|(known, _)| *known == name) {
            same.push(*suffix);
        } else {
            kinds.push((name, vec![*suffix]));
        }
        apply_isotopes(draft, *suffix, budget)?;
    }
    let mut work = Attachment {
        atoms: draft.workshop.fragment(fragment).atoms().to_vec(),
        draft,
        budget,
        group,
        fragment,
        joined: Vec::new(),
        closes_ring: false,
    };
    for (name, same) in kinds {
        let mut places = None;
        for (number, suffix) in same.iter().enumerate() {
            let turn = Turn {
                suffix: *suffix,
                name,
                number,
                count: same.len(),
            };
            let steps = steps_of(work.draft, group, *suffix, vocabulary)?;
            work.apply(turn, steps, &mut places)?;
        }
    }
    work.merge()?;
    if work.closes_ring {
        work.draft.workshop.find_ring_atoms(fragment, work.budget)?;
    }
    Ok(())
}

/// The suffix that is being joined.
#[derive(Debug, Clone, Copy)]
struct Turn {
    suffix: NodeId,
    name: SuffixName,
    /// Its place among the suffixes with the same name.
    number: usize,
    /// How many suffixes have this name.
    count: usize,
}

struct Attachment<'work> {
    draft: &'work mut Draft,
    budget: &'work mut Budget,
    group: NodeId,
    fragment: FragmentId,
    /// The atoms of the group without its suffixes.
    atoms: Vec<AtomId>,
    /// The suffixes that have their bonds and are still fragments of their own, so that no other
    /// suffix is put on them.
    joined: Vec<FragmentId>,
    closes_ring: bool,
}

impl Attachment<'_> {
    fn apply(
        &mut self,
        turn: Turn,
        steps: &[SuffixStep],
        places: &mut Option<Vec<AtomId>>,
    ) -> Result<(), Refusal> {
        let mut added = None;
        for step in steps {
            match step {
                SuffixStep::AddGroup(rule) => {
                    let missing = || refused(format!("-{} has no atoms", turn.name.as_table()));
                    let fragment = self.draft.suffix_fragment(turn.suffix);
                    let fragment = fragment.filter(|_| added.is_none()).ok_or_else(missing)?;
                    self.join(turn, rule, fragment, places)?;
                    added = Some(fragment);
                }
                SuffixStep::Charge { charge, protons } => {
                    let change = ChargeChange {
                        charge: *charge,
                        protons: *protons,
                    };
                    self.charge(turn, change, added)?;
                }
                SuffixStep::OpenEnd { bonds } => self.open(turn, *bonds, added)?,
                SuffixStep::AcidicElement(element) => {
                    let elements = match element {
                        Some(element) => vec![*element],
                        None => elements_in(&self.draft.tree.node(turn.suffix).text)?,
                    };
                    let acid = added.unwrap_or(self.fragment);
                    make_acidic(&mut self.draft.workshop, acid, &elements)?;
                }
                // These have happened when the fragments were made.
                SuffixStep::PrefixOnRing(_)
                | SuffixStep::HydroxyToAcidSites
                | SuffixStep::HydroxyToAnions
                | SuffixStep::HydroxyToOpenEnds
                | SuffixStep::HydroxyToCations
                | SuffixStep::RemoveOxygen(_) => {}
            }
        }
        if let Some(added) = added {
            self.joined.push(added);
            self.draft.set_suffix_fragment(turn.suffix, None);
        }
        Ok(())
    }

    /// Binds the atoms of a suffix to the group.
    fn join(
        &mut self,
        turn: Turn,
        rule: &AddedGroup,
        added: FragmentId,
        places: &mut Option<Vec<AtomId>>,
    ) -> Result<(), Refusal> {
        if suffix_at(self.draft, turn.suffix)?.shape == SuffixShape::CycleFormer {
            self.closes_ring = true;
            return close_ring(self.draft, self.fragment, turn.suffix, added);
        }
        let shop = &self.draft.workshop;
        let place = shop.fragment(added).first_atom();
        let place = place.filter(|place| !shop.atom(*place).bonds().is_empty());
        let place = place.ok_or_else(|| refused("a suffix has no bond to its group"))?;
        let order = shop.bond_sum(place);
        let atom = if let Some(atom) = self.chosen_atom(turn.suffix)? {
            atom
        } else {
            if places.is_none() {
                *places = Some(self.find_places(turn, rule, bond_of(order)?)?);
            }
            let atom = places.as_ref().and_then(|places| places.get(turn.number));
            *atom.ok_or_else(|| no_place(self.draft, turn.suffix))?
        };
        let shop = &mut self.draft.workshop;
        let is_aldehyde = matches!(
            turn.name,
            SuffixName::Aldehyde | SuffixName::Al | SuffixName::Aldoxime
        );
        for bond in shop.atom(place).bonds().to_vec() {
            let old = *shop.bond(bond);
            let first = old.other_end(place);
            shop.add_bond(atom, first, old.order)?;
            shop.remove_bond(bond);
            // Methanal can be substituted, so its carbon gets no mark.
            if is_aldehyde && shop.bond_sum(atom) > 2 {
                let own_carbon = shop.atom(first).locants().first();
                let own_carbon = own_carbon.is_some_and(|label| label.as_str() == NO_POSITION);
                let carbon = if own_carbon { first } else { atom };
                let marks = &mut shop.atom_mut(carbon).marks;
                if !marks.contains(&AtomMark::Aldehyde) {
                    marks.push(AtomMark::Aldehyde);
                }
            }
        }
        Ok(())
    }

    /// The best atoms for all suffixes of one name.
    fn find_places(
        &mut self,
        turn: Turn,
        rule: &AddedGroup,
        order: BondOrder,
    ) -> Result<Vec<AtomId>, Refusal> {
        let shop = &self.draft.workshop;
        let all = shop.fragment(self.fragment).atoms();
        let first = self.atoms.first().copied();
        let demand = Demand::usual(turn.count, order);
        let found = shop.atoms_among(all, first, demand, self.budget)?;
        let mut found = found.ok_or_else(|| no_place(self.draft, turn.suffix))?;
        if found.iter().any(|atom| shop.is_characteristic(*atom)) {
            return Err(no_place(self.draft, turn.suffix));
        }
        if rule.is_ketone && first.is_some_and(|first| !shop.atom(first).in_ring) {
            let inner = found.iter().copied();
            let inner: Vec<_> = inner.filter(|atom| can_be_ketone(shop, *atom)).collect();
            // Ethanone is fine too: a substituent can make a ketone of it.
            if inner.len() >= turn.count {
                found = inner;
            }
        }
        let is_stem = matches!(
            group_at(self.draft, self.group)?.subkind,
            GroupSubkind::AlkaneStem | GroupSubkind::HeteroStem
        );
        // `propanol` is taken for propan-1-ol without a doubt.
        let at_start = found.first().copied() == all.first().copied();
        let is_usual = turn.count == 1 && is_stem && at_start;
        if !is_usual && shop.is_ambiguous(&found, turn.count, self.budget)? {
            let name = title(self.draft, turn.suffix);
            let group = &self.draft.tree.node(self.group).text;
            let reason = format!("the place of -{name} on {group}");
            doubt(self.draft, reason);
        }
        Ok(found)
    }

    /// The atom that the name or a rule gives to a suffix. `getFragAtomToUse`
    fn chosen_atom(&self, suffix: NodeId) -> Result<Option<AtomId>, Refusal> {
        let shop = &self.draft.workshop;
        match self.draft.tree.node(suffix).locants.as_slice() {
            [] => {}
            [locant] => {
                let missing = || refused(format!("the group has no position {locant}"));
                let atom = shop.atom_at(self.fragment, locant);
                return atom.ok_or_else(missing).map(Some);
            }
            _ => {
                let name = title(self.draft, suffix);
                return Err(refused(format!("-{name} has more than one position")));
            }
        }
        match self.draft.sites(suffix) {
            Some(Sites::Usual(atom)) => return Ok(Some(*atom)),
            Some(Sites::Fixed(atoms)) => {
                return match *atoms.as_slice() {
                    [atom] => Ok(Some(atom)),
                    _ => Err(refused("a suffix would bind to two atoms")),
                };
            }
            None => {}
        }
        // The open end of `sulfonyl` is on the sulfur, and that is certain.
        let is_acid = matches!(
            group_at(self.draft, self.group)?.kind,
            GroupKind::AcidStem | GroupKind::NonCarboxylicAcid | GroupKind::ChalcogenAcidStem
        );
        let first = shop.fragment(self.fragment).first_atom();
        Ok(first.filter(|_| is_acid))
    }

    fn charge(
        &mut self,
        turn: Turn,
        change: ChargeChange,
        added: Option<FragmentId>,
    ) -> Result<(), Refusal> {
        let atom = if suffix_at(self.draft, turn.suffix)?.prefix.is_some() {
            Some(self.end_of_prefix(added)?)
        } else {
            self.chosen_atom(turn.suffix)?
        };
        let shop = &mut self.draft.workshop;
        if let Some(atom) = atom {
            shop.atom_mut(atom)
                .add_charge(change.charge, change.protons);
            return Ok(());
        }
        let choice = charge_likely_atom(shop, &self.atoms, change, self.budget)?;
        if choice == Choice::Doubtful {
            let group = &self.draft.tree.node(self.group).text;
            let reason = format!("the place of the charge on {group}");
            doubt(self.draft, reason);
        }
        Ok(())
    }

    fn open(&mut self, turn: Turn, bonds: u8, added: Option<FragmentId>) -> Result<(), Refusal> {
        let order = bond_of(i32::from(bonds))?;
        if suffix_at(self.draft, turn.suffix)?.prefix.is_some() {
            // `-carbonyl` on a ring: the end is on the carbon of the suffix.
            let atom = self.end_of_prefix(added)?;
            let fragment = self.draft.workshop.atom(atom).fragment();
            let end = OpenEnd::new(atom, order, EndOrigin::Named);
            self.draft
                .workshop
                .fragment_mut(fragment)
                .open_ends
                .push(end);
            return Ok(());
        }
        // `glucitol-O1-yl` names an atom of the suffix before it.
        self.merge()?;
        let end = if let Some(atom) = self.chosen_atom(turn.suffix)? {
            OpenEnd::new(atom, order, EndOrigin::Named)
        } else {
            let first = self.draft.workshop.fragment(self.fragment).first_atom();
            let first = first.ok_or_else(|| no_place(self.draft, turn.suffix))?;
            OpenEnd::new(first, order, EndOrigin::Assumed)
        };
        let group = self.draft.workshop.fragment_mut(self.fragment);
        group.open_ends.push(end);
        Ok(())
    }

    /// The atom of a suffix that is bound to the group, for a suffix with something in between.
    fn end_of_prefix(&self, added: Option<FragmentId>) -> Result<AtomId, Refusal> {
        let shop = &self.draft.workshop;
        let wrong = || refused("a suffix with a prefix needs one bond to its group");
        let added = added.ok_or_else(wrong)?;
        let [link] = *shop.fragment(added).links() else {
            return Err(wrong());
        };
        let mut ends = shop.bond(link).ends().into_iter();
        ends.find(|end| shop.atom(*end).fragment() == added)
            .ok_or_else(wrong)
    }

    /// Makes the joined suffixes a part of the group. `mergeSuffixFrags`
    fn merge(&mut self) -> Result<(), Refusal> {
        let shop = &mut self.draft.workshop;
        for added in self.joined.drain(..) {
            if let Some(place) = shop.fragment(added).first_atom() {
                shop.remove_atom(place);
            }
            // The 2' of a hydrazide must not hide the 2' of biphenyl.
            for atom in shop.fragment(added).atoms().to_vec() {
                let numbers = shop.atom(atom).locants().iter();
                let numbers = numbers
                    .filter(|label| label.as_str().starts_with(|c: char| c.is_ascii_digit()));
                let known: Vec<_> = numbers
                    .filter(|label| shop.atom_at(self.fragment, label).is_some())
                    .cloned()
                    .collect();
                shop.remove_locants(atom, |label| known.contains(label));
            }
            shop.absorb(added, self.fragment)?;
        }
        Ok(())
    }
}

/// Whether an atom stands between two carbons, so that `-one` makes a ketone there.
/// `getProKetonePositions`
fn can_be_ketone(shop: &Workshop, atom: AtomId) -> bool {
    let bonds = shop.atom(atom).bonds();
    let to_carbon = |bond| {
        let bond = shop.bond(bond);
        let other = shop.atom(bond.other_end(atom));
        bond.order == BondOrder::Single && other.element == Element::CARBON
    };
    bonds.len() == 2 && bonds.iter().all(|bond| to_carbon(*bond))
}

fn bond_of(pairs: i32) -> Result<BondOrder, Refusal> {
    match pairs {
        1 => Ok(BondOrder::Single),
        2 => Ok(BondOrder::Double),
        3 => Ok(BondOrder::Triple),
        _ => Err(refused("a suffix would need more than three bonds")),
    }
}

fn no_place(draft: &Draft, suffix: NodeId) -> Refusal {
    let name = title(draft, suffix);
    refused(format!("no atom can take -{name}"))
}
