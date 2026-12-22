//! `pyridine oxide`, `styrene oxide`, `carbon dioxide`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, AtomRole, BondId, Conjugation, Valence};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::valence_table::highest_valence;
use crate::fragment::workshop::Workshop;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::GroupKind;
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

/// What an oxide without a position binds to.
#[derive(Debug, Clone, Copy)]
enum OxidePlace {
    Atom(AtomId),
    /// Both atoms, as in `styrene oxide`.
    Bond([AtomId; 2]),
}

impl Draft {
    /// `StructureBuilder.buildOxide`
    pub(super) fn join_oxide(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let word = self.word_at(words, 0)?;
        let function = self.word_at(words, 1)?;
        self.join_parts(word, budget)?;
        self.expect_kind(function, WordKind::FunctionalTerm)?;
        let parent = self.fragment_of(self.oxide_group(word)?)?;
        let written = self.take_multiplier_of(function)?;
        let count = written.unwrap_or_else(|| self.usual_oxides(parent));
        let locants = self.take_locants_of(function)?;
        if !locants.is_empty() && locants.len() != count {
            let positions = locants.len();
            let reason = format!("{positions} positions do not fit {count} oxides");
            return Err(refused(reason));
        }
        let (_, group) = self.functional_group(function)?;
        let mut oxides = Vec::new();
        for index in 0..count {
            let oxide = self.draw(&group.structure, &group.labels, budget)?;
            let atom = self.workshop.fragment(oxide).first_atom();
            let atom = atom.ok_or_else(|| refused("an oxide has no atom"))?;
            oxides.push(oxide);
            let size = self.workshop.fragment(parent).atoms().len();
            budget.spend(size.try_into().unwrap_or(u64::MAX))?;
            let place = match locants.get(index) {
                Some(locant) => {
                    let target = self.atom_at(parent, locant)?;
                    let is_carbon = self.workshop.atom(target).element == Element::CARBON;
                    if is_carbon && !is_element(&self.workshop, parent) {
                        let title = self.title_of(parent);
                        let reason = format!("the carbon at {locant} of {title} takes no oxide");
                        return Err(refused(reason));
                    }
                    OxidePlace::Atom(target)
                }
                None => find_place(&self.workshop, parent).ok_or_else(|| {
                    let title = self.title_of(parent);
                    refused(format!("{title} has no place for an oxide"))
                })?,
            };
            self.workshop.add_oxide(place, atom)?;
            if locants.is_empty() && is_element(&self.workshop, parent) {
                self.lower_charge(parent);
            }
        }
        for oxide in oxides {
            self.workshop.absorb(oxide, parent)?;
        }
        Ok(())
    }

    /// The group that is oxidized. For words that belong together, as in `nicotinic acid N-oxide`,
    /// it is that of the last word that is a compound.
    fn oxide_group(&self, word: NodeId) -> Result<NodeId, Refusal> {
        let last = if matches!(self.tree.part(word), Part::Words(_)) {
            let words = self.tree.descendants(word);
            let words = words.filter(|word| matches!(self.tree.part(*word), Part::Word(_)));
            let full = words.filter(|word| self.tree.word_kind(*word) == Some(WordKind::Full));
            let found = full.last();
            found.ok_or_else(|| {
                let letters = self.letters(word);
                refused(format!("\"{letters}\" does not say where the oxide is"))
            })?
        } else {
            word
        };
        self.main_group_of(last)
    }

    /// The number of oxygens that an element takes, as in `calcium oxide`. One for other groups.
    fn usual_oxides(&self, parent: FragmentId) -> usize {
        let shop = &self.workshop;
        let atom = shop.fragment(parent).first_atom();
        let Some(atom) = atom.filter(|_| is_element(shop, parent)) else {
            return 1;
        };
        let data = shop.atom(atom);
        let charge = i32::from(data.charge);
        let free = if charge > 0 && charge % 2 == 0 {
            charge
        } else {
            data.oxidation
                .map_or(0, |state| i32::from(state) - shop.bond_sum(atom))
        };
        if free > 0 && free % 2 == 0 {
            usize::try_from(free / 2).unwrap_or(1)
        } else {
            1
        }
    }

    /// The oxygen takes two charges of an ion such as `[Fe+2]`.
    fn lower_charge(&mut self, parent: FragmentId) {
        if let Some(atom) = self.workshop.fragment(parent).first_atom() {
            let atom = self.workshop.atom_mut(atom);
            if atom.charge >= 2 {
                atom.charge -= 2;
            }
        }
    }
}

fn is_element(shop: &Workshop, fragment: FragmentId) -> bool {
    let kind = shop.fragment(fragment).kind;
    matches!(kind, FragmentKind::Group(GroupKind::ElementaryAtom, _))
}

/// The best place in a group: the heteroatom of a suffix, any other heteroatom, a double bond, a
/// bond of a conjugated ring, and at last an oxygen, as in `propan-2-one oxide`.
fn find_place(shop: &Workshop, fragment: FragmentId) -> Option<OxidePlace> {
    let data = shop.fragment(fragment);
    if is_element(shop, fragment) {
        return data.first_atom().map(OxidePlace::Atom);
    }
    let is_carbon = |atom: AtomId| shop.atom(atom).element == Element::CARBON;
    let is_oxygen = |atom: AtomId| shop.atom(atom).element == Element::OXYGEN;
    let in_suffix = |atom: AtomId| shop.atom(atom).role == AtomRole::Suffix;
    let find = |wanted: &dyn Fn(AtomId) -> bool| {
        let mut atoms = data.atoms().iter().copied();
        atoms.find(|atom| wanted(*atom))
    };
    let hetero = |atom| !is_carbon(atom) && !is_oxygen(atom);
    let first = find(&|atom| in_suffix(atom) && hetero(atom)).or_else(|| find(&hetero));
    if let Some(atom) = first {
        return Some(OxidePlace::Atom(atom));
    }
    let is_pending = |atom: AtomId| shop.atom(atom).conjugation == Conjugation::Pending;
    let find_bond = |wanted: &dyn Fn(BondId, [AtomId; 2]) -> bool| {
        let mut bonds = data.bonds().iter().copied();
        bonds.find_map(|bond| {
            let ends = shop.bond(bond).ends();
            let fits = ends.into_iter().all(is_carbon) && wanted(bond, ends);
            fits.then_some(OxidePlace::Bond(ends))
        })
    };
    find_bond(&|bond, _| shop.bond(bond).order == BondOrder::Double)
        .or_else(|| find_bond(&|_, ends| ends.into_iter().all(is_pending)))
        .or_else(|| {
            let last = find(&|atom| in_suffix(atom) && !is_carbon(atom));
            let last = last.or_else(|| find(&|atom| !is_carbon(atom)));
            last.map(OxidePlace::Atom)
        })
}

impl Workshop {
    fn add_oxide(&mut self, place: OxidePlace, oxide: AtomId) -> Result<(), Refusal> {
        let ends = match place {
            OxidePlace::Atom(atom) => return self.oxidize(atom, oxide),
            OxidePlace::Bond(ends) => ends,
        };
        let [from, to] = ends;
        if let Some(bond) = self.bond_between(from, to) {
            self.bond_mut(bond).order = BondOrder::Single;
        }
        for end in ends {
            self.atom_mut(end).conjugation = Conjugation::None;
            self.add_bond(end, oxide, BondOrder::Single)?;
        }
        Ok(())
    }

    /// Binds an oxide with a double bond, or with a single one and two charges when the atom has no
    /// room, as in `pyridine oxide`.
    /// `StructureBuilder.formAppropriateBondToOxideAndAdjustCharges`
    fn oxidize(&mut self, atom: AtomId, oxide: AtomId) -> Result<(), Refusal> {
        let used = self.bond_sum(atom) + self.open_order(atom);
        let limit = |shop: &Self| {
            let atom = shop.atom(atom);
            let limit = highest_valence(atom.element.known()?, atom.charge);
            limit.map(i32::from)
        };
        if limit(self).is_none_or(|limit| used + 2 <= limit) {
            // Some names give the valence with the oxide already in it.
            let is_exact = matches!(self.atom(atom).valence, Valence::Exactly(_));
            if !(is_exact && self.has_room_for(atom, BondOrder::Double)) {
                self.atom_mut(atom).add_charge(0, 2);
            }
            self.add_bond(atom, oxide, BondOrder::Double)?;
            return Ok(());
        }
        let no_room = || refused("an atom has no room for an oxide");
        if self.atom(atom).charge != 0 || self.atom(oxide).charge != 0 {
            return Err(no_room());
        }
        self.atom_mut(atom).add_charge(1, 1);
        self.atom_mut(oxide).add_charge(-1, -1);
        if limit(self).is_some_and(|limit| used + 1 > limit) {
            return Err(no_room());
        }
        self.add_bond(atom, oxide, BondOrder::Single)?;
        Ok(())
    }
}
