//! Makes a fragment from a text.

use std::collections::BTreeMap;

use super::atom_text::{AtomText, WrittenHydrogens};
use super::centres::{Centre, Centres};
use super::double_bonds::{Slashes, place_sides};
use super::symbols::{Cursor, Problem, Slash, Symbol, bond_order};
use super::{hydrogens, labels};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, AtomMark, AtomRole, Place, Valence, WorkAtom};
use crate::fragment::fragments::{EndOrigin, FragmentId, FragmentKind, OpenEnd};
use crate::fragment::workshop::Workshop;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::groups::{Labels, Notation};

/// Adds the fragment of a table text to the workshop. `SMILESFragmentBuilder.build`
///
/// The atoms are in the order of the text. The hydrogens of a metal, as in `[NaH]`, are atoms too
/// and come after all the others, without a label. An empty text gives an empty fragment.
pub(crate) fn fragment(
    shop: &mut Workshop,
    kind: FragmentKind,
    text: &Notation,
    labels: &Labels,
    budget: &mut Budget,
) -> Result<FragmentId, Refusal> {
    let id = shop.add_fragment(kind);
    let text = text.as_str();
    if text.is_empty() {
        return Ok(id);
    }
    let drawn = Drawing::new(shop, budget, id).draw(text, labels);
    drawn.map_err(|problem| match problem {
        Problem::Wrong(reason) => Refusal::Contradiction(format!("{reason} in {text}")),
        Problem::Refused(refusal) => refusal,
    })?;
    Ok(id)
}

/// A fragment while its text is being read.
#[derive(Debug)]
struct Drawing<'name> {
    shop: &'name mut Workshop,
    budget: &'name mut Budget,
    fragment: FragmentId,
    role: AtomRole,
    /// The open end in front of the text.
    first_end: Option<BondOrder>,
    /// Where the text goes on.
    front: Front,
    /// The atoms to which the open branches go back.
    branches: Vec<Option<AtomId>>,
    /// The ring bonds with one end, by their numbers.
    openings: BTreeMap<u8, Opening>,
    centres: Centres,
    slashes: Slashes,
    /// The atoms whose number of hydrogens is written.
    written: Vec<(AtomId, u8)>,
}

/// The atom that binds next, and what is known about its bond.
#[derive(Debug, Clone, Copy, Default)]
struct Front {
    atom: Option<AtomId>,
    order: Option<BondOrder>,
    slash: Option<Slash>,
}

/// The first end of a ring bond.
#[derive(Debug, Clone, Copy)]
struct Opening {
    atom: AtomId,
    order: Option<BondOrder>,
    slash: Option<Slash>,
    /// The place that is kept for the other end when the atom is a stereocentre.
    place: Option<usize>,
}

impl<'name> Drawing<'name> {
    fn new(shop: &'name mut Workshop, budget: &'name mut Budget, fragment: FragmentId) -> Self {
        let role = match shop.fragment(fragment).kind {
            FragmentKind::Suffix => AtomRole::Suffix,
            FragmentKind::Other | FragmentKind::Group(..) => AtomRole::Main,
        };
        Self {
            shop,
            budget,
            fragment,
            role,
            first_end: None,
            front: Front::default(),
            branches: Vec::new(),
            openings: BTreeMap::new(),
            centres: Centres::default(),
            slashes: Slashes::new(),
            written: Vec::new(),
        }
    }

    fn draw(mut self, text: &str, labels: &Labels) -> Result<(), Problem> {
        self.budget
            .spend(u64::try_from(text.len()).unwrap_or(u64::MAX))?;
        self.first_end = text.chars().next().and_then(bond_order);
        let mut inside = text.chars();
        if self.first_end.is_some() {
            inside.next();
        }
        let last_end = inside.clone().next_back().and_then(bond_order);
        if last_end.is_some() {
            inside.next_back();
        }
        let mut cursor = Cursor::new(inside.as_str());
        while let Some(symbol) = cursor.next_symbol()? {
            self.add(symbol)?;
        }
        self.expect_no_bond()?;
        self.finish(last_end, labels)
    }

    fn add(&mut self, symbol: Symbol) -> Result<(), Problem> {
        match symbol {
            Symbol::Atom(text) => self.add_atom(&text)?,
            Symbol::Order(order) => {
                self.expect_no_bond()?;
                self.front.order = Some(order);
            }
            Symbol::Slash(slash) => {
                self.expect_no_bond()?;
                self.front.slash = Some(slash);
            }
            Symbol::Ring(number) => {
                let atom = self.front.atom.ok_or(NO_ATOM)?;
                match self.openings.remove(&number) {
                    Some(opening) => self.close_ring(opening, atom)?,
                    None => self.open_ring(number, atom),
                }
                self.front = Front::at(atom);
            }
            Symbol::BranchStart => {
                self.expect_no_bond()?;
                self.branches.push(self.front.atom);
            }
            Symbol::BranchEnd => {
                self.expect_no_bond()?;
                let atom = self.branches.pop();
                self.front.atom = atom.ok_or(Problem::Wrong("a branch ends and never starts"))?;
            }
            Symbol::Gap => {
                self.expect_no_bond()?;
                self.front.atom = None;
            }
        }
        Ok(())
    }

    /// Refuses a second sign for the same bond, and a sign that no atom follows.
    fn expect_no_bond(&self) -> Result<(), Problem> {
        if self.front.order.is_some() || self.front.slash.is_some() {
            return Err(Problem::Wrong("a bond has two signs or no second atom"));
        }
        Ok(())
    }

    fn add_atom(&mut self, text: &AtomText) -> Result<(), Problem> {
        let front = self.front;
        let is_first = self.shop.fragment(self.fragment).atoms().is_empty();
        let mut atom = WorkAtom::new(text.element);
        atom.role = self.role;
        atom.isotope = text.isotope;
        atom.charge = text.charge;
        atom.conjugation = text.conjugation;
        if let Some(valence) = text.valence {
            atom.valence = Valence::Exactly(valence);
        }
        let id = self.shop.add_atom(self.fragment, atom, self.budget)?;
        if text.has_indicated_hydrogen() {
            let fragment = self.shop.fragment_mut(self.fragment);
            fragment.indicated_hydrogens.push(id);
        }
        if let Some(before) = front.atom {
            self.join([before, id], front.order, front.slash)?;
            self.centres.add(before, id);
        } else if front.order.is_some() || front.slash.is_some() {
            return Err(NO_ATOM);
        }
        if let Some(turn) = text.turn {
            // The open end of a sugar such as `-[C@H]` is where the hydroxy group was.
            let replaced = is_first && self.first_end == Some(BondOrder::Single);
            let before = front
                .atom
                .map(Place::Atom)
                .or_else(|| replaced.then_some(Place::DeoxyHydrogen));
            let centre = Centre::new(turn, before);
            let centre = if text.hydrogens == WrittenHydrogens::Count(0) {
                centre
            } else {
                centre.with_hydrogen()
            };
            self.centres.insert(id, centre);
        }
        if let WrittenHydrogens::Count(count) = text.hydrogens
            && text.valence.is_none()
        {
            self.written.push((id, count));
        }
        self.front = Front::at(id);
        Ok(())
    }

    fn join(
        &mut self,
        [from, to]: [AtomId; 2],
        order: Option<BondOrder>,
        slash: Option<Slash>,
    ) -> Result<(), Problem> {
        let order = order.unwrap_or(BondOrder::Single);
        let bond = self.shop.add_bond(from, to, order)?;
        if let Some(slash) = slash {
            self.slashes.insert(bond, slash);
        }
        Ok(())
    }

    fn open_ring(&mut self, number: u8, atom: AtomId) {
        let opening = Opening {
            atom,
            order: self.front.order,
            slash: self.front.slash,
            place: self.centres.reserve(atom),
        };
        self.openings.insert(number, opening);
    }

    /// `SMILESFragmentBuilder.processRingClosure`
    fn close_ring(&mut self, opening: Opening, atom: AtomId) -> Result<(), Problem> {
        let order = match (opening.order, self.front.order) {
            (Some(first), Some(second)) if first != second => {
                return Err(Problem::Wrong("a ring bond has two orders"));
            }
            (first, second) => first.or(second),
        };
        // A slash is read away from the atom behind which it stands.
        if self.front.slash.is_some() {
            if opening.slash == self.front.slash {
                return Err(Problem::Wrong("the slashes of a ring bond disagree"));
            }
            self.join([atom, opening.atom], order, self.front.slash)?;
        } else {
            self.join([opening.atom, atom], order, opening.slash)?;
        }
        self.centres.add(atom, opening.atom);
        if let Some(place) = opening.place {
            self.centres.fill(opening.atom, place, atom);
        }
        Ok(())
    }

    /// Does what needs the whole text. The hydrogens come after the open ends, which count as
    /// bonds, and after the labels, which the hydrogens of a metal do not get.
    fn finish(self, last_end: Option<BondOrder>, labels: &Labels) -> Result<(), Problem> {
        if !self.openings.is_empty() {
            return Err(Problem::Wrong("a ring bond has one end"));
        }
        if !self.branches.is_empty() {
            return Err(Problem::Wrong("a branch does not end"));
        }
        let atoms = self.shop.fragment(self.fragment).atoms().to_vec();
        let ends = [
            (self.first_end, atoms.first().copied()),
            (last_end, self.front.atom),
        ];
        for (order, atom) in ends {
            if let Some(order) = order {
                let end = OpenEnd::new(atom.ok_or(NO_ATOM)?, order, EndOrigin::Named);
                self.shop.fragment_mut(self.fragment).open_ends.push(end);
            }
        }
        labels::apply(self.shop, &atoms, labels)?;
        self.centres.finish(self.shop)?;
        place_sides(self.shop, self.fragment, &self.slashes)?;
        for (atom, count) in self.written {
            hydrogens::apply(self.shop, atom, count, self.budget)?;
        }
        self.shop.find_ring_atoms(self.fragment, self.budget)?;
        for atom in atoms {
            // Phosphonate has P=O. The chain ClClClCl of "tetrachloranyl" is no such group.
            let mut bonds = self.shop.atom(atom).bonds().iter();
            let has_multiple = bonds.any(|bond| self.shop.bond(*bond).order != BondOrder::Single);
            if has_multiple && self.shop.raised_with_hydrogen(atom).is_some() {
                self.shop.atom_mut(atom).marks.push(AtomMark::HigherValence);
            }
        }
        Ok(())
    }
}

impl Front {
    fn at(atom: AtomId) -> Self {
        Self {
            atom: Some(atom),
            ..Self::default()
        }
    }
}

const NO_ATOM: Problem = Problem::Wrong("a bond or a ring number needs an atom");
