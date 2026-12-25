//! What each compound inside a part of a salt can do: carry a charge, give a proton, take one, bind
//! a metal.

use crate::molecule::{Atom, AtomIndex, Bond, BondOrder, Element, Molecule};

/// What a compound has for a metal, the least first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default)]
pub(super) enum Ligand {
    #[default]
    No,
    /// A lone pair, a negative charge or a double bond.
    Weak,
    /// A negative carbon, as `carbanide` has and `cyanide` has not. It binds even magnesium and
    /// lithium.
    Carbanion,
}

/// Atoms that bonds hold together.
#[derive(Debug, Default)]
pub(super) struct Piece {
    pub(super) atoms: Vec<AtomIndex>,
    pub(super) charge: i32,
    pub(super) is_acid: bool,
    pub(super) is_base: bool,
    pub(super) ligand: Ligand,
    pub(super) metals: Vec<Element>,
}

/// A molecule with the bonds of each atom.
#[derive(Debug)]
pub(super) struct Graph<'part> {
    molecule: &'part Molecule,
    bonds: Vec<Vec<&'part Bond>>,
}

/// The other end of a bond.
#[derive(Debug, Clone, Copy)]
struct Neighbour {
    atom: AtomIndex,
    element: Element,
    order: BondOrder,
}

impl Piece {
    /// The compounds of a part. `sodium acetate` has two.
    pub(super) fn all(molecule: &Molecule) -> Vec<Self> {
        let graph = Graph::new(molecule);
        let mut seen = vec![false; molecule.atoms().len()];
        let mut pieces = Vec::new();
        for start in 0..seen.len() {
            let mut piece = Self::default();
            let mut waiting = vec![AtomIndex(start)];
            let mut is_new = false;
            while let Some(atom) = waiting.pop() {
                let Some(seen) = seen.get_mut(atom.0).filter(|seen| !**seen) else {
                    continue;
                };
                *seen = true;
                is_new = true;
                piece.take(&graph, atom);
                waiting.extend(graph.around(atom).map(|other| other.atom));
            }
            if is_new {
                pieces.push(piece);
            }
        }
        pieces
    }

    fn take(&mut self, graph: &Graph<'_>, atom: AtomIndex) {
        let Some(data) = graph.molecule.atoms().get(atom.0) else {
            return;
        };
        self.atoms.push(atom);
        self.charge += i32::from(data.charge);
        if data.element.is_metal() {
            self.metals.push(data.element);
        }
        self.is_acid |= graph.gives_proton(atom);
        self.is_base |= graph.takes_proton(atom);
        self.ligand = self.ligand.max(graph.ligand(atom, *data));
    }
}

impl<'part> Graph<'part> {
    pub(super) fn new(molecule: &'part Molecule) -> Self {
        let mut bonds = vec![Vec::new(); molecule.atoms().len()];
        for bond in molecule.bonds() {
            for end in bond.ends {
                if let Some(bonds) = bonds.get_mut(end.0) {
                    bonds.push(bond);
                }
            }
        }
        Self { molecule, bonds }
    }

    fn around(&self, atom: AtomIndex) -> impl Iterator<Item = Neighbour> {
        let bonds = self.bonds.get(atom.0).into_iter().flatten();
        bonds.filter_map(move |bond| {
            let [first, second] = bond.ends;
            let other = if first == atom { second } else { first };
            Some(Neighbour {
                atom: other,
                element: self.molecule.atoms().get(other.0)?.element,
                order: bond.order,
            })
        })
    }

    /// The neighbours that are not hydrogen, such as the deuterium of `(2H)ammonia`.
    fn heavy(&self, atom: AtomIndex) -> impl Iterator<Item = Neighbour> {
        let around = self.around(atom);
        around.filter(|other| other.element != Element::HYDROGEN)
    }

    fn ligand(&self, atom: AtomIndex, data: Atom) -> Ligand {
        let has = |order| self.around(atom).any(|other| other.order == order);
        let is_carbon = data.element == Element::CARBON;
        if is_carbon && data.charge < 0 && !has(BondOrder::Triple) {
            return Ligand::Carbanion;
        }
        let has_pair = matches!(
            data.element.symbol(),
            "N" | "P" | "As" | "O" | "S" | "Se" | "Te"
        );
        let has_double_bond = is_carbon && (has(BondOrder::Double) || has(BondOrder::Triple));
        if data.charge < 0 || data.charge == 0 && has_pair || has_double_bond {
            Ligand::Weak
        } else {
            Ligand::No
        }
    }

    /// The hydroxy group of an acid such as acetic, sulfuric or nitric acid, or a hydrogen halide.
    pub(super) fn gives_proton(&self, atom: AtomIndex) -> bool {
        let Some(data) = self.molecule.atoms().get(atom.0) else {
            return false;
        };
        if data.charge != 0 || self.hydrogens(atom) == 0 {
            return false;
        }
        let mut heavy = self.heavy(atom);
        match (heavy.next(), heavy.next()) {
            (None, _) => data.element.is_halogen(),
            (Some(centre), None) => {
                matches!(data.element, Element::OXYGEN | Element::SULFUR)
                    && self.draws_electrons(centre.atom)
            }
            (Some(_), Some(_)) => false,
        }
    }

    /// A hydrogen halide, such as hydrogen chloride.
    pub(super) fn is_hydrohalide(&self, atom: AtomIndex) -> bool {
        let data = self.molecule.atoms().get(atom.0);
        data.is_some_and(|data| data.element.is_halogen()) && self.gives_proton(atom)
    }

    /// The nitrogen of an amine, an imine, a pyridine or a guanidine. The lone pair of an amide, a
    /// nitrile, a pyrrole or a diphenylamine is not free.
    pub(super) fn takes_proton(&self, atom: AtomIndex) -> bool {
        let data = self.molecule.atoms().get(atom.0);
        if !data.is_some_and(|data| data.element == Element::NITROGEN && data.charge == 0) {
            return false;
        }
        let mut has_double_bond = false;
        let mut unsaturated = 0;
        for other in self.heavy(atom) {
            let is_carbon = other.element == Element::CARBON;
            let is_usual = is_carbon
                || other.order == BondOrder::Single
                    && matches!(other.element, Element::NITROGEN | Element::OXYGEN);
            if !is_usual || other.order == BondOrder::Triple || self.draws_electrons(other.atom) {
                return false;
            }
            has_double_bond |= other.order == BondOrder::Double;
            let mut bonds = self.around(other.atom);
            if is_carbon && bonds.any(|bond| bond.order != BondOrder::Single) {
                unsaturated += 1;
            }
        }
        has_double_bond || unsaturated < 2
    }

    /// The hydrogens of an atom, counted or written as in `(2H)`.
    pub(super) fn hydrogens(&self, atom: AtomIndex) -> usize {
        let data = self.molecule.atoms().get(atom.0);
        let counted = data.map_or(0, |data| usize::from(data.hydrogens));
        counted + self.around(atom).count() - self.heavy(atom).count()
    }

    /// The nitrogen of `C=N-OH`.
    pub(super) fn is_oxime(&self, atom: AtomIndex) -> bool {
        let is = |atom: AtomIndex, element| {
            let data = self.molecule.atoms().get(atom.0);
            data.is_some_and(|data| data.element == element && data.charge == 0)
        };
        let has = |element, order| {
            let mut heavy = self.heavy(atom);
            heavy.find(|other| other.element == element && other.order == order)
        };
        let oxygen = has(Element::OXYGEN, BondOrder::Single);
        is(atom, Element::NITROGEN)
            && has(Element::CARBON, BondOrder::Double).is_some()
            && oxygen.is_some_and(|other| self.hydrogens(other.atom) > 0)
    }

    /// An anion whose cation is not beside it, as in the inner salt carnitine. The oxygen of a
    /// nitro group and that of an N-oxide have their cation as a neighbour.
    pub(super) fn is_free_anion(&self, atom: AtomIndex) -> bool {
        let atoms = self.molecule.atoms();
        let charge = |atom: AtomIndex| atoms.get(atom.0).map_or(0, |atom| atom.charge);
        charge(atom) < 0 && self.around(atom).all(|other| charge(other.atom) <= 0)
    }

    /// Whether an atom has a double bond to oxygen or sulfur, or is the carbon of a nitrile.
    fn draws_electrons(&self, atom: AtomIndex) -> bool {
        self.around(atom).any(|other| match other.order {
            BondOrder::Single => false,
            BondOrder::Double => matches!(
                other.element,
                Element::OXYGEN | Element::SULFUR | Element::SELENIUM
            ),
            BondOrder::Triple => other.element == Element::NITROGEN,
        })
    }
}
