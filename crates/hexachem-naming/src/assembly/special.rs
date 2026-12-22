//! Groups whose charge depends on what they are joined to.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, Conjugation, Valence, WorkAtom};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::valence::pairs;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{GroupKind, GroupSubkind};

/// The nucleosides that get a charge when their nitrogen 7 has a substituent.
const NUCLEOSIDES: [&str; 6] = [
    "adenosin",
    "guanosin",
    "inosin",
    "thioinosin",
    "xanthosin",
    "nucleocidin",
];
const NUCLEOTIDES: [&str; 4] = ["adenylic", "guanylic", "inosinic", "xanthylic"];
const NUCLEOSIDE_ENDINGS: [&str; 8] = [
    "adenylyl",
    "adenosyl",
    "guanylyl",
    "guanosyl",
    "inosinylyl",
    "inosyl",
    "xanthylyl",
    "xanthosyl",
];

impl Draft {
    /// `StructureBuilder.processSpecialCases`
    pub(super) fn settle_special_groups(
        &mut self,
        groups: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for node in groups {
            budget.spend(1)?;
            let (Some(group), Some(fragment)) =
                (self.tree.part(*node).group(), self.fragment(*node))
            else {
                continue;
            };
            let first = self.workshop.fragment(fragment).first_atom();
            let isotope = match self.title(*node) {
                "borodeuteride" | "borodeuterid" => Some(2),
                "borotritide" | "borotritid" => Some(3),
                _ => None,
            };
            if group.subkind == GroupSubkind::OxidoLike {
                if let Some(atom) = first {
                    self.settle_oxido(atom);
                }
            } else if group.kind == GroupKind::AminoAcid {
                self.settle_sulfonium(fragment);
            } else if group.subkind == GroupSubkind::Biochemical {
                self.settle_nucleoside(*node, fragment);
            } else if let (Some(isotope), Some(atom)) = (isotope, first) {
                self.fill_with_isotope(atom, isotope, budget)?;
            }
        }
        Ok(())
    }

    /// `oxido` is a double bond on a metal, on sulfur and on phosphorus, and gives nitrogen a
    /// charge.
    fn settle_oxido(&mut self, oxido: AtomId) {
        let shop = &self.workshop;
        let [bond] = *shop.atom(oxido).bonds() else {
            return;
        };
        let other = shop.bond(bond).other_end(oxido);
        let atom = shop.atom(other);
        let has_oxo = shop
            .neighbours(other)
            .any(|near| self.title_of(shop.atom(near).fragment()) == "oxo");
        if has_oxo {
            // `oxido(trioxo)ruthenium`
            return;
        }
        let kind = shop.fragment(atom.fragment()).kind;
        let is_metal = matches!(kind, FragmentKind::Group(GroupKind::ElementaryAtom, _));
        let is_acid = atom.element == Element::SULFUR || atom.element == Element::PHOSPHORUS;
        let becomes_oxo =
            is_acid && atom.charge == 0 && shop.has_room_for(other, BondOrder::Single);
        let used = shop.bond_sum(other) + shop.open_order(other);
        let is_nitrogen = atom.element == Element::NITROGEN && atom.charge == 0;
        let is_exact = atom.valence == Valence::Exactly(5);
        let is_pending = atom.conjugation == Conjugation::Pending;
        if is_metal || becomes_oxo || is_nitrogen && used == 4 && is_exact {
            self.workshop.atom_mut(oxido).neutralise();
            self.workshop.bond_mut(bond).order = BondOrder::Double;
        } else if is_nitrogen && used == 3 && self.is_amide_ion(other) {
            self.workshop.atom_mut(other).conjugation = Conjugation::None;
        } else if is_nitrogen && (used == 3 && is_pending || used == 4) {
            // `N-oxidopyridine`
            self.workshop.atom_mut(other).add_charge(1, 1);
        }
    }

    /// `4-oxido-1-oxoquinoxalin-1-ium`: the name gives the charge at 1, and the other atoms of the
    /// ring can pair without the nitrogen at 4. OPSIN adds a charge and a hydrogen.
    fn is_amide_ion(&self, nitrogen: AtomId) -> bool {
        let shop = &self.workshop;
        let fragment = shop.atom(nitrogen).fragment();
        let atoms = shop.fragment(fragment).atoms().iter().copied();
        let has_charge = atoms.clone().any(|atom| {
            let data = shop.atom(atom);
            atom != nitrogen && data.element == Element::NITROGEN && data.charge > 0
        });
        let has_double = |atom: AtomId| {
            let mut bonds = shop.atom(atom).bonds().iter();
            bonds.any(|bond| shop.bond(*bond).order == BondOrder::Double)
        };
        let waiting = atoms.filter(|atom| shop.is_pending(*atom) && !has_double(*atom));
        shop.is_pending(nitrogen) && has_charge && waiting.count() % 2 == 1
    }

    /// The sulfur of an amino acid with three bonds, as in S-adenosylmethionine.
    fn settle_sulfonium(&mut self, fragment: FragmentId) {
        for atom in self.workshop.fragment(fragment).atoms().to_vec() {
            let data = self.workshop.atom(atom);
            let is_chalcogen = data.element.is_chalcogen() && data.element != Element::OXYGEN;
            let has_three = data.bonds().len() == 3 && self.workshop.bond_sum(atom) == 3;
            if is_chalcogen && has_three && data.charge == 0 {
                self.workshop.atom_mut(atom).add_charge(1, 1);
            }
        }
    }

    /// `7-methylguanosine` is a cation.
    fn settle_nucleoside(&mut self, group: NodeId, fragment: FragmentId) {
        let title = self.title(group);
        let is_nucleoside = NUCLEOSIDES.contains(&title)
            || NUCLEOTIDES.iter().any(|name| title.contains(name))
            || NUCLEOSIDE_ENDINGS.iter().any(|name| title.ends_with(name));
        let place = Locant::from_normal("7");
        let Some(atom) = self.workshop.atom_at(fragment, &place) else {
            return;
        };
        let data = self.workshop.atom(atom);
        let has_three = data.bonds().len() == 3 && self.workshop.bond_sum(atom) == 3;
        if is_nucleoside
            && has_three
            && data.element == Element::NITROGEN
            && data.conjugation == Conjugation::Pending
            && data.charge == 0
        {
            self.workshop.atom_mut(atom).add_charge(1, 1);
        }
    }

    /// The hydrogens of `borodeuteride` that no substituent replaced.
    fn fill_with_isotope(
        &mut self,
        boron: AtomId,
        isotope: u16,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let fragment = self.workshop.atom(boron).fragment();
        for _ in 0..self.workshop.substitutable_hydrogens(boron) {
            let mut hydrogen = WorkAtom::new(Element::HYDROGEN);
            hydrogen.isotope = Some(isotope);
            let hydrogen = self.workshop.add_atom(fragment, hydrogen, budget)?;
            self.workshop.add_bond(boron, hydrogen, BondOrder::Single)?;
        }
        Ok(())
    }

    /// Gives a metal the charge that its oxidation state leaves when its ligands are taken off.
    /// `StructureBuilder.processOxidationNumbers`
    pub(super) fn settle_oxidation_numbers(&mut self, groups: &[NodeId]) -> Result<(), Refusal> {
        for node in groups {
            let kind = self.tree.part(*node).group().map(|group| group.kind);
            let fragment = self.fragment(*node);
            let Some(fragment) = fragment.filter(|_| kind == Some(GroupKind::ElementaryAtom))
            else {
                continue;
            };
            let shop = &self.workshop;
            let Some(metal) = shop.fragment(fragment).first_atom() else {
                continue;
            };
            let Some(state) = shop.atom(metal).oxidation else {
                continue;
            };
            let bonds = shop.atom(metal).bonds().iter().map(|bond| shop.bond(*bond));
            let charged = bonds.filter(|bond| {
                let ligand = shop.atom(bond.other_end(metal)).fragment();
                !self.is_neutral_ligand(ligand)
            });
            let taken: i32 = charged.map(|bond| pairs(bond.order)).sum();
            let charge = i8::try_from(i32::from(state) - taken);
            let title = self.title(*node);
            let no_charge = |_| refused(format!("\"{title}\" has too many ligands"));
            self.workshop.atom_mut(metal).charge = charge.map_err(no_charge)?;
        }
        Ok(())
    }

    /// Whether a ligand is `carbonyl` or `nitrosyl`.
    fn is_neutral_ligand(&self, fragment: FragmentId) -> bool {
        let kind = self.workshop.fragment(fragment).kind;
        let is_acid = matches!(kind, FragmentKind::Group(GroupKind::NonCarboxylicAcid, _));
        let title = self.title_of(fragment);
        title == "nitrosyl" || title == "carbon" && is_acid
    }
}
