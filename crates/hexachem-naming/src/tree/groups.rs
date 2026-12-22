//! Groups: the parts of a name that have atoms, such as `prop`, `benzene` or `acet`.

use std::num::NonZeroU16;
use std::sync::Arc;

use super::table_enum::table_enum;
use crate::locant::Locant;
use crate::molecule::BondOrder;

/// A SMILES text of the tables, with the additions of OPSIN. The module `notation` reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Notation(Arc<str>);

impl Notation {
    pub(crate) fn new(smiles: &str) -> Self {
        Self(smiles.into())
    }

    pub(crate) fn as_str(&self) -> &str {
        &self.0
    }
}

/// The place of an atom in the [`Notation`] of its group. The first atom has rank 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct AtomRank(NonZeroU16);

impl AtomRank {
    /// `None` for 0, because the tables count from 1.
    pub(crate) fn new(rank: u16) -> Option<Self> {
        NonZeroU16::new(rank).map(Self)
    }

    /// The same place, counted from 0.
    pub(crate) fn offset(self) -> usize {
        usize::from(self.0.get()) - 1
    }
}

/// An atom of a group, as the tables name it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum AtomPlace {
    Rank(AtomRank),
    Locant(Locant),
}

/// A part of a name that has atoms, and what the tables say about it.
///
/// Positions that the name gives to the group are in [`super::Node::locants`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Group {
    pub(crate) kind: GroupKind,
    pub(crate) subkind: GroupSubkind,
    pub(crate) structure: Notation,
    pub(crate) labels: Labels,
    pub(crate) traits: Vec<GroupTrait>,
    /// Where the group binds as a substituent, in the order of use.
    pub(crate) open_ends: Vec<AtomRank>,
    /// The acid oxygens, which an ester or a salt changes.
    pub(crate) acid_sites: Vec<AtomRank>,
    /// How many of the acid sites the name takes away, as `hydrogen` in `hydrogen sulfate` does.
    pub(crate) acid_sites_lost: u16,
    /// The atoms that take the suffixes, in order. The name cannot change them.
    pub(crate) suffix_sites: Vec<AtomRank>,
    /// The atoms that take the suffixes when the name gives no position.
    pub(crate) usual_suffix_sites: Vec<AtomRank>,
    /// The atom that takes a substituent when the name gives no position.
    pub(crate) entry: Option<AtomPlace>,
    /// The positions that may stand in front of the group and belong to it, as in `1,3-xylene`.
    pub(crate) front_locants: Vec<Locant>,
    /// What to add to [`Group::structure`], in order.
    pub(crate) additions: Vec<Addition>,
    /// The open chain of a sugar, when [`Group::structure`] is the ring.
    pub(crate) open_chain: Option<Notation>,
    /// The labels that the atoms get when the group is a part of a fused ring system, one list for
    /// each atom. Empty when the usual rules number the system.
    pub(crate) fused_labels: Vec<Vec<Locant>>,
    /// The order of the ring atoms, clockwise, that says which side alpha and beta are on.
    pub(crate) face_order: Vec<FaceAtom>,
    /// The oxidation states of a metal.
    pub(crate) oxidation: Option<OxidationStates>,
    /// The number of open ends, once it is known that the group joins several others.
    pub(crate) joined_ends: Option<u16>,
}

impl Group {
    /// A group about which the tables say nothing more.
    pub(crate) const fn new(kind: GroupKind, subkind: GroupSubkind, structure: Notation) -> Self {
        Self {
            kind,
            subkind,
            structure,
            labels: Labels::None,
            traits: Vec::new(),
            open_ends: Vec::new(),
            acid_sites: Vec::new(),
            acid_sites_lost: 0,
            suffix_sites: Vec::new(),
            usual_suffix_sites: Vec::new(),
            entry: None,
            front_locants: Vec::new(),
            additions: Vec::new(),
            open_chain: None,
            fused_labels: Vec::new(),
            face_order: Vec::new(),
            oxidation: None,
            joined_ends: None,
        }
    }

    pub(crate) fn has(&self, asked: GroupTrait) -> bool {
        self.traits.contains(&asked)
    }
}

/// The labels of the atoms of a group.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Labels {
    /// The atoms have no labels, or get them later. The text `none`.
    None,
    /// 1, 2, 3 and so on, in the order of the atoms. The text `numeric`.
    Numeric,
    /// The rules for fused rings give them. The text `fusedRing`.
    FusedRing,
    /// One list for each atom. An atom may have no label or several.
    Listed(Vec<Vec<Locant>>),
}

table_enum! {
    /// Yes or no questions about a group. The text is the name of the attribute.
    GroupTrait {
        /// It can join two groups in multiplicative names, as `oxy` does.
        Joiner = "usableAsAJoiner",
        /// A radical before it can bind to it in additive names, as in `ethyleneoxy`.
        AdditiveBonds = "acceptsAdditiveBonds",
        /// It binds with one double or two single bonds, as `imino` does.
        IminoLike = "iminoLike",
        /// The natural compound is the mirror image of the one in the table.
        NaturalIsMirrorImage = "naturalEntIsOpposite",
        /// Its bonds to the other groups are made. No table has it.
        Resolved = "resolved",
    }
}

/// Something that a trivial name has more than its structure, as the methyl groups of `xylene`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Addition {
    pub(crate) what: Added,
    pub(crate) place: AdditionPlace,
    /// The label of the added atom.
    pub(crate) label: Option<Locant>,
}

/// What an [`Addition`] adds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Added {
    /// A group that replaces hydrogen. The attribute `addGroup`.
    Group(Notation),
    /// An atom that replaces the one at the place. The attribute `addHeteroAtom`.
    Heteroatom(Notation),
    /// A higher order for a bond. The attribute `addBond`.
    Bond(BondOrder),
}

/// Where an [`Addition`] goes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum AdditionPlace {
    /// Always there. The words `id` and `locant`.
    Fixed(AtomPlace),
    /// There when the name gives no position. The words `defaultId` and `defaultLocant`.
    Usual(AtomPlace),
    /// Where the name says, and the name has to say it. The place `required`.
    Required,
    /// The table names no place, as for the double bond of a ring name in `-ole`.
    Unstated,
}

/// An atom of [`Group::face_order`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FaceAtom {
    Locant(Locant),
    /// The oxygen of the ring, which has no label. The text `UnlabelledO`.
    UnlabelledOxygen,
}

/// The oxidation states of a metal. The text `2,3:6` gives 2 and 3 as the common ones, 6 at most.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct OxidationStates {
    /// The common ones, the lowest first.
    pub(crate) common: Vec<u8>,
    pub(crate) highest: u8,
}

table_enum! {
    /// The kind of a group, which decides which suffix rules apply to it.
    GroupKind {
        /// `prop`, `disila`
        Chain = "chain",
        /// `benzene`
        Ring = "ring",
        /// `acet`, which needs a suffix.
        AcidStem = "acidStem",
        /// `alan`
        AminoAcid = "aminoAcid",
        /// `gluc`
        Carbohydrate = "carbohydrate",
        /// `sulfon`
        ChalcogenAcidStem = "chalcogenAcidStem",
        /// `sodium`
        ElementaryAtom = "elementaryAtom",
        /// `phosphor`
        NonCarboxylicAcid = "nonCarboxylicAcid",
        /// `water`
        SimpleGroup = "simpleGroup",
        /// `chloro`
        Substituent = "substituent",
    }
}

table_enum! {
    /// What is special about a group within its [`GroupKind`].
    GroupSubkind {
        AlkaneStem = "alkaneStem",
        Amyl = "amyl",
        ApioFuranose = "apioFuranose",
        ArylSubstituent = "arylSubstituent",
        Biochemical = "biochemical",
        CarbohydrateStemAldose = "carbohydrateStemAldose",
        CarbohydrateStemKetose = "carbohydrateStemKetose",
        CyclicUnsaturableHydrocarbon = "cyclicUnsaturableHydrocarbon",
        /// `thio`, `hydrazono` and the like when they only replace oxygen.
        DedicatedReplacementPrefix = "dedicatedFunctionalReplacementPrefix",
        EndInAn = "endInAn",
        EndInIc = "endInIc",
        EndInIne = "endInIne",
        /// It bridges two atoms of the same group, as `epoxy` does. No table has it.
        EpoxyLike = "epoxyLike",
        FusionRing = "fusionRing",
        GroupStem = "groupStem",
        HalideOrPseudoHalide = "halideOrPseudoHalide",
        HantzschWidman = "hantzschWidman",
        HeteroStem = "heteroStem",
        MultiRadicalSubstituent = "multiRadicalSubstituent",
        NoAcyl = "noAcyl",
        None = "none",
        /// A metal whose oxidation state is in its name, as in `ferrous`.
        OusIcAtom = "ousIcAtom",
        OxidoLike = "oxidoLike",
        Perhalogeno = "perhalogeno",
        Phane = "phane",
        Phospho = "phospho",
        Ring = "ring",
        SaltComponent = "saltComponent",
        SimpleGroup = "simpleGroup",
        SimpleSubstituent = "simpleSubstituent",
        Substituent = "substituent",
        SystematicAldose = "systematicCarbohydrateStemAldose",
        /// No table has it.
        SystematicKetose = "systematicCarbohydrateStemKetose",
        YlForAcyl = "ylForAcyl",
        YlForNothing = "ylForNothing",
        YlForYl = "ylForYl",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::table_enum::TableValue as _;

    #[test]
    fn ranks_count_from_one() {
        assert_eq!(AtomRank::new(0), None);
        assert_eq!(AtomRank::new(1).map(AtomRank::offset), Some(0));
    }

    #[test]
    fn a_text_of_the_tables_has_one_variant() {
        let kind = GroupKind::from_table("acidStem");
        assert_eq!(kind, Some(GroupKind::AcidStem));
        assert_eq!(kind.map(|kind| kind.as_table()), Some("acidStem"));
        assert_eq!(GroupKind::from_table("acidstem"), None);
    }
}
