//! What a node of the tree is.

use super::functions::{FunctionalClass, FunctionalGroup, Modifier};
use super::groups::{Group, Notation};
use super::suffixes::{Infix, Suffix};
use super::terms::{
    AlkaneShape, Fraction, Heteroatom, Hydro, HydrocarbonRings, IsotopeSystem, LocantStyle,
    Multiplier, PolySpiro, StereoTerm, Subtraction,
};
use super::word_rules::{Word, WordGroup};
use crate::locant::Locant;
use crate::molecule::BondOrder;

/// What a part of a name is.
///
/// There is a variant for each kind of token in `resources/`, and for each part that OPSIN makes
/// while it cleans a tree. The comment of a variant gives the name of its element in OPSIN where
/// ours is different.
///
/// A variant that starts with `Written`, and any other without data, holds nothing but its
/// letters: they are in [`super::Node::text`]. The first step of the components takes the
/// `Written` parts apart, so no later step has to read a text.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Part {
    // Parts that hold others
    /// The whole name. `molecule`
    Name {
        /// Whether the name says that it is a salt.
        is_salt: bool,
    },
    /// Words that belong together, such as those of an ester. `wordRule`
    Words(WordGroup),
    /// One word.
    Word(Word),
    /// The main part of a word, such as `propane` in `2-methylpropane`.
    Root,
    /// A part that replaces hydrogen, such as `methyl`.
    Substituent,
    /// Several parts that act as one.
    Bracket(BracketOrigin),
    /// What a word such as `ether` or `oxime` is made of.
    FunctionalTerm,

    // Atoms
    /// `prop`, `benzene`, `chloro`
    Group(Box<Group>),
    /// A group that takes the place of a suffix, as the acid in `benzeneacetic acid`.
    /// `conjunctiveSuffixGroup`
    ConjunctiveGroup(Box<Group>),
    /// `oxa`, `aza`
    Heteroatom(Heteroatom),
    /// A part of the number in the name of an alkane, such as `do` and `dec`.
    /// `alkaneStemComponent`
    AlkaneCount(u16),
    /// `tert-`, `iso`. `None` for the letters `n-`, `i-` and `s-`, whose meaning depends on what
    /// follows. `alkaneStemModifier`
    AlkaneShape(Option<AlkaneShape>),
    /// `[10]annulene`
    Annulen,
    /// `acene`, `helicene`. `hydrocarbonFusedRingSystem`
    HydrocarbonRings(HydrocarbonRings),

    // Suffixes and what changes them
    /// `ol`, `oic`, `yl`
    Suffix(Box<Suffix>),
    /// `sulfon` in `sulfonamide`: what stands between the group and the suffix.
    SuffixPrefix(Notation),
    /// `thio` in `thioic`
    Infix(Infix),
    /// `an`, `en`, `yn`: the order of a bond in a chain or a ring. `unsaturator`
    Unsaturation(BondOrder),
    /// The letters `ine`, which may be the end of `amine` or of a ring.
    Ine,
    /// `acid`
    AcidWord,
    /// `OS-acid`: which atom of a peroxy acid has the hydrogen. `acidSymbols`
    AcidSymbols,

    // Words of functional class names
    /// `acetal`, `ester`
    FunctionalClass(FunctionalClass),
    /// `oxime`, `chloride`
    FunctionalGroup(FunctionalGroup),
    /// `poly`, `cyclo`. `functionalModifier`
    Modifier(Modifier),

    // Positions and numbers
    /// Positions as they stand in the name, such as `1,N,4(2H)-`. `locant`
    WrittenLocants(LocantStyle),
    /// Positions that are read: `1,3` gives two. `locant`
    Locants { style: LocantStyle, at: Vec<Locant> },
    /// `o-`, `meta-`. Reading it needs the parts that follow, and gives [`Part::Locants`].
    OrthoMetaPara,
    /// The positions where a multiplied root binds, as `4,4'` in `4,4'-methylenedibenzene`.
    /// `multiplicativeLocant`
    MultiplicativeLocants(Vec<Locant>),
    /// `1,2:3,4-`, `1,1':4',1''-`. `colonOrSemiColonDelimitedLocant`
    WrittenLocantSets,
    /// `di`, `bis`
    Multiplier(Multiplier),
    /// `hemi`, `sesqui`. `fractionalMultiplier`
    Fraction(Fraction),
    /// `1lambda4,3-`
    WrittenLambda,
    /// The number of bonds of the atom at [`super::Node::locants`]. `lambdaConvention`
    Lambda(u8),
    /// `(2+)`: the charge of the atom before it. `chargeSpecifier`
    Charge(i8),
    /// `(II)`: the oxidation state of the atom before it. `oxidationNumberSpecifier`
    OxidationNumber(u8),

    // Hydrogens
    /// `hydro`
    Hydro(Hydro),
    /// `1H,3H-`
    WrittenHydrogens,
    /// One hydrogen of a ring, at [`super::Node::locants`]. `indicatedHydrogen`
    IndicatedHydrogen,
    /// One hydrogen that a suffix brings with it, at [`super::Node::locants`]. `addedHydrogen`
    AddedHydrogen,
    /// A double bond at [`super::Node::locants`] that a hydrogen has pushed there. `delta`
    Delta,
    /// `deoxy`, `anhydro`. `subtractivePrefix`
    Subtraction(Subtraction),

    // Rings
    /// `cyclo`
    Cyclo,
    /// `cyclo[2.2.1]`. `vonBaeyer`
    WrittenBicycle,
    /// `spiro[4.5]`. `spiro`
    WrittenSpiro,
    /// `[2,3-b]`. `fusion`
    WrittenFusion,
    /// `epoxy`, `methano` before a fused ring system. `fusedRingBridge`
    RingBridge(Notation),
    /// The letter `o` that makes a bridge of the group before it, as in `benzeno`.
    /// `bridgeFormingO`
    BridgeEnding,
    /// `spirobi`, `spiro` between components. `polyCyclicSpiro`
    PolySpiro(PolySpiro),
    /// `1,2'-` between the components of a spiro system. `spiroLocant`
    WrittenSpiroLocants,
    /// `bi`, `ter`: the same ring several times in a row. `ringAssemblyMultiplier`
    RingAssembly(u16),
    /// `1(1,3)`: the ring at each place of a phane. `phaneLocants`
    WrittenPhaneLocants,

    // Sugars and peptides
    /// `pyran` in `pyranose`: the number of ring atoms. `carbohydrateRingSize`
    SugarRing(u8),
    /// `(1->4)`. `biochemicalLinkage`
    WrittenLinkage,

    // Configurations and isotopes
    /// `R`, `cis`, `alpha`
    Stereo(StereoTerm),
    /// `2-14C`. `isotopeSpecification`
    WrittenIsotopes(IsotopeSystem),

    // Signs
    /// `(`
    OpenBracket,
    /// `)`
    CloseBracket,
    /// `[` that belongs to a term, as in `spiro[benzene...]`. `structuralOpenBracket`
    StructuralOpenBracket,
    /// `]` that belongs to a term. `structuralCloseBracket`
    StructuralCloseBracket,
    /// `-` or `,` without a meaning of its own.
    Hyphen,
}

/// Where a [`Part::Bracket`] comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum BracketOrigin {
    /// The name has it.
    Written,
    /// The rules put it there, as around `chloromethyl` in `chloromethylbenzene`.
    Implied,
}

impl Part {
    /// The group, for a part that has atoms of its own.
    pub(crate) fn group(&self) -> Option<&Group> {
        if let Self::Group(group) | Self::ConjunctiveGroup(group) = self {
            Some(group)
        } else {
            None
        }
    }

    pub(crate) fn group_mut(&mut self) -> Option<&mut Group> {
        if let Self::Group(group) | Self::ConjunctiveGroup(group) = self {
            Some(group)
        } else {
            None
        }
    }

    /// The positions that it lists, once they are read.
    pub(crate) fn positions(&self) -> Option<&[Locant]> {
        if let Self::Locants { at, .. } = self {
            Some(at)
        } else {
            None
        }
    }

    /// How many times a multiplier asks for the next part.
    pub(crate) fn count(&self) -> Option<u16> {
        if let Self::Multiplier(multiplier) = self {
            Some(multiplier.count)
        } else {
            None
        }
    }

    pub(crate) fn suffix(&self) -> Option<&Suffix> {
        if let Self::Suffix(suffix) = self {
            Some(suffix)
        } else {
            None
        }
    }

    pub(crate) fn suffix_mut(&mut self) -> Option<&mut Suffix> {
        if let Self::Suffix(suffix) = self {
            Some(suffix)
        } else {
            None
        }
    }
}
