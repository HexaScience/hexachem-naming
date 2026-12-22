//! The small parts of a name: multipliers, stereochemical terms, ring terms and the like.

use super::groups::Notation;
use super::table_enum::table_enum;
use crate::molecule::Element;

/// How many times the next part is there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Multiplier {
    pub(crate) kind: MultiplierKind,
    pub(crate) count: u16,
}

table_enum! {
    /// The series that a multiplier comes from.
    MultiplierKind {
        /// `di`, `tri`
        Basic = "basic",
        /// `bis`, `tris`: the next part has a multiplier or positions of its own.
        Group = "group",
        /// `bi`, `tri` before `cyclo`: the number of rings.
        VonBaeyer = "VonBaeyer",
    }
}

/// `hemi` or `sesqui`: a compound that is there less than once for each of the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Fraction {
    pub(crate) numerator: u16,
    pub(crate) denominator: u16,
}

/// How a list of positions is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum LocantStyle {
    /// `1,3-`
    Plain,
    /// `[1,3]`: the positions of the atoms of one component of a fused ring system.
    Bracketed,
    /// `o-` or `meta-`: relative to another position.
    OrthoMetaPara,
    /// `1(2H)-`: the hydrogens in brackets are a part of their own.
    AddedHydrogen,
}

/// `oxa`, `aza` and the like: an atom that replaces carbon.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Heteroatom {
    pub(crate) structure: Notation,
    /// The number of bonds that the lambda convention gives to the atom.
    pub(crate) lambda: Option<u8>,
}

table_enum! {
    /// The word before the name of an alkane that says how the chain is branched.
    AlkaneShape {
        Normal = "normal",
        Iso = "iso",
        Secondary = "sec",
        Tertiary = "tert",
        Neo = "neo",
    }
}

table_enum! {
    /// How many hydrogens a prefix adds.
    Hydro {
        /// One for each position.
        Hydro = "hydro",
        /// As many as there is room for.
        Perhydro = "perhydro",
    }
}

table_enum! {
    /// The families of fused hydrocarbons whose name counts the rings, such as `tetracene`.
    HydrocarbonRings {
        Acene = "polyacene",
        Alene = "polyalene",
        Aphene = "polyaphene",
        Helicene = "polyhelicene",
        Naphthylene = "polynaphthylene",
        Phenylene = "polyphenylene",
    }
}

table_enum! {
    /// Ring systems that are named by their components and share single atoms.
    PolySpiro {
        /// `spiro[cyclopentane-1,1'-indene]`
        Spiro = "spiro",
        /// `cyclopentanespirocyclobutane`
        SpiroOldMethod = "spiroOldMethod",
        /// `spirobi[fluorene]`
        Spirobi = "spirobi",
        /// `spiroter[...]`
        Spiroter = "spiroter",
        /// `dispiroter[...]`
        Dispiroter = "dispiroter",
    }
}

table_enum! {
    /// How isotopes are written.
    IsotopeSystem {
        /// `ethane-1-d`
        Boughton = "boughtonSystem",
        /// `(2-14C)ethane`
        Iupac = "iupacSystem",
    }
}

/// A prefix that takes atoms away.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Subtraction {
    /// Water, with a new ring. The type `anhydro`.
    Anhydro,
    /// Two hydrogens. The type `dehydro`.
    Dehydro,
    /// This atom of a sugar or a nucleoside. The type `deoxy`.
    Deoxy(Element),
    /// This ring atom. The type `heteratomRemoval` of the tables.
    Heteroatom(Element),
}

/// A stereochemical term. A term with positions has them in [`super::Node::locants`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum StereoTerm {
    /// As it stands in the name, before it is split into the terms below.
    Written(WrittenStereo),
    /// `R` or `S`
    Chiral {
        symbol: ChiralSymbol,
        certainty: Certainty,
    },
    /// `E` or `Z`
    DoubleBond(DoubleBondSymbol),
    /// `EZ`, `E*` or `EorZ`: there is a double bond with two forms, and the name leaves open which
    /// one it is.
    OpenDoubleBond,
    /// `cis` or `trans`
    CisTrans(CisTrans),
    /// `endo`, `exo`, `syn` or `anti`
    Bridge(BridgeSide),
    /// `alpha`, `beta` or `xi`
    Face(FaceSide),
    /// `M`, `Ra` and the like
    Axial { symbol: Axial, certainty: Certainty },
    /// The configurations of a chain, as in `gluco`, the first centre first.
    SugarPrefix(Vec<Fischer>),
    /// `D` or `L`
    Handed(Handed),
    /// `(+)` or `(-)`, which says nothing about the structure.
    OpticalRotation,
    /// `rac-` for the whole compound.
    Racemic,
    /// `rel-` for the whole compound.
    Relative,
}

table_enum! {
    /// The spelling of a stereochemical term that one token holds.
    WrittenStereo {
        /// `(2R,3S)-`
        Bracket = "stereochemistryBracket",
        /// `3alpha,5beta-`
        AlphaOrBeta = "alphaOrBeta",
        /// `r-1,t-2,c-4-`
        RelativeCisTrans = "relativeCisTrans",
        /// `E` without brackets.
        EOrZ = "EorZ",
    }
}

table_enum! {
    ChiralSymbol {
        R = "R",
        S = "S",
    }
}

table_enum! {
    DoubleBondSymbol {
        E = "E",
        Z = "Z",
    }
}

table_enum! {
    CisTrans {
        Cis = "cis",
        Trans = "trans",
    }
}

table_enum! {
    /// Where a substituent of a bridged ring points.
    BridgeSide {
        Endo = "endo",
        Exo = "exo",
        Syn = "syn",
        Anti = "anti",
    }
}

table_enum! {
    /// The side of a ring.
    FaceSide {
        Alpha = "alpha",
        Beta = "beta",
        /// The side is not known.
        Xi = "xi",
    }
}

table_enum! {
    /// The configuration of an axis or a plane.
    Axial {
        M = "M",
        P = "P",
        Ra = "Ra",
        Sa = "Sa",
        Rp = "Rp",
        Sp = "Sp",
    }
}

table_enum! {
    /// The side of a hydroxy group in a Fischer projection.
    Fischer {
        Right = "r",
        Left = "l",
        /// Either side, as after `DL-`. No table has it.
        Unknown = "?",
    }
}

table_enum! {
    /// The series of a sugar or an amino acid. `s` and `g` name the compound that it is compared
    /// with, serine or glyceraldehyde.
    Handed {
        D = "d",
        L = "l",
        Dl = "dl",
        DSerine = "ds",
        DGlyceraldehyde = "dg",
        LSerine = "ls",
        LGlyceraldehyde = "lg",
    }
}

table_enum! {
    /// What a configuration is worth.
    Certainty {
        /// The one that is written.
        Absolute = "Abs",
        /// Equal parts of it and of its mirror image.
        Racemic = "Rac",
        /// Known relative to the other centres only.
        Relative = "Rel",
    }
}
