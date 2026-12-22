//! The parts of a name and how they are nested.
//!
//! The nodes live in one list and are named by number. The stages move, copy and remove nodes, and
//! the order of the children is the order in the name. What a part means is a [`Part`], never a
//! text to compare: the vocabulary turns the tables into these types once.

use crate::locant::Locant;

/// A node of a [`Tree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct NodeId(u32);

/// The parts of one interpretation of a name. The first node holds all the others.
#[derive(Debug)]
pub(crate) struct Tree {
    nodes: Vec<Node>,
}

/// A part of a name and its place.
#[derive(Debug)]
pub(crate) struct Node {
    parent: Option<NodeId>,
    children: Vec<NodeId>,
    pub(crate) part: Part,
}

/// What a part of a name is.
///
/// These are the variants of the first names. Package A of docs/PLAN.md adds one for each kind of
/// token, before the other packages start.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Part {
    /// The whole name.
    Name,
    /// Words that belong together, such as those of an ester.
    Words(WordRule),
    /// One word.
    Word(WordKind),
    /// The main part of a word, such as `propane` in `2-methylpropane`.
    Root,
    /// A part that replaces hydrogen, such as `methyl`.
    Substituent,
    /// What stands between brackets, written or implied.
    Bracket,
    /// Positions, as they are written: `1,3` gives two.
    Locants(Vec<Locant>),
    /// How many times the next part is there.
    Multiplier(u16),
}

/// What a word can be.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum WordKind {
    /// It names a compound, such as `benzene`.
    Full,
    /// It names a part of a compound, such as `ethyl`.
    Substituent,
    /// It names a class or a function, such as `ether`.
    FunctionalTerm,
    /// It names a repeated unit, such as `poly(styrene)`.
    Polymer,
}

/// The rules that say how words go together.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum WordRule {
    /// `ethanal dimethyl acetal`
    Acetal,
    /// `carbon tetrachloride`
    AdditionCompound,
    /// `acetyl chloride`
    AcidHalide,
    /// `acetic acid hydrazide`
    AcidReplacingGroup,
    /// Two acids joined by one diamine.
    AmineDiConjunctiveSuffix,
    /// `acetic anhydride`
    Anhydride,
    /// `acetone oxime`
    CarbonylDerivative,
    /// `cyclo(alanylglycyl)`
    CyclicPeptide,
    /// `diethyl ether`
    DivalentGroup,
    /// `ethyl ethanoate`
    Ester,
    /// `acetic acid ethyl ester`
    FunctionalClassEster,
    /// `cyanide` on its own.
    FunctionalGroupAsGroup,
    /// `ethylene glycol`
    Glycol,
    /// `ethylene glycol dimethyl ether`
    GlycolEther,
    /// `ethyl alcohol`
    MonovalentGroup,
    /// `ethylene diacetate`
    MultiEster,
    /// `pyridine oxide`
    Oxide,
    /// `poly(ethylene)`
    Polymer,
    /// `ethanol acetate`
    PotentialAlcoholEster,
    /// One word that needs no other.
    Simple,
    /// A radical on its own.
    Substituent,
}
