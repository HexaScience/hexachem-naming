//! Suffixes such as `-ol` and `-oic`, and the infixes that change them.

use super::groups::Notation;
use super::suffix_names::SuffixName;
use super::table_enum::table_enum;

/// A suffix. Its positions are in [`super::Node::locants`], and the atoms that a rule chose for it
/// are in the draft.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Suffix {
    pub(crate) kind: SuffixKind,
    pub(crate) shape: SuffixShape,
    pub(crate) name: SuffixName,
    /// A second suffix that the same letters stand for, as the acid in `-amic acid`.
    pub(crate) also: Option<SuffixName>,
    /// The infixes that belong to this suffix, in the order of the name. A multiplied infix is
    /// there several times.
    pub(crate) infixes: Vec<Infix>,
    /// What stands between the group and the suffix, as the sulfur in `-sulfonamide`.
    pub(crate) prefix: Option<Notation>,
}

impl Suffix {
    pub(crate) const fn new(kind: SuffixKind, shape: SuffixShape, name: SuffixName) -> Self {
        Self {
            kind,
            shape,
            name,
            also: None,
            infixes: Vec::new(),
            prefix: None,
        }
    }
}

table_enum! {
    /// Where a suffix may stand.
    SuffixKind {
        /// It changes a charge, as `-ium` does.
        Charge = "charge",
        /// It makes a substituent, as `-yl` does.
        Inline = "inline",
        /// It ends a word, as `-ol` does.
        Root = "root",
    }
}

/// How a suffix binds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum SuffixShape {
    /// To one atom.
    Usual,
    /// To two atoms, with which it closes a ring, as `-lactone` does. The subtype `cycleformer`.
    CycleFormer,
    /// To the end of a chain only, as `-nitrile` does. The subtype `terminal`.
    Terminal,
}

/// Letters inside a suffix that replace oxygen, such as `thio` in `-thioic`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Infix {
    pub(crate) replaces: InfixTarget,
    pub(crate) by: Notation,
}

table_enum! {
    /// The oxygen that an [`Infix`] replaces. The text is what stands before the `:` in the table.
    InfixTarget {
        /// The oxygen of a carbonyl.
        Double = "=O",
        /// The oxygen of a hydroxy group.
        Single = "-O",
        /// The oxygen of a hydroxy group, by atoms that stand between carbon and hydrogen.
        SingleInChain = "-O-",
        /// One of the two, the carbonyl first.
        Either = "=O,-O",
        /// Both at once, as `nitrido` does.
        Both = "#O",
    }
}
