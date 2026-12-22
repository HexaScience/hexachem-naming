//! What the caller learns about a name.

use thiserror::Error;

use crate::molecule::Molecule;

/// What a name gives.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Reading {
    /// The name has one meaning and this is it.
    Certain(Molecule),
    /// A structure was built, and something in the name was unclear or left out. Show the doubts
    /// before anybody uses it.
    Doubtful {
        /// The most likely structure.
        molecule: Molecule,
        /// What was unclear. It is never empty.
        doubts: Vec<Doubt>,
    },
    /// No structure.
    Refused(Refusal),
}

/// Why a structure may not be the one that was meant.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Error)]
pub enum Doubt {
    /// The name fits several structures.
    #[error("the name fits several structures: {0}")]
    Ambiguous(String),
    /// The structure does not show a stereochemical term: it fits no atom or bond, or it says that
    /// a configuration is unknown, as `(2EZ)` and `(3xi)` do.
    #[error("the structure does not show the term {0}")]
    StereoLeftOut(String),
    /// The name gives no configuration for a compound that has several, as in `proline`. The
    /// structure has the usual one.
    #[error("the name does not say the configuration of {0}, and the usual one was taken")]
    ConfigurationAssumed(String),
}

/// Why a name gives no structure.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum Refusal {
    /// The name holds no letter and no digit.
    #[error("there is no name to read")]
    Empty,
    /// A limit of [`crate::Limits`] was reached.
    #[error("the name reaches the limit on its {0}")]
    LimitReached(Limit),
    /// A part of the text is not chemistry that this crate knows.
    #[error("cannot read \"{rest}\"")]
    Unknown {
        /// The text from the first letter that no rule explains.
        rest: String,
    },
    /// Every word is known, and together they contradict each other, as a fifth bond on carbon
    /// does.
    #[error("the name contradicts itself: {0}")]
    Contradiction(String),
    /// The name describes a radical and [`crate::Radicals::Refuse`] is set.
    #[error("the name describes a part of a molecule, not a molecule")]
    Radical,
    /// The name may be right, and this library has no rule for a part of it.
    #[error("this library has no rule for this yet: {0}")]
    NotCovered(String),
}

/// A name whose parts do not fit together, with the reason.
pub(crate) fn refused(reason: impl Into<String>) -> Refusal {
    Refusal::Contradiction(reason.into())
}

/// What a limit counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum Limit {
    /// The length of the text.
    #[error("length")]
    Length,
    /// The work that reading takes.
    #[error("work")]
    Work,
    /// The size of the structure.
    #[error("number of atoms")]
    Atoms,
}

/// Why the tables inside the crate cannot be used. A test loads them, so a released version does
/// not give this error.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum LoadError {
    /// A table has a line that does not follow its format.
    #[error("the table {table} is wrong: {reason}")]
    Table {
        /// The file name of the table.
        table: &'static str,
        /// What is wrong.
        reason: String,
    },
}
