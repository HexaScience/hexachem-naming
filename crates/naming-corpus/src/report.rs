//! Reads the corpus and counts what comes out.

use std::fmt;

use hexachem_naming::{Molecule, NameReader, Options, Radicals, Reading};

use crate::fixtures::{Case, Family};
use crate::identifier::{compared_layers, inchi_of};

/// How one name compares with its expected structure.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Outcome {
    /// The right structure, with or without a doubt.
    Equal,
    /// No structure. The text gives the reason.
    Refused(String),
    /// Another structure. This is worse than a refusal.
    Different(String),
}

/// The three outcomes without their texts, to choose which names to show.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// See [`Outcome::Equal`].
    Equal,
    /// See [`Outcome::Refused`].
    Refused,
    /// See [`Outcome::Different`].
    Different,
}

impl Outcome {
    /// The outcome without its text.
    #[must_use]
    pub const fn kind(&self) -> Kind {
        match self {
            Self::Equal => Kind::Equal,
            Self::Refused(_) => Kind::Refused,
            Self::Different(_) => Kind::Different,
        }
    }
}

/// How many names had each outcome.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Tally {
    /// Right structures.
    pub equal: usize,
    /// Names without a structure.
    pub refused: usize,
    /// Wrong structures.
    pub different: usize,
}

impl Tally {
    /// Counts one more name.
    pub const fn add(&mut self, kind: Kind) {
        match kind {
            Kind::Equal => self.equal += 1,
            Kind::Refused => self.refused += 1,
            Kind::Different => self.different += 1,
        }
    }

    /// Adds another count to this one.
    pub const fn merge(&mut self, other: Self) {
        self.equal += other.equal;
        self.refused += other.refused;
        self.different += other.different;
    }

    /// How many names were read.
    #[must_use]
    pub const fn total(self) -> usize {
        self.equal + self.refused + self.different
    }
}

impl fmt::Display for Tally {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self {
            equal,
            refused,
            different,
        } = self;
        let total = self.total();
        write!(
            f,
            "{equal} of {total} equal, {refused} refused, {different} different"
        )
    }
}

/// Reads one name and compares its structure.
#[must_use]
pub fn compare(reader: &NameReader, case: Case) -> Outcome {
    // OPSIN's tests accept radicals for every family.
    let options = Options {
        radicals: Radicals::Accept,
        ..Options::default()
    };
    match reader.read(case.name, &options) {
        Reading::Certain(molecule) | Reading::Doubtful { molecule, .. } => {
            same_structure(&molecule, case.inchi)
        }
        Reading::Refused(reason) => Outcome::Refused(reason.to_string()),
    }
}

/// Compares a structure with an InChI text.
#[must_use]
pub fn same_structure(molecule: &Molecule, expected: &str) -> Outcome {
    match inchi_of(molecule) {
        Ok(found) if compared_layers(&found) == compared_layers(expected) => Outcome::Equal,
        Ok(found) => Outcome::Different(found),
        // The structure exists, and nothing shows that it is right.
        Err(error) => Outcome::Different(error.to_string()),
    }
}

/// Every case of a family with its outcome.
pub fn read_family<'a>(
    reader: &'a NameReader,
    family: &Family,
) -> impl Iterator<Item = (Case, Outcome)> + use<'a> {
    family.cases().map(|case| (case, compare(reader, case)))
}
