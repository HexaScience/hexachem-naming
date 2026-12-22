//! What the caller chooses.

/// How to read a name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Options {
    /// What to do with a part of a molecule, such as `ethyl`.
    pub radicals: Radicals,
    /// How much a name may cost.
    pub limits: Limits,
}

/// What to do with a name that describes a part of a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Radicals {
    /// Refuse it.
    #[default]
    Refuse,
    /// Give the structure with its free valences.
    Accept,
}

/// How much a name may cost. A name that reaches a limit is refused, never cut.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// The longest text, in bytes.
    pub max_bytes: usize,
    /// The most units of work. A unit is one step of a search or one change of a fragment, so the
    /// same name costs the same on every computer.
    pub max_work: u64,
    /// The most atoms, with those of the fragments that are thrown away.
    pub max_atoms: usize,
}

impl Default for Limits {
    /// Room for names far larger than those of OPSIN's 1,466 tests. The largest of these is 211
    /// atoms and 599,201 units of work, and half of them need fewer than 10,000 units. With these
    /// limits a peptide of 1,705 atoms is still read, and every text that was made to keep the
    /// library busy ended within a second on one computer
    /// (`make measure`).
    fn default() -> Self {
        Self {
            max_bytes: 2_048,
            max_work: 10_000_000,
            max_atoms: 4_096,
        }
    }
}
