//! The parts of a salt side by side, with what the name leaves open.

use super::metals::{give_charges, unbound};
use super::piece::Piece;
use super::rule::is_salt;
use crate::budget::Budget;
use crate::molecule::Molecule;
use crate::reading::{Doubt, Reading, Refusal};

/// The endings of the words that add a hydrohalic acid, with any multiplier before them.
const HYDROHALIDES: [&str; 6] = [
    "hydrofluoride",
    "hydrochloride",
    "hydrobromide",
    "hydroiodide",
    "hydriodide",
    "hydroastatide",
];

/// What a part means, with what was unclear.
#[derive(Debug)]
pub(crate) struct Meaning {
    pub(crate) molecule: Molecule,
    pub(crate) doubts: Vec<Doubt>,
}

/// The parts that were read, in the order of the name.
#[derive(Debug, Default)]
pub(crate) struct Salt {
    components: Vec<Component>,
}

/// One part.
#[derive(Debug)]
pub(super) struct Component {
    /// Whether the word is `hydrochloride` or the like.
    pub(super) is_hydrohalide: bool,
    /// Whether the name says that a metal has no charge, as in `sodium(0)`.
    pub(super) is_neutral: bool,
    pub(super) meaning: Meaning,
    /// What the word means as one ion, when `meaning` takes its multiplier as a number of ions.
    as_one_ion: Option<Meaning>,
}

impl Meaning {
    /// The same compound `count` times.
    pub(crate) fn times(mut self, count: u8, budget: &mut Budget) -> Result<Self, Refusal> {
        let one = self.molecule.clone();
        for _ in 1..count {
            budget.spend_atoms(one.atoms().len())?;
            self.molecule.add(one.clone());
        }
        Ok(self)
    }
}

impl Component {
    pub(super) fn charge(&self) -> i32 {
        let atoms = self.meaning.molecule.atoms().iter();
        atoms.map(|atom| i32::from(atom.charge)).sum()
    }

    fn exchange_meanings(&mut self) {
        if let Some(other) = &mut self.as_one_ion {
            std::mem::swap(&mut self.meaning, other);
        }
    }
}

impl Salt {
    pub(crate) fn add(&mut self, text: &str, meaning: Meaning, as_one_ion: Option<Meaning>) {
        let text = text.to_ascii_lowercase();
        let mut atoms = meaning.molecule.atoms().iter();
        self.components.push(Component {
            is_hydrohalide: HYDROHALIDES.iter().any(|end| text.ends_with(end))
                && atoms.all(|atom| atom.element.is_halogen()),
            is_neutral: text.contains("(0)"),
            meaning,
            as_one_ion,
        });
    }

    fn charge(&self) -> i32 {
        self.components.iter().map(Component::charge).sum()
    }

    /// Gives metals their charge, and chooses what words such as `disulfate` mean: two sulfates, or
    /// the one ion of that name when only this makes the charges cancel.
    fn settle_charges(&mut self) {
        give_charges(&mut self.components);
        if self.charge() == 0 {
            return;
        }
        for _ in 0..2 {
            // The second round takes the first meanings again.
            let components = self.components.iter_mut();
            components.for_each(Component::exchange_meanings);
            give_charges(&mut self.components);
            if self.charge() == 0 {
                return;
            }
        }
    }

    /// Puts the parts side by side, and notes what the name leaves open.
    pub(crate) fn join(mut self, budget: &mut Budget) -> Result<Reading, Refusal> {
        self.settle_charges();
        let mut pieces = Vec::new();
        for component in &self.components {
            let molecule = &component.meaning.molecule;
            let size = molecule.atoms().len() + molecule.bonds().len();
            budget.spend(u64::try_from(size).unwrap_or(u64::MAX))?;
            pieces.push(Piece::all(molecule));
        }
        if !is_salt(&self.components, &pieces) {
            return Err(Refusal::Mixture);
        }
        let charge = self.charge();
        let mut meanings = self.components.into_iter().map(|part| part.meaning);
        let Some(mut whole) = meanings.next() else {
            return Err(Refusal::Empty);
        };
        for other in meanings {
            whole.molecule.add(other.molecule);
            whole.doubts.extend(other.doubts);
        }
        let Meaning {
            molecule,
            mut doubts,
        } = whole;
        if charge != 0 {
            doubts.push(Doubt::ChargeLeft(charge));
        }
        if let Some(metals) = unbound(&pieces) {
            doubts.push(Doubt::MetalWithoutBonds(metals));
        }
        Ok(if doubts.is_empty() {
            Reading::Certain(molecule)
        } else {
            Reading::Doubtful { molecule, doubts }
        })
    }
}
