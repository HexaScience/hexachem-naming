//! Puts the stages in order and chooses between the interpretations of a name.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::grammar::Grammar;
use crate::molecule::Molecule;
use crate::options::{Options, Radicals};
use crate::reading::{Doubt, LoadError, Reading, Refusal};
use crate::vocabulary::Vocabulary;
use crate::{assembly, components, stereo, text, words};

/// Reads names. Build it once and keep it: loading the tables is the slow part.
///
/// Several threads may use the same reader at the same time.
#[derive(Debug)]
pub struct NameReader {
    vocabulary: Vocabulary,
    grammar: Grammar,
}

impl NameReader {
    /// Loads the tables of the crate.
    ///
    /// # Errors
    ///
    /// When a table inside the crate is wrong, which a test of this crate rules out.
    pub fn new() -> Result<Self, LoadError> {
        let vocabulary = Vocabulary::load()?;
        Ok(Self {
            grammar: Grammar::new(vocabulary.rules())?,
            vocabulary,
        })
    }

    /// Reads one name.
    #[must_use]
    pub fn read(&self, name: &str, options: &Options) -> Reading {
        self.best(name, options).unwrap_or_else(Reading::Refused)
    }

    /// The first interpretation without a doubt. Without one, the first that gives a structure,
    /// and without any, the reason that the first one failed.
    fn best(&self, name: &str, options: &Options) -> Result<Reading, Refusal> {
        let text = text::prepare(name, &options.limits)?;
        let mut budget = Budget::new(&options.limits);
        let mut doubtful = None;
        let mut reason = None;
        let trees = words::interpretations(
            &text,
            &self.vocabulary,
            &self.grammar,
            options.radicals,
            &mut budget,
        )?;
        for tree in trees {
            let mut draft = Draft::new(tree);
            match self.build(&mut draft, options.radicals, &mut budget) {
                Ok(molecule) if draft.doubts.is_empty() => return Ok(Reading::Certain(molecule)),
                Ok(molecule) => {
                    // The words are clear then, and another interpretation would be worse.
                    let mut doubts = draft.doubts.iter();
                    let is_clear =
                        doubts.all(|doubt| matches!(doubt, Doubt::ConfigurationAssumed(_)));
                    let reading = Reading::Doubtful {
                        molecule,
                        doubts: draft.doubts,
                    };
                    if is_clear {
                        return Ok(reading);
                    }
                    doubtful.get_or_insert(reading);
                }
                // Another interpretation would spend from the same empty budget.
                Err(refusal @ Refusal::LimitReached(_)) => return Err(refusal),
                Err(refusal) => {
                    reason.get_or_insert(refusal);
                }
            }
        }
        doubtful.ok_or_else(|| reason.unwrap_or(Refusal::Unknown { rest: text }))
    }

    fn build(
        &self,
        draft: &mut Draft,
        radicals: Radicals,
        budget: &mut Budget,
    ) -> Result<Molecule, Refusal> {
        components::resolve(draft, &self.vocabulary, budget)?;
        assembly::join(draft, budget)?;
        stereo::finish(draft, radicals, budget)
    }
}
