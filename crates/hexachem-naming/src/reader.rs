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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tree::arena::Tree;
    use crate::tree::groups::Group;
    use crate::tree::part::Part;

    /// Names around a group, which stands in the place of `~`. The first ones fit the most groups.
    const FRAMES: &[&str] = &[
        "~",
        "~yl",
        "~ic acid",
        "~[2,3-b]pyridine",
        // `ferrous`
        "~ chloride",
        "~ane",
        "~ose",
        "ox~",
        "~benzene",
        "methyl ~",
        "~ine",
        "~(3'->5')adenosine",
        "~phosphonic acid",
        "~[1,2-a]pyridine",
        "~[4,3-a]pyridine",
        // `pyrindan` needs the position of its nitrogen.
        "1-~",
        "1,4-diox~",
        // `aldehydo`
        "~-D-glucose",
        "sodium phenyl~",
        "propanal dimethyl di~acetal",
        "(ethylenebis(~))tetraacetic acid",
        "1,4(1,4)-dibenzenacyclohexa~e",
        // The systematic stems of sugars, from three carbons to sixteen.
        "D-glycero-~ose",
        "D-erythro-~ose",
        "D-ribo-~ose",
        "D-gluco-~ose",
        "D-glycero-D-gluco-~ose",
        "D-erythro-D-gluco-~ose",
        "D-ribo-D-gluco-~ose",
        "D-gluco-D-gluco-~ose",
        "D-glycero-D-gluco-D-gluco-~ose",
        "D-erythro-D-gluco-D-gluco-~ose",
        "D-ribo-D-gluco-D-gluco-~ose",
        "D-gluco-D-gluco-D-gluco-~ose",
        "D-glycero-D-gluco-D-gluco-D-gluco-~ose",
        "D-erythro-D-gluco-D-gluco-D-gluco-~ose",
    ];

    impl NameReader {
        /// Whether an interpretation of the name has the group and gives a molecule.
        fn draws(&self, name: &str, group: &Group) -> bool {
            let options = Options {
                radicals: Radicals::Accept,
                ..Options::default()
            };
            let mut budget = Budget::new(&options.limits);
            let Ok(text) = text::prepare(name, &options.limits) else {
                return false;
            };
            let trees = words::interpretations(
                &text,
                &self.vocabulary,
                &self.grammar,
                options.radicals,
                &mut budget,
            );
            trees.unwrap_or_default().into_iter().any(|tree| {
                let is_it =
                    |node| matches!(tree.part(node), Part::Group(found) if **found == *group);
                let mut nodes = tree.descendants(Tree::root());
                nodes.any(is_it)
                    && self
                        .build(&mut Draft::new(tree), options.radicals, &mut budget)
                        .is_ok()
            })
        }
    }

    /// The groups that no name of [`FRAMES`] draws.
    ///
    /// - `acrindolin`: the name leaves its hydrogen out. The first ring nitrogen would take it, and
    ///   the double bonds that are left then find no place. `13H-acrindoline` is read.
    const REFUSED: [&str; 1] = ["acrindolin"];

    /// It shows that no other group of the tables breaks a stage. Whether a structure is the right one is
    /// for the corpus to say.
    #[test]
    fn every_group_of_the_tables_is_drawn() {
        let reader = NameReader::new().unwrap();
        let mut count = 0;
        let mut refused = Vec::new();
        for (token, spellings) in reader.vocabulary.spellings() {
            let Some(Part::Group(group)) = &token.part else {
                continue;
            };
            count += 1;
            let mut names = FRAMES.iter().flat_map(|frame| {
                let spellings = spellings.iter();
                spellings.map(|word| frame.replace('~', word))
            });
            if !names.any(|name| reader.draws(&name, group)) {
                refused.push(spellings[0]);
            }
        }
        assert_eq!(count, 3_188);
        assert_eq!(refused, REFUSED);
    }
}
