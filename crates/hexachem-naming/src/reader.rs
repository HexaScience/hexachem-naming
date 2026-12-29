//! Puts the stages in order and chooses between the interpretations of a name.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::grammar::Grammar;
use crate::molecule::Molecule;
use crate::options::{Options, Radicals};
use crate::reading::{Doubt, LoadError, Reading, Refusal};
use crate::salts::{Meaning, Salt};
use crate::tree::arena::Surroundings;
use crate::vocabulary::Vocabulary;
use crate::{assembly, components, salts, stereo, text, words};

/// Reads names. Build it once and keep it: loading the tables is the slow part.
///
/// Several threads may use the same reader at the same time.
#[derive(Debug)]
pub struct NameReader {
    vocabulary: Vocabulary,
    grammar: Grammar,
}

/// The best interpretation so far, when it has a doubt.
struct Doubtful {
    reading: Reading,
    has_open_charge: bool,
    /// Whether no valence is free.
    is_closed: bool,
    /// [`Draft::side_by_side`]
    side_by_side: Option<usize>,
}

/// Whether an interpretation with clear words takes the place of an earlier one with a doubt. One
/// with a free valence does not, and neither does one that has made the ions of a salt neutral:
/// `mercaptopurine dicyanamide` has no two molecules of cyanamide.
fn is_better(molecule: &Molecule, first: &Doubtful) -> bool {
    let has_ions = || molecule.atoms().iter().any(|atom| atom.charge != 0);
    (molecule.free_valences().is_empty() || !first.is_closed)
        && (!first.has_open_charge || has_ions())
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
    ///
    /// Semicolons without a space behind them separate the parts of a salt, as `PubChem` writes it:
    /// `disodium;sulfate`. Each part is read as a name, and nothing is added, multiplied or moved.
    #[must_use]
    pub fn read(&self, name: &str, options: &Options) -> Reading {
        self.answer(name, options).unwrap_or_else(Reading::Refused)
    }

    fn answer(&self, name: &str, options: &Options) -> Result<Reading, Refusal> {
        let text = text::prepare(name, &options.limits)?;
        let mut budget = Budget::new(&options.limits);
        match salts::split(&text) {
            Some(parts) => self.salt(&parts, options.radicals, &mut budget),
            None => self.best(&text, Surroundings::Alone, options.radicals, &mut budget),
        }
    }

    /// Reads each part by itself, with one budget for all, and puts them side by side.
    fn salt(
        &self,
        parts: &[&str],
        radicals: Radicals,
        budget: &mut Budget,
    ) -> Result<Reading, Refusal> {
        let mut salt = Salt::default();
        for (number, text) in (1..).zip(parts) {
            let as_written = self.part(text, radicals, budget)?;
            let counted = match salts::counted(text) {
                Some((count, word)) => match self.part(word, radicals, budget)? {
                    Ok(one) => Some(one.times(count, budget)?),
                    Err(_) => None,
                },
                None => None,
            };
            match (counted, as_written) {
                (Some(counted), as_written) => salt.add(text, counted, as_written.ok()),
                (None, Ok(as_written)) => salt.add(text, as_written, None),
                (None, Err(reason)) => {
                    return Err(Refusal::InPart {
                        number,
                        text: (*text).to_owned(),
                        reason: Box::new(reason),
                    });
                }
            }
        }
        salt.join(budget)
    }

    /// Reads one part of a salt. A limit ends the whole name, and any other refusal is about the
    /// part.
    fn part(
        &self,
        text: &str,
        radicals: Radicals,
        budget: &mut Budget,
    ) -> Result<Result<Meaning, Refusal>, Refusal> {
        if text.is_empty() {
            return Ok(Err(Refusal::Empty));
        }
        match self.best(text, Surroundings::InSalt, radicals, budget) {
            Ok(Reading::Certain(molecule)) => Ok(Ok(Meaning {
                molecule,
                doubts: Vec::new(),
            })),
            Ok(Reading::Doubtful { molecule, doubts }) => Ok(Ok(Meaning { molecule, doubts })),
            Err(refusal @ Refusal::LimitReached(_)) => Err(refusal),
            Ok(Reading::Refused(reason)) | Err(reason) => Ok(Err(reason)),
        }
    }

    /// The first interpretation without a doubt about its words. Without one, the first that gives a
    /// structure, and without any, the reason that the first one failed.
    ///
    /// Compounds side by side give way to words that bind them. `disulfate` is one acid beside an
    /// alcohol, or two that are bound to it.
    fn best(
        &self,
        text: &str,
        surroundings: Surroundings,
        radicals: Radicals,
        budget: &mut Budget,
    ) -> Result<Reading, Refusal> {
        let mut doubtful: Option<Doubtful> = None;
        let mut reason = None;
        let trees =
            words::interpretations(text, &self.vocabulary, &self.grammar, radicals, budget)?;
        for mut tree in trees {
            tree.surroundings = surroundings;
            let mut draft = Draft::new(tree);
            draft.side_by_side = doubtful.as_ref().and_then(|first| first.side_by_side);
            match self.build(&mut draft, radicals, budget) {
                Ok(molecule) => {
                    let first = doubtful.as_ref();
                    let is_better = first.is_none_or(|first| is_better(&molecule, first));
                    let is_closed = molecule.free_valences().is_empty();
                    // The words are clear then, and another interpretation would be worse.
                    let is_assumed =
                        |doubt: &&Doubt| matches!(doubt, Doubt::ConfigurationAssumed(_));
                    let assumed = draft.doubts.iter().filter(is_assumed).count();
                    let is_clear = assumed + draft.structure_doubts == draft.doubts.len();
                    let reading = if draft.doubts.is_empty() {
                        Reading::Certain(molecule)
                    } else {
                        Reading::Doubtful {
                            molecule,
                            doubts: draft.doubts,
                        }
                    };
                    if is_clear && is_better {
                        if draft.side_by_side.is_none() {
                            return Ok(reading);
                        }
                        doubtful = None;
                    }
                    doubtful.get_or_insert(Doubtful {
                        reading,
                        has_open_charge: draft.has_open_charge,
                        is_closed,
                        side_by_side: draft.side_by_side,
                    });
                }
                // Another interpretation would spend from the same empty budget.
                Err(refusal @ Refusal::LimitReached(_)) => return Err(refusal),
                Err(refusal) => {
                    reason.get_or_insert(refusal);
                }
            }
        }
        let unknown = || Refusal::Unknown {
            rest: text.to_owned(),
        };
        let reading = doubtful.map(|first| first.reading);
        reading.ok_or_else(|| reason.unwrap_or_else(unknown))
    }

    fn build(
        &self,
        draft: &mut Draft,
        radicals: Radicals,
        budget: &mut Budget,
    ) -> Result<Molecule, Refusal> {
        components::resolve(draft, &self.vocabulary, budget)?;
        assembly::join(draft, budget)?;
        let molecule = stereo::finish(draft, radicals, budget)?;
        salts::doubt_compounds(draft, &molecule, budget)?;
        Ok(molecule)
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

    /// It shows that no group of the tables breaks a stage. Whether a structure is the right one is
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
        assert_eq!(refused, [""; 0]);
    }
}
