//! One name for each group of the tables, from its text to its molecule.
//!
//! It shows that no group of the tables breaks a stage. Whether a structure is the right one is
//! for the corpus to say.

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

/// The groups that no name draws, each with its reason.
const REFUSED: &[(&str, &str)] = &[("phan", "the skeleton of a phane is not written yet")];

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
            let is_it = |node| matches!(tree.part(node), Part::Group(found) if **found == *group);
            let mut nodes = tree.descendants(Tree::root());
            nodes.any(is_it)
                && self
                    .build(&mut Draft::new(tree), options.radicals, &mut budget)
                    .is_ok()
        })
    }
}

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
    let expected: Vec<_> = REFUSED.iter().map(|(word, _)| *word).collect();
    assert_eq!(refused, expected);
}
