//! Groups the tokens of a name into words, and the words into trees.

mod adjustments;
#[cfg(test)]
mod corpus;
mod grouping;
mod index_names;
mod interpretations;
mod ionic;
mod matching;
mod phrase;
#[cfg(test)]
mod samples;
mod spaces;
mod trees;

pub(crate) use interpretations::interpretations;
