//! The words that chemical names are made of, read once from the tables in `resources/`.
//!
//! [`Vocabulary::tokens_at`] finds the tokens that start at a place of a word, and
//! [`Vocabulary::token`] says what each one is. Which of them may stand there is the question that
//! [`crate::grammar`] answers.

mod groups;
#[cfg(test)]
mod loading;
pub(crate) mod lookup;
pub(crate) mod parts;
mod patterns;
pub(crate) mod rules;
pub(crate) mod suffix_rules;
pub(crate) mod symbols;
mod tables;
mod values;
pub(crate) mod word_rules;
pub(crate) mod words;

pub(crate) use lookup::Vocabulary;
