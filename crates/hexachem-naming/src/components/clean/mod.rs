//! Takes the written terms of a tree apart, before any atom is made.
//!
//! The words and tokens of a name come as the grammar cut them. These steps give each term its
//! meaning: positions, configurations, chains, rings that a descriptor counts out, brackets. They
//! also refuse a cut that makes no chemical sense, so that the next one gets its turn.
//! `ComponentGenerator`

mod acids;
mod alkanes;
mod ambiguities;
mod brackets;
#[cfg(test)]
mod chain_cases;
mod chains;
#[cfg(test)]
mod corpus;
mod glycols;
mod hydrides;
mod hydrocarbons;
mod infixes;
mod inorganic;
mod irregular;
#[cfg(test)]
mod irregular_cases;
mod lambda;
mod locant_text;
mod locants;
mod look;
#[cfg(test)]
mod opsin_cases;
mod peroxo;
#[cfg(test)]
mod ring_cases;
mod ring_names;
mod salts;
#[cfg(test)]
mod sample;
mod skeleton;
mod spiro;
mod steps;
#[cfg(test)]
mod stereo_cases;
mod stereo_terms;
mod stereo_text;
#[cfg(test)]
mod suffix_cases;
mod suffixes;
mod sugars;
mod von_baeyer;

pub(crate) use steps::clean;
