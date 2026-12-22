//! Finds the stereocentres and gives them the configuration that the name asks for.

mod descriptors;
mod faces;
mod finish;
mod handed;
#[cfg(test)]
mod inchi;
#[cfg(test)]
mod name_cases;
mod output;
mod reach;
mod ring_sides;
mod settle;
mod survey;
mod terms;
#[cfg(test)]
mod tests;
mod whole;

pub(crate) use finish::finish;
