//! Finds the stereocentres and gives them the configuration that the name asks for.

#![cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "the rest of package M chooses the fragment of each term"
    )
)]

mod descriptors;
mod faces;
mod finish;
mod output;
mod ring_sides;
mod settle;
mod survey;
#[cfg(test)]
mod tests;
mod turns;

pub(crate) use finish::finish;
