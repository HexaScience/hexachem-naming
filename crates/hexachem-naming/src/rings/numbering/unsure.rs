//! Why a ring system gets no numbers.

use thiserror::Error;

use crate::reading::Refusal;

/// The reason why the numbers of a ring system are not certain.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub(crate) enum Unsure {
    #[error("a fused system needs two rings")]
    OneRing,
    #[error("an atom stands outside the rings")]
    AtomOutside,
    #[error("the rings cannot be drawn on paper with one bond between two neighbours")]
    NotFlat,
    #[error("a ring with more than eight atoms is fused to more than two others")]
    LargeRing,
    #[error("a ring is fused on all sides where the drawing has to begin")]
    NoStart,
    #[error("the rings can be laid out in too many ways")]
    TooManyLayouts,
    #[error("the rings lie on top of each other, as in a helix")]
    Overlap,
    #[error("the longest row of rings is not the same in every drawing")]
    Row,
    #[error("the outside of the rings is not one closed line")]
    Periphery,
    #[error("several numberings are left after every rule")]
    Choice,
}

/// Why a step of the numbering ends early.
#[derive(Debug)]
pub(super) enum Stop {
    Unsure(Unsure),
    Refused(Refusal),
}

impl From<Unsure> for Stop {
    fn from(reason: Unsure) -> Self {
        Self::Unsure(reason)
    }
}

impl From<Refusal> for Stop {
    fn from(refusal: Refusal) -> Self {
        Self::Refused(refusal)
    }
}
