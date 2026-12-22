//! What a salt is, and what is only a mixture.

use super::piece::Piece;
use super::salt::Component;

/// Whether the parts form a salt. This is the whole rule of decision 0007, and one of these three
/// is enough:
///
/// 1. A part has an ion.
/// 2. A part is a word such as `hydrochloride`, and another one is not.
/// 3. A part has a neutral acid, and another one has a basic nitrogen.
///
/// Everything else is a mixture. Water is none of the three, so `hydrate` makes no salt.
pub(super) fn is_salt(components: &[Component], pieces: &[Vec<Piece>]) -> bool {
    let has_ion = pieces.iter().flatten().any(|piece| piece.charge != 0);
    let hydrohalides = components.iter().filter(|part| part.is_hydrohalide).count();
    let has_acid = |part: &Vec<Piece>| part.iter().any(|piece| piece.is_acid);
    let has_base = |part: &Vec<Piece>| part.iter().any(|piece| piece.is_base);
    let acids = pieces.iter().filter(|part| has_acid(part)).count();
    let bases = pieces.iter().filter(|part| has_base(part)).count();
    let is_one_part = |part: &Vec<Piece>| has_acid(part) && has_base(part);
    let is_pair = match (acids, bases) {
        (0, _) | (_, 0) => false,
        // An amino acid is both, and needs another part.
        (1, 1) => !pieces.iter().any(is_one_part),
        _ => true,
    };
    has_ion || hydrohalides > 0 && hydrohalides < components.len() || is_pair
}
