//! What a salt is, and what is only a mixture.

use super::piece::{Piece, Trait};
use super::salt::Component;
use crate::budget::Budget;
use crate::molecule::Molecule;
use crate::reading::Refusal;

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
    let has_acid = |part: &Vec<Piece>| part.iter().any(|piece| piece.has(Trait::Acid));
    let has_base = |part: &Vec<Piece>| part.iter().any(|piece| piece.has(Trait::Base));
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

/// Whether a name such as `iodobenzene diacetate` puts neutral compounds side by side without a
/// reason. They may be bound to each other, or the name is a mixture.
///
/// A reason is an ion, a hydrohalide, a metal, or an acid beside a basic nitrogen. `hydrate` is one
/// too, and so is a sign in the name that counts or separates the compounds: `(1:1)`, `; ` or
/// `compound with`.
pub(crate) fn is_unexplained(
    name: &str,
    molecule: &Molecule,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let name = name.to_ascii_lowercase();
    let is_list = ["; ", " with ", " and ", " salt"];
    let is_list = is_list.iter().any(|sign| name.contains(sign)) || has_ratio(&name);
    if is_list || molecule.atoms().len() < 2 {
        return Ok(false);
    }
    let size = molecule.atoms().len() + molecule.bonds().len();
    budget.spend(u64::try_from(size).unwrap_or(u64::MAX))?;
    let mut pieces = Piece::all(molecule);
    let is_hydrate = name.contains("hydrat");
    pieces.retain(|piece| !(is_hydrate && piece.has(Trait::Water)));
    let has_reason = |piece: &Piece| {
        piece.charge != 0 || piece.has(Trait::Hydrohalic) || !piece.metals.is_empty()
    };
    if pieces.len() < 2 || pieces.iter().any(has_reason) {
        return Ok(false);
    }
    let is_acid = |piece: &&Piece| piece.has(Trait::Acid) || piece.has(Trait::WeakAcid);
    let is_base = |piece: &&Piece| piece.has(Trait::Base) && !piece.has(Trait::Oxime);
    let acids = pieces.iter().filter(is_acid).count();
    let bases = pieces.iter().filter(is_base).count();
    let is_salt = match (acids, bases) {
        (0, _) | (_, 0) => false,
        // A compound that is both needs another one.
        (1, 1) => !pieces
            .iter()
            .any(|piece| is_acid(&piece) && is_base(&piece)),
        _ => true,
    };
    Ok(!is_salt)
}

/// Whether a name counts its compounds in brackets, as in `(1:2)`. A colon also separates
/// positions, as in `benzo[1,2-b:4,5-b']dithiophene`.
fn has_ratio(name: &str) -> bool {
    let is_count = |text: &str| !text.is_empty() && text.bytes().all(|byte| byte.is_ascii_digit());
    let mut brackets = name.split(['(', ')', '[', ']']);
    brackets.any(|text| text.contains(':') && text.split(':').all(is_count))
}

#[cfg(test)]
mod tests {
    use super::has_ratio;

    #[test]
    fn a_ratio_is_not_a_list_of_positions() {
        let cases = [
            ("phenol acetate (1:2)", true),
            ("phenol acetate [1:2:1]", true),
            ("benzo[1,2-b:4,5-b']dithiophene diacetate", false),
            ("phenol acetate", false),
            ("phenol acetate (1:)", false),
        ];
        for (name, expected) in cases {
            assert_eq!(has_ratio(name), expected, "{name}");
        }
    }
}
