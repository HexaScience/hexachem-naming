//! Ions whose name with a multiplier is also the name of one larger ion.

/// The multipliers, from two.
const MULTIPLIERS: [&str; 11] = [
    "di", "tri", "tetra", "penta", "hexa", "hepta", "octa", "nona", "deca", "undeca", "dodeca",
];

/// The ions. `PubChem` writes two sulfates as `disulfate`, which alone is the ion of disulfuric
/// acid, and two ammonium ions as `diazanium`, which alone is that of hydrazine. The last four
/// have a multiplier already, and a second one is read nowhere else.
const IONS: [&str; 18] = [
    "azanium",
    "sulfate",
    "sulfite",
    "thiosulfate",
    "selenate",
    "selenite",
    "phosphate",
    "phosphite",
    "phosphonate",
    "arsenate",
    "silicate",
    "borate",
    "carbonate",
    "chromate",
    "hexafluorophosphate",
    "hexafluoroarsenate",
    "hexafluoroantimonate",
    "tetrafluoroborate",
];

/// The number of ions and the word for one, when a part of a salt is such a word.
pub(crate) fn counted(text: &str) -> Option<(u8, &str)> {
    (2..).zip(MULTIPLIERS).find_map(|(count, multiplier)| {
        let (start, word) = text.split_at_checked(multiplier.len())?;
        let is_ion = IONS.iter().any(|ion| word.eq_ignore_ascii_case(ion));
        (start.eq_ignore_ascii_case(multiplier) && is_ion).then_some((count, word))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_multiplier_right_before_an_ion_counts() {
        assert_eq!(counted("disulfate"), Some((2, "sulfate")));
        assert_eq!(counted("Hexaazanium"), Some((6, "azanium")));
        let twice = counted("trihexafluorophosphate");
        assert_eq!(twice, Some((3, "hexafluorophosphate")));
        for text in ["sulfate", "dodecyl sulfate", "dihydrogen phosphate", "di"] {
            assert_eq!(counted(text), None, "{text}");
        }
    }
}
