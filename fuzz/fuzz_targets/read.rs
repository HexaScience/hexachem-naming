//! Reads any text as a name. It must end with an answer that agrees with itself, without a panic.

#![no_main]

use std::sync::LazyLock;

use hexachem_naming::{Limits, NameReader, Options, Radicals, Reading};
use libfuzzer_sys::fuzz_target;

static READER: LazyLock<NameReader> = LazyLock::new(|| NameReader::new().expect("the tables load"));

/// Less than by default, so that many short texts are tried instead of a few long ones. The test
/// `hostile_names_end_on_a_small_stack` has the long ones.
const OPTIONS: Options = Options {
    radicals: Radicals::Accept,
    limits: Limits {
        max_bytes: 512,
        max_work: 1_000_000,
        max_atoms: 1_024,
    },
};

fuzz_target!(|text: &str| {
    let reading = READER.read(text, &OPTIONS);
    match &reading {
        Reading::Certain(molecule) | Reading::Doubtful { molecule, .. } => {
            assert!(!molecule.atoms().is_empty(), "a molecule without atoms");
            assert!(molecule.atoms().len() <= OPTIONS.limits.max_atoms);
            if let Ok(smiles) = molecule.to_smiles() {
                assert!(!smiles.is_empty(), "an empty SMILES");
            }
        }
        Reading::Refused(refusal) => assert!(!refusal.to_string().is_empty()),
    }
    if let Reading::Doubtful { doubts, .. } = &reading {
        assert!(!doubts.is_empty(), "a doubt without a reason");
    }
    // The reader keeps what it learned about the grammar. That must not change an answer.
    assert_eq!(READER.read(text, &OPTIONS), reading);
});
