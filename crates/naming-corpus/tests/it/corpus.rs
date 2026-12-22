//! What the library must do with the names of OPSIN's tests.

use hexachem_naming::{Doubt, NameReader, Options, Radicals, Reading};
use naming_corpus::fixtures::{AMBIGUOUS, FAMILIES, Family, UNAMBIGUOUS, UNINTERPRETABLE, lines};
use naming_corpus::report::{Outcome, Tally, read_family};

/// The right structures so far. Raise it in the pull request that gives more. A lower number needs
/// a reason, and so does every change of an expected number: see `make weakened-tests`.
const RIGHT_STRUCTURES: usize = 1_466;

#[test]
fn no_structure_is_wrong_and_none_is_lost() {
    let reader = NameReader::new().unwrap();
    let mut tally = Tally::default();
    let mut wrong = Vec::new();
    for (case, outcome) in FAMILIES
        .iter()
        .flat_map(|family| read_family(&reader, family))
    {
        tally.add(outcome.kind());
        if let Outcome::Different(found) = outcome {
            wrong.push((case.name, found));
        }
    }
    assert_eq!(wrong, [], "{tally}");
    assert_eq!(tally.equal, RIGHT_STRUCTURES, "{tally}");
}

#[test]
fn the_corpus_is_complete() {
    assert_eq!(FAMILIES.len(), 32);
    let cases: Vec<_> = FAMILIES.iter().flat_map(Family::cases).collect();
    assert_eq!(cases.len(), 1_466);
    assert!(cases.iter().all(|case| case.inchi.starts_with("InChI=1")));
    assert_eq!(lines(AMBIGUOUS).count(), 39);
    assert_eq!(lines(UNAMBIGUOUS).count(), 65);
    assert_eq!(lines(UNINTERPRETABLE).count(), 77);
}

#[test]
fn a_name_without_a_meaning_is_refused() {
    let reader = NameReader::new().unwrap();
    for name in lines(UNINTERPRETABLE) {
        let reading = reader.read(name, &Options::default());
        assert!(matches!(reading, Reading::Refused(_)), "{name}");
    }
}

/// `AmbiguityDetectionTest` of OPSIN. A refusal is an answer too, but never a certain structure.
#[test]
fn an_unclear_name_is_never_certain() {
    let reader = NameReader::new().unwrap();
    for name in lines(AMBIGUOUS) {
        let reading = reader.read(name, &options());
        assert!(!matches!(reading, Reading::Certain(_)), "{name}");
    }
    for name in lines(UNAMBIGUOUS) {
        let reading = reader.read(name, &options());
        let is_clear = match reading {
            Reading::Certain(_) => true,
            // `cyclo(tyrosinylvalylprolyl)` does not say L, which is another question.
            Reading::Doubtful { doubts, .. } => doubts
                .iter()
                .all(|doubt| matches!(doubt, Doubt::ConfigurationAssumed(_))),
            Reading::Refused(_) => false,
        };
        assert!(is_clear, "{name}");
    }
}

fn options() -> Options {
    Options {
        radicals: Radicals::Accept,
        ..Options::default()
    }
}
