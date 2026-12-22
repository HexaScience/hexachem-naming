//! Names that give no structure, and why.

use hexachem_naming::{Limit, Limits, NameReader, Options, Reading, Refusal};

fn refusal(name: &str, options: &Options) -> Refusal {
    match NameReader::new().unwrap().read(name, options) {
        Reading::Refused(refusal) => refusal,
        reading @ (Reading::Certain(_) | Reading::Doubtful { .. }) => {
            panic!("{name} gives {reading:?}")
        }
    }
}

#[test]
fn a_name_without_letters_is_refused() {
    for name in ["", "  \n", "-,-", "\u{0}"] {
        assert_eq!(refusal(name, &Options::default()), Refusal::Empty);
    }
}

#[test]
fn a_name_over_a_limit_is_refused() {
    let length = Options {
        limits: Limits {
            max_bytes: 5,
            ..Limits::default()
        },
        ..Options::default()
    };
    assert_eq!(
        refusal("ethane", &length),
        Refusal::LimitReached(Limit::Length)
    );
    let work = Options {
        limits: Limits {
            max_work: 5,
            ..Limits::default()
        },
        ..Options::default()
    };
    assert_eq!(refusal("ethane", &work), Refusal::LimitReached(Limit::Work));
}

/// `ParserTest.testParseThrowsWhenNameIsUninterpretable` and
/// `NameToStructureConfigurationsTest.testAllowRadicals`
#[test]
fn a_refusal_says_what_is_wrong_with_the_words() {
    let options = Options::default();
    let rest = "|foo toluene".to_owned();
    let refused = refusal("ethyl acet|foo toluene", &options);
    assert_eq!(refused, Refusal::Unknown { rest });
    assert_eq!(refusal("methyl", &options), Refusal::Radical);
}

#[test]
fn one_reader_serves_several_threads() {
    fn shared<T: Send + Sync>() {}
    shared::<NameReader>();
}

/// A descriptor that does not fit its chain, and rings that no molecule has.
#[test]
fn an_impossible_ring_is_refused() {
    let many = format!("{}furan", "naphtho[2,3-b]".repeat(20));
    for name in [
        "cycloethane",
        "bicyclo[2.2.1]octane",
        "tricyclo[2.2.1.0]heptane",
        "spiro[7]octane",
        "spiro[4.5]nonane",
        &many,
    ] {
        let refused = refusal(name, &Options::default());
        assert!(!matches!(refused, Refusal::LimitReached(_)), "{name}");
    }
}
