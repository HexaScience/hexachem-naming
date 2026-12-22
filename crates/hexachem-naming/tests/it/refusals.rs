//! Names that give no structure, and why.

use hexachem_naming::{Limit, Limits, NameReader, Options, Reading, Refusal, Stage};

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

#[test]
fn a_stage_that_is_not_written_says_so() {
    let refused = refusal("1,4(1,4)-dibenzenacyclohexaphane", &Options::default());
    assert_eq!(refused, Refusal::NotBuilt(Stage::Components));
    assert_eq!(
        refused.to_string(),
        "the reading of components of this library is not written yet"
    );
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
