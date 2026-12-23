//! An acid beside another compound: an ester, a salt, or something that the name leaves open.
//! Issue 26 has the names.

use hexachem_naming::Reading;

use super::unclear_names::{assert_same, certain, read};

const ESTER_OR_SALT: &str = "forms an ester or a salt here";
const NO_SALT: &str = "the compounds form no salt, and may be bound to each other";
const ONE_OXYGEN_OR_TWO: &str = "the carbonate binds one oxygen or two";

/// Each name has one doubt, and its text ends with `reason`.
#[track_caller]
fn assert_doubtful(names: &[&str], reason: &str) {
    for name in names {
        match read(name) {
            Reading::Doubtful { doubts, .. } => assert!(
                matches!(doubts.as_slice(), [doubt] if doubt.to_string().ends_with(reason)),
                "{name}: {doubts:?}"
            ),
            other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
        }
    }
}

#[test]
fn an_alcohol_with_an_amine_and_an_inorganic_acid_give_a_doubt() {
    let names = [
        "codeine phosphate",
        "codeine sulfate",
        "2-aminoethanol sulfate",
        "2-(2-aminoethoxy)ethanol sulfate",
        "2-(piperidin-4-yl)ethanol sulfate",
        "4-(aminomethyl)phenol phosphate",
        "2-[2-(2-aminoethoxy)ethoxy]ethanol phosphate",
        "(2R)-1-(isopropylamino)-3-(naphthalen-1-yloxy)propan-2-ol sulfate",
    ];
    assert_doubtful(&names, ESTER_OR_SALT);
}

#[test]
fn an_ester_with_a_position_or_without_an_amine_is_certain() {
    for name in [
        "adenosine triphosphate",
        "uridine 5'-phosphate",
        "propan-2-ol phosphate",
        "2-(2-methoxyethoxy)ethanol sulfate",
        "sodium ethanol carbonate",
    ] {
        certain(name);
    }
}

#[test]
fn a_phenol_without_the_ending_of_an_alcohol_forms_an_ester() {
    assert_same("hydroquinone diacetate", "benzene-1,4-diyl diacetate");
    assert_same("hydroquinone dibenzoate", "benzene-1,4-diyl dibenzoate");
    assert_same("vanillin acetate", "4-formyl-2-methoxyphenyl acetate");
}

#[test]
fn a_carbonate_with_a_free_acid_gives_a_doubt() {
    assert_doubtful(
        &["catechol carbonate", "ethanol carbonate"],
        ONE_OXYGEN_OR_TWO,
    );
}

#[test]
fn neutral_compounds_that_form_no_salt_give_a_doubt() {
    let names = [
        "iodobenzene diacetate",
        "benzo[1,2-b:4,5-b']dithiophene diacetate",
        "benzene-1,2,4,5-tetracarboxylic acid 1,2;4,5-dianhydride toluene",
        "pyridine tert-butyl hydroperoxide",
        "benzaldehyde diacetate",
        "salicylic acid acetate",
        "benzaldehyde oxime acetate",
        "anthracene-9,10-diol dicarbonate",
        "ethanol toluene",
        "acetone water",
    ];
    assert_doubtful(&names, NO_SALT);
}

#[test]
fn a_salt_a_hydrate_and_counted_compounds_are_certain() {
    for name in [
        "pyridine acetate",
        "4-(2-aminoethyl)benzene-1,2-diol phosphate",
        "aniline acetate",
        "caffeine citrate",
        "1,3,5-triazine-2,4,6-triamine phosphite",
        "bis(7H-purin-6-amine);sulfuric acid",
        "morphine hydrochloride",
        "sodium acetate trihydrate",
        "citric acid monohydrate",
        "phenol acetate (1:2)",
        "ethane; toluene",
    ] {
        certain(name);
    }
}

#[test]
fn a_hydroxide_beside_a_hydrate_is_an_ion() {
    match read("ethanol toluene hydroxide hydrate") {
        Reading::Doubtful { doubts, .. } => {
            assert!(
                doubts
                    .iter()
                    .all(|doubt| !doubt.to_string().ends_with(NO_SALT)),
                "{doubts:?}"
            );
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{other:?}"),
    }
}
