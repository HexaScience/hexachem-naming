//! An acid beside another compound: an ester, a salt, or something that the name leaves open.
//! Issue 26 has the names.

use hexachem_naming::Reading;

use super::unclear_names::{assert_same, certain, read};

#[track_caller]
fn assert_doubtful(names: &[&str]) {
    for name in names {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Doubtful { .. }),
            "{name}: {reading:?}"
        );
    }
}

#[test]
fn an_alcohol_with_an_amine_and_an_inorganic_acid_give_a_doubt() {
    assert_doubtful(&[
        "codeine phosphate",
        "codeine sulfate",
        "2-aminoethanol sulfate",
        "(2R)-1-(isopropylamino)-3-(naphthalen-1-yloxy)propan-2-ol sulfate",
    ]);
}

#[test]
fn an_ester_with_a_position_or_without_an_amine_is_certain() {
    for name in [
        "adenosine triphosphate",
        "uridine 5'-phosphate",
        "propan-2-ol phosphate",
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
    assert_doubtful(&["catechol carbonate"]);
}

#[test]
fn neutral_compounds_that_form_no_salt_give_a_doubt() {
    assert_doubtful(&[
        "iodobenzene diacetate",
        "benzaldehyde diacetate",
        "salicylic acid acetate",
        "benzaldehyde oxime acetate",
        "anthracene-9,10-diol dicarbonate",
        "ethanol toluene",
        "acetone water",
    ]);
}

#[test]
fn a_salt_a_hydrate_and_counted_compounds_are_certain() {
    for name in [
        "pyridine acetate",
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
