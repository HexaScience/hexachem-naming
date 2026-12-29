//! An acid beside another compound: an ester, a salt, or something that the name leaves open.
//! Issue 26 has the first names.

use hexachem_naming::Reading;

use super::unclear_names::{ambiguous, assert_doubt, assert_same, certain, read};

const ESTER_OR_SALT: &str = "forms an ester or a salt here";
const BOUND_OR_NOT: &str = "the compounds are bound to each other or stand side by side";
const ONE_OXYGEN_OR_TWO: &str = "the carbonate binds one oxygen or two";
const ONE_ACID_OR_SEVERAL: &str = "is one acid here or several";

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

#[track_caller]
fn assert_certain(names: &[&str]) {
    for name in names {
        certain(name);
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

/// Decision 0007 says which nitrogen takes a proton. The usual compound of the second name is a
/// developer of photographs, and that of the third one an antiseptic. Both are salts.
#[test]
fn every_nitrogen_that_takes_a_proton_gives_the_doubt() {
    let names = [
        "4-aminophenol phosphate",
        "4-(methylamino)phenol sulfate",
        "quinolin-8-ol sulfate",
        "quinolin-8-ol benzoate",
        "2-guanidinoethanol sulfate",
        "1-(4-chlorophenyl)-2-(1H-imidazol-1-yl)ethanol nitrate",
    ];
    assert_doubtful(&names, ESTER_OR_SALT);
}

#[test]
fn an_ester_with_a_position_or_without_a_base_is_certain() {
    assert_certain(&[
        "adenosine triphosphate",
        "uridine 5'-phosphate",
        "propan-2-ol phosphate",
        "2-(2-methoxyethoxy)ethanol sulfate",
        "4-acetamidophenol sulfate",
        "1H-indol-3-ol sulfate",
        "4-nitrophenol phosphate",
    ]);
}

/// OPSIN binds the acid of a nucleotide, and of the vitamins B6, at the oxygen 5'.
#[test]
fn the_usual_oxygen_of_a_nucleotide_leaves_no_doubt() {
    assert_same("pyridoxamine phosphate", "pyridoxamine 5'-phosphate");
    assert_same("adenosine phosphate", "adenosine 5'-phosphate");
}

/// Choline is an ion. The salt cancels its charge, and the ester does not.
#[test]
fn a_cation_with_an_alcohol_and_an_acid_give_a_doubt() {
    let names = [
        "choline acetate",
        "choline bitartrate",
        "choline phosphate",
        "1-methylpyridin-1-ium-3-ol sulfate",
    ];
    assert_doubtful(&names, ESTER_OR_SALT);
    assert_certain(&["choline phosphate chloride", "choline acetate;chloride"]);
}

#[test]
fn the_doubt_keeps_the_acid_of_the_name() {
    for (name, clear) in [
        (
            "2-aminoethanol diphosphate",
            "2-aminoethyl trihydrogen diphosphate",
        ),
        (
            "2-aminoethanol triphosphate",
            "2-aminoethyl tetrahydrogen triphosphate",
        ),
    ] {
        let doubt = ambiguous("2-aminoethanol forms an ester or a salt here");
        assert_doubt(name, clear, &[doubt]);
    }
}

/// `menadiol diphosphate` has two phosphates in `PubChem`, and `hydroquinone diphosphate` can mean
/// the same. That of `adenosine diphosphate` is one acid, and so is that of an alcohol with too few
/// hydroxy groups.
#[test]
fn a_diphosphate_with_several_hydroxy_groups_gives_a_doubt() {
    let names = [
        "hydroquinone diphosphate",
        "butane-1,4-diol diphosphate",
        "glycerol diphosphate",
        "glycerol triphosphate",
    ];
    assert_doubtful(&names, ONE_ACID_OR_SEVERAL);
    assert_certain(&[
        "adenosine diphosphate",
        "adenosine triphosphate",
        "hexan-1-ol diphosphate",
        "hexane-1,6-diol triphosphate",
        "hexane-1,6-diol bis(diphosphate)",
        "hydroquinone phosphate",
    ]);
}

/// `PubChem` has two phosphates for the first compound, under the name `bisphenol A diphosphate`.
#[test]
fn the_hydroxy_groups_of_the_whole_alcohol_count_for_a_diphosphate() {
    let names = [
        "4,4'-(propane-2,2-diyl)diphenol diphosphate",
        "2,2'-oxydiethanol diphosphate",
        "4-hydroxyphenol diphosphate",
        "2,3-dihydroxypropan-1-ol triphosphate",
    ];
    assert_doubtful(&names, ONE_ACID_OR_SEVERAL);
    assert_certain(&[
        "2,3-dihydroxypropan-1-ol 1-diphosphate",
        "4-hydroxybutan-1-ol triphosphate",
        "4-(carboxymethyl)phenol diphosphate",
        "4-methoxyphenol diphosphate",
    ]);
}

#[test]
fn a_phenol_without_the_ending_of_an_alcohol_forms_an_ester() {
    assert_same("hydroquinone diacetate", "benzene-1,4-diyl diacetate");
    assert_same("hydroquinone dibenzoate", "benzene-1,4-diyl dibenzoate");
    assert_same("vanillin acetate", "4-formyl-2-methoxyphenyl acetate");
    assert_same(
        "methylhydroquinone diacetate",
        "2-methylbenzene-1,4-diyl diacetate",
    );
}

#[test]
fn hemi_counts_the_acid_of_a_salt() {
    assert_same("quinolin-8-ol hemisulfate", "quinolin-8-ol sulfate (2:1)");
    assert_same("adenosine hemisulfate", "adenosine sulfate (2:1)");
    assert_doubtful(&["hydroquinone hemisulfate"], BOUND_OR_NOT);
}

#[test]
fn a_carbonate_with_a_free_acid_gives_a_doubt() {
    assert_doubtful(
        &["catechol carbonate", "ethanol carbonate"],
        ONE_OXYGEN_OR_TWO,
    );
}

/// Water says nothing about the second oxygen, and neither does another neutral compound.
#[test]
fn a_neutral_compound_beside_a_carbonate_keeps_the_doubt() {
    let names = [
        "catechol carbonate hydrate",
        "catechol carbonate dihydrate",
        "catechol carbonate hemihydrate",
        "ethanol carbonate monohydrate",
        "catechol carbonate hydrochloride",
        "ethanol carbonate pyridine",
    ];
    assert_doubtful(&names, ONE_OXYGEN_OR_TWO);
}

#[test]
fn a_cation_takes_the_second_oxygen_of_a_carbonate() {
    assert_certain(&[
        "sodium ethanol carbonate",
        "sodium catechol carbonate",
        "calcium ethanol carbonate",
        "sodium ethanol carbonate hydrate",
        "ethanol hydrogen carbonate",
    ]);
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
        "ethanol toluene",
        "ethanol toluene dihydrate",
        "acetone water",
        "hydratropic acid water",
        "naphthalene picrate",
        "toluene TFA",
        "bis(ethanol) hydrogen carbonate",
    ];
    assert_doubtful(&names, BOUND_OR_NOT);
}

/// Glycine is an acid and a base. Two of them are still one compound.
#[test]
fn copies_of_one_compound_are_no_salt() {
    let names = ["iodobenzene bis(glycinate)", "bis(glycine) toluene"];
    assert_doubtful(&names, BOUND_OR_NOT);
}

/// The phosphate may be that of the amine, and the alcohol a third compound.
#[test]
fn a_base_before_an_ester_gives_a_doubt() {
    let names = [
        "tryptamine hydroquinone phosphate",
        "pyridine phenol sulfate",
    ];
    assert_doubtful(&names, BOUND_OR_NOT);
    assert_certain(&["hydroquinone phosphate tryptamine", "sodium phenol sulfate"]);
}

/// `disulfate` and `diglycolate` can be one acid or two. Two of them bind everything that the name
/// has, and one leaves an acid beside an alcohol.
#[test]
fn a_reading_that_binds_the_compounds_is_drawn_with_the_doubt() {
    for (name, clear) in [
        ("catechol disulfate", "1,2-phenylene bis(hydrogen sulfate)"),
        (
            "catechol disulfate hydrate",
            "1,2-phenylene bis(hydrogen sulfate) hydrate",
        ),
        (
            "propane-1,2-diol diphosphate",
            "propane-1,2-diyl bis(dihydrogen phosphate)",
        ),
        (
            "glycerol diglycolate",
            "3-hydroxypropane-1,2-diyl bis(hydroxyacetate)",
        ),
        (
            "estra-1,3,5(10)-triene-3,17beta-diol disulfate",
            "estra-1,3,5(10)-triene-3,17beta-diyl bis(hydrogen sulfate)",
        ),
    ] {
        assert_doubt(name, clear, &[ambiguous(BOUND_OR_NOT)]);
    }
    let doubts = [ONE_OXYGEN_OR_TWO, BOUND_OR_NOT].map(ambiguous);
    let clear = "anthracene-9,10-diyl bis(hydrogen carbonate)";
    assert_doubt("anthracene-9,10-diol dicarbonate", clear, &doubts);
}

/// Other words give five molecules of erythritol here, a chain of arsenic atoms, diselenic acid and
/// a methanolate.
#[test]
fn a_reading_that_binds_nothing_more_changes_nothing() {
    for (name, clear) in [
        (
            "pyridine pentaerythritol acetate",
            "pentaerythritol acetate pyridine (1:1)",
        ),
        ("ethanol triarsenate", "ethanol arsenic acid (1:3)"),
        ("ethanol diselenate", "ethanol selenic acid (1:2)"),
        ("toluene carbanolate", "toluene carbanolate (1:1)"),
    ] {
        assert_doubt(name, clear, &[ambiguous(BOUND_OR_NOT)]);
    }
    let name = "pentaerythritol carbonate hydrochloride";
    let clear = "3-hydroxy-2,2-bis(hydroxymethyl)propyl hydrogen carbonate;hydrochloride";
    assert_doubt(name, clear, &[ambiguous(ONE_OXYGEN_OR_TWO)]);
}

#[test]
fn a_salt_a_hydrate_and_counted_compounds_are_certain() {
    assert_certain(&[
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
    ]);
}

/// The other compound is there twice then, and it is still one compound with its water.
#[test]
fn half_a_water_is_a_hydrate_too() {
    assert_certain(&[
        "caffeine hemihydrate",
        "citric acid hemihydrate",
        "4-nitrophenol sesquihydrate",
        "bis(ethanol) hydrate",
    ]);
}

#[test]
fn a_ratio_and_a_separator_have_several_spellings() {
    assert_certain(&[
        "phenol acetate [1:2]",
        "phenol acetate (1/2)",
        "phenol acetate (1:?)",
        "phenol - acetone",
    ]);
}

/// Nothing in the structure of picric acid says that it is an acid. The name does.
#[test]
fn an_anion_of_the_name_and_a_base_are_a_salt() {
    assert_certain(&[
        "pyridine picrate",
        "glycine picrate",
        "pyridine ascorbate",
        "quinolin-8-ol picrate",
    ]);
    let names = [
        "phenol picrate",
        "toluene glycinate",
        "picric acid methyl ether pyridine",
    ];
    assert_doubtful(&names, BOUND_OR_NOT);
}

#[test]
fn an_inner_salt_takes_the_proton_of_an_acid() {
    certain("carnitine tartrate");
}

#[test]
fn a_hydroxide_beside_a_hydrate_is_an_ion() {
    match read("ethanol toluene hydroxide hydrate") {
        Reading::Doubtful { doubts, .. } => {
            assert!(
                doubts
                    .iter()
                    .all(|doubt| !doubt.to_string().ends_with(BOUND_OR_NOT)),
                "{doubts:?}"
            );
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{other:?}"),
    }
}
