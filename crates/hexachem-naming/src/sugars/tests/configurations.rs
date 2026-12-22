//! The configurations of whole sugars, compared with published ones.
//!
//! The expected symbols have two sources. For a name of `carbohydrates.txt`, the tests of OPSIN
//! from IUPAC's 2-Carb rules, they are the CIP labels that `RDKit` 2026.09.3 gives to the InChI of
//! that line. The others are the systematic names of `PubChem`, by their CID.

use super::names::{Sugar, settled, try_settled};
use crate::reading::Refusal;

fn configured(name: &str) -> Sugar {
    let mut sugar = settled(name);
    sugar.apply_prefixes().unwrap();
    sugar
}

fn assert_all(cases: &[(&str, &str)]) {
    for (name, expected) in cases {
        assert_eq!(configured(name).cip(), *expected, "{name}");
    }
}

#[test]
fn open_chains() {
    assert_all(&[
        // D-Glucose, and CID 107526: (2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanal
        ("D gluc", "2R 3S 4R 5R"),
        // Mirror image of the line before, as in L-glucitol.
        ("L gluc", "2S 3R 4S 5S"),
        // CID 161658, D-mannose: (2S,3S,4R,5R)
        ("D mann", "2S 3S 4R 5R"),
        // D-arabino-Hex-2-ulose, which is D-fructose
        ("D fruct", "3S 4R 5R"),
        ("D arabino 2 hex =ulose", "3S 4R 5R"),
        // CID 3034656, L-fucose: (2S,3R,4R,5S)
        ("L fuc", "2S 3R 4R 5S"),
        ("fuc", "2S 3R 4R 5S"),
        ("D fuc", "2R 3S 4S 5R"),
    ]);
}

#[test]
fn chains_with_prefixes() {
    assert_all(&[
        ("D gluco hex", "2R 3S 4R 5R"),
        ("D ribo pent", "2R 3R 4R"),
        ("D glycero L gulo hept", "2S 3S 4R 5S 6R"),
        ("L glycero D manno 2 oct =ulose", "3S 4S 5R 6R 7S"),
        // D-gluco-2-hept-ulose
        ("D gluco 2 hept =ulose", "3R 4S 5R 6R"),
        ("L threo hex 2,5 x2 =ulose", "3R 4R"),
        ("D glycero D ido non 3,6 x2 =ulose", "2R 4R 5R 7R 8R"),
        ("D arabino hex 3 =osulose", "2R 4R 5R"),
        ("L threo tetr =dialdose", "2R 3R"),
        // The same centres without a series are those of D.
        ("gluco hex", "2R 3S 4R 5R"),
        ("DL threo tetr", "2? 3?"),
    ]);
}

#[test]
fn pyranoses() {
    assert_all(&[
        // CID 79025, alpha-D-glucopyranose: (2S,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol
        ("alpha D gluc pyran", "1S 2R 3S 4S 5R"),
        // CID 64689, beta-D-glucopyranose: (2R,3R,4S,5S,6R)
        ("beta D gluc pyran", "1R 2R 3S 4S 5R"),
        ("beta L gluc pyran", "1S 2S 3R 4R 5S"),
        ("alpha,beta D gluc pyran", "1? 2R 3S 4S 5R"),
        ("D gluc pyran", "1? 2R 3S 4S 5R"),
        // Methyl alpha-L-arabinopyranoside. The methyl group changes no symbol.
        ("alpha L arabin pyran", "1R 2R 3S 4S"),
        // beta-Tyvelopyranose
        ("beta tyvel pyran", "1R 2S 4S 5R"),
        // CID 439710, alpha-L-rhamnopyranose: (2R,3R,4R,5R,6S)
        ("alpha L rhamn pyran", "1R 2R 3R 4R 5S"),
        // CID 439554, alpha-L-fucopyranose: (2R,3S,4R,5S,6S)
        ("alpha L fuc pyran", "1R 2S 3R 4S 5S"),
    ]);
}

#[test]
fn other_ring_sizes() {
    assert_all(&[
        // CID 439709, beta-D-fructofuranose: (2R,3S,4S,5R)
        // and Methyl beta-D-fructofuranoside
        ("beta D fruct furan", "2R 3S 4S 5R"),
        // CID 11105942, alpha-D-fructofuranose: (2S,3S,4S,5R)
        ("alpha D fruct furan", "2S 3S 4S 5R"),
        // Methyl beta-D-galactofuranoside
        ("beta D galact furan", "1R 2R 3R 4S 5R"),
        // Methyl beta-L-threofuranoside
        ("beta L thre furan", "1S 2R 3S"),
        ("alpha D gluc oxir", "1S 2R 3S 4R 5R"),
        // Methyl beta-D-allooxiroside
        ("beta D all oxir", "1R 2R 3R 4R 5R"),
        // Methyl alpha-L-altrooxetoside
        ("alpha L altr oxet", "1R 2R 3S 4S 5S"),
        ("alpha D gluc septan", "1S 2R 3S 4R 5R"),
    ]);
}

#[test]
fn rings_of_chains_with_prefixes() {
    assert_all(&[
        ("alpha D gluco hex pyran", "1S 2R 3S 4S 5R"),
        ("beta L gluco hex pyran", "1S 2S 3R 4R 5S"),
        // Methyl L-glycero-alpha-D-manno-heptopyranoside
        ("L glycero alpha D manno hept pyran", "1S 2S 3S 4S 5R 6S"),
        ("D altro 2 hept =ulose pyran", "2? 3S 4R 5S 6R"),
        ("alpha D gluco hex =dialdose 1,5 pyran", "1S 2R 3S 4S 5S"),
        // (6R)-D-gluco-Hexodialdo-6,2-pyranose, before (6R) is used
        ("D gluco hex =dialdose 6,2 pyran", "2R 3S 4S 5S 6?"),
        ("alpha D threo hex 2,4 x2 =ulose 2,5 furan", "2S 3S 5R"),
    ]);
}

#[test]
fn a_prefix_counts_the_centres_that_are_left() {
    // 2-deoxy-D-erythro-pentose
    let mut sugar = settled("D erythro pent").deoxy("2");
    let settled_now = sugar.apply_prefixes().unwrap();
    assert_eq!(settled_now, [sugar.atom("3"), sugar.atom("4")].into());
    assert_eq!(sugar.cip(), "3S 4R");
    assert_eq!(sugar.parts(), "pent");
    // 2-deoxyribose has its centres from the table, and is the same.
    assert_eq!(settled("D rib").deoxy("2").cip(), "3S 4R");
    // 3,6-Dideoxy-beta-D-arabino-hexopyranose
    let mut sugar = settled("beta D arabino hex pyran").deoxy("3").deoxy("6");
    sugar.apply_prefixes().unwrap();
    assert_eq!(sugar.cip(), "1R 2S 4S 5R");
    // 4-Deoxy-beta-D-xylo-hexopyranose
    let mut sugar = settled("beta D xylo hex pyran").deoxy("4");
    sugar.apply_prefixes().unwrap();
    assert_eq!(sugar.cip(), "1R 2R 3S 5S");
}

#[test]
fn a_prefix_for_another_number_of_centres_is_refused() {
    for name in ["D erythro pent", "D gluco pent", "D gluco hex 3 =ulose"] {
        let refused = settled(name).apply_prefixes();
        assert!(matches!(refused, Err(Refusal::Contradiction(_))), "{name}");
    }
}

#[test]
fn uronic_and_aldaric_acids() {
    // D-Glucuronic acid
    let sugar = settled("D gluc =uronic_acid").acid();
    assert_eq!(sugar.cip(), "2R 3S 4S 5S");
    // CID 441478, beta-D-glucopyranuronic acid: (2S,3S,4S,5R,6R)
    let sugar = settled("beta D gluc pyran =uronic_acid").acid();
    assert_eq!(sugar.cip(), "1R 2R 3S 4S 5S");
    // alpha-D-Mannopyranuronic acid
    let sugar = settled("alpha D mann pyran =uronic_acid").acid();
    assert_eq!(sugar.cip(), "1S 2S 3S 4S 5S");
    assert_all(&[
        // D-Glucaric acid and D-threaric acid
        ("D gluc =aric_acid", "2R 3S 4S 5S"),
        ("D thre =aric_acid", "2S 3S"),
    ]);
}

#[test]
fn sugars_that_the_tables_draw_with_a_ring() {
    assert_all(&[
        // beta-muramic acid. The centre of the lactic acid has no label.
        ("beta muramic_acid", "R 1R 2R 3R 4S 5R"),
        ("alpha muramic_acid", "R 1S 2R 3R 4S 5R"),
        // CID 445621, alpha-D-glucosamine: (2S,3R,4R,5S,6R)
        ("alpha D glucosamine", "1S 2R 3R 4S 5R"),
        ("glucosamine", "1? 2R 3R 4S 5R"),
        // CID 11219339 and 513472, neuraminic acid: (2R,4S,5R,6R)-5-amino-2,4-dihydroxy-6-
        // [(1R,2R)-1,2,3-trihydroxypropyl]oxane-2-carboxylic acid, and (2S,...) for beta
        ("alpha neuraminic_acid", "2R 4S 5R 6R 7R 8R"),
        ("beta neuraminic_acid", "2S 4S 5R 6R 7R 8R"),
    ]);
}

#[test]
fn both_mirror_images_of_a_sugar_are_one_group() {
    let sugar = settled("alpha DL gluc pyran");
    assert_eq!(sugar.cip(), "1S&1 2R&1 3S&1 4S&1 5R&1");
}

#[test]
fn alpha_without_one_series_is_refused() {
    for name in [
        "alpha DL gluco hex pyran",
        "alpha hex pyran",
        "alpha L glycero D manno hept pyran",
        "alpha D gluco hex =dialdose 6,2 pyran",
    ] {
        let refused = try_settled(name).err();
        assert!(matches!(refused, Some(Refusal::NotCovered(_))), "{name}");
    }
}
