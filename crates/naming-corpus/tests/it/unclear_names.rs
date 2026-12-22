//! Rules for names as chemists and databases write them, against the clear name of the same
//! structure.

use hexachem_naming::{Doubt, Molecule, NameReader, Options, Reading};
use naming_corpus::identifier::inchi_of;

fn read(name: &str) -> Reading {
    let reader = NameReader::new().unwrap();
    reader.read(name, &Options::default())
}

fn certain(name: &str) -> Molecule {
    match read(name) {
        Reading::Certain(molecule) => molecule,
        other @ (Reading::Doubtful { .. } | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// Both names are certain and give the same atoms, hydrogens and configurations.
fn assert_same(name: &str, clear: &str) {
    let [found, expected] = [name, clear].map(|name| inchi_of(&certain(name)).unwrap());
    assert_eq!(found, expected, "{name}");
}

#[test]
fn the_position_of_furfuryl_repeats_where_the_ring_binds() {
    assert_same("2-furfurylamine", "furan-2-ylmethanamine");
}

#[test]
fn a_position_1_before_a_ring_on_one_carbon_is_about_the_ring() {
    assert_same(
        "(1-imidazolylmethyl)benzene",
        "(imidazol-1-ylmethyl)benzene",
    );
}

#[test]
fn a_position_1_that_two_parts_share_is_about_the_carbon() {
    assert_same(
        "1-azido-1-cyclobutylmethanimine",
        "1-azido-1-(cyclobutyl)methanimine",
    );
}

#[test]
fn a_hydrogen_that_the_name_leaves_out_is_on_nitrogen() {
    assert_same("4-quinolone", "1H-quinolin-4-one");
}

#[test]
fn equal_places_for_a_fused_ring_give_no_doubt() {
    certain("dibenzofuran-2-ol");
}

#[test]
fn a_position_may_be_written_right_before_the_mass_of_carbon() {
    assert_same("(113C)ethanol", "(1-13C)ethanol");
    assert_same("(213C)ethanol", "(2-13C)ethanol");
}

#[test]
fn cis_beside_configurations_is_about_the_same_ring() {
    assert_same(
        "cis-(1S,3R)-3-(2-methylcyclopropyl)cyclopentan-1-ol",
        "(1S,3R)-3-(2-methylcyclopropyl)cyclopentan-1-ol",
    );
}

#[test]
fn trans_that_does_not_say_which_neighbours_it_compares_gives_a_doubt() {
    let clear = certain("(1R,2S)-1-azido-1,2-dimethylcyclopropane");
    match read("trans-(1R,2S)-1-azido-1,2-dimethylcyclopropane") {
        Reading::Doubtful { molecule, doubts } => {
            assert_eq!(inchi_of(&molecule).unwrap(), inchi_of(&clear).unwrap());
            assert_eq!(doubts, [Doubt::StereoLeftOut("trans".to_owned())]);
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{other:?}"),
    }
}

/// Reads a name whose only doubts are these, and compares its structure with that of a clear name.
fn assert_doubt(name: &str, clear: &str, expected: &[Doubt]) {
    let clear = certain(clear);
    match read(name) {
        Reading::Doubtful { molecule, doubts } => {
            let [found, wanted] = [&molecule, &clear].map(|it| inchi_of(it).unwrap());
            assert_eq!(found, wanted, "{name}");
            assert_eq!(doubts, expected, "{name}");
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

fn assumed(group: &str) -> Doubt {
    Doubt::ConfigurationAssumed(group.to_owned())
}

#[test]
fn an_amino_acid_without_d_or_l_gives_a_doubt() {
    assert_doubt("proline", "L-proline", &[assumed("prol")]);
    assert_doubt("glycylalanine", "glycyl-L-alanine", &[assumed("alan")]);
}

#[test]
fn an_amino_acid_is_certain_when_the_name_gives_its_configuration() {
    assert_same("(2R)-proline", "D-proline");
    for name in ["DL-proline", "rac-proline", "glycine", "glycylglycine"] {
        certain(name);
    }
}

#[test]
fn muconic_acid_without_its_double_bonds_gives_a_doubt() {
    assert_doubt("muconic acid", "(2E,4E)-muconic acid", &[assumed("mucon")]);
    certain("cis,cis-muconic acid");
}
