//! Rules for names as chemists and databases write them, against the clear name of the same
//! structure.

use hexachem_naming::{Doubt, Molecule, NameReader, Options, Reading};
use naming_corpus::identifier::inchi_of;

pub(super) fn read(name: &str) -> Reading {
    let reader = NameReader::new().unwrap();
    reader.read(name, &Options::default())
}

pub(super) fn certain(name: &str) -> Molecule {
    match read(name) {
        Reading::Certain(molecule) => molecule,
        other @ (Reading::Doubtful { .. } | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// Both names are certain and give the same atoms, hydrogens and configurations.
pub(super) fn assert_same(name: &str, clear: &str) {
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
pub(super) fn assert_doubt(name: &str, clear: &str, expected: &[Doubt]) {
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

#[test]
fn a_substituent_before_oximino_is_on_its_oxygen() {
    assert_same("2-methyloximino-acetic acid", "2-(methoxyimino)acetic acid");
    assert_same(
        "2-(1-carboxy-1-methyl-ethyl)oximino-acetic acid",
        "2-[(2-carboxypropan-2-yl)oxyimino]acetic acid",
    );
}

#[test]
fn the_position_before_sulfanilyl_is_where_it_binds() {
    assert_same(
        "1-butyl-3-sulfanilyl-urea",
        "1-butyl-3-(4-aminobenzenesulfonyl)urea",
    );
}

#[test]
fn capryloxy_may_come_from_two_acids() {
    let reason = "capryloxy is octanoyloxy or decanoyloxy";
    let doubt = Doubt::Ambiguous(reason.to_owned());
    assert_doubt("capryloxybenzene", "octanoyloxybenzene", &[doubt]);
    certain("caprylyloxybenzene");
}

pub(super) fn ambiguous(reason: &str) -> Doubt {
    Doubt::Ambiguous(reason.to_owned())
}

#[test]
fn cis_before_words_with_a_double_bond_and_a_configured_ring_gives_a_doubt() {
    assert_doubt(
        "cis-but-2-enyl (1R,3R)-3-methylcyclohexane-1-carboxylate",
        "(Z)-but-2-enyl (1R,3R)-3-methylcyclohexane-1-carboxylate",
        &[ambiguous("cis may be about a double bond or about a ring")],
    );
}

#[test]
fn n_and_n_prime_stay_on_their_nitrogens() {
    assert_same(
        "1-N'-methyl-1-N-phenylethene-1,1-diamine",
        "N-[1-(methylamino)ethenyl]aniline",
    );
}

#[test]
fn dihydro_before_selenochromene_is_no_hydroseleno() {
    assert_same("3,4-dihydroselenochromene", "selenochromane");
}

#[test]
fn an_ion_of_porphyrin_loses_the_hydrogens_at_the_named_nitrogens() {
    assert_same("porphyrin-21,24-diide", "porphyrin-21,23-diide");
}

#[test]
fn indicated_hydrogens_of_porphyrin_are_the_only_ones_on_nitrogen() {
    assert_same("22H,24H-porphyrin", "21H,23H-porphyrin");
    certain("22H,23H-porphyrin");
}

#[test]
fn a_hydrogen_that_only_the_program_chose_gives_a_doubt() {
    assert_doubt(
        "2,3-dihydroselenochromene",
        "3,4-dihydro-2H-selenochromene",
        &[ambiguous("the hydrogen at 4")],
    );
    for name in ["indene", "chromene", "azole", "tetrazole"] {
        certain(name);
    }
}

#[test]
fn one_group_on_the_sulfur_of_a_ring_gives_a_doubt() {
    let doubt = ambiguous("the valence of S at 1");
    assert_doubt(
        "1-methylthiophene",
        "1-methyl-1H-1lambda4-thiophene",
        &[doubt],
    );
    certain("1,1-dimethylthiane");
    certain("1-methylthian-1-ium");
}

#[test]
fn oxido_beside_a_written_charge_makes_no_second_one() {
    assert_same(
        "4-oxido-1-oxoquinoxalin-1-ium",
        "4-oxidanidyl-1-oxoquinoxalin-1-ium",
    );
    assert_same("1-oxidopyridine", "1-oxidopyridin-1-ium");
}

#[test]
fn a_whole_acid_beside_a_metal_gives_a_doubt() {
    let doubt = ambiguous("the charges of the compounds do not cancel");
    match read("sodium benzoic acid") {
        Reading::Doubtful { doubts, .. } => assert_eq!(doubts, [doubt]),
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{other:?}"),
    }
    certain("sodium benzoate");
    certain("ethanol ethanolate");
}

#[test]
fn a_multiplied_anion_that_fits_the_metal_is_no_condensed_acid() {
    assert_same("trizinc diphosphate", "zinc phosphate");
}

#[test]
fn a_cation_with_an_acid_group_and_a_halide_are_a_salt() {
    assert_same(
        "1-methylpyridin-1-ium-3-carboxylic acid iodide",
        "3-carboxy-1-methylpyridin-1-ium iodide",
    );
}

#[test]
fn a_cation_with_an_alcohol_and_an_anion_are_a_salt() {
    assert_same(
        "2-(trimethylazaniumyl)ethanol methanesulfonate",
        "2-hydroxy-N,N,N-trimethylethanaminium methanesulfonate",
    );
}

#[test]
fn an_amine_with_an_alcohol_and_an_anion_give_a_doubt() {
    let reason = "2-aminoethanol forms an ester or a salt here";
    let clear = "2-aminoethyl acetate";
    assert_doubt("2-aminoethanol acetate", clear, &[ambiguous(reason)]);
    assert_same("ethanol acetate", "ethyl acetate");
}

#[test]
fn the_anhydride_of_an_amino_acid_gives_a_doubt() {
    let reason = "glycine anhydride is often the cyclic dipeptide";
    let clear = "aminoacetic anhydride";
    assert_doubt("glycine anhydride", clear, &[ambiguous(reason)]);
    certain("N-acetylglycine anhydride");
}

#[test]
fn two_benzo_rings_around_a_large_ring_have_unclear_numbers() {
    let reason = "the direction of the numbers of benzo[b]benzazepin";
    let clear = "5H-dibenzo[b,f]azepine";
    assert_doubt("5H-benzo[b][1]benzazepine", clear, &[ambiguous(reason)]);
    certain("6,11-dihydrobenzo[c][1]benzoxepine");
}

#[test]
fn a_ring_that_is_odd_by_itself_needs_the_place_of_its_hydrogen() {
    let doubt = ambiguous("the hydrogen at 12");
    assert_doubt("phthaloperine", "12H-phthaloperine", &[doubt]);
    let doubt = ambiguous("the hydrogen at 7");
    assert_doubt("acrindoline", "7H-acrindoline", &[doubt]);
    let doubt = ambiguous("the hydrogen at 2");
    assert_doubt("1,4-thiazine", "2H-1,4-thiazine", &[doubt]);
}

#[test]
fn a_group_that_makes_a_ring_odd_does_not_say_where_the_hydrogen_is() {
    for name in ["4a-chlorocinnoline", "quinoxalin-4-ol", "4H-pyridine"] {
        let reading = read(name);
        assert!(matches!(reading, Reading::Doubtful { .. }), "{name}");
    }
}

#[test]
fn a_ring_with_an_oxo_group_and_one_possible_nitrogen_is_certain() {
    assert_same("quinolin-7-one", "1H-quinolin-7-one");
    assert_same("pyridin-4-imine", "1H-pyridin-4-imine");
    let doubt = ambiguous("the hydrogen at 1");
    assert_doubt("pyrimidin-4-one", "1H-pyrimidin-4-one", &[doubt]);
}

#[test]
fn a_configuration_that_the_name_calls_unknown_gives_a_doubt() {
    let doubt = |term: &str| Doubt::StereoLeftOut(term.to_owned());
    assert_doubt("(2\u{3be})-butan-2-ol", "butan-2-ol", &[doubt("2xi")]);
    assert_doubt(
        "(2R,3\u{3be})-3-methylpentan-2-ol",
        "(2R)-3-methylpentan-2-ol",
        &[doubt("3xi")],
    );
}

#[test]
fn a_double_bond_that_the_name_leaves_open_gives_a_doubt() {
    let doubt = Doubt::StereoLeftOut("2EZ".to_owned());
    assert_doubt("(2EZ)-but-2-ene", "but-2-ene", &[doubt]);
}

fn assert_doubtful(names: &[&str]) {
    for name in names {
        let reading = read(name);
        assert!(matches!(reading, Reading::Doubtful { .. }), "{name}");
    }
}

#[test]
fn a_group_on_an_azole_does_not_say_where_the_hydrogen_is() {
    assert_doubtful(&["2-chlorofurazan", "furoxane-2-carboxylic acid"]);
}

#[test]
fn a_group_between_two_rings_leaves_the_hydrogen_open_beside_an_oxo_group() {
    assert_doubtful(&["4a-aminocinnolin-6-one"]);
    certain("3,3-dimethylquinoline-2,4-dione");
}

#[test]
fn a_position_1_before_a_ring_that_cannot_bind_there_gives_a_doubt() {
    assert_doubtful(&[
        "1-pyridinylmethanol",
        "(1-thienylmethyl)benzene",
        "(1-thiolanylmethyl)benzene",
        "1,1'-bithiazole",
    ]);
}

#[test]
fn benzo_numbers_from_the_other_end_give_a_doubt_beside_another_position() {
    assert_same("3-benzothiophene", "1-benzothiophene");
    assert_doubtful(&["4-chloro-3-benzothiophene", "3-oxo-4,1-benzoxazine"]);
    for name in [
        "4-chloro-1,3-benzothiazole",
        "4-methyl-3,1-benzoxazine",
        "1H-3-benzazepine",
        "5-chloro-2,1,3-benzothiadiazole",
        "4-chloro-2-benzofuran",
    ] {
        let reading = read(name);
        assert!(!matches!(reading, Reading::Refused(_)), "{name}");
        if let Reading::Doubtful { doubts, .. } = reading {
            let is_about_numbers = |doubt: &Doubt| doubt.to_string().contains("before benzo");
            assert!(!doubts.iter().any(is_about_numbers), "{name}");
        }
    }
}

#[test]
fn a_heteroatom_with_a_number_of_the_benzene_ring_gives_a_doubt() {
    assert_doubtful(&["4-benzofuran", "4-benzofuran-2-carboxylic acid"]);
}

#[test]
fn a_fused_ring_that_cannot_be_conjugated_is_never_certain() {
    for name in [
        "thieno[3,2-g]acridine",
        "cyclohepta[c]acridine",
        "[1,3]oxazolo[5,4-d]acridine",
    ] {
        assert!(!matches!(read(name), Reading::Certain(_)), "{name}");
    }
}

/// Phthaloyl binds at two atoms, so the 1 in front of it is a place on the next ring, and that ring
/// can bind only one of them there.
#[test]
fn a_group_with_several_bonds_does_not_lose_its_position() {
    for name in [
        "1-phthaloylbenzene-2,3-dicarbonyl chloride",
        "1-pyromellitoyl-1-oxacyclopropane-2,3-dicarbonyl chloride",
    ] {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Refused(_)),
            "{name}: {reading:?}"
        );
    }
}

/// OPSIN drops the 4, and binds the sulfur beside the nitrogen or to it.
#[test]
fn sulfanilyl_binds_at_the_position_in_front_of_it() {
    assert_same(
        "(4-sulfanilylphenyl)amine",
        "4-(4-aminobenzenesulfonyl)aniline",
    );
}
