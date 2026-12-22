//! Names that were read as another compound without a doubt. A comparison with OPSIN and with
//! another reader found them.
//!
//! The clear name beside each one says the same structure in a form that was read well.

use hexachem_naming::{NameReader, Options, Radicals, Reading, Refusal};
use naming_corpus::identifier::inchi_of;

use crate::unclear_names::{assert_same, certain, read};

/// Reads a name as a program does that also wants parts of molecules.
pub(crate) fn read_with_radicals(name: &str) -> Reading {
    let options = Options {
        radicals: Radicals::Accept,
        ..Options::default()
    };
    NameReader::new().unwrap().read(name, &options)
}

/// The same structure without a doubt, also when an open end would be allowed.
fn assert_same_with_radicals(name: &str, clear: &str) {
    assert_same(name, clear);
    let clear = inchi_of(&certain(clear)).unwrap();
    match read_with_radicals(name) {
        Reading::Certain(molecule) => assert_eq!(inchi_of(&molecule).unwrap(), clear, "{name}"),
        other @ (Reading::Doubtful { .. } | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

fn assert_refused(name: &str) {
    for reading in [read(name), read_with_radicals(name)] {
        assert!(
            matches!(reading, Reading::Refused(Refusal::Contradiction(_))),
            "{name}: {reading:?}"
        );
    }
}

fn assert_doubtful(name: &str) {
    let reading = read(name);
    assert!(
        matches!(reading, Reading::Doubtful { .. }),
        "{name}: {reading:?}"
    );
}

/// `ComponentProcessor.determineElementsToResolveIntoRingAssembly` refuses the other reading.
#[test]
fn a_row_of_rings_in_a_bracket_binds_at_its_own_position() {
    for (name, clear) in [
        (
            "4-(2,2'-bithiophen-5-yl)butanoic acid",
            "4-([2,2'-bithiophen]-5-yl)butanoic acid",
        ),
        (
            "1-(2,2'-bithiophen-5-yl)ethanone",
            "1-([2,2'-bithiophen]-5-yl)ethanone",
        ),
        (
            "1-(2,2'-binaphthalen-6-yl)ethanone",
            "1-([2,2'-binaphthalen]-6-yl)ethanone",
        ),
        (
            "2-(2,2'-bipyridin-4-yl)acetonitrile",
            "2-([2,2'-bipyridin]-4-yl)acetonitrile",
        ),
        (
            "1-(2,1'-bipyrrol-2'-yl)methanol",
            "([2,1'-bipyrrol]-2'-yl)methanol",
        ),
        (
            "4-(2,2'-bipyridin-5-yl)benzoic acid",
            "4-([2,2'-bipyridin]-5-yl)benzoic acid",
        ),
        (
            "2-(1,1':4',1''-terphenyl-3-yl)acetic acid",
            "2-([1,1':4',1''-terphenyl]-3-yl)acetic acid",
        ),
        (
            "4-(1,1'-bi(cyclohexyl)-4-yl)butanoic acid",
            "4-([1,1'-bi(cyclohexyl)]-4-yl)butanoic acid",
        ),
    ] {
        assert_same_with_radicals(name, clear);
    }
}

/// `phenyl` ends in an open end, and `-yl` behind it is about both rings.
#[test]
fn biphenyl_without_positions_takes_an_ending() {
    for (name, clear) in [
        (
            "1-(4-biphenylyl)ethanone",
            "1-([1,1'-biphenyl]-4-yl)ethanone",
        ),
        (
            "4-(4'-methylbiphenyl-4-yl)butanoic acid",
            "4-(4'-methyl[1,1'-biphenyl]-4-yl)butanoic acid",
        ),
        (
            "4-biphenylyl ethyl amine",
            "N-ethyl-[1,1'-biphenyl]-4-amine",
        ),
        ("biphenyl-2-ol", "[1,1'-biphenyl]-2-ol"),
    ] {
        assert_same(name, clear);
    }
}

#[test]
fn a_row_of_rings_before_a_second_word_is_bound_to_it() {
    for (name, clear) in [
        (
            "1,1'-binaphthalen-2-yl ethyl amine",
            "N-ethyl-[1,1'-binaphthalen]-2-amine",
        ),
        (
            "2,2'-bithiophen-5-yl methyl amine",
            "N-methyl-[2,2'-bithiophen]-5-amine",
        ),
        (
            "3,3'-bipyridin-5-yl ethanal",
            "2-([3,3'-bipyridin]-5-yl)ethanal",
        ),
    ] {
        assert_same_with_radicals(name, clear);
    }
}

#[test]
fn a_configuration_is_no_mass_that_does_not_exist() {
    for name in [
        "(12S)-propane-1-thiol",
        "(11S)-ethanethiol",
        "[12S]ethanethiol",
        "(24S)-ethanethiol",
        "(12S)-pentadecane-1-sulfonamide",
        "(10S)-8a-sulfanylphenanthrene-8-carboxylic acid",
        "(200C)methane",
    ] {
        assert_refused(name);
    }
    for name in ["(28S)-ethanethiol", "(45S)-ethanethiol", "(10N)-ethanamine"] {
        assert_doubtful(name);
    }
    for name in ["(32S)-ethanethiol", "(35S)ethanethiol", "(15N)ethanamine"] {
        certain(name);
    }
}

#[test]
fn the_end_of_yl_is_no_configuration() {
    for (name, clear) in [
        ("2-hydroxyl-malic acid", "2-hydroxymalic acid"),
        ("2-methoxyl-malic acid", "2-methoxymalic acid"),
        ("3-hydroxyl-lactic acid", "3-hydroxylactic acid"),
        ("2-hydroxyl-pipecolinic acid", "2-hydroxypipecolinic acid"),
    ] {
        assert_same(name, clear);
    }
    assert_same("3-hydroxy-l-lactic acid", "3-hydroxy-L-lactic acid");
    let reading = [read("l-malic acid"), read("malic acid")];
    assert_ne!(reading[0], reading[1]);
}

/// OPSIN reads these names.
#[test]
fn a_bracket_that_another_kind_closes_is_refused() {
    for name in [
        "(ethyl]benzene",
        "1-{ethyl)-4-methylbenzene",
        "2,2'-bi(cyclohexyl]",
        "bicyclo[2.2.1)heptane",
    ] {
        assert_refused(name);
    }
}

/// OPSIN refuses the first names. It puts a double bond between the rings of the others.
#[test]
fn each_ring_of_a_row_has_its_own_double_bonds() {
    for (name, clear) in [
        ("2,2'-bipyrrole", "2-(1H-pyrrol-2-yl)-1H-pyrrole"),
        ("2,2'-biindole", "2-(1H-indol-2-yl)-1H-indole"),
        ("3-methyl-2,2'-biindolyl", "3-methyl-1H,1'H-2,2'-biindole"),
        (
            "4,2'-bipyrrole-5-thiol",
            "3-(1H-pyrrol-2-yl)-1H-pyrrole-2-thiol",
        ),
        (
            "3-methyl-1,2'-bipyrrole",
            "3-methyl-1-(1H-pyrrol-2-yl)pyrrole",
        ),
        ("2,2'-biimidazole", "2-(1H-imidazol-2-yl)-1H-imidazole"),
        ("4,4'-bipyrazole", "4-(1H-pyrazol-4-yl)-1H-pyrazole"),
        ("3,3'-biindole", "3,3'-bi(1H-indole)"),
        ("9,9'-bifluorene", "9-(9H-fluoren-9-yl)-9H-fluorene"),
        ("2,2'-bi-3H-indole", "2-(3H-indol-2-yl)-3H-indole"),
        ("2,2'-bipyridine", "2-(pyridin-2-yl)pyridine"),
    ] {
        assert_same(name, clear);
    }
    assert_ne!(read("9,9'-bifluorene"), read("9,9'-bifluorenylidene"));
    certain("5,5'-bitetrazole");
}

/// The bond of a group on a row, its suffix and a place used twice are read as with a written
/// hydrogen. OPSIN reads only the second name of each pair, except in the last two, which it
/// reads as a double bond between the rings and as a diol of benzene.
#[test]
fn a_row_without_a_written_hydrogen_is_the_row_with_it() {
    for (name, clear) in [
        (
            "5,4'-biindol-7'-ylmethanamine",
            "1-(1H,1'H-5,4'-biindol-7'-yl)methanamine",
        ),
        (
            "2-(2,5'-bipyrrol-4-yl)butanoic acid",
            "2-(1H,1'H-2,5'-bipyrrol-4-yl)butanoic acid",
        ),
        (
            "3-(1,2'-biimidazol-5-ylcarbonyl)phenol",
            "3-(1'H-1,2'-biimidazol-5-ylcarbonyl)phenol",
        ),
        (
            "1,5':2',1''-terimidazol-2''-yl methanol",
            "1,5':2',1''-ter-1H-imidazol-2''-yl methanol",
        ),
        ("3-methyl-3,3'-biindolyl", "3-methyl-3H,1'H-3,3'-biindole"),
        (
            "1-([4,4-biindol]-2-yl)hydrazine",
            "1-(1H,1'H-[4,4'-biindol]-2-yl)hydrazine",
        ),
        (
            "2-(6,3'-biquinolyl-2-yl)ethanone",
            "2-(6,3'-biquinolin-2-yl)ethanone",
        ),
    ] {
        assert_same(name, clear);
    }
}
