//! Names that were read as another compound without a doubt. A comparison with OPSIN and with
//! another reader found them.
//!
//! The clear name beside each one says the same structure in a form that was read well.

use hexachem_naming::{NameReader, Options, Radicals, Reading};
use naming_corpus::identifier::inchi_of;

use crate::unclear_names::{assert_same, certain, read};

/// Reads a name as a program does that also wants parts of molecules.
fn read_with_radicals(name: &str) -> Reading {
    let options = Options {
        radicals: Radicals::Accept,
        ..Options::default()
    };
    NameReader::new().unwrap().read(name, &options)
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
        assert_same(name, clear);
        let clear = inchi_of(&certain(clear)).unwrap();
        match read_with_radicals(name) {
            Reading::Certain(molecule) => assert_eq!(inchi_of(&molecule).unwrap(), clear),
            other @ (Reading::Doubtful { .. } | Reading::Refused(_)) => panic!("{name}: {other:?}"),
        }
    }
}
