//! Hydrogens and valences that a name leaves open or contradicts.

use hexachem_naming::{Reading, Refusal};
use naming_corpus::identifier::inchi_of;

use crate::misread_names::read_with_radicals;
use crate::unclear_names::{assert_same, certain, read};

fn assert_doubtful(name: &str) {
    let reading = read(name);
    assert!(
        matches!(reading, Reading::Doubtful { .. }),
        "{name}: {reading:?}"
    );
}

/// By the lambda convention the name has to say such a valence. OPSIN reads these names.
#[test]
fn a_higher_valence_that_the_name_does_not_say_gives_a_doubt() {
    for name in [
        "thiophen-1-ol",
        "1,1'-bithiazole",
        "3-thiaoct-2-ene",
        "1,3-diselenol-3-amine",
        "trisulfane-2-thiol",
        "2,3-thiaphosphinin-3-one",
    ] {
        assert_doubtful(name);
    }
    for name in [
        "1H-1lambda4-thiophen-1-ol",
        "sulfilimine",
        "phosphonic acid",
        "ethyl phosphinate",
        "arsonic acid",
        "2-sulfuranylethanol",
        "sulfur hexafluoride",
        "phosphorus pentachloride",
        "1-methylthian-1-ium",
        "1,1-dimethylthiane",
        "thiophene 1-oxide",
        "thiolane 1,1-dioxide",
        "dimethyl sulfoxide",
        "triphenylphosphine oxide",
        "pyridine 1-oxide",
        "nitrobenzene",
    ] {
        certain(name);
    }
}

/// The doubt is about the structure. It gives no reason to read the words in another way.
#[test]
fn a_doubt_about_a_valence_does_not_choose_other_words() {
    let salt = "2-cyclohexyltetrabromogallate";
    match read(salt) {
        Reading::Doubtful { molecule, .. } => {
            assert!(inchi_of(&molecule).unwrap().contains("Ga"));
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{salt}: {other:?}"),
    }
    certain("3-(4,2'-biquinolyl-3-ylmethyl)pyridine");
    assert_doubtful("5-tetrachloranyl-1H-pyrimidin-4-one");
    let one = inchi_of(&certain("diethyl diphosphonate")).unwrap();
    assert!(one.starts_with("InChI=1/C4H12O5P2/"), "{one}");
}

/// OPSIN adds the hydrogen and says nothing.
#[test]
fn a_hydrogen_that_a_group_makes_necessary_gives_a_doubt() {
    for name in [
        "3-methylthiazole",
        "2,2'-bithiazol-3'-ol",
        "3-methyl-1,3-benzoxazole",
        "1,3-dimethylimidazole",
        "4,4-dimethyl-1,3-oxazole",
        "3H-1,3-oxazole",
        "2-(thiazol-3-yl)ethanol",
        "2-(1-benzothiophen-3-ylidene)acetic acid",
    ] {
        assert_doubtful(name);
    }
    for name in ["thiazol-3-yl", "5,2'-bibenzothiophen-3'-ylidene"] {
        let reading = read_with_radicals(name);
        assert!(
            matches!(reading, Reading::Doubtful { .. }),
            "{name}: {reading:?}"
        );
    }
    for name in [
        "barbituric acid",
        "pyrimidine-2,4,6-trione",
        "pyrrole-2,5-dione",
        "indene-1,3-dione",
        "thiazole-2,4-dione",
        "1-benzofuran-3-one",
        "1,3-dioxole",
        "3,4-dihydrochromene",
        "3H-1,3-oxazol-2-one",
        "1H-imidazole",
        "1,3-benzodioxole",
        "3-methylthiazol-3-ium",
        "3-methylthiazol-2-one",
        "3-methyl-2,3-dihydrothiazole",
        "1-methylimidazole",
        "2,2-dimethyl-1,3-dioxole",
    ] {
        certain(name);
    }
}

/// The oxo group leaves an odd number of atoms, and the first of them is the wrong one to fill.
#[test]
fn a_ring_that_can_pair_in_one_way_only_is_read_with_a_doubt() {
    for (name, clear) in [
        ("1-benzothiophen-5-one", "1-benzothiophen-5(4H)-one"),
        (
            "2,2'-bi-1-benzothiophen-5'-one",
            "2-(1-benzothiophen-2-yl)-1-benzothiophen-5(4H)-one",
        ),
    ] {
        match read(name) {
            Reading::Doubtful { molecule, .. } => {
                let clear = inchi_of(&certain(clear)).unwrap();
                assert_eq!(inchi_of(&molecule).unwrap(), clear, "{name}");
            }
            other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
        }
    }
    assert_doubtful("9-hydroxy-9-phenylanthracene");
}

#[test]
fn a_hydrogen_on_the_oxygen_of_a_ring_is_not_dropped() {
    for name in ["1H-thiophene", "1H-furan", "10H-xanthene"] {
        assert_doubtful(name);
    }
    for name in [
        "3-oxo-4H-4,1-benzoxazine",
        "4H-4,1-benzoxazin-3-one",
        "4H-4,1-benzoxazine",
    ] {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Refused(Refusal::Contradiction(_))),
            "{name}: {reading:?}"
        );
    }
    certain("9H-xanthene");
    certain("4H-3,1-benzoxazine");
    certain("1H-1lambda4-thiophene");
}

/// Chromium(III) with too few chlorides, or chromyl chloride.
#[test]
fn a_halide_of_a_metal_acid_gives_a_doubt() {
    assert_doubtful("chromic dichloride");
    assert_doubtful("manganic dichloride");
    assert_same("chromic chloride", "chromium(3+) trichloride");
    certain("sulfuric dichloride");
}
