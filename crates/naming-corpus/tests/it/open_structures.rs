//! Structures that a name does not settle, where OPSIN gives one without a word, and the names beside
//! them that are clear.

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

fn formula_in_doubt(name: &str) -> String {
    match read(name) {
        Reading::Doubtful { molecule, .. } => {
            let inchi = inchi_of(&molecule).unwrap();
            inchi.split('/').nth(1).unwrap_or_default().to_owned()
        }
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// Another way to read the words removes the doubt only by a worse structure: a sulfate instead of
/// a sulfonic acid, a hydrogen azide, one more ring position.
#[test]
fn a_doubt_about_the_structure_does_not_choose_other_words() {
    for name in [
        "5-chlorosulfosalicylic acid",
        "4-trimethylsilyl-1,2,5-tris(tert-butoxycarbonyl)-3,6-diureidosulfosalicylic acid",
        "3-ethoxy-2-nitromesitylenate",
        "cis-8a-mercaptoberbine",
    ] {
        assert_doubtful(name);
    }
    certain("4-(quinol-2-yl)pyridine");
    certain("4-(4,2'-biquinolyl-3-yl)pyridine");
    certain("quinol");
}

#[test]
fn an_open_charge_does_not_make_the_ions_neutral() {
    for name in [
        "dicyanamide-pristane",
        "mercaptopurine dicyanamide",
        "dipentaerythritol bistriflimide",
    ] {
        let formula = formula_in_doubt(name);
        assert!(!formula.contains(".2C"), "{name}: {formula}");
    }
    certain("trizinc diphosphate");
    certain("ammonium dihydrophosphate");
    certain("sodium hydromaleate");
}

/// The table has both hydrogens of `dihydromaleate`. OPSIN also counts two ions.
#[test]
fn the_number_before_hydro_counts_hydrogens() {
    for name in ["sodium dihydromaleate", "sodium dihydrosuccinate"] {
        assert_doubtful(name);
    }
    certain("disodium bis(hydromaleate)");
}

#[test]
fn a_free_valence_is_no_reason_to_drop_a_reading() {
    let name = "5-azido-4-cyano-6-(hexamethyleneimino)-1,3-selenaphosphinine";
    match read_with_radicals(name) {
        Reading::Doubtful { molecule, .. } => assert_eq!(molecule.free_valences(), []),
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// The hydrogen on the nitrogen of pyridinone comes by custom, so the group can be there too.
#[test]
fn a_group_without_a_position_can_be_on_the_nitrogen() {
    assert_doubtful("2,6-dimethyl-(2-oxo-1-pyridyl)pyridin-4-one");
    certain("2,6-dimethylpyridin-4-one");
    certain("tetraphenylpyrrole");
}

/// The purine of isoguanosine has an amino group at 6 already.
#[test]
fn a_second_group_on_a_ring_atom_gives_a_doubt() {
    for name in [
        "isoguanosin-6-ol",
        "isoguanosine-6-carboxylic acid",
        "thymin-5-ol",
    ] {
        assert_doubtful(name);
    }
    for name in [
        "3,3-dimethylquinoline-2,4-dione",
        "5-hydroxy-5,6-dihydrothymine",
        "4-methyl-2-phenyl-7,7a-dihydro-3aH-4,7-epoxyisoindole-1,3-dione",
        "3-hydroxyflavone",
    ] {
        certain(name);
    }
}

#[test]
fn an_element_has_no_valence_above_its_highest() {
    for name in [
        "2lambda6-propane",
        "4lambda6-pyridine",
        "4alambda6-naphthalene",
    ] {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Refused(Refusal::Contradiction(_))),
            "{name}: {reading:?}"
        );
    }
    for name in ["lambda6-sulfane", "lambda5-phosphane", "lambda5-azane"] {
        certain(name);
    }
}

/// The bond d of naphthalene ends at 4a, which two rings share already. That carbon has four bonds
/// in rings, so it takes no double bond, and the name needs no hydrogen for it.
#[test]
fn a_ring_on_a_shared_carbon_leaves_one_structure() {
    certain("2,4a,8,8-tetramethyl-1,1a,4,4a,5,6,7,8-octahydrocyclopropa[d]naphthalene");
    certain("cyclopenta[1,2-b:5,1-b']bis[1,4]oxathiine");
}

/// The charge at 1 is about nitrogen, and the carbon at 5 keeps its double bond.
#[test]
fn an_oxido_group_on_carbon_leaves_the_ring_as_it_is() {
    let one = inchi_of(&certain("1,5-dioxidoimidazole")).unwrap();
    assert!(one.contains("/h1-2"), "{one}");
    // Every atom of this ring has its group, and nothing is left for a hydrogen.
    let full = certain("1,2,3-trioxidoimidazole-4,5-dithione");
    assert!(
        full.atoms().iter().all(|atom| atom.hydrogens == 0),
        "{full:?}"
    );
}

#[test]
fn a_benzo_ring_needs_the_positions_of_its_heteroatoms() {
    for name in [
        "7H-benzazepin-8-one",
        "benzoxepine",
        "3,4-dihydro-2H-benzoxazine",
        "benzothiadiazole",
    ] {
        assert_doubtful(name);
    }
    for name in [
        "benzoxazole",
        "benzothiazole",
        "benzodioxole",
        "benzoselenazole",
        "2,3-dihydrobenzodioxin",
        "benzofuran",
        "benzopyran",
        "3-benzoxepine",
        "3,4-dihydro-2H-1,4-benzoxazine",
    ] {
        certain(name);
    }
}

#[test]
fn a_group_before_a_parent_in_brackets_may_belong_to_the_parent() {
    assert_doubtful("4-oxidanylidene-4-pyridin-3-yl-(butanamide)");
    certain("4-oxidanylidene-4-pyridin-3-yl-butanamide");
}

/// OPSIN puts sulfur into both acids of tartaric acid.
#[test]
fn one_thio_does_not_say_which_acid_it_changes() {
    assert_doubtful("tartarthioic acid");
    certain("tartaric acid");
    certain("ethanethioic S-acid");
}

/// OPSIN puts the second oxygen into the ring of the sugar.
#[test]
fn peroxy_on_a_sugar_is_a_group() {
    assert_same(
        "2-butylperoxy-2-deoxy-D-glucopyranose",
        "2-(butylperoxy)-2-deoxy-D-glucopyranose",
    );
    certain("diethyl peroxide");
}

#[test]
fn a_group_on_an_amino_acid_goes_to_the_nitrogen_only_when_it_is_acyl() {
    for name in ["nitrophenylalanine", "bromotyrosine"] {
        match read(name) {
            Reading::Doubtful { doubts, .. } => assert_eq!(doubts.len(), 2, "{name}: {doubts:?}"),
            other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
        }
    }
    certain("benzoylglycine");
}

/// `PubChem` gives the ring atom 6a of ursolic acid a hydrogen beside its methyl group, and 12b none.
/// Only one atom can take the hydrogen that is left.
#[test]
fn a_hydrogen_listed_at_a_filled_atom_belongs_to_the_atom_left_alone() {
    certain(
        "2,2,6a,6b,9,9,12a-heptamethyl-1,3,4,5,6,6a,7,8,8a,10,11,12,13,14b-tetradecahydropicene-\
         4a-carboxylic acid",
    );
    certain(
        "dimethyl (2aR,3S,4S,4aR,5S,7aS,8R,10R,10aS,10bR)-10-acetoxy-3,5-dihydroxy-4-\
         [(1aR,2S,3aS,6aS,7S,7aS)-6a-hydroxy-7a-methyl-3a,6a,7,7a-tetrahydro-2,7-\
         methanofuro[2,3-b]oxireno[e]oxepin-1a(2H)-yl]-4-methyl-8-{[(2E)-2-methylbut-2-enoyl]oxy}\
         octahydro-1H-naphtho[1,8a-c:4,5-b'c']difuran-5,10a(8H)-dicarboxylate",
    );
    // Without the hydrogen at 6a, nothing says that one is missing.
    assert_doubtful(
        "2,2,6a,6b,9,9,12a-heptamethyl-1,3,4,5,6,7,8,8a,10,11,12,13-dodecahydropicene-\
         4a-carboxylic acid",
    );
}

/// The atoms that the hydrogens of a name leave alone do not depend on the groups.
#[test]
fn a_group_on_a_saturated_atom_leaves_no_doubt() {
    certain("5-ethyl-6-methyl-2-phenyltetrahydropyran-5-ol");
    certain("(5E)-5-ethylidene-4H-pyran-3-carboxylic acid");
    assert_same("xanthone", "9H-xanthen-9-one");
}
