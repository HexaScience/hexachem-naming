use crate::components::samples::{placed, sample};
use crate::tree::arena::Tree;
use crate::tree::part::Part;

/// The number of atoms and bonds of the only root, which tells joined rings from single ones.
fn size(name: &str) -> [usize; 2] {
    let sample = sample(name).unwrap_or_else(|refusal| panic!("{name}: {refusal}"));
    let draft = &sample.draft;
    let mut nodes = draft.tree.descendants(Tree::root());
    let root = nodes
        .find(|id| *draft.tree.part(*id) == Part::Root)
        .unwrap();
    let group = draft.tree.group_in(root).unwrap();
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(group).unwrap()).atoms();
    let ends = atoms
        .iter()
        .map(|atom| shop.neighbours_inside(*atom).count());
    [atoms.len(), ends.sum::<usize>() / 2]
}

#[test]
fn rings_of_heteroatoms() {
    assert_eq!(placed("1,2,4-triazole"), "<azazazol>");
    assert_eq!(size("1,3-oxazole"), [5, 5]);
    assert_eq!(size("1,4-dioxane"), [6, 6]);
    assert!(placed("thiol").contains("probably not meant as a ring"));
}

#[test]
fn fused_rings_become_one_group() {
    for (name, drawing, expected) in [
        ("1-benzofuran", "<benzofuran>", [9, 10]),
        ("3,1-benzoxazine", "<benzoxazin>", [10, 11]),
        ("thieno[2,3-b]pyridine", "<thieno[2,3-b]pyridin>", [9, 10]),
        (
            "difuro[2,3-b:3',2'-e]pyridine",
            "<furo[2,3-b:3',2'-e]pyridin>",
            [12, 14],
        ),
        ("cyclopenta[b]pyridine", "<pent[b]pyridin>", [9, 10]),
    ] {
        assert_eq!(placed(name), drawing, "{name}");
        assert_eq!(size(name), expected, "{name}");
    }
}

#[test]
fn a_bridge_joins_two_atoms_of_a_ring() {
    assert_eq!(size("1,4-epoxynaphthalene"), [11, 13]);
    assert_eq!(size("1,4-methanonaphthalene"), [11, 13]);
    // All places of benzene are the same, those of naphthalene are not.
    let doubts = |name| sample(name).unwrap().draft.doubts.len();
    assert_eq!(doubts("epoxybenzene"), 0);
    assert_eq!(doubts("epoxynaphthalene"), 2);
}

#[test]
fn rings_in_a_row() {
    assert_eq!(
        placed("4-chloro-2,2'-bipyridine"),
        "@4 {chloro} <bipyridin>"
    );
    assert_eq!(size("1,1':4',1''-terphenyl"), [18, 20]);
    assert_eq!(size("1,1'-bi(cyclohexane)"), [12, 13]);
    assert!(placed("terphenyl").contains("needs positions"));
}

#[test]
fn rings_that_share_an_atom() {
    for (name, expected) in [
        ("spiro[cyclopentane-1,1'-indene]", [13, 15]),
        ("1,1'-spirobi[indene]", [17, 20]),
        ("cyclohexane-1-spiro-1'-cyclopentane", [10, 11]),
        ("cyclohexanespirocyclopentane", [10, 11]),
        (
            "dispiro[cyclopentane-1,1'-cyclohexane-4',1''-indene]",
            [18, 21],
        ),
    ] {
        assert_eq!(size(name), expected, "{name}");
    }
}

/// `phanes.txt` of OPSIN has the structures. Here only the joined rings are counted.
#[test]
fn rings_take_the_place_of_atoms() {
    for (name, expected) in [
        ("1,4(1,4)-dibenzenacyclohexaphane", [16, 18]),
        ("1(2,7)-naphthalena-4(1,4)-benzenacycloheptaphane", [21, 24]),
        ("1,4(1,3)-dicyclohexanacyclohexaphane", [16, 18]),
        ("4,12(1,3)-dibenzenaspiro[7.7]pentadecaphane", [25, 28]),
        (
            "1(1,4)-bicyclo[2.2.1]heptana-11(1,4)-benzenacycloicosaphane",
            [31, 34],
        ),
    ] {
        assert_eq!(size(name), expected, "{name}");
    }
    assert!(placed("1(1,4)-cyclohex-2-enacyclohexaphane").contains("inside of a phane"));
    assert!(placed("1,4(1,4)-tribenzenacyclohexaphane").contains("not as many rings as places"));
}

/// `PhaneAmplifier.warnIfAmbiguousLocantsAreUsed`. OPSIN has no test for it.
#[test]
fn a_position_without_superscript_can_be_unclear() {
    let doubts = |name: &str| sample(name).unwrap().draft.doubts.len();
    // 12 is an atom of the ring of 16, and the atom 2 of the benzene at 1.
    let rings = "1,9(1,3)-dibenzenacyclohexadecaphane";
    assert_eq!(doubts(&format!("12-chloro-{rings}")), 1);
    assert_eq!(doubts(&format!("2-chloro-{rings}")), 0);
    assert_eq!(doubts(&format!("1^4,12-dichloro-{rings}")), 0);
    // The ring at 9 has no such neighbour: 94 is only `9^4`.
    assert_eq!(doubts(&format!("94-chloro-{rings}")), 0);
}
