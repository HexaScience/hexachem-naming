//! Names of OPSIN's lists, built from drawn components. The InChI are the ones of the lists.

use super::super::bridges::{add_bridge, bridgeheads};
use super::super::numbering::choice::Numbering;
use super::super::positions::Positions;
use super::super::samples::{assert_skeleton, atom, bonds, budget, draw, draw_ring, element};
use super::super::spiro::components::join_copies;
use super::benzo::{HeteroatomNumbers, fuse_benzo, move_heteroatoms};
use super::builder::{AtomOrder, FusedPart, FusedSystem, FusionName, Prefix, fuse};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::reading::Refusal;

const BENZENE: &str = "c1ccccc1";
const FURAN: &str = "o1cccc1";
const PYRAN: &str = "o1ccccc1";
const PYRIDINE: &str = "n1ccccc1";
const PYRAZINE: &str = "n1ccncc1";
const CYCLOPENTANE: &str = "c1cccc1";
const BENZOFURAN: &str = "o1ccc2ccccc12";
const CHROMENE: &str = "o1cccc2ccccc12";
const NAPHTHALENE: &str = "c1cccc2ccccc12";

/// A component in front: how many, its drawing in the order of its numbers, and the bracket.
type Front<'name> = (usize, &'name str, &'name str);

fn part(shop: &mut Workshop, text: &str) -> FusedPart {
    FusedPart {
        ring: draw_ring(shop, text),
        order: AtomOrder::ByNumber,
    }
}

fn build(
    fronts: &[Front<'_>],
    parents: usize,
    parent: &str,
) -> Result<(Workshop, FragmentId, FusedSystem), Refusal> {
    let mut shop = Workshop::default();
    let mut prefixes = Vec::new();
    for (count, text, bracket) in fronts {
        prefixes.push(Prefix {
            part: part(&mut shop, text),
            count: *count,
            bracket: (!bracket.is_empty()).then_some(bracket),
        });
    }
    let parent = part(&mut shop, parent);
    let name = FusionName {
        prefixes: &prefixes,
        parent,
        parents,
    };
    let system = fuse(&mut shop, &name, &mut budget())?;
    Ok((shop, parent.ring, system))
}

#[test]
fn fused_systems_of_opsin() {
    let cases = [
        // imidazo[4,5-d]pyridine
        (
            vec![(1, "n1cncc1", "[4,5-d]")],
            1,
            PYRIDINE,
            "InChI=1S/C6H5N3/c1-2-7-3-6-5(1)8-4-9-6/h1-4H,(H,8,9)",
        ),
        // pyrido[2,3-b]pyrazine
        (
            vec![(1, PYRIDINE, "[2,3-b]")],
            1,
            PYRAZINE,
            "InChI=1S/C7H5N3/c1-2-6-7(9-3-1)10-5-4-8-6/h1-5H",
        ),
        // perhydropyrazino[2,1-c][1,4]oxazine
        (
            vec![(1, PYRAZINE, "[2,1-c]")],
            1,
            "o1ccncc1",
            "InChI=1S/C7H14N2O/c1-2-9-3-4-10-6-7(9)5-8-1/h7-8H,1-6H2",
        ),
        // pyrazino[1,2-a]pyrazine
        (
            vec![(1, PYRAZINE, "[1,2-a]")],
            1,
            PYRAZINE,
            "InChI=1S/C7H7N3/c1-3-10-4-2-9-6-7(10)5-8-1/h1-7H",
        ),
        // cyclopenta[1,2-b:5,1-b']bis[1,4]oxathiine
        (
            vec![(1, CYCLOPENTANE, "[1,2-b:5,1-b']")],
            2,
            "o1ccscc1",
            "InChI=1S/C9H6O2S2/c1-2-8-9(11-4-5-12-8)7(1)10-3-6-13-9/h1-6H",
        ),
        // 6a,11a-dihydro-6H-[1]benzofuro[3,2-c][1]benzopyran
        (
            vec![(1, BENZOFURAN, "[3,2-c]")],
            1,
            CHROMENE,
            "InChI=1S/C15H12O2/c1-4-8-14-10(5-1)12-9-16-13-7-3-2-6-11(13)15(12)17-14/h1-8,12,15H,9H2",
        ),
        // tetrahydro[1]benzopyrano[3,4-b][1]benzopyran
        (
            vec![(1, CHROMENE, "[3,4-b]")],
            1,
            CHROMENE,
            "InChI=1S/C16H14O2/c1-3-7-14-11(5-1)9-13-12-6-2-4-8-15(12)17-10-16(13)18-14/h1-8,13,16H,9-10H2",
        ),
    ];
    for (fronts, parents, parent, inchi) in cases {
        let (shop, id, system) = build(&fronts, parents, parent).unwrap();
        assert_skeleton(&shop, id, inchi);
        assert_eq!(system.positions, Positions::Known, "{fronts:?}");
        assert_eq!(system.copies, 1);
    }
}

/// The bridges of these names of `fusedRings.txt` stand on the right atoms only when the numbers
/// of the fused system are right.
#[test]
fn bridges_prove_the_numbers() {
    let cases = [
        // 1,12-ethenobenzo[4,5]cyclohepta[1,2,3-de]naphthalene
        (
            vec![(1, BENZENE, "[4,5]"), (1, "c1cccccc1", "[1,2,3-de]")],
            NAPHTHALENE,
            vec![("-cc-", ["1", "12"])],
            "InChI=1S/C20H12/c1-3-13-7-8-14-4-2-6-16-10-12-17-11-9-15(5-1)18(13)20(17)19(14)16/h1-12H",
        ),
        // 2,6:5,7-dimethanoindeno[7,1-bc]furan
        (
            vec![(1, "c1ccc2ccccc12", "[7,1-bc]")],
            FURAN,
            vec![("-C-", ["2", "6"]), ("-C-", ["5", "7"])],
            "InChI=1S/C12H6O/c1-2-6-10-4-8-7-3-9(8)12(13-10)11(6)5(1)7/h1-2H,3-4H2",
        ),
        // 6,14:7,14-dimethanobenzo[7,8]cycloundeca[1,2-b]pyridine
        (
            vec![(1, BENZENE, "[7,8]"), (1, "c1cccccccccc1", "[1,2-b]")],
            PYRIDINE,
            vec![("-C-", ["6", "14"]), ("-C-", ["7", "14"])],
            "InChI=1S/C20H15N/c1-2-5-16-10-20-11-17(8-14(16)4-1)18(12-20)9-15-6-3-7-21-19(15)13-20/h1-10,13H,11-12H2",
        ),
        // 6,13-ethano-6,13-methanodibenzo[b,g][1,6]diazecine
        (
            vec![(2, BENZENE, "[b,g]")],
            "n1ccccncccc1",
            vec![("-CC-", ["6", "13"]), ("-C-", ["6", "13"])],
            "InChI=1S/C19H16N2/c1-3-7-16-14(5-1)11-18-9-10-19(13-18,20-16)12-15-6-2-4-8-17(15)21-18/h1-8,11-12H,9-10,13H2",
        ),
        // 2H-3,5-(epoxymethano)furo[3,4-b]pyran
        (
            vec![(1, FURAN, "[3,4-b]")],
            PYRAN,
            vec![("-OC-", ["3", "5"])],
            "InChI=1S/C8H6O3/c1-5-2-10-8-4-11-7(3-9-5)6(1)8/h1,4H,2-3H2",
        ),
        // 2H-5,3-(epoxymethano)furo[2,3-c]pyran
        (
            vec![(1, FURAN, "[2,3-c]")],
            PYRAN,
            vec![("-OC-", ["5", "3"])],
            "InChI=1S/C8H6O3/c1-6-5-2-9-7(6)4-11-8(1)10-3-5/h1,4H,2-3H2",
        ),
    ];
    for (fronts, parent, bridges, inchi) in cases {
        let (mut shop, id, system) = build(&fronts, 1, parent).unwrap();
        assert_eq!(system.numbering, Numbering::Given, "{fronts:?}");
        for (text, ends) in bridges {
            let bridge = draw(&mut shop, text);
            let ends = bridgeheads(&shop, id, &ends.map(Locant::from_normal)).unwrap();
            add_bridge(&mut shop, bridge, ends).unwrap();
        }
        assert_skeleton(&shop, id, inchi);
    }
}

/// `5,5'-spirobi[benzo[b]phosphindolium]` of `spiro.txt`.
#[test]
fn a_fused_system_is_copied_for_a_spiro_name() {
    let (mut shop, id, _) = build(&[(1, BENZENE, "[b]")], 1, "p1ccc2ccccc12").unwrap();
    let positions = ["5", "5'"].map(Locant::from_normal);
    join_copies(&mut shop, id, &positions, &mut budget()).unwrap();
    let inchi = "InChI=1S/C24H16P/c1-5-13-21-17(9-1)18-10-2-6-14-22(18)25(21)23-15-7-3-11-19(23)20-12-4-8-16-24(20)25/h1-16H/q+1";
    assert_skeleton(&shop, id, inchi);
}

/// `phenanthro[1',2':1,2]cyclopenta[2,3-b]oxirene`, a steroid with an oxirene: the first bracket is
/// about cyclopentane. The numbers are the ones that the name in `fusedRings.txt` uses.
#[test]
fn a_component_is_fused_to_the_one_behind_it() {
    let phenanthrene = "c1cccc2c3ccccc3ccc12";
    let fronts = [
        (1, phenanthrene, "[1',2':1,2]"),
        (1, CYCLOPENTANE, "[2,3-b]"),
    ];
    let (shop, id, system) = build(&fronts, 1, "o1cc1").unwrap();
    assert_eq!(system.numbering, Numbering::Given);
    assert_eq!(shop.fragment(id).atoms().len(), 18);
    let labelled = bonds(&shop, id);
    for bond in ["O1-1a", "O1-11a", "1a-2", "1a-11a", "3a-3b"] {
        assert!(labelled.contains(&bond.to_owned()), "{bond}: {labelled:?}");
    }
    for label in ["1a", "2", "3", "3a", "3b", "9a", "9b", "11a"] {
        atom(&shop, id, label);
    }
}

/// Three rings on one bond are no flat drawing.
#[test]
fn three_rings_on_a_bond_have_no_numbers() {
    let fronts = [(2, FURAN, "[2,3-b:2',3'-b]")];
    let (_, _, system) = build(&fronts, 1, PYRIDINE).unwrap();
    assert!(matches!(system.numbering, Numbering::Unsure(_)));
}

/// `1,2,3-benzotriazine` has the InChI of the lists. `2-benzofuran` is isobenzofuran.
#[test]
fn a_benzo_ring_moves_the_heteroatoms() {
    let mut shop = Workshop::default();
    let triazine = part(&mut shop, "n1nnccc1");
    let benzo = draw_ring(&mut shop, BENZENE);
    let system = fuse_benzo(&mut shop, benzo, triazine, &mut budget()).unwrap();
    assert_eq!(system.numbering, Numbering::Given);
    let numbers = ["1", "2", "3"].map(Locant::from_normal);
    let moved = move_heteroatoms(&mut shop, triazine.ring, &numbers);
    assert_eq!(moved, Ok(HeteroatomNumbers::Used));
    let inchi = "InChI=1S/C7H5N3/c1-2-4-7-6(3-1)5-8-10-9-7/h1-5H";
    assert_skeleton(&shop, triazine.ring, inchi);

    let furan = part(&mut shop, FURAN);
    let benzo = draw_ring(&mut shop, BENZENE);
    let system = fuse_benzo(&mut shop, benzo, furan, &mut budget()).unwrap();
    // The number in front of the name decides, or its absence.
    assert_eq!(system.positions, Positions::Assumed);
    let two = [Locant::from_normal("2")];
    let moved = move_heteroatoms(&mut shop, furan.ring, &two);
    assert_eq!(moved, Ok(HeteroatomNumbers::Used));
    let [one, two] = ["1", "2"].map(|label| element(&shop, atom(&shop, furan.ring, label)));
    assert_eq!([one, two], ["C", "O"]);
    let numbers = ["1", "3"].map(Locant::from_normal);
    move_heteroatoms(&mut shop, furan.ring, &numbers).unwrap_err();
    let bridgehead = [Locant::from_normal("3a")];
    move_heteroatoms(&mut shop, furan.ring, &bridgehead).unwrap_err();
}

/// The number of `2,2'-bibenzo[b]furan` is for the whole system.
#[test]
fn a_number_can_be_for_the_whole_system() {
    let (_, _, system) = build(&[(2, FURAN, "[2,3-b]")], 1, PYRIDINE).unwrap();
    assert_eq!(system.copies, 2);
    let (_, _, system) = build(&[(2, BENZENE, "[b]")], 1, FURAN).unwrap();
    assert_eq!(system.copies, 2);
}

#[test]
fn a_name_without_positions_is_an_assumption() {
    let (_, _, system) = build(&[(1, FURAN, "")], 1, PYRIDINE).unwrap();
    assert_eq!(system.positions, Positions::Assumed);
    // Every bond of benzene is the same, and imidazole has one between carbon atoms.
    let (_, _, system) = build(&[(1, "n1cncc1", "")], 1, BENZENE).unwrap();
    assert_eq!(system.positions, Positions::Known);
    // Two rings on furan leave no choice, and two on naphthalene do.
    let (_, _, system) = build(&[(2, BENZENE, "")], 1, FURAN).unwrap();
    assert_eq!(system.positions, Positions::Known);
    let (_, _, system) = build(&[(2, FURAN, "")], 1, BENZENE).unwrap();
    assert_eq!(system.positions, Positions::Assumed);
}

#[test]
fn wrong_brackets_are_refused() {
    let cases = [
        // A heteroatom of one ring only.
        (vec![(1, FURAN, "[1,2-b]")], 1, PYRIDINE),
        // Two atoms that are no bond.
        (vec![(1, FURAN, "[2,4-b]")], 1, PYRIDINE),
        (vec![(1, FURAN, "[2,3-h]")], 1, PYRIDINE),
        (vec![(1, FURAN, "[2,3-bc]")], 1, PYRIDINE),
        (vec![(1, FURAN, "[2,9-b]")], 1, PYRIDINE),
        (vec![(1, FURAN, "[2,3-b']")], 1, PYRIDINE),
        // Two parents and nothing between them.
        (vec![(1, BENZENE, "[1,2-b]")], 2, FURAN),
        (vec![(1, BENZENE, "[1,2-b:4,5-b]")], 2, FURAN),
        // A component of the third order without one of the second.
        (vec![(1, BENZENE, "[1'',2'':4',5']")], 1, FURAN),
        (vec![], 1, FURAN),
        (vec![(1, "CCC", "[1,2-b]")], 1, FURAN),
    ];
    for (fronts, parents, parent) in cases {
        assert!(build(&fronts, parents, parent).is_err(), "{fronts:?}");
    }
}
