//! The suffixes on real groups, from the letters of the tables to the atoms.

use super::capacity::capacity_after_suffixes;
use super::make::make_fragments;
use super::samples::{Sample, WORDS};
use crate::fragment::atoms::AtomMark;
use crate::fragment::fragments::EndOrigin;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::tree::arena::Node;
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::terms::IsotopeSystem;

const BENZENE: &str = "c1ccccc1";

/// `SuffixApplierTest`: what is left on `sil` before its suffixes are joined.
#[track_caller]
fn capacity(suffixes: &[&str]) -> Option<i32> {
    let mut sample = Sample::chain("[SiH?]");
    for suffix in suffixes {
        sample = sample.suffix(suffix, "");
    }
    let nodes = sample.suffixes();
    let draft = &mut sample.draft;
    make_fragments(draft, sample.group, &nodes, &WORDS, &mut sample.budget).unwrap();
    let left = capacity_after_suffixes(draft, sample.group, &nodes, &WORDS).unwrap();
    // The question changes nothing.
    let fragment = draft
        .workshop
        .fragment(draft.fragment(sample.group).unwrap());
    assert_eq!(fragment.open_ends, []);
    let silicon = fragment.first_atom().unwrap();
    assert_eq!(draft.workshop.bond_sum(silicon), 0);
    left
}

/// `SuffixApplierTest.reservesOutwardBondValence`, `reservesDoubleBondToSuffix`,
/// `reservesBothHydroxyAttachmentsWithoutApplyingThem` and `declinesChargeChanges`
#[test]
fn a_group_of_one_atom_keeps_room_for_its_suffixes() {
    assert_eq!(capacity(&["yl"]), Some(3));
    assert_eq!(capacity(&["ylidene"]), Some(2));
    assert_eq!(capacity(&["ylidyne"]), Some(1));
    assert_eq!(capacity(&["ol", "ol"]), Some(2));
    assert_eq!(capacity(&["one"]), Some(2));
    assert_eq!(capacity(&["ium"]), None);
}

#[test]
fn suffixes_on_a_chain() {
    let on = |chain, suffix, at| Sample::chain(chain).suffix(suffix, at).built();
    on("CCC", "ol", "").gives("CCCO").without_doubt().acids("");
    on("CCC", "ol", "2").gives("CC(O)C").without_doubt();
    on("CC", "amine", "").gives("CCN").without_doubt();
    on("CC", "ic acid", "").gives("CC(=O)O").acids("O");
    on("CC", "ate", "").gives("CC(=O)[O-]").acids("O");
    on("CC", "amide", "").gives("CC(=O)N").acids("N N");
    on("CC", "nitrile", "").gives("CC#N").without_doubt();
    on("CC", "thione", "").gives("CC=S").without_doubt();
}

#[test]
fn a_ketone_goes_inside_the_chain() {
    let on = |chain| Sample::chain(chain).suffix("one", "").built();
    on("CCC").gives("CC(=O)C").without_doubt();
    on("CCCC").gives("CC(=O)CC").without_doubt();
    on("CCCCC").gives("CC(=O)CCC").with_doubt();
    // There is no such place in ethane, and a substituent can still make a ketone.
    on("CC").gives("CC=O").without_doubt();
}

#[test]
fn an_aldehyde_carbon_is_marked() {
    let marked = |sample: Sample| {
        let shop = &sample.draft.workshop;
        let atoms = shop.fragment(sample.fragment()).atoms().iter();
        let marked = atoms.filter(|atom| shop.atom(**atom).has(AtomMark::Aldehyde));
        marked.count()
    };
    let on = |chain| Sample::chain(chain).suffix("al", "").built();
    assert_eq!(marked(on("CC").gives("CC=O")), 1);
    // Methanal can be substituted.
    assert_eq!(marked(on("C").gives("C=O")), 0);
    let ring = Sample::ring(BENZENE).suffix("aldehyde", "").built();
    assert_eq!(marked(ring.gives("c1ccccc1C=O")), 1);
}

#[test]
fn an_open_end_without_a_position_is_not_certain() {
    let ends = |at: &str, suffix: &str| {
        let sample = Sample::chain("CCC").suffix(suffix, at).built();
        let shop = &sample.draft.workshop;
        let fragment = shop.fragment(sample.fragment());
        let place = |atom| fragment.atoms().iter().position(|own| *own == atom);
        let ends = fragment.open_ends.iter();
        ends.map(|end| (place(end.atom).unwrap(), end.order, end.origin))
            .collect::<Vec<_>>()
    };
    let (assumed, named) = (EndOrigin::Assumed, EndOrigin::Named);
    assert_eq!(ends("", "yl"), [(0, BondOrder::Single, assumed)]);
    assert_eq!(ends("2", "yl"), [(1, BondOrder::Single, named)]);
    assert_eq!(ends("2", "ylidene"), [(1, BondOrder::Double, named)]);
}

#[test]
fn a_ring_gets_a_carbon_before_the_suffix() {
    let on = |suffix| Sample::ring(BENZENE).suffix(suffix, "").built();
    on("amide").gives("c1ccccc1C(=O)N").without_doubt();
    on("nitrile").gives("c1ccccc1C#N");
    on("ol").gives("c1ccccc1O").without_doubt();
    let sulfo = |suffix| Sample::ring(BENZENE).suffix(suffix, "").prefix("sulfon");
    sulfo("amide").built().gives("c1ccccc1S(=O)(=O)N");
    sulfo("ate")
        .built()
        .gives("c1ccccc1S(=O)(=O)[O-]")
        .acids("O");
}

#[test]
fn several_suffixes_and_positions() {
    let diol = Sample::chain("CCC").suffix("ol", "1").suffix("ol", "3");
    diol.built().gives("OCCCO").without_doubt();
    // `glycinol` and the like: a suffix after another one.
    let both = Sample::chain("CCC").suffix("one", "2").suffix("yl", "1");
    both.built().gives("-CC(=O)C");
    let reason = Sample::chain("CC").suffix("ol", "3").refusal();
    assert!(reason.contains("no position 3"), "{reason}");
    let reason = Sample::chain("CC").suffix("ol", "1,2").refusal();
    assert!(reason.contains("more than one position"), "{reason}");
}

#[test]
fn trivial_acids_choose_the_places() {
    let of = |acid, suffix| Sample::word(acid).suffix(suffix, "");
    of("acet", "ic acid")
        .built()
        .gives("CC(=O)O")
        .without_doubt();
    of("acet", "yl").built().gives("CC(=O)-");
    of("succin", "ic acid")
        .built()
        .gives("OC(=O)CCC(=O)O")
        .acids("O O");
    of("succin", "amic acid").built().gives("NC(=O)CCC(=O)O");
    of("succin", "imide").built().gives("O=C1CCC(=O)N1");
    let reason = Sample::word("succin").refusal();
    assert!(reason.contains("needs a suffix"), "{reason}");
    let reason = of("acet", "amic acid").refusal();
    assert!(reason.contains("does not fit"), "{reason}");
}

#[test]
fn acids_that_are_the_group_itself() {
    let of = |acid, suffix| Sample::word(acid).suffix(suffix, "").built();
    of("phosphor", "ic acid").gives("OP(O)(O)=O").acids("O O O");
    of("phosphor", "ate").gives("[O-]P([O-])([O-])=O");
    of("carbam", "ic acid").gives("NC(=O)O").acids("O");
    of("phosphor", "yl").ends_taken(3).gives("P=O");
    of("sulfur", "yl").ends_taken(2).gives("S(=O)=O");
}

#[test]
fn suffixes_that_close_a_ring() {
    let lactone = |at| Sample::chain("CCCCCC").suffix("lactone", at);
    lactone("6").built().gives("C1(=O)CCCCCO1").without_doubt();
    lactone("1,5").built().gives("C1(=O)CCCC(C)O1");
    lactone("").built().gives("C1(=O)CCCCCO1");
    let reason = lactone("1").refusal();
    assert!(reason.contains("twice"), "{reason}");
    let reason = Sample::chain("CC(C)C").suffix("lactone", "").refusal();
    assert!(reason.contains("two positions"), "{reason}");
}

#[test]
fn a_closed_ring_is_found() {
    let sample = Sample::chain("CCCCCC").suffix("lactone", "6").built();
    let shop = &sample.draft.workshop;
    let atoms = shop.fragment(sample.fragment()).atoms().iter();
    assert_eq!(atoms.filter(|atom| shop.atom(**atom).in_ring).count(), 7);
}

#[test]
fn a_charge_prefers_nitrogen() {
    Sample::ring("c1cnccc1")
        .suffix("ium", "")
        .built()
        .gives("c1c[nH+]ccc1")
        .without_doubt();
    // Two nitrogens that are not alike.
    let two = Sample::chain("NCCNC").suffix("ium", "").built();
    two.gives("[NH3+]CCNC").with_doubt();
    // In an amino acid the one beside the acid is meant.
    let kind = (GroupKind::AminoAcid, GroupSubkind::EndInIne);
    let lysine = Sample::drawn(kind.0, kind.1, "NCCCCN").suffix("ium", "");
    lysine.built().gives("[NH3+]CCCCN").without_doubt();
    Sample::chain("CC")
        .suffix("ylium", "")
        .built()
        .gives("C[CH2+]")
        .without_doubt();
}

#[test]
fn a_suffix_that_does_not_go_with_the_group_is_refused() {
    let reason = Sample::word("acet").suffix("ol", "").refusal();
    assert!(reason.contains("acet, ol"), "{reason}");
}

#[test]
fn isotopes_beside_a_suffix_go_into_it() {
    let isotope = |text, system| Node::new(Part::WrittenIsotopes(system), text);
    let mut before = Sample::chain("CC").suffix("ol", "");
    let ol = before.suffixes()[0];
    let term = isotope("18O", IsotopeSystem::Iupac);
    let term = before.draft.tree.add(term);
    before.draft.tree.put_before(ol, term).unwrap();
    let before = before.built().gives("CC[18OH]");
    assert_eq!(before.draft.tree.parent(term), None);

    let behind = |text| {
        let mut sample = Sample::chain("CC").suffix("ol", "");
        let term = isotope(text, IsotopeSystem::Boughton);
        let term = sample.draft.tree.append_new(sample.parent, term).unwrap();
        let sample = sample.built();
        let is_left = sample.draft.tree.parent(term).is_some();
        (sample, is_left)
    };
    let (sample, is_left) = behind("-d");
    assert!(!is_left);
    sample.gives("CCO[2H]");
    // Carbon is only in the group.
    let (sample, is_left) = behind("-14C");
    assert!(is_left);
    sample.gives("CCO");
}

#[test]
fn a_number_of_the_group_hides_that_of_a_suffix() {
    // `hydrazide` has nitrogens 1' and 2'.
    let mut sample = Sample::ring(BENZENE).suffix("hydrazide", "");
    let fragment = sample.fragment();
    let shop = &mut sample.draft.workshop;
    let last = shop.fragment(fragment).atoms()[5];
    let two = Locant::from_normal("2'");
    shop.add_locant(last, two.clone());
    let sample = sample.built().gives("c1ccccc1C(=O)NN");
    let shop = &sample.draft.workshop;
    assert_eq!(shop.atom_at(fragment, &two), Some(last));
    let one = shop.atom_at(fragment, &Locant::from_normal("1'"));
    assert!(one.is_some());
}
