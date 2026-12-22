//! Groups whose meaning depends on the parts around them.

use super::look::count;
use super::sample::{
    Sample, an, chain, change, en, group, is_refused, listed, number, read, ring, root, simple,
    substituent, suffix,
};
use crate::tree::arena::Node;
use crate::tree::groups::{AtomRank, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::{BracketOrigin, Part};
use crate::tree::suffix_names::SuffixName;
use crate::tree::word_rules::WordRule;

fn named() -> Sample {
    Sample::new(WordRule::Simple)
}

fn ranks(ranks: &[u16]) -> Vec<AtomRank> {
    ranks
        .iter()
        .map(|rank| AtomRank::new(*rank).unwrap())
        .collect()
}

fn ends(sample: &Sample, path: &[usize]) -> Vec<usize> {
    let ends = sample.group(path).open_ends.iter();
    ends.map(|end| end.offset() + 1).collect()
}

fn aryl(text: &str) -> Node {
    group(GroupKind::Ring, GroupSubkind::Ring, [text, "c1ccccc1"])
}

#[test]
fn thiophenol_is_a_phenol() {
    let ol = || suffix("ol", SuffixName::Ol);
    assert!(is_refused(root([aryl("thiophen"), ol()])));
    root([read("2"), aryl("thiophen"), ol()]).clean().unwrap();
    root([aryl("thiophen"), read("2"), ol()]).clean().unwrap();
}

#[test]
fn chromene_may_have_its_double_bond_in_front() {
    let sample = root([read("2"), aryl("chromen")]).clean().unwrap();
    assert_eq!(sample.structure(&[0, 1]), "O1CCCc2ccccc12");
    let ring = sample.group(&[0, 1]);
    assert_eq!(ring.additions.len(), 1);
    assert_eq!(listed(&ring.front_locants), "2,3");
    for parts in [
        vec![read("4"), aryl("chromen")],
        vec![read("2"), aryl("chromen"), suffix("ol", SuffixName::Ol)],
    ] {
        let sample = root(parts).clean().unwrap();
        assert_eq!(sample.structure(&[0, 1]), "c1ccccc1");
    }
}

#[test]
fn anthrone_has_its_ketone_at_nine() {
    let one = || suffix("one", SuffixName::One);
    let sample = root([aryl("anthr"), one()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["anthr", "", "9", "one"]);
    let hydrogen = sample.node(&[0, 1]);
    assert_eq!(hydrogen.part, Part::AddedHydrogen);
    assert_eq!(listed(&hydrogen.locants), "10");
    let sample = root([read("1"), aryl("anthr"), one()]).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["1", "anthr", "one"]);
    let xanthic = [aryl("xanth"), suffix("ic acid", SuffixName::Ic)];
    assert!(is_refused(root(xanthic)));
}

fn dioxy(with: Vec<Node>) -> Vec<Node> {
    let mut parts = vec![number("di", 2), simple("oxy", "-O-")];
    parts.extend(with);
    parts
}

#[test]
fn methylenedioxy_is_one_bridge() {
    for (text, structure, binds) in [
        ("methylene", "C(O)O", [2, 3]),
        ("ethylene", "C(O)CO", [2, 4]),
    ] {
        let sample = named()
            .with(Part::Substituent, [simple(text, "C")])
            .with(Part::Substituent, dioxy(vec![Node::new(Part::Hyphen, "-")]))
            .with(Part::Root, [ring()]);
        let sample = sample.clean().unwrap();
        assert_eq!(sample.texts(&[0]), [format!("{text}dioxy"), "-".to_owned()]);
        assert_eq!(sample.structure(&[0, 0]), structure);
        assert_eq!(ends(&sample, &[0, 0]), binds);
        assert_eq!(sample.group(&[0, 0]).subkind, GroupSubkind::EpoxyLike);
        assert_eq!(sample.node(&[1]).part, Part::Root);
    }
}

#[test]
fn glycols_have_oxygen_between_their_units() {
    let glycol = |text, count| {
        let parts = [number("n", count), simple(text, "CC")];
        let sample = Sample::new(WordRule::Glycol).with(Part::Substituent, parts);
        sample.clean().unwrap()
    };
    let ethylene = glycol("ethylene", 3);
    assert_eq!(ethylene.structure(&[0, 0]), "CCOCCOCC");
    assert_eq!(ends(&ethylene, &[0, 0]), [1, 8]);
    assert_eq!(ethylene.group(&[0, 0]).labels, Labels::Numeric);
    let propylene = glycol("propylene", 2);
    assert_eq!(propylene.structure(&[0, 0]), "CCCOC(C)C");
    assert_eq!(ends(&propylene, &[0, 0]), [2, 7]);
    // Elsewhere it is three groups.
    let parts = [number("tri", 3), simple("ethylene", "CC")];
    let sample = substituent(parts).clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["tri", "ethylene"]);
}

#[test]
fn ethylene_amines_have_one_more_nitrogen() {
    let amine = |units, amines| {
        named()
            .with(
                Part::Substituent,
                [number("n", units), simple("ethylene", "CC")],
            )
            .with(Part::Root, [number("n", amines), simple("amine", "N")])
    };
    let sample = amine(2, 3).clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "NCCNCCN");
    assert_eq!(sample.node(&[0]).part, Part::Root);
    assert_eq!(sample.tree.children(sample.word).len(), 1);
    assert!(is_refused(amine(2, 4)));
}

#[test]
fn phospho_is_a_phosphate_beside_a_biochemical_compound() {
    let phospho = || simple("phospho", "P(=O)=O");
    let serine = group(GroupKind::AminoAcid, GroupSubkind::EndInIne, ["ser", "N"]);
    let sample = named()
        .with(Part::Substituent, [phospho()])
        .with(Part::Root, [serine]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "-P(=O)(O)O");
    assert!(sample.group(&[0, 0]).has(GroupTrait::Joiner));
    let sample = named()
        .with(Part::Substituent, [phospho()])
        .with(Part::Root, [ring()]);
    assert_eq!(sample.clean().unwrap().structure(&[0, 0]), "P(=O)=O");
}

#[test]
fn hydrogen_stays_on_the_acid() {
    let acid = |text| {
        group(
            GroupKind::NonCarboxylicAcid,
            GroupSubkind::None,
            [text, "P"],
        )
    };
    let sample = named()
        .with(
            Part::Substituent,
            [number("di", 2), simple("hydrogen", "[H]")],
        )
        .with(Part::Root, [acid("phosphite")]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.texts(&[0]), ["phosphite"]);
    assert_eq!(sample.group(&[0, 0]).acid_sites_lost, 2);
    let other = named()
        .with(Part::Substituent, [simple("hydrogen", "[H]")])
        .with(Part::Root, [ring()]);
    assert!(is_refused(other));
}

#[test]
fn acrylamide_has_one_reading() {
    let sample = named()
        .with(Part::Substituent, [simple("acryl", "C=CC=O")])
        .with(Part::Root, [simple("amid", "[NH2-]")]);
    assert!(is_refused(sample));
}

#[test]
fn azobenzene_has_two_rings() {
    let azo = |root: Vec<Node>| {
        named()
            .with(Part::Substituent, [simple("azo", "N=N")])
            .with(Part::Root, root)
    };
    let sample = azo(vec![ring()]).clean().unwrap();
    assert_eq!(sample.texts(&[1]), ["", "benzen"]);
    assert_eq!(count(&sample.tree, sample.id(&[1, 0])), Some(2));
    let acid = vec![ring(), suffix("oic acid", SuffixName::Ic)];
    assert_eq!(azo(acid).clean().unwrap().texts(&[1]).len(), 2);
    // A substituent in front stays outside.
    let sample = named()
        .with(Part::Substituent, [simple("chloro", "Cl")])
        .with(Part::Substituent, [simple("azo", "N=N")])
        .with(Part::Root, [ring()]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.node(&[0, 1]).part, Part::Hyphen);
}

fn acid_stem(text: &str, sites: &[u16]) -> Node {
    let acid = group(GroupKind::AcidStem, GroupSubkind::YlForYl, [text, "CCC"]);
    change(acid, |acid| acid.suffix_sites = ranks(sites))
}

#[test]
fn a_part_in_front_of_coenzyme_a_is_an_acyl_group() {
    let sample = named()
        .with(
            Part::Substituent,
            [acid_stem("malon", &[1, 3]), suffix("yl", SuffixName::Yl)],
        )
        .with(Part::Root, [simple("coenzyme a", "S")]);
    let sample = sample.clean().unwrap();
    assert_eq!(
        sample.node(&[0]).part,
        Part::Bracket(BracketOrigin::Implied)
    );
    assert_eq!(sample.group(&[0, 0, 0]).subkind, GroupSubkind::YlForAcyl);
    assert_eq!(sample.suffix(&[0, 0, 1]).also, Some(SuffixName::Ic));
    assert_eq!(sample.node(&[1]).part, Part::Root);
}

#[test]
fn a_chain_in_front_of_sphinganine_is_an_acyl_group() {
    let sample = named()
        .with(
            Part::Substituent,
            [chain("hexadec", "CCC"), suffix("yl", SuffixName::Yl)],
        )
        .with(Part::Root, [simple("sphinganine", "N")]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.suffix(&[0, 1]).name, SuffixName::Oyl);
}

#[test]
fn amino_acids_keep_their_other_acid() {
    let acid = |text, sites: &[u16]| {
        let acid = group(GroupKind::AminoAcid, GroupSubkind::EndInIc, [text, "N"]);
        change(acid, |acid| acid.suffix_sites = ranks(sites))
    };
    let yl = || suffix("yl", SuffixName::Yl);
    let sample = substituent([acid("aspart", &[1, 2]), yl()])
        .clean()
        .unwrap();
    assert_eq!(sample.suffix(&[0, 1]).also, Some(SuffixName::Ic));
    let sample = substituent([acid("hippur", &[1]), yl()]).clean().unwrap();
    assert_eq!(sample.suffix(&[0, 1]).also, None);
    // `succinylglycine`: the acid in front of an amino acid.
    let glycine = group(GroupKind::AminoAcid, GroupSubkind::EndInIne, ["glyc", "N"]);
    let sample = named()
        .with(Part::Substituent, [acid_stem("succin", &[1, 3]), yl()])
        .with(Part::Root, [glycine]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.suffix(&[0, 1]).also, Some(SuffixName::Ic));
}

#[test]
fn methylselenopyruvate_has_a_substituent_with_selenium() {
    let sample = named()
        .with(
            Part::Substituent,
            [chain("meth", "C"), suffix("yl", SuffixName::Yl)],
        )
        .with(Part::Substituent, [simple("seleno", "[Se]")])
        .with(
            Part::Root,
            [simple("pyruv", "CC(=O)C"), suffix("ate", SuffixName::Ate)],
        );
    let sample = sample.clean().unwrap();
    assert_eq!(sample.node(&[1, 1]).part, Part::Hyphen);
}

#[test]
fn fluorides_around_one_atom_make_an_ion() {
    let anion = |before: Vec<Vec<Node>>, text: &'static str| {
        let mut sample = named();
        for parts in before {
            sample = sample.with(Part::Substituent, parts);
        }
        let acid = group(
            GroupKind::NonCarboxylicAcid,
            GroupSubkind::None,
            [text, "B(O)(O)O"],
        );
        sample.with(Part::Root, [acid, suffix("ate", SuffixName::Ate)])
    };
    let fluoro = |count| vec![number("n", count), simple("fluoro", "F")];
    let sample = anion(vec![fluoro(4)], "bor").clean().unwrap();
    assert_eq!(sample.structure(&[1, 0]), "[B-]");
    assert_eq!(sample.texts(&[1]), ["bor"]);
    assert_eq!(sample.group(&[1, 0]).kind, GroupKind::SimpleGroup);
    let sample = anion(vec![fluoro(6)], "phosphor").clean().unwrap();
    assert_eq!(sample.structure(&[1, 0]), "[P-]");
    // The usual short name has no number.
    let sample = anion(vec![vec![simple("fluoro", "F")]], "bor")
        .clean()
        .unwrap();
    assert_eq!(sample.structure(&[0, 0]), "F[B-](F)(F)F");
    // Three need a fourth substituent. Two make a borate.
    let phenyl = vec![ring(), suffix("yl", SuffixName::Yl)];
    let sample = anion(vec![phenyl, fluoro(3)], "bor").clean().unwrap();
    assert_eq!(sample.structure(&[2, 0]), "[B-]");
    let sample = anion(vec![fluoro(3)], "bor").clean().unwrap();
    assert_eq!(sample.structure(&[1, 0]), "B(O)(O)O");
}

#[test]
fn an_acid_with_a_charged_atom_has_its_hydrogens_beside_it() {
    let silicic = group(
        GroupKind::NonCarboxylicAcid,
        GroupSubkind::None,
        ["silicic acid", "O"],
    );
    let sample = named()
        .with(
            Part::Substituent,
            [number("hexa", 6), simple("fluoro", "F")],
        )
        .with(Part::Root, [silicic]);
    let sample = sample.clean().unwrap();
    assert_eq!(sample.structure(&[1, 0]), "[Si|6-2].[H+].[H+]");
}

#[test]
fn dinitrogen_alone_is_a_molecule() {
    let atom = || {
        group(
            GroupKind::ElementaryAtom,
            GroupSubkind::None,
            ["nitrogen", "[N]"],
        )
    };
    let sample = root([number("di", 2), atom()]).clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "N#N");
    let sample = named()
        .with(Part::Root, [number("di", 2), atom()])
        .with(Part::Root, [ring()]);
    assert_eq!(sample.clean().unwrap().structure(&[0, 1]), "[N]");
}

#[test]
fn selenium_is_an_element() {
    let sel = group(
        GroupKind::Chain,
        GroupSubkind::HeteroStem,
        ["sel", "[SeH2]"],
    );
    let ium = suffix("ium", SuffixName::Ium);
    assert!(is_refused(root([number("tri", 3), sel, en(), ium])));
}

#[test]
fn an_ous_or_ic_atom_needs_an_anion() {
    let iron = group(
        GroupKind::ElementaryAtom,
        GroupSubkind::OusIcAtom,
        ["ferr", "[Fe]"],
    );
    assert!(is_refused(root([iron])));
}

#[test]
fn keto_opens_a_sugar() {
    let sugar = || {
        let sugar = group(
            GroupKind::Carbohydrate,
            GroupSubkind::Ring,
            ["fructose", "C1CCCO1"],
        );
        change(sugar, |sugar| {
            sugar.open_chain = Some(Notation::new("OCC(=O)CCO"));
        })
    };
    let keto = |parts: Vec<Node>| {
        named()
            .with(Part::Substituent, [simple("keto", "=O")])
            .with(Part::Root, parts)
    };
    let sample = keto(vec![sugar()]).clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "OCC(=O)CCO");
    let sized = vec![sugar(), Node::new(Part::SugarRing(5), "furan")];
    assert!(is_refused(keto(sized)));
    assert!(is_refused(keto(vec![read("alpha"), sugar()])));
    let glycosyl = vec![sugar(), suffix("yl", SuffixName::Yl)];
    assert!(is_refused(keto(glycosyl)));
    // Without a sugar, `keto` is a ketone and `aldehydo` means nothing.
    let sample = keto(vec![ring()]).clean().unwrap();
    assert_eq!(sample.structure(&[0, 0]), "=O");
    let aldehydo = named()
        .with(Part::Substituent, [simple("aldehydo", "=O")])
        .with(Part::Root, [ring(), an()]);
    assert!(is_refused(aldehydo));
}
