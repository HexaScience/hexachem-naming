//! Replacements on real groups, from the letters of the tables to the atoms.

use super::prefixes::replace_by_prefixes;
use super::preparation::prepare_suffixes;
use super::words::replace_by_words;
use crate::fragment::atoms::{AtomId, Place};
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::suffixes::attach::attach_suffixes;
use crate::suffixes::samples::{Sample, WORDS, add_group, part_of};
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Notation};
use crate::tree::part::Part;
use crate::tree::terms::LocantStyle;
use crate::tree::word_rules::{Word, WordGroup, WordKind, WordRule};

const BENZENE: &str = "c1ccccc1";

impl Sample {
    /// Puts infixes such as `thi` into the last suffix.
    #[track_caller]
    fn infixes(mut self, letters: &[&str]) -> Self {
        let read = |letters: &&str| {
            let node = part_of(letters, |part| matches!(part, Part::Infix(_)));
            let Part::Infix(infix) = node.part else {
                panic!("no infix {letters}");
            };
            infix
        };
        let infixes = letters.iter().map(read).collect();
        let last = *self.suffixes().last().unwrap();
        let suffix = self.draft.tree.node_mut(last).part.suffix_mut().unwrap();
        suffix.infixes = infixes;
        self
    }

    /// All steps for the suffixes, with their infixes.
    fn prepared(mut self) -> Result<Self, Refusal> {
        prepare_suffixes(&mut self.draft, self.group, &WORDS, &mut self.budget)?;
        Ok(self)
    }

    /// Joins the suffixes that are left.
    fn joined(mut self) -> Result<Self, Refusal> {
        let suffixes = self.suffixes();
        let (draft, budget) = (&mut self.draft, &mut self.budget);
        attach_suffixes(draft, self.group, &suffixes, &WORDS, budget)?;
        Ok(self)
    }

    #[track_caller]
    fn made(self) -> Self {
        self.prepared().unwrap().joined().unwrap()
    }

    #[track_caller]
    fn failure(self) -> String {
        self.prepared().unwrap_err().to_string()
    }

    /// Puts a prefix in front of the group, with positions and a multiplier. Gives whether it
    /// replaces something.
    #[track_caller]
    fn after_prefix(mut self, before: &[Node], letters: &str) -> (Self, bool) {
        let mut sample = self.prepared().unwrap();
        let draft = &mut sample.draft;
        let substituent = draft.tree.add(Node::added(Part::Substituent));
        draft.tree.put_before(sample.parent, substituent).unwrap();
        for node in before {
            draft.tree.append_new(substituent, node.clone()).unwrap();
        }
        let node = part_of(letters, |part| matches!(part, Part::Group(_)));
        let prefix = add_group(draft, substituent, node, &mut sample.budget);
        let mut groups = vec![prefix, sample.group];
        let mut substituents = vec![substituent];
        let budget = &mut sample.budget;
        let replaced = replace_by_prefixes(draft, &mut groups, &mut substituents, budget);
        let replaced = replaced.unwrap();
        assert_eq!(groups.contains(&prefix), !replaced);
        assert_eq!(substituents.is_empty(), replaced);
        assert_eq!(draft.tree.parent(substituent).is_none(), replaced);
        self = sample.joined().unwrap();
        (self, replaced)
    }

    #[track_caller]
    fn replaced(self, before: &[Node], letters: &str) -> Self {
        let (sample, replaced) = self.after_prefix(before, letters);
        assert!(replaced, "{letters} is a substituent");
        sample
    }

    /// The atoms with one bond that can be acidic, as in `ChalcogenAcidLocantTest`.
    fn ends(&self) -> String {
        let shop = &self.draft.workshop;
        let atoms = shop.fragment(self.fragment()).atoms().iter();
        let is_end = |atom: &&AtomId| {
            let atom = shop.atom(**atom);
            atom.element.is_chalcogen() && atom.bonds().len() == 1
        };
        let mut ends: Vec<_> = atoms
            .filter(is_end)
            .map(|atom| {
                let symbol = shop.atom(*atom).element.known().unwrap().symbol();
                match shop.bond_sum(*atom) {
                    1 => format!("{symbol}H"),
                    2 => format!("={symbol}"),
                    _ => panic!("{symbol} with a triple bond"),
                }
            })
            .collect();
        ends.sort_unstable();
        ends.join(" ")
    }
}

fn multiplier(letters: &str) -> Node {
    part_of(letters, |part| matches!(part, Part::Multiplier(_)))
}

fn positions(at: &str) -> Node {
    let part = Part::Locants {
        style: LocantStyle::Plain,
        at: at.split(',').map(Locant::from_normal).collect(),
    };
    Node::new(part, at)
}

#[test]
fn an_infix_replaces_an_oxygen_of_the_suffix() {
    let acid = |infixes: &[&str]| Sample::chain("CC").suffix("ic acid", "").infixes(infixes);
    acid(&["thi"]).made().gives("CC(=S)O").acids("O");
    acid(&["thi", "thi"]).made().gives("CC(=S)S").acids("S");
    acid(&["imid"]).made().gives("CC(=N)O").acids("O");
    acid(&["hydrazon"]).made().gives("CC(=NN)O");
    acid(&["hydroxim"]).made().gives("CC(=NO)O");
    acid(&["perox"]).made().gives("CC(=O)OO").acids("O");
    acid(&["os-thioperox"]).made().gives("CC(=O)OS").acids("S");
    // The imide can only take the double bond, so it goes first.
    acid(&["thi", "imid"]).made().gives("CC(=N)S").acids("S");
    acid(&["selen", "thi"])
        .made()
        .gives("CC(=[Se])S")
        .acids("S");
    let reason = acid(&["perox", "perox"]).failure();
    assert!(reason.contains("no oxygen"), "{reason}");
    let reason = acid(&["thi", "thi", "thi"]).failure();
    assert!(reason.contains("no oxygen"), "{reason}");
}

#[test]
fn an_infix_keeps_the_charge() {
    let anion = |infixes: &[&str]| Sample::chain("CC").suffix("ate", "").infixes(infixes);
    anion(&["perox"]).made().gives("CC(=O)O[O-]").acids("O");
    anion(&["thi", "thi"]).made().gives("CC(=S)[S-]").acids("S");
}

#[test]
fn the_choice_between_oxygens_is_noted() {
    let of = |infixes: &[&str]| {
        let sample = Sample::chain("CC").suffix("ic acid", "").infixes(infixes);
        let sample = sample.made();
        let shop = &sample.draft.workshop;
        let atoms = shop.fragment(sample.fragment()).atoms().iter();
        atoms.map(|atom| shop.alike(*atom).len()).max()
    };
    assert_eq!(of(&["thi"]), Some(2));
    // Sulfur took the place of a candidate for selenium.
    assert_eq!(of(&["selen", "thi"]), Some(2));
    assert_eq!(of(&["imid"]), Some(0));
}

#[test]
fn infixes_on_acids_that_are_the_group() {
    let acid = |group, infixes: &[&str]| {
        let sample = Sample::word(group).suffix("ic acid", "");
        sample.infixes(infixes).made()
    };
    acid("phosphor", &["chlorid"])
        .gives("OP(O)(Cl)=O")
        .acids("O O");
    acid("phosphor", &["amid", "amid"]).gives("OP(N)(N)=O");
    acid("phosphor", &["nitrid"]).gives("OP(O)#N").acids("O O");
    acid("carbon", &["perox"]).gives("OC(=O)OO").acids("O O");
    let chloride = Sample::word("carbon")
        .suffix("yl", "")
        .infixes(&["chlorid"]);
    chloride.made().gives("-C(Cl)=O");
}

/// `ChalcogenAcidLocantTest`, the names with a suffix. The ester needs the package that joins
/// words.
#[test]
fn a_position_of_an_acid_names_the_atom_with_the_hydrogen() {
    let (thi, sel, tel) = ("thi", "selen", "tellur");
    let cases: [(&str, &[&str], &str, &str); 23] = [
        ("carbon", &[thi], "ic s-acid", "=O OH SH"),
        ("carbon", &[thi], "ic o,o-acid", "=S OH OH"),
        ("carbon", &[thi; 2], "ic s,s-acid", "=O SH SH"),
        ("carbon", &[thi; 2], "ic o,s-acid", "=S OH SH"),
        ("carbon", &[sel; 2], "ic se,se-acid", "=O SeH SeH"),
        ("carbam", &[thi], "ic o-acid", "=S OH"),
        ("carbam", &[thi], "ic s-acid", "=O SH"),
        ("carbam", &[sel], "ic se-acid", "=O SeH"),
        ("sulfur", &[thi], "ic s-acid", "=O =O OH SH"),
        ("sulfur", &[thi], "ic o,o-acid", "=O =S OH OH"),
        ("bor", &[thi], "ic s-acid", "OH OH SH"),
        ("bor", &[thi; 3], "ic s,s,s-acid", "SH SH SH"),
        ("phosphor", &[thi], "ic s-acid", "=O OH OH SH"),
        ("phosphor", &[thi], "ic o,o,o-acid", "=S OH OH OH"),
        ("phosphor", &[thi; 2], "ic s,s-acid", "=O OH SH SH"),
        ("phosphor", &[thi; 3], "ic s,s,s-acid", "=O SH SH SH"),
        ("phosphon", &[thi], "ic o,o-acid", "=S OH OH"),
        ("phosphin", &[thi], "ic s-acid", "=O SH"),
        ("arsor", &[thi], "ic o,o,o-acid", "=S OH OH OH"),
        ("phosphor", &[thi], "ous s-acid", "OH OH SH"),
        ("phosphon", &[thi; 2], "ous s,s-acid", "SH SH"),
        ("sulfur", &[thi], "ous o-acid", "=S OH OH"),
        ("carbam", &[tel], "ic te-acid", "=O TeH"),
    ];
    for (group, infixes, suffix, expected) in cases {
        let sample = Sample::word(group).suffix(suffix, "").infixes(infixes);
        assert_eq!(
            sample.made().ends(),
            expected,
            "{group} {infixes:?} {suffix}"
        );
    }
    let hexane = Sample::chain("CCCCCC").suffix("ic s-acid", "");
    assert_eq!(hexane.infixes(&[sel, thi]).made().ends(), "=Se SH");
    let ring = Sample::ring("C1CCCCC1").suffix("ic se-acid", "");
    let ring = ring.prefix("carbo").infixes(&[sel, thi]);
    assert_eq!(ring.made().ends(), "=S SeH");
}

#[test]
fn an_acid_position_that_does_not_fit_is_refused() {
    let acid = Sample::chain("CC")
        .suffix("ic se-acid", "")
        .infixes(&["thi"]);
    let reason = acid.prepared().unwrap().joined().unwrap_err().to_string();
    assert!(reason.contains("Se"), "{reason}");
}

/// A suffix behind a multiplied infix that is still in the tree.
fn multiplied(suffix: &str, at: Option<&str>) -> Sample {
    let mut sample = Sample::chain("CCCC").suffix(suffix, "").infixes(&["thi"]);
    let last = sample.suffixes()[0];
    let infix = part_of("thi", |part| matches!(part, Part::Infix(_)));
    let nodes = at.map(positions).into_iter();
    for node in nodes.chain([multiplier("di"), infix]) {
        let node = sample.draft.tree.add(node);
        sample.draft.tree.put_before(last, node).unwrap();
    }
    sample
}

/// `disambiguateMultipliedInfixMeaning`: `butanedithione` and `butanedithioic acid`
#[test]
fn a_multiplier_belongs_to_the_infix_or_to_the_suffix() {
    let acid = multiplied("ic acid", None).made().gives("CCCC(=S)S");
    assert_eq!(acid.draft.tree.children(acid.parent).len(), 2);
    let ketone = multiplied("one", Some("1,3")).made();
    let ketone = ketone.gives("C(=S)CC(=S)C").without_doubt();
    assert_eq!(ketone.suffixes().len(), 2);
    let reason = multiplied("one", Some("1,2,3")).failure();
    assert!(reason.contains("3 positions"), "{reason}");
}

#[test]
fn oxalic_acid_is_one_acid() {
    let acid = Sample::word("oxal").suffix("ic acid", "").prepared();
    let acid = acid.unwrap().gives("OC(=O)C(=O)O").acids("O O");
    assert_eq!(acid.suffixes(), []);
}

#[test]
fn hydrogens_of_an_acid_salt_fill_acid_sites() {
    let salt = |lost| {
        let mut sample = Sample::word("sulfur").suffix("ate", "");
        let group = sample.draft.tree.node_mut(sample.group).part.group_mut();
        group.unwrap().acid_sites_lost = lost;
        sample
    };
    salt(1).made().gives("OS([O-])(=O)=O").acids("O");
    let reason = salt(3).failure();
    assert!(reason.contains("fewer places"), "{reason}");
}

#[test]
fn a_chalcogen_prefix_replaces_an_oxygen() {
    let acetic = || Sample::word("acet").suffix("ic acid", "");
    acetic().replaced(&[], "thio").gives("CC(=S)O").acids("O");
    acetic()
        .replaced(&[multiplier("di")], "thio")
        .gives("CC(=S)S")
        .acids("S");
    acetic().replaced(&[], "thiono").gives("CC(=S)O");
    // Benzene has no oxygen, so it gets a substituent.
    let (_, replaced) = Sample::ring(BENZENE).after_prefix(&[], "thio");
    assert!(!replaced);
    // An ether is replaced as well.
    let pyran = Sample::ring("C1CCOCC1").replaced(&[], "thio");
    pyran.gives("C1CCSCC1");
}

#[test]
fn positions_of_a_prefix() {
    let succinic = || Sample::word("succin").suffix("ic acid", "");
    // The oxygens of biuret have no labels, but their carbons have the positions 2 and 4.
    let sample = Sample::word("biuret").replaced(&[positions("4")], "thio");
    let sample = sample.gives("NC(=O)NC(=S)N");
    assert_eq!(sample.draft.tree.children(sample.parent), [sample.group]);
    // There is no oxygen at 3, so the position belongs to the group.
    let sample = Sample::word("biuret").replaced(&[positions("3")], "thio");
    let first = sample.draft.tree.children(sample.parent)[0];
    assert!(matches!(
        sample.draft.tree.part(first),
        Part::Locants { .. }
    ));
    // Three positions for two prefixes fit nothing.
    let di = [positions("1,2,3"), multiplier("di")];
    let (_, replaced) = succinic().after_prefix(&di, "thio");
    assert!(!replaced);
}

#[test]
fn prefixes_on_phosphoric_acid() {
    let acid = |group| Sample::word(group).suffix("ic acid", "");
    acid("phosphor")
        .replaced(&[], "chloro")
        .gives("OP(O)(Cl)=O")
        .acids("O O");
    acid("phosphor").replaced(&[], "amido").gives("OP(O)(N)=O");
    acid("phosphor").replaced(&[], "imido").gives("OP(O)(O)=N");
    acid("phosphor").replaced(&[], "nitrido").gives("OP(O)#N");
    acid("phosphor")
        .replaced(&[], "peroxy")
        .gives("OOP(O)(O)=O")
        .acids("O O O");
    // The hydrogen on phosphorus takes the chlorine.
    let (_, replaced) = acid("phosphon").after_prefix(&[], "chloro");
    assert!(!replaced);
    let oxalic = acid("oxal").replaced(&[], "hydrazono");
    oxalic.gives("OC(=NN)C(=O)O");
}

#[test]
fn peroxy_on_a_suffix_and_in_an_ether() {
    let benzoic = Sample::word("benz").suffix("ic acid", "");
    benzoic
        .replaced(&[], "peroxy")
        .gives("c1ccccc1C(=O)OO")
        .acids("O");
    Sample::ring("C1CCOCC1")
        .replaced(&[], "peroxy")
        .gives("C1CCOOCC1");
}

#[test]
fn a_longer_ether_keeps_the_configuration_beside_it() {
    let ether = Sample::chain("C[C@H](F)OC").replaced(&[], "peroxy");
    let ether = ether.gives("CC(F)OOC");
    let shop = &ether.draft.workshop;
    let centre = shop.fragment(ether.fragment()).atoms()[1];
    let configuration = shop.atom(centre).configuration.as_ref().unwrap();
    let near: Vec<_> = shop.neighbours(centre).map(Place::Atom).collect();
    let named = |place: &&Place| matches!(place, Place::Atom(_));
    let mut named = configuration.neighbours.iter().filter(named);
    assert!(named.all(|place| near.contains(place)));
}

#[test]
fn a_dedicated_prefix_needs_an_acid() {
    let mut sample = Sample::ring(BENZENE);
    let draft = &mut sample.draft;
    let substituent = draft.tree.add(Node::added(Part::Substituent));
    draft.tree.put_before(sample.parent, substituent).unwrap();
    let node = part_of("imido", |part| matches!(part, Part::Group(_)));
    let imido = add_group(draft, substituent, node, &mut sample.budget);
    let (mut groups, mut substituents) = (vec![imido], vec![substituent]);
    let budget = &mut sample.budget;
    let result = replace_by_prefixes(draft, &mut groups, &mut substituents, budget);
    let reason = result.unwrap_err().to_string();
    assert!(reason.contains("imido"), "{reason}");
}

/// Puts words around an acid: `<acid> <word>`.
struct Words {
    sample: Sample,
    acid: NodeId,
    other: NodeId,
}

impl Words {
    fn new(group: &str, kind: WordKind) -> Self {
        let mut sample = Sample::word(group)
            .suffix("ic acid", "")
            .prepared()
            .unwrap();
        let tree = &mut sample.draft.tree;
        let words = Part::Words(WordGroup {
            rule: WordRule::AcidReplacingGroup,
            amount: None,
        });
        let words = tree.append_new(Tree::root(), Node::added(words)).unwrap();
        let word = |kind| {
            let is_salt = false;
            Node::added(Part::Word(Word { kind, is_salt }))
        };
        let acid = tree.append_new(words, word(WordKind::Full)).unwrap();
        tree.append(acid, sample.parent).unwrap();
        let other = tree.append_new(words, word(kind)).unwrap();
        Self {
            sample,
            acid,
            other,
        }
    }

    /// `<acid> 1,2-dihydrazide`
    fn term(group: &str, before: &[Node], letters: &str) -> Self {
        let mut words = Self::new(group, WordKind::FunctionalTerm);
        let tree = &mut words.sample.draft.tree;
        let term = Node::added(Part::FunctionalTerm);
        let term = tree.append_new(words.other, term).unwrap();
        for node in before {
            tree.append_new(term, node.clone()).unwrap();
        }
        let node = part_of(letters, |part| matches!(part, Part::FunctionalGroup(_)));
        tree.append_new(term, node).unwrap();
        words
    }

    fn run(mut self) -> Result<Sample, Refusal> {
        let (draft, budget) = (&mut self.sample.draft, &mut self.sample.budget);
        replace_by_words(draft, self.sample.parent, self.acid, budget)?;
        self.sample.joined()
    }
}

#[test]
fn a_word_replaces_hydroxy_groups() {
    let word = |acid, before: &[Node], letters| Words::term(acid, before, letters).run();
    let amide = word("phosphor", &[multiplier("tri")], "amide").unwrap();
    amide.gives("NP(N)(N)=O").acids("");
    let hydrazide = word("acet", &[], "hydrazide").unwrap();
    hydrazide.gives("CC(=O)NN").acids("");
    let hydrazide = word("phosphor", &[multiplier("di")], "hydrazide").unwrap();
    hydrazide.gives("NNP(O)(NN)=O").acids("O");
    let anilide = word("acet", &[], "anilide").unwrap();
    anilide.gives("CC(=O)Nc1ccccc1");
    let one = word("oxal", &[positions("1")], "amide").unwrap();
    one.gives("NC(=O)C(=O)O").acids("O");
    let reason = word("oxal", &[positions("3")], "amide").unwrap_err();
    assert!(reason.to_string().contains("at 3"), "{reason}");
    let reason = word("acet", &[multiplier("di")], "amide").unwrap_err();
    assert!(reason.to_string().contains("too few"), "{reason}");
}

/// The words are read from right to left, so `ethylamide` has its nitrogen when the acid is read.
#[test]
fn a_word_with_its_own_group_replaces_a_hydroxy_group() {
    let mut words = Words::new("acet", WordKind::Full);
    let sample = &mut words.sample;
    let root = Node::added(Part::Root);
    let root = sample.draft.tree.append_new(words.other, root).unwrap();
    let amide = Notation::new("[NH2-]");
    let amide = Group::new(GroupKind::SimpleGroup, GroupSubkind::SimpleGroup, amide);
    let amide = Node::new(Part::Group(Box::new(amide)), "amide");
    let amide = add_group(&mut sample.draft, root, amide, &mut sample.budget);
    let nitrogen = sample.draft.fragment(amide).unwrap();
    let sample = words.run().unwrap();
    // The fragments stay apart: the assembly joins them.
    let shop = &sample.draft.workshop;
    let first = shop.fragment(nitrogen).first_atom().unwrap();
    assert_eq!(
        shop.atom_at(nitrogen, &Locant::from_normal("N")),
        Some(first)
    );
    let neighbours: Vec<_> = shop.neighbours(first).collect();
    let [carbon] = neighbours.as_slice() else {
        panic!("one bond");
    };
    let acid = shop.fragment(sample.fragment());
    assert!(acid.atoms().contains(carbon));
    assert_eq!((acid.atoms().len(), acid.acid_sites.len()), (3, 0));
}
