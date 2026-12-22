//! Compares the loaded tables with a plain scan of their files.

use std::collections::{BTreeMap, BTreeSet};

use super::Vocabulary;
use super::lookup::{Match, Spelling};
use super::parts::Token;
use super::tables::{FILES, GRAMMAR, Row, SUFFIX_RULES, SUFFIX_USES, Table, WORD_RULES};
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::LoadError;
use crate::tree::functions::FunctionalClass;
use crate::tree::groups::{
    Added, AdditionPlace, AtomPlace, FaceAtom, GroupKind, GroupSubkind, GroupTrait, Labels,
};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::SuffixShape;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{Certainty, StereoTerm};
use crate::vocabulary::parts::token;
use crate::vocabulary::suffix_rules::{NoSuffixRule, SuffixFamily, SuffixStep};
use crate::vocabulary::symbols::SymbolSet;

fn file(name: &str) -> String {
    let text = FILES.iter().find(|(file, _)| *file == name).unwrap().1;
    // Without the comments, which hold examples of rows.
    let parts = text.split("<!--").enumerate();
    let parts = parts.map(|(place, part)| match place {
        0 => part,
        _ => part.split_once("-->").unwrap().1,
    });
    parts.collect()
}

fn count(text: &str, start: &str) -> usize {
    text.matches(start).count()
}

/// The texts between `start` and `end`, which stand on one line.
fn between<'text>(text: &'text str, start: &str, end: &str) -> Vec<&'text str> {
    let pieces = text.split(start).skip(1);
    pieces
        .map(|piece| piece.split_once(end).unwrap().0)
        .collect()
}

/// The tokens of one kind that start `text`, with their letters.
fn found(vocabulary: &Vocabulary, text: &str, at: usize, letter: char) -> Vec<(String, Token)> {
    let symbol = vocabulary.symbols().get(letter).unwrap();
    let word = Spelling::new(text);
    let found = vocabulary.tokens_at(&word, at, &SymbolSet::from_iter([symbol]));
    let pair = |found: &Match| {
        let token = vocabulary.token(found.token).clone();
        (word.text(at, found).to_owned(), token)
    };
    found.iter().map(pair).collect()
}

/// The part of the token with exactly this text and kind.
#[track_caller]
fn part(vocabulary: &Vocabulary, text: &str, letter: char) -> Part {
    let found = found(vocabulary, text, 0, letter);
    let token = found.into_iter().find(|(letters, _)| letters == text);
    token.unwrap().1.part.unwrap()
}

#[test]
fn every_token_of_the_files_is_loaded() {
    let vocabulary = Vocabulary::load().unwrap();
    let index = file("index.xml");
    let files = between(&index, "<tokenFile>", "</tokenFile>");
    assert_eq!(files.len(), 34);
    // Every file with words is in the index.
    let mut unused: BTreeSet<_> = FILES.iter().map(|(name, _)| *name).collect();
    let mut tokens = 0;
    let mut spellings = 0;
    for name in files {
        assert!(unused.remove(name), "{name}");
        let text = file(name);
        tokens += count(&text, "<token ");
        for token in between(&text, "<token ", "</token>") {
            // No column has the sign `>` in its text.
            let letters = token.rsplit_once('>').unwrap().1;
            spellings += 1 + count(letters, "|");
        }
    }
    let others = [
        "index.xml",
        "regexTokens.xml",
        GRAMMAR,
        SUFFIX_USES,
        SUFFIX_RULES,
        WORD_RULES,
    ];
    assert_eq!(unused, BTreeSet::from(others));
    let patterns = count(&file("regexTokens.xml"), "<regexToken ");

    assert_eq!((tokens, spellings, patterns), (4_363, 6_624, 27));
    assert_eq!(vocabulary.tokens().len(), tokens + patterns);
    assert_eq!(vocabulary.patterns().len(), patterns);
    // Two acids are in simpleCyclicGroups.xml twice, with the same columns.
    assert_eq!(vocabulary.words().entries().len(), spellings - 2);
}

#[test]
fn every_rule_of_the_files_is_loaded() {
    let vocabulary = Vocabulary::load().unwrap();
    assert_eq!(
        vocabulary.rules().list().len(),
        count(&file(GRAMMAR), "<regex ")
    );
    assert_eq!(vocabulary.rules().list().len(), 340);
    let rules = count(&file(SUFFIX_RULES), "<rule ");
    let uses = count(&file(SUFFIX_USES), "<suffix ");
    assert_eq!(vocabulary.suffix_rules().counts(), (rules, uses));
    let words = file(WORD_RULES);
    let patterns = vocabulary.word_patterns();
    assert_eq!(patterns.len(), count(&words, "<wordRule "));
    let tests: usize = patterns.iter().map(|pattern| pattern.words.len()).sum();
    assert_eq!(tests, count(&words, "<word "));
}

/// The number of tokens with each tag name, from the files and from the parts.
#[test]
fn every_kind_of_token_becomes_its_part() {
    let vocabulary = Vocabulary::load().unwrap();
    let mut written: BTreeMap<bool, usize> = BTreeMap::new();
    let mut groups = 0;
    for name in between(&file("index.xml"), "<tokenFile>", "</tokenFile>") {
        let text = file(name);
        for list in text.split("<tokenList ").skip(1) {
            let head = list.split_once("\">").unwrap().0;
            let tokens = count(list, "<token ");
            *written
                .entry(head.contains("ignoreWhenWritingXML"))
                .or_default() += tokens;
            if head.contains("tagname=\"group\"") {
                groups += tokens;
            }
        }
    }
    let tokens: Vec<_> = vocabulary.tokens().iter().collect();
    // Two of the expressions only look at a neighbour, and the 25 others give a part.
    let without = tokens.iter().filter(|token| token.part.is_none()).count();
    assert_eq!(without, written[&true] + 2);
    assert_eq!(tokens.len() - without, written[&false] + 25);
    let parts = tokens.iter().filter_map(|token| token.part.as_ref());
    assert_eq!(parts.filter(|part| part.group().is_some()).count(), groups);
}

#[test]
fn the_columns_of_a_group_become_its_fields() {
    let vocabulary = Vocabulary::load().unwrap();
    let groups = vocabulary
        .tokens()
        .iter()
        .filter_map(|token| token.part.as_ref()?.group());
    let groups: Vec<_> = groups.collect();
    let texts: Vec<_> = between(&file("index.xml"), "<tokenFile>", "</tokenFile>")
        .into_iter()
        .map(file)
        .collect();
    // Columns that only groups have.
    let columns = |name: &str| {
        let name = format!(" {name}=\"");
        texts.iter().map(|text| count(text, &name)).sum::<usize>()
    };
    let having = |test: &dyn Fn(&&&crate::tree::groups::Group) -> bool| {
        groups.iter().filter(|group| test(group)).count()
    };
    assert_eq!(having(&|g| !g.open_ends.is_empty()), columns("outIDs"));
    assert_eq!(
        having(&|g| !g.acid_sites.is_empty()),
        columns("functionalIDs")
    );
    assert_eq!(
        having(&|g| !g.suffix_sites.is_empty()),
        columns("suffixAppliesTo")
    );
    let usual = columns("suffixAppliesToByDefault");
    assert_eq!(having(&|g| !g.usual_suffix_sites.is_empty()), usual);
    let entries = columns("defaultInID") + columns("defaultInLocant");
    assert_eq!(having(&|g| g.entry.is_some()), entries);
    assert_eq!(
        having(&|g| !g.front_locants.is_empty()),
        columns("frontLocantsExpected")
    );
    let added = columns("addGroup") + columns("addBond") + columns("addHeteroAtom");
    assert_eq!(having(&|g| !g.additions.is_empty()), added);
    assert_eq!(
        having(&|g| !g.fused_labels.is_empty()),
        columns("fusedRingNumbering")
    );
    let faces = columns("alphaBetaClockWiseAtomOrdering");
    assert_eq!(having(&|g| !g.face_order.is_empty()), faces);
    let oxidation = columns("commonOxidationStatesAndMax");
    assert_eq!(having(&|g| g.oxidation.is_some()), oxidation);
    for asked in [
        GroupTrait::Joiner,
        GroupTrait::AdditiveBonds,
        GroupTrait::IminoLike,
        GroupTrait::NaturalIsMirrorImage,
    ] {
        assert_eq!(
            having(&|g| g.has(asked)),
            columns(asked.as_table()),
            "{asked:?}"
        );
    }
}

#[test]
fn tokens_say_what_their_columns_say() {
    let vocabulary = Vocabulary::load().unwrap();
    let Part::Group(benzil) = part(&vocabulary, "benzil", '¾') else {
        panic!("benzil is a group");
    };
    assert_eq!(benzil.kind, GroupKind::Ring);
    assert_eq!(benzil.structure.as_str(), "c1(ccccc1)C(=O)C(=O)c2ccccc2");
    let Labels::Listed(labels) = &benzil.labels else {
        panic!("benzil has labels");
    };
    let ortho = [Locant::from_normal("2"), Locant::from_normal("ortho")];
    assert!(labels.iter().any(|atom| *atom == ortho));

    assert_eq!(
        part(&vocabulary, "ene", 'u'),
        Part::Unsaturation(BondOrder::Double)
    );
    assert_eq!(part(&vocabulary, "n-", 'n'), Part::AlkaneShape(None));
    let sulfur = [Element::SULFUR, Element::SULFUR];
    let acetal = Part::FunctionalClass(FunctionalClass::Acetal(sulfur));
    assert_eq!(part(&vocabulary, "mercaptal", '¿'), acetal);
    let Part::Suffix(amic) = part(&vocabulary, "amic acid", 'ü') else {
        panic!("amic acid is a suffix");
    };
    assert_eq!(
        (amic.name, amic.also),
        (SuffixName::Ic, Some(SuffixName::Amide))
    );
    assert_eq!(amic.shape, SuffixShape::Terminal);
    let certainty = |text| {
        let part = part(&vocabulary, text, 'ā');
        let Part::Stereo(StereoTerm::Chiral { certainty, .. }) = part else {
            panic!("{text} is {part:?}");
        };
        certainty
    };
    assert_eq!(certainty("r"), Certainty::Absolute);
    assert_eq!(certainty("r and s"), Certainty::Racemic);
}

#[test]
fn some_tokens_bring_their_position() {
    let vocabulary = Vocabulary::load().unwrap();
    let written: usize = between(&file("index.xml"), "<tokenFile>", "</tokenFile>")
        .into_iter()
        .map(|name| count(&file(name), " locant=\""))
        .sum();
    let tokens = vocabulary.tokens().iter().filter(|t| t.locant.is_some());
    assert_eq!(tokens.count(), written);
    let (_, ane) = found(&vocabulary, "ane", 0, '¤').pop().unwrap();
    assert_eq!(ane.locant, Some(Locant::from_normal("1")));
    assert_eq!(ane.part, Some(Part::Unsaturation(BondOrder::Single)));
}

#[test]
fn additions_keep_their_place() {
    let vocabulary = Vocabulary::load().unwrap();
    let groups = vocabulary
        .tokens()
        .iter()
        .filter_map(|token| token.part.as_ref()?.group());
    let additions: Vec<_> = groups.flat_map(|group| &group.additions).collect();
    let places =
        |test: fn(&AdditionPlace) -> bool| additions.iter().filter(|a| test(&a.place)).count();
    // `addBond="2"` is there twice, and so is `locant required`.
    assert_eq!(places(|place| *place == AdditionPlace::Unstated), 2);
    assert_eq!(places(|place| *place == AdditionPlace::Required), 2);
    let alpha = Some(Locant::from_normal("alpha"));
    let labelled = additions.iter().find(|addition| addition.label == alpha);
    let labelled = labelled.unwrap();
    assert!(matches!(&labelled.what, Added::Group(group) if group.as_str() == "C"));
    let fourth = AtomPlace::Locant(Locant::from_normal("4"));
    assert_eq!(labelled.place, AdditionPlace::Usual(fourth));
    let mut faces = vocabulary
        .tokens()
        .iter()
        .filter_map(|token| token.part.as_ref()?.group());
    assert!(faces.any(|group| group.face_order.contains(&FaceAtom::UnlabelledOxygen)));
}

#[test]
fn a_suffix_has_the_rule_of_its_group() {
    let vocabulary = Vocabulary::load().unwrap();
    assert_eq!(
        vocabulary.suffix_family(GroupKind::Ring),
        SuffixFamily::Standard
    );
    let acid = vocabulary.suffix_family(GroupKind::AcidStem);
    assert_eq!(acid, SuffixFamily::Of(GroupKind::AcidStem));
    let steps = |name, subkind| vocabulary.suffix_steps(acid, name, subkind);
    let ic = steps(SuffixName::Ic, GroupSubkind::None).unwrap();
    assert!(matches!(
        ic,
        [SuffixStep::PrefixOnRing(_), SuffixStep::AddGroup(_)]
    ));
    // `yl` means something else after each kind of acid.
    let yl = |subkind| steps(SuffixName::Yl, subkind);
    assert_ne!(yl(GroupSubkind::YlForAcyl), yl(GroupSubkind::YlForYl));
    assert_eq!(yl(GroupSubkind::Ring), Err(NoSuffixRule::Subkind));
    let ol = steps(SuffixName::Itol, GroupSubkind::None);
    assert_eq!(ol, Err(NoSuffixRule::Family));
}

#[test]
fn an_expression_gives_its_longest_match() {
    let vocabulary = Vocabulary::load().unwrap();
    let cases = [
        ("2,3-dimethyl", 'l', Some("2,3-")),
        ("N,N-di", 'l', Some("N,N-")),
        ("n,n-di", 'l', None),
        // The sign `<` is a sign here, not the start of a word.
        ("N<4>-methyl", 'l', Some("N<4>-")),
        ("Bicyclo[2.2.1]hept", 'B', None),
        ("Cyclo[2.2.1]hept", 'B', Some("Cyclo[2.2.1]")),
        ("(2R,3S)-buta", 'E', Some("(2R,3S)-")),
        ("1lambda4,3-", '¡', Some("1lambda4,3-")),
        ("[2,3-b]", 'F', Some("[2,3-b]")),
        ("2H-pyran", 'e', Some("2H-")),
        ("m-xylene", 'O', Some("m-")),
        ("M-xylene", 'O', Some("M-")),
        ("P-xylene", 'O', None),
        ("OS-acid", 'ĉ', Some("OS-acid")),
    ];
    for (text, letter, expected) in cases {
        let found = found(&vocabulary, text, 0, letter).pop();
        assert_eq!(
            found.map(|(text, _)| text).as_deref(),
            expected,
            "{letter} in {text}"
        );
    }
}

#[test]
fn two_empty_tokens_look_at_their_neighbour() {
    let vocabulary = Vocabulary::load().unwrap();
    let is_there = |text, at, letter| !found(&vocabulary, text, at, letter).is_empty();
    assert!(is_there("l-ala", 0, 'Ă'));
    assert!(!is_there("al", 1, 'Ă'));
    assert!(is_there("a-l", 2, 'Ă'));
    assert!(is_there("al", 2, 'ă'));
    assert!(!is_there("al", 1, 'ă'));
    assert!(is_there("a-l", 1, 'ă'));
}

/// A word of the tables is found in any case, and OPSIN keeps its letters in lower case.
#[test]
fn words_ignore_capitals_and_expressions_do_not() {
    let vocabulary = Vocabulary::load().unwrap();
    let (text, _) = found(&vocabulary, "CHLOROethane", 0, 'x').pop().unwrap();
    assert_eq!(text, "chloro");
    let (text, _) = found(&vocabulary, "CycLO[2.2.1]", 0, 'B').pop().unwrap();
    assert_eq!(text, "CycLO[2.2.1]");
}

/// The same tokens in the same order, whatever else is allowed.
#[test]
fn tokens_come_by_symbol_then_by_length() {
    let vocabulary = Vocabulary::load().unwrap();
    let letters = ('\0'..'\u{200}').filter_map(|letter| vocabulary.symbols().get(letter));
    let all: SymbolSet = letters.collect();
    let word = Spelling::new("ylidene");
    let found = vocabulary.tokens_at(&word, 0, &all);
    assert!(found.len() > 5);
    assert!(found.is_sorted_by_key(|found| (found.symbol, found.end)));
    // Past the end only the empty tokens are left.
    let last = vocabulary.tokens_at(&word, 7, &all);
    assert!(last.iter().all(|found| found.end == 7));
    assert_ne!(last, []);
}

#[test]
fn a_wrong_table_names_the_row() {
    let read = |text| Table::read("test.xml", text);
    let first = |text| {
        let table = read(text).unwrap();
        let list = table.root();
        let row: Row<'_> = list.rows().next().unwrap();
        token(&list, &row)
    };
    let cases = [
        (
            r#"<l tagname="what"><token value="1">x</token></l>"#,
            "no part",
        ),
        (
            r#"<l tagname="hydro"><token>x</token></l>"#,
            "no column value",
        ),
        (
            r#"<l tagname="hydro"><token value="h">x</token></l>"#,
            "does not fit",
        ),
        (
            r#"<l tagname="hydro"><token value="hydro" y="">x</token></l>"#,
            "unknown column y",
        ),
    ];
    for (text, expected) in cases {
        let Err(LoadError::Table { table, reason }) = first(text) else {
            panic!("{text} was read");
        };
        assert_eq!(table, "test.xml");
        assert!(reason.contains(expected), "{reason}");
    }
    read("<l>").unwrap_err();
}
