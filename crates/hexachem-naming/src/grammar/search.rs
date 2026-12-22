//! Cuts words into tokens, to test the grammar together with the vocabulary.
//!
//! This is the search of OPSIN (`ParseRules.getParses`) without its limit on the number of
//! results. The real one belongs to the module `tokens`.

use super::cache::State;
use super::walk::{Grammar, SPARE_CACHES};
use crate::budget::Budget;
use crate::options::Limits;
use crate::reading::{Limit, Refusal};
use crate::vocabulary::Vocabulary;
use crate::vocabulary::lookup::{Match, Spelling};

/// What a word gives.
#[derive(Debug, PartialEq)]
struct Found {
    /// The texts of the tokens, for each way to cut the longest part that is a word.
    cuts: Vec<Vec<String>>,
    /// The letters after that part.
    rest: String,
    /// The letters that no token explains, even when the word before them is not complete.
    unknown: String,
}

struct Step {
    state: State,
    end: usize,
    found: Option<(usize, Match)>,
}

fn search(vocabulary: &Vocabulary, grammar: &Grammar, word: &str) -> Found {
    let mut budget = Budget::new(&Limits::default());
    try_search(vocabulary, grammar, word, &mut budget).unwrap()
}

fn try_search(
    vocabulary: &Vocabulary,
    grammar: &Grammar,
    word: &str,
    budget: &mut Budget,
) -> Result<Found, Refusal> {
    let spelling = Spelling::new(word);
    let mut walk = grammar.walk()?;
    let mut steps = vec![Step {
        state: walk.start(),
        end: 0,
        found: None,
    }];
    let mut open = vec![0];
    let mut ends = Vec::new();
    let mut longest = 0;
    let mut farthest = 0;
    while let Some(place) = open.pop() {
        let Step { state, end: at, .. } = steps[place];
        farthest = farthest.max(at);
        if walk.accepts(state) && at >= longest {
            if at > longest {
                ends.clear();
                longest = at;
            }
            ends.push(place);
        }
        for found in vocabulary.tokens_at(&spelling, at, &walk.follow(state)) {
            let state = walk.step(state, found.symbol, budget)?;
            open.push(steps.len());
            steps.push(Step {
                state: state.unwrap(),
                end: found.end,
                found: Some((place, found)),
            });
        }
    }
    let cut = |mut place: usize| {
        let mut texts = Vec::new();
        while let Some((before, found)) = &steps[place].found {
            texts.push(spelling.text(steps[*before].end, found).to_owned());
            place = *before;
        }
        texts.reverse();
        texts
    };
    Ok(Found {
        cuts: ends.into_iter().map(cut).collect(),
        rest: word.get(longest..).unwrap().to_owned(),
        unknown: word.get(farthest..).unwrap().to_owned(),
    })
}

fn load() -> (Vocabulary, Grammar) {
    let vocabulary = Vocabulary::load().unwrap();
    let grammar = Grammar::new(vocabulary.rules()).unwrap();
    (vocabulary, grammar)
}

/// The words of `TokenizerTest` and `ParserTest` of OPSIN, with the tokens that it expects.
#[test]
fn words_are_cut_as_in_the_tests_of_opsin() {
    let (vocabulary, grammar) = load();
    let cases: [(&str, &[&str]); 12] = [
        ("hexane", &["hex", "ane", ""]),
        (
            "hexachlorohexane",
            &["hex", "a", "chloro", "", "hex", "ane", ""],
        ),
        ("ethyl", &["eth", "yl", ""]),
        ("methyl", &["meth", "yl", ""]),
        ("chloride", &["chloride", ""]),
        (
            "(hexachloro)hexane",
            &["(", "hex", "a", "chloro", ")", "", "hex", "ane", ""],
        ),
        ("acetic acid", &["acet", "ic acid", ""]),
        ("Carbonyl", &["carbon", "yl", ""]),
        ("cyanide", &["cyanide", ""]),
        ("m-chlorophenyl", &["m-", "chloro", "", "phenyl", ""]),
        ("oxime", &["oxime", ""]),
        ("ethyl-benzene", &["eth", "yl", "-", "", "benzen", "e", ""]),
    ];
    for (word, expected) in cases {
        let found = search(&vocabulary, &grammar, word);
        assert_eq!(found.cuts, [expected], "{word}");
        assert_eq!(found.rest, "", "{word}");
    }
    // A missing space gives several cuts, and a later step chooses this one.
    let found = search(&vocabulary, &grammar, "ethylchloride");
    let expected = ["eth", "yl", "", "chloride", ""];
    assert!(found.cuts.iter().any(|cut| cut == &expected));
}

/// The words of `TokenizerTest` that OPSIN cannot read to their end.
#[test]
fn a_word_that_breaks_the_grammar_is_not_read_to_its_end() {
    let (vocabulary, grammar) = load();
    let cases = [
        ("hexachlorohexaneeeeeee", "eeeeee", "eeeeee"),
        ("ethyl-2H-foo|ene", "2H-foo|ene", "foo|ene"),
        ("acet|foo toluene", "acet|foo toluene", "|foo toluene"),
        ("eth", "eth", ""),
        ("yl", "yl", "yl"),
        ("methane -ethane", " -ethane", " -ethane"),
        ("", "", ""),
    ];
    for (word, rest, unknown) in cases {
        let found = search(&vocabulary, &grammar, word);
        assert_eq!((&*found.rest, &*found.unknown), (rest, unknown), "{word}");
    }
}

const NAMES: [&str; 4] = [
    "(2R,3S)-3-chloro-2-hydroxybutanoic acid",
    "N,N'-dimethyl-4H-pyrano[2,3-b]pyridine-2-carboxamide",
    "bicyclo[2.2.1]hept-2-ene",
    "alpha-D-glucopyranosyl",
];

/// The cache only saves time: a new one, a full one and one that is always thrown away give the
/// same answers, and they take the same work from the budget.
#[test]
fn the_cache_never_changes_an_answer() {
    let (vocabulary, warm) = load();
    let mut forgetful = Grammar::new(vocabulary.rules()).unwrap();
    forgetful.max_spots = 0;
    for name in NAMES {
        search(&vocabulary, &warm, name);
        search(&vocabulary, &forgetful, name);
    }
    assert_eq!(warm.spare.lock().unwrap().len(), 1);
    assert_eq!(forgetful.spare.lock().unwrap().len(), 0);
    for name in NAMES {
        let mut refused = 0;
        for max_work in (0..25).map(|step| step * 4_000) {
            let limits = Limits {
                max_work,
                ..Limits::default()
            };
            let read = |grammar| try_search(&vocabulary, grammar, name, &mut Budget::new(&limits));
            let found = read(&warm);
            refused += usize::from(found == Err(Refusal::LimitReached(Limit::Work)));
            assert_eq!(found, read(&forgetful), "{name} with {max_work}");
        }
        assert!(
            (1..25).contains(&refused),
            "{name} is refused {refused} times"
        );
    }
}

/// Two threads can read a name at the same time: each walk has its own cache, and gives it back.
#[test]
fn two_walks_do_not_disturb_each_other() {
    const fn shared<T: Send + Sync>(_: &T) {}
    let (vocabulary, grammar) = load();
    shared(&vocabulary);
    shared(&grammar);
    let expected = NAMES.map(|name| search(&vocabulary, &grammar, name));
    let walks = [(); SPARE_CACHES + 1].map(|()| grammar.walk().unwrap());
    let found = NAMES.map(|name| search(&vocabulary, &grammar, name));
    assert_eq!(found, expected);
    drop(walks);
    assert_eq!(grammar.spare.lock().unwrap().len(), SPARE_CACHES);
    let found = NAMES.map(|name| search(&vocabulary, &grammar, name));
    assert_eq!(found, expected);
}

/// Every rule is a network once, so the whole grammar stays small.
#[test]
fn a_rule_that_is_used_often_is_there_once() {
    let (_, grammar) = load();
    assert!(grammar.network.len() < 2_500);
}
