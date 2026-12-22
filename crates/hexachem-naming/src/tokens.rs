//! Finds the ways to cut a word into tokens, which the vocabulary and the grammar both accept.

use crate::budget::Budget;
use crate::grammar::Grammar;
use crate::grammar::cache::State;
use crate::grammar::walk::Walk;
use crate::reading::Refusal;
use crate::tree::word_rules::WordKind;
use crate::vocabulary::Vocabulary;
use crate::vocabulary::lookup::{Match, Spelling};
use crate::vocabulary::symbols::Symbol;
use crate::vocabulary::words::TokenId;

/// OPSIN gives up when a word has 129 cuts already and gets another one.
const MAX_CUTS: usize = 129;

/// A token at its place in a word. `ParseTokens` holds a list of them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Piece {
    pub(crate) symbol: Symbol,
    pub(crate) token: TokenId,
    /// The letters: those of the table for a word of the tables, else those of the name.
    pub(crate) text: Box<str>,
    /// What ends here: a substituent, the main part, or a functional term.
    pub(crate) ends: Option<WordKind>,
}

/// One way to cut a word. It is never empty.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Cut {
    kind: WordKind,
    pieces: Vec<Piece>,
}

impl Cut {
    /// `None` when the last token does not end a part of a word.
    pub(crate) fn new(pieces: Vec<Piece>) -> Option<Self> {
        let kind = pieces.last()?.ends?;
        Some(Self { kind, pieces })
    }

    /// What the word is. `OpsinTools.determineWordType`
    pub(crate) const fn kind(&self) -> WordKind {
        self.kind
    }

    /// The tokens of each substituent, main part and functional term.
    /// `WordTools.chunkAnnotations`
    pub(crate) fn parts(&self) -> impl Iterator<Item = &[Piece]> {
        self.pieces.split_inclusive(|piece| piece.ends.is_some())
    }

    /// The letters of all tokens.
    pub(crate) fn text(&self) -> String {
        self.pieces.iter().map(|piece| &*piece.text).collect()
    }
}

/// The ways to cut the longest start of a text that is a word. `ParseRulesResults`
#[derive(Debug)]
pub(crate) struct Cuts {
    pub(crate) ways: Vec<Cut>,
    /// The number of bytes that the ways explain, and 0 without any.
    pub(crate) read: usize,
    /// The place that a token reached, even when the word before it is not complete.
    pub(crate) farthest: usize,
}

/// Cuts the words of one name.
#[derive(Debug)]
pub(crate) struct Cutter<'name> {
    vocabulary: &'name Vocabulary,
    walk: Walk<'name>,
    pub(crate) budget: &'name mut Budget,
}

struct Step {
    state: State,
    end: usize,
    /// The place of the step before, and the token between the two.
    last: Option<(usize, Match)>,
}

impl<'name> Cutter<'name> {
    pub(crate) fn new(
        vocabulary: &'name Vocabulary,
        grammar: &'name Grammar,
        budget: &'name mut Budget,
    ) -> Result<Self, Refusal> {
        Ok(Self {
            vocabulary,
            walk: grammar.walk()?,
            budget,
        })
    }

    /// Cuts the start of a text. The order of the ways is the one of OPSIN, which follows the
    /// last token first. `ParseRules.getParses`
    pub(crate) fn cut(&mut self, text: &str) -> Result<Cuts, Refusal> {
        let spelling = Spelling::new(text);
        let mut steps = vec![Step {
            state: self.walk.start(),
            end: 0,
            last: None,
        }];
        let mut open = vec![0];
        let mut ends = Vec::new();
        let mut read = 0;
        let mut farthest = 0;
        while let Some(place) = open.pop() {
            let Some(&Step { state, end: at, .. }) = steps.get(place) else {
                continue;
            };
            farthest = farthest.max(at);
            if self.walk.accepts(state) && at >= read {
                if at > read {
                    ends.clear();
                    read = at;
                } else if ends.len() >= MAX_CUTS {
                    return Err(Refusal::Contradiction(format!(
                        "\"{text}\" can be cut into words in too many ways"
                    )));
                }
                ends.push(place);
            }
            for found in self
                .vocabulary
                .tokens_at(&spelling, at, &self.walk.follow(state))
            {
                let next = self.walk.step(state, found.symbol, self.budget)?;
                if let Some(state) = next {
                    open.push(steps.len());
                    steps.push(Step {
                        state,
                        end: found.end,
                        last: Some((place, found)),
                    });
                }
            }
        }
        let mut ways = Vec::with_capacity(ends.len());
        for end in ends {
            let way = self.way(&spelling, &steps, end)?;
            ways.push(way.ok_or_else(|| {
                Refusal::Contradiction(format!("\"{text}\" stops in the middle of a word"))
            })?);
        }
        Ok(Cuts {
            ways,
            read,
            farthest,
        })
    }

    /// The tokens up to a step.
    fn way(
        &mut self,
        spelling: &Spelling<'_>,
        steps: &[Step],
        end: usize,
    ) -> Result<Option<Cut>, Refusal> {
        let mut pieces = Vec::new();
        let mut step = steps.get(end);
        while let Some((before, found)) = step.and_then(|step| step.last.as_ref()) {
            self.budget.spend(1)?;
            step = steps.get(*before);
            let start = step.map_or(0, |step| step.end);
            pieces.push(Piece {
                symbol: found.symbol,
                token: found.token,
                text: spelling.text(start, found).into(),
                ends: self.vocabulary.symbols().ending(found.symbol),
            });
        }
        pieces.reverse();
        Ok(Cut::new(pieces))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::options::Limits;

    #[test]
    fn the_longest_word_at_the_start_is_cut() {
        let vocabulary = Vocabulary::load().unwrap();
        let grammar = Grammar::new(vocabulary.rules()).unwrap();
        let mut budget = Budget::new(&Limits::default());
        let mut cutter = Cutter::new(&vocabulary, &grammar, &mut budget).unwrap();
        let cuts = cutter.cut("Hexachlorohexane|x").unwrap();
        assert_eq!((cuts.read, cuts.farthest), (16, 16));
        let [way] = &*cuts.ways else {
            panic!("one way");
        };
        assert_eq!(way.kind(), WordKind::Full);
        assert_eq!(way.text(), "hexachlorohexane");
        let parts: Vec<Vec<_>> = way
            .parts()
            .map(|part| part.iter().map(|piece| &*piece.text).collect())
            .collect();
        assert_eq!(
            parts,
            [vec!["hex", "a", "chloro", ""], vec!["hex", "ane", ""]]
        );
        let cuts = cutter.cut("eth").unwrap();
        assert_eq!((cuts.ways.len(), cuts.read, cuts.farthest), (0, 0, 3));
    }
}
