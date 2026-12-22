//! The tables together, and the questions to them.

use super::parts::{Token, token, token_of_pattern};
use super::patterns::{Macros, Pattern};
use super::rules::Rules;
use super::suffix_rules::{NoSuffixRule, SuffixFamily, SuffixRules, SuffixStep};
use super::symbols::{Symbol, SymbolSet, Symbols};
use super::tables::{EXPRESSIONS, GRAMMAR, INDEX, Row, Table};
use super::word_rules::{self, WordPattern};
use super::words::{Entry, TokenId, Words};
use crate::reading::LoadError;
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::suffix_names::SuffixName;

/// Every table of the crate, ready to use. It never changes after loading.
#[derive(Debug)]
pub(crate) struct Vocabulary {
    symbols: Symbols,
    rules: Rules,
    tokens: Vec<Token>,
    words: Words,
    /// The expressions in the order of their symbols, each with its token.
    patterns: Vec<(Symbol, Pattern, TokenId)>,
    suffix_rules: SuffixRules,
    word_patterns: Vec<WordPattern>,
}

/// A word in the two spellings that the tables need.
///
/// The words of the tables are compared in lower case. The expressions see the letters of the
/// name, because `S` and `s` are different positions.
#[derive(Debug)]
pub(crate) struct Spelling<'name> {
    written: &'name str,
    lower: String,
}

impl<'name> Spelling<'name> {
    pub(crate) fn new(written: &'name str) -> Self {
        Self {
            written,
            lower: written.to_ascii_lowercase(),
        }
    }

    /// The letters of a token that starts at `start`: those of the table for a word, those of the
    /// name for an expression, as in OPSIN.
    pub(crate) fn text(&self, start: usize, found: &Match) -> &str {
        let text = if found.is_word {
            &self.lower
        } else {
            self.written
        };
        // Every token is ASCII, so it starts and ends at a letter.
        text.get(start..found.end).unwrap_or_default()
    }
}

/// A token that a word may have at some place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Match {
    pub(crate) symbol: Symbol,
    /// The place after the last letter. An empty token ends where it starts.
    pub(crate) end: usize,
    pub(crate) token: TokenId,
    /// Whether the letters of the token are in the tables. An expression gave the others.
    is_word: bool,
}

impl Vocabulary {
    /// Reads every table.
    pub(crate) fn load() -> Result<Self, LoadError> {
        let (rules, symbols) = Rules::load(&Table::open(GRAMMAR)?)?;
        let mut lists = Lists {
            symbols: &symbols,
            tokens: Vec::new(),
            entries: Vec::new(),
        };
        for file in Table::open(INDEX)?.root().rows() {
            lists.read_file(&Table::open(file.text())?)?;
        }
        let patterns = lists.read_patterns(&Table::open(EXPRESSIONS)?)?;
        let Lists {
            mut tokens,
            entries,
            ..
        } = lists;
        tokens.shrink_to_fit();
        Ok(Self {
            words: Words::new(entries),
            tokens,
            patterns,
            suffix_rules: SuffixRules::load()?,
            word_patterns: word_rules::load()?,
            rules,
            symbols,
        })
    }

    pub(crate) const fn symbols(&self) -> &Symbols {
        &self.symbols
    }

    /// The rules that [`crate::grammar::Grammar`] is made of.
    pub(crate) const fn rules(&self) -> &Rules {
        &self.rules
    }

    /// The tokens of the kinds `allowed` that start at the byte `at` of a word.
    ///
    /// The order is the one in which OPSIN tries them (`ParseRules.getParses`): by symbol, then
    /// the words of the tables with the shortest first, then the expression. An expression gives
    /// its longest match only. OPSIN puts them on a stack, so it follows the last one first.
    pub(crate) fn tokens_at(
        &self,
        word: &Spelling<'_>,
        at: usize,
        allowed: &SymbolSet,
    ) -> Vec<Match> {
        let rest = word.lower.as_bytes().get(at..).unwrap_or_default();
        let words = self.words.starting(rest);
        let before = at
            .checked_sub(1)
            .and_then(|at| word.lower.as_bytes().get(at));
        let is_inside = before.is_some_and(u8::is_ascii_alphabetic);
        let words = words.filter(|entry| {
            allowed.contains(entry.symbol) && !(is_inside && starts_with_series(&entry.text))
        });
        let mut found: Vec<_> = words
            .map(|entry| Match {
                symbol: entry.symbol,
                end: at + entry.text.len(),
                token: entry.token,
                is_word: true,
            })
            .collect();
        for (symbol, pattern, token) in &self.patterns {
            if !allowed.contains(*symbol) {
                continue;
            }
            let Some(end) = pattern.end(word.written, at) else {
                continue;
            };
            // OPSIN looks for the token by its letters, so a word of the tables goes first even
            // when the expression found it.
            let text = word.written.get(at..end).unwrap_or_default();
            found.push(Match {
                symbol: *symbol,
                end,
                token: self.words.exactly(text, *symbol).unwrap_or(*token),
                is_word: false,
            });
        }
        // The sort keeps the order of equals.
        found.sort_by_key(|found| found.symbol);
        found
    }

    /// What a token is.
    pub(crate) fn token(&self, id: TokenId) -> &Token {
        /// The number of another vocabulary finds a token without a meaning.
        static NOTHING: Token = Token {
            part: None,
            locant: None,
        };
        self.tokens.get(id.0).unwrap_or(&NOTHING)
    }

    /// The patterns of words, in the order in which they are tried.
    pub(crate) fn word_patterns(&self) -> &[WordPattern] {
        &self.word_patterns
    }

    /// The family whose rules hold for the suffixes of a group.
    /// `SuffixRules.isGroupTypeWithSpecificSuffixRules`
    pub(crate) fn suffix_family(&self, kind: GroupKind) -> SuffixFamily {
        self.suffix_rules.family(kind)
    }

    /// What a suffix does to a group, in order. `SuffixRules.getSuffixRuleTags`
    pub(crate) fn suffix_steps(
        &self,
        family: SuffixFamily,
        name: SuffixName,
        subkind: GroupSubkind,
    ) -> Result<&[SuffixStep], NoSuffixRule> {
        self.suffix_rules.steps(family, name, subkind)
    }

    /// Every token: those of the lists in the order of the files, then those of the expressions.
    #[cfg(test)]
    pub(super) fn tokens(&self) -> &[Token] {
        &self.tokens
    }

    /// The tokens of the lists, each with its spellings.
    #[cfg(test)]
    pub(crate) fn spellings(&self) -> Vec<(&Token, Vec<&str>)> {
        let mut all: Vec<_> = self.tokens.iter().map(|token| (token, vec![])).collect();
        for entry in self.words.entries() {
            all[entry.token.0].1.push(entry.text.as_ref());
        }
        all
    }

    #[cfg(test)]
    pub(super) fn words(&self) -> &Words {
        &self.words
    }

    #[cfg(test)]
    pub(super) fn patterns(&self) -> &[(Symbol, Pattern, TokenId)] {
        &self.patterns
    }

    #[cfg(test)]
    pub(super) const fn suffix_rules(&self) -> &SuffixRules {
        &self.suffix_rules
    }
}

/// Whether a word of the tables starts with the `L` or `D` of a configuration, as `l-malic` does.
///
/// Directly behind a letter there is none: `2-methoxyl-malic acid` is `methoxyl` and `malic`. The
/// grammar says so for the other words with a `L` or `D` (`notPrecededByLetter`).
fn starts_with_series(text: &str) -> bool {
    let after = text
        .strip_prefix("dl")
        .or_else(|| text.strip_prefix(['d', 'l']));
    after.is_some_and(|after| after.starts_with(['-', '(', ',']))
}

/// The tokens while the files are read.
struct Lists<'load> {
    symbols: &'load Symbols,
    tokens: Vec<Token>,
    entries: Vec<Entry>,
}

impl Lists<'_> {
    fn add(&mut self, token: Token) -> TokenId {
        self.tokens.push(token);
        TokenId(self.tokens.len() - 1)
    }

    /// The symbol of a list of tokens or of an expression.
    fn symbol(&self, row: &Row<'_>) -> Result<Symbol, LoadError> {
        row.needed_typed("symbol", |text| {
            let mut letters = text.chars();
            let letter = letters.next()?;
            let symbol = self.symbols.get(letter)?;
            letters.next().is_none().then_some(symbol)
        })
    }

    /// Reads a file that holds one list or several.
    fn read_file(&mut self, table: &Table) -> Result<(), LoadError> {
        let root = table.root();
        if root.kind() == "tokenList" {
            return self.read_list(&root);
        }
        for list in root.rows() {
            self.read_list(&list)?;
        }
        Ok(())
    }

    fn read_list(&mut self, list: &Row<'_>) -> Result<(), LoadError> {
        list.only(&[
            "tagname",
            "symbol",
            "type",
            "subType",
            "ignoreWhenWritingXML",
        ])?;
        let symbol = self.symbol(list)?;
        for row in list.rows() {
            let token = token(list, &row)?;
            let token = self.add(token);
            for text in spellings(&row)? {
                self.entries.push(Entry {
                    text: text.into(),
                    symbol,
                    token,
                });
            }
        }
        Ok(())
    }

    fn read_patterns(
        &mut self,
        table: &Table,
    ) -> Result<Vec<(Symbol, Pattern, TokenId)>, LoadError> {
        let mut macros = Macros::default();
        let mut patterns: Vec<(Symbol, Pattern, TokenId)> = Vec::new();
        for row in table.root().rows() {
            let expression = macros.replace(&row)?;
            if row.kind() == "regex" {
                row.only(&["name", "regex"])?;
                macros.insert(row.needed("name")?, expression);
                continue;
            }
            row.only(&[
                "regex",
                "symbol",
                "tagname",
                "type",
                "subType",
                "value",
                "determinise",
                "ignoreWhenWritingXML",
            ])?;
            let symbol = self.symbol(&row)?;
            if patterns.iter().any(|(known, ..)| *known == symbol) {
                return Err(row.wrong("a second expression for this symbol"));
            }
            let token = self.add(token_of_pattern(&row)?);
            patterns.push((symbol, Pattern::new(&row, &expression)?, token));
        }
        patterns.sort_by_key(|(symbol, ..)| *symbol);
        Ok(patterns)
    }
}

/// The spellings of a token, which `|` separates. A `\` takes the meaning of the next sign away.
fn spellings(row: &Row<'_>) -> Result<Vec<String>, LoadError> {
    let mut texts = vec![];
    let mut text = String::new();
    let mut signs = row.text().chars();
    while let Some(sign) = signs.next() {
        match sign {
            '|' => texts.push(std::mem::take(&mut text)),
            '\\' => text.push(signs.next().ok_or_else(|| row.wrong("a \\ at the end"))?),
            _ => text.push(sign),
        }
    }
    texts.push(text);
    // The search compares lower case letters, byte by byte.
    if texts
        .iter()
        .any(|text| !text.is_ascii() || text.contains(|sign: char| sign.is_ascii_uppercase()))
    {
        return Err(row.wrong("a letter that no name can match"));
    }
    Ok(texts)
}
