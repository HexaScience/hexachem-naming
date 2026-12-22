//! The rules of `regexes.xml`: which kinds of token may follow each other.

use std::collections::{BTreeSet, HashMap};
use std::iter::Peekable;
use std::str::Chars;

use super::symbols::{Symbol, Symbols};
use super::tables::{GRAMMAR, Table, wrong};
use crate::reading::LoadError;

/// The rule that a whole word follows.
const WHOLE: &str = "%chemical%";

/// The place of a rule in [`Rules::list`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RuleId(usize);

impl RuleId {
    pub(crate) const fn place(self) -> usize {
        self.0
    }
}

/// What a rule accepts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Expression {
    /// One token of this kind.
    Symbol(Symbol),
    /// What another rule accepts. It stands before the one that uses it.
    Rule(RuleId),
    /// One after the other. Nothing at all when the list is empty.
    Sequence(Vec<Self>),
    /// One of them.
    Choice(Vec<Self>),
    /// The same several times.
    Repeat {
        what: Box<Self>,
        least: u8,
        /// `None` when there is no upper limit.
        most: Option<u8>,
    },
}

/// The rules in the order of the file. A rule uses only those before it.
#[derive(Debug)]
pub(crate) struct Rules {
    list: Vec<Expression>,
    whole: RuleId,
}

impl Rules {
    pub(crate) fn list(&self) -> &[Expression] {
        &self.list
    }

    /// The rule that a whole word follows.
    pub(crate) const fn whole(&self) -> RuleId {
        self.whole
    }

    /// Reads the rules, and the symbols that they speak about.
    pub(super) fn load(table: &Table) -> Result<(Self, Symbols), LoadError> {
        let mut texts = Vec::new();
        for row in table.root().rows() {
            row.only(&["name", "value"])?;
            texts.push((row.needed("name")?, row.needed("value")?));
        }
        let mut letters = BTreeSet::new();
        for (_, text) in &texts {
            for sign in Signs::new(text) {
                if let Sign::Letter(letter) = sign? {
                    letters.insert(letter);
                }
            }
        }
        let symbols = Symbols::new(letters)?;
        let mut names = HashMap::new();
        let mut list = Vec::new();
        for (name, text) in texts {
            list.push(expression(text, &names, &symbols)?);
            if names.insert(name, RuleId(list.len() - 1)).is_some() {
                return Err(wrong(GRAMMAR, format!("two rules have the name {name}")));
            }
        }
        let whole = names.get(WHOLE).copied();
        let whole = whole.ok_or_else(|| wrong(GRAMMAR, format!("no rule {WHOLE}")))?;
        Ok((Self { list, whole }, symbols))
    }
}

/// A piece of the text of a rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sign<'text> {
    Letter(char),
    /// The name with its two `%`.
    Rule(&'text str),
    Open,
    Close,
    Or,
    /// `?`, `*`, `+`, `{0,2}` or `{2,}`
    Times {
        least: u8,
        most: Option<u8>,
    },
}

/// Cuts the text of a rule into signs.
struct Signs<'text> {
    text: &'text str,
    rest: Chars<'text>,
}

impl<'text> Signs<'text> {
    fn new(text: &'text str) -> Self {
        Self {
            text,
            rest: text.chars(),
        }
    }

    fn wrong(&self) -> LoadError {
        wrong(GRAMMAR, format!("cannot read the rule {}", self.text))
    }

    /// The name of a rule, whose first `%` is taken already.
    fn name(&mut self, from: &'text str) -> Option<Sign<'text>> {
        let length = from.get(1..)?.find('%')? + 2;
        let (name, rest) = from.split_at_checked(length)?;
        self.rest = rest.chars();
        Some(Sign::Rule(name))
    }

    /// The numbers between braces, whose `{` is taken already.
    fn times(&mut self) -> Option<Sign<'text>> {
        let (range, rest) = self.rest.as_str().split_once('}')?;
        self.rest = rest.chars();
        let (least, most) = range.split_once(',')?;
        let most = if most.is_empty() {
            None
        } else {
            Some(most.parse().ok()?)
        };
        Some(Sign::Times {
            least: least.parse().ok()?,
            most,
        })
    }
}

impl<'text> Iterator for Signs<'text> {
    type Item = Result<Sign<'text>, LoadError>;

    fn next(&mut self) -> Option<Self::Item> {
        let from = self.rest.as_str();
        let times = |least, most| Some(Sign::Times { least, most });
        let sign = match self.rest.next()? {
            '%' => self.name(from),
            '{' => self.times(),
            '(' => Some(Sign::Open),
            ')' => Some(Sign::Close),
            '|' => Some(Sign::Or),
            '?' => times(0, Some(1)),
            '*' => times(0, None),
            '+' => times(1, None),
            letter => Some(Sign::Letter(letter)),
        };
        Some(sign.ok_or_else(|| self.wrong()))
    }
}

fn expression(
    text: &str,
    names: &HashMap<&str, RuleId>,
    symbols: &Symbols,
) -> Result<Expression, LoadError> {
    let signs: Vec<_> = Signs::new(text).collect::<Result<_, _>>()?;
    let mut reader = Reader {
        text,
        signs: signs.into_iter().peekable(),
        names,
        symbols,
    };
    let expression = reader.choice()?;
    if reader.signs.next().is_some() {
        return Err(reader.wrong("a bracket too many"));
    }
    Ok(expression)
}

/// Reads one rule. It calls itself for each bracket, and the brackets are those of our own table.
struct Reader<'a, 'text, I: Iterator<Item = Sign<'text>>> {
    text: &'text str,
    signs: Peekable<I>,
    names: &'a HashMap<&'a str, RuleId>,
    symbols: &'a Symbols,
}

impl<'text, I: Iterator<Item = Sign<'text>>> Reader<'_, 'text, I> {
    fn wrong(&self, reason: &str) -> LoadError {
        wrong(GRAMMAR, format!("{reason} in the rule {}", self.text))
    }

    fn choice(&mut self) -> Result<Expression, LoadError> {
        let first = self.sequence()?;
        let mut choices = vec![first];
        while self.signs.next_if_eq(&Sign::Or).is_some() {
            choices.push(self.sequence()?);
        }
        Ok(alone_or(choices, Expression::Choice))
    }

    fn sequence(&mut self) -> Result<Expression, LoadError> {
        let mut parts = Vec::new();
        while let Some(sign) = self
            .signs
            .next_if(|sign| !matches!(sign, Sign::Or | Sign::Close))
        {
            let mut part = self.one(sign)?;
            while let Some(&Sign::Times { least, most }) = self.signs.peek() {
                self.signs.next();
                part = Expression::Repeat {
                    what: Box::new(part),
                    least,
                    most,
                };
            }
            parts.push(part);
        }
        Ok(alone_or(parts, Expression::Sequence))
    }

    fn one(&mut self, sign: Sign<'text>) -> Result<Expression, LoadError> {
        match sign {
            Sign::Letter(letter) => {
                let symbol = self.symbols.get(letter).map(Expression::Symbol);
                symbol.ok_or_else(|| self.wrong("an unknown symbol"))
            }
            Sign::Rule(name) => {
                let rule = self.names.get(name).copied().map(Expression::Rule);
                rule.ok_or_else(|| self.wrong(&format!("{name} is not above its use")))
            }
            Sign::Open => {
                let inside = self.choice()?;
                if self.signs.next() == Some(Sign::Close) {
                    Ok(inside)
                } else {
                    Err(self.wrong("a bracket that does not close"))
                }
            }
            Sign::Close | Sign::Or | Sign::Times { .. } => {
                Err(self.wrong("a sign with nothing before it"))
            }
        }
    }
}

/// The only one of the list, or all of them together.
fn alone_or(mut list: Vec<Expression>, all: fn(Vec<Expression>) -> Expression) -> Expression {
    if list.len() == 1
        && let Some(only) = list.pop()
    {
        only
    } else {
        all(list)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str) -> Result<Expression, LoadError> {
        let symbols = Symbols::new("abéâû".chars().collect()).unwrap();
        expression(text, &HashMap::from([("%x%", RuleId(0))]), &symbols)
    }

    #[test]
    fn a_rule_is_read_with_its_signs() {
        let symbols = Symbols::new("abéâû".chars().collect()).unwrap();
        let [a, b] = ['a', 'b'].map(|letter| Expression::Symbol(symbols.get(letter).unwrap()));
        let twice = Expression::Repeat {
            what: Box::new(b),
            least: 2,
            most: None,
        };
        let sequence = Expression::Sequence(vec![Expression::Rule(RuleId(0)), twice]);
        let nothing = Expression::Sequence(Vec::new());
        let expected = Expression::Choice(vec![a, sequence, nothing]);
        assert_eq!(read("(a|%x%b{2,}|)"), Ok(expected));
    }

    #[test]
    fn a_wrong_rule_is_refused() {
        for text in [
            "(a", "a)", "?a", "%x", "%y%", "c", "a{2", "a{2}", "a{x,}", "a|*",
        ] {
            assert!(read(text).is_err(), "{text}");
        }
    }
}
