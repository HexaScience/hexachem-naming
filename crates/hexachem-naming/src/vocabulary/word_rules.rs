//! The patterns that say which words go together, such as the two words of an ester.

use super::tables::{Row, Table, WORD_RULES};
use crate::reading::LoadError;
use crate::tree::functions::{FunctionalClass, FunctionalGroupKind};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::table_enum::TableValue as _;
use crate::tree::word_rules::{WordKind, WordRule};

/// Words that belong together. The patterns are tried in the order of the table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct WordPattern {
    pub(crate) rule: WordRule,
    /// What the words are together.
    pub(crate) gives: WordKind,
    pub(crate) words: Vec<WordTest>,
}

/// What a word has to be. Every test that is not `None` has to hold.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct WordTest {
    pub(crate) kind: WordKind,
    /// The whole word, in lower case.
    pub(crate) text: Option<Box<str>>,
    /// What the last part of the word is, apart from closing brackets.
    pub(crate) function: Option<FunctionTest>,
    /// The end of the group before the brackets.
    pub(crate) role: Option<WordRole>,
    /// The letters of the word.
    pub(crate) letters: Option<WordLetters>,
    /// The last group of the word.
    pub(crate) group_kind: Option<GroupKind>,
    /// The last group of the word.
    pub(crate) group_subkind: Option<GroupSubkind>,
}

/// The kind of a functional term.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FunctionTest {
    /// `acetal` and the like. The subtype `acetalLike`.
    Acetal,
    /// `glycol` and the like. The subtype `glycolOrHalohydrin`.
    Glycol,
    Group(FunctionalGroupKind),
}

impl FunctionTest {
    pub(crate) fn accepts(self, part: &Part) -> bool {
        match (self, part) {
            (Self::Acetal, Part::FunctionalClass(FunctionalClass::Acetal(_)))
            | (Self::Glycol, Part::FunctionalClass(FunctionalClass::Glycol(_))) => true,
            (Self::Group(kind), Part::FunctionalGroup(group)) => group.kind == kind,
            _ => false,
        }
    }
}

/// What a word does in an ester or with an acid. The column `endsWith`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WordRole {
    /// `acid`
    Acid,
    /// It ends like `-ate`, `-ite` or `-amide`. The value `ateGroup`.
    Ate,
}

/// The letters that a word has. The tables write an expression in the column `endsWithRegex`, and
/// there are only these seven. Capitals do not matter, and closing brackets may follow all but the
/// last two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum WordLetters {
    /// The end `-triyl`, `-tetrayl` and so on, up to ten.
    TriylOrMore,
    /// The same from `-diyl` on.
    DiylOrMore,
    /// The end `-diyl` or `-ylene`.
    DiylOrYlene,
    /// The end `-amide`.
    Amide,
    /// The end `-ol`, or one of the [`PHENOLS`] without it.
    Ol,
    /// Another end than `-ic` and `-ous`.
    NotIcOrOus,
    /// The whole word is `diacetic acid` or `diacetate`, and may start with `N,N-`.
    Diacetate,
}

/// The ends of [`WordLetters::TriylOrMore`].
const TRIYL_OR_MORE: [&str; 8] = [
    "triyl", "tetrayl", "pentayl", "hexayl", "heptayl", "octayl", "nonayl", "decayl",
];

/// Phenols that do not end in `-ol`. OPSIN reads `hydroquinone diacetate` as three compounds, and
/// nothing in them makes a salt.
const PHENOLS: [&str; 3] = ["hydroquinone", "hydroquinon", "vanillin"];

impl WordLetters {
    fn from_table(text: &str) -> Option<Self> {
        Some(match text {
            r"(triyl|tetrayl|pentayl|hexayl|heptayl|octayl|nonayl|decayl)[\]\)\}]*" => {
                Self::TriylOrMore
            }
            r"(diyl|triyl|tetrayl|pentayl|hexayl|heptayl|octayl|nonayl|decayl)[\]\)\}]*" => {
                Self::DiylOrMore
            }
            r"(diyl|ylen[e]?)[\]\)\}]*" => Self::DiylOrYlene,
            r"amid[e]?[\]\)\}]*" => Self::Amide,
            r"ol[\]\)\}]*" => Self::Ol,
            "(?<!ic|ous)" => Self::NotIcOrOus,
            "^(N,N-)?diacet(ic[ ]?acid|at[e]?)" => Self::Diacetate,
            _ => return None,
        })
    }

    pub(crate) fn accept(self, word: &str) -> bool {
        let word = word.to_ascii_lowercase();
        let open = word.trim_end_matches([']', ')', '}']);
        let ends = |ends: &[&str]| ends.iter().any(|end| open.ends_with(end));
        match self {
            Self::TriylOrMore => ends(&TRIYL_OR_MORE),
            Self::DiylOrMore => ends(&["diyl"]) || ends(&TRIYL_OR_MORE),
            Self::DiylOrYlene => ends(&["diyl", "ylen", "ylene"]),
            Self::Amide => ends(&["amid", "amide"]),
            Self::Ol => ends(&["ol"]) || ends(&PHENOLS),
            Self::NotIcOrOus => !(word.ends_with("ic") || word.ends_with("ous")),
            Self::Diacetate => {
                let acid = word.strip_prefix("n,n-").unwrap_or(&word);
                let ends = ["ic acid", "icacid", "at", "ate"];
                acid.strip_prefix("diacet")
                    .is_some_and(|end| ends.contains(&end))
            }
        }
    }
}

pub(super) fn load() -> Result<Vec<WordPattern>, LoadError> {
    let table = Table::open(WORD_RULES)?;
    let patterns = table.root().rows().map(|row| {
        row.only(&["name", "type"])?;
        Ok(WordPattern {
            rule: row.needed_typed("name", WordRule::from_table)?,
            gives: row.needed_typed("type", WordKind::from_table)?,
            words: row
                .rows()
                .map(|word| test(&word))
                .collect::<Result<_, _>>()?,
        })
    });
    patterns.collect()
}

fn test(row: &Row<'_>) -> Result<WordTest, LoadError> {
    row.only(&[
        "type",
        "value",
        "functionalGroupType",
        "functionalGroupSubType",
        "endsWith",
        "endsWithRegex",
        "endsWithGroupType",
        "endsWithGroupSubType",
    ])?;
    let function = match row.column("functionalGroupType") {
        Some("functionalClass") => {
            Some(
                row.needed_typed("functionalGroupSubType", |text| match text {
                    "acetalLike" => Some(FunctionTest::Acetal),
                    "glycolOrHalohydrin" => Some(FunctionTest::Glycol),
                    _ => FunctionalGroupKind::from_table(text).map(FunctionTest::Group),
                })?,
            )
        }
        _ if row.column("functionalGroupSubType").is_some() => {
            return Err(row.wrong("a subtype without the type functionalClass"));
        }
        _ => row
            .typed("functionalGroupType", FunctionalGroupKind::from_table)?
            .map(FunctionTest::Group),
    };
    Ok(WordTest {
        kind: row.needed_typed("type", WordKind::from_table)?,
        text: row.column("value").map(Into::into),
        function,
        role: row.typed("endsWith", |text| match text {
            "acid" => Some(WordRole::Acid),
            "ateGroup" => Some(WordRole::Ate),
            _ => None,
        })?,
        letters: row.typed("endsWithRegex", WordLetters::from_table)?,
        group_kind: row.typed("endsWithGroupType", GroupKind::from_table)?,
        group_subkind: row.typed("endsWithGroupSubType", GroupSubkind::from_table)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_letters_of_a_word_decide() {
        let cases = [
            (WordLetters::TriylOrMore, "propane-1,2,3-triyl)]", true),
            (WordLetters::TriylOrMore, "ethane-1,2-diyl", false),
            (WordLetters::DiylOrMore, "Ethane-1,2-DIYL", true),
            (WordLetters::DiylOrYlene, "ethylen)", true),
            (WordLetters::DiylOrYlene, "ethyl", false),
            (WordLetters::Amide, "amide}", true),
            (WordLetters::Ol, "ethanol", true),
            (WordLetters::Ol, "ethanoli", false),
            (WordLetters::Ol, "hydroquinone", true),
            (WordLetters::Ol, "hydroquinon", true),
            (WordLetters::Ol, "Vanillin", true),
            (WordLetters::Ol, "quinone", false),
            (WordLetters::NotIcOrOus, "ferric", false),
            (WordLetters::NotIcOrOus, "ferrOUS", false),
            (WordLetters::NotIcOrOus, "ferric)", true),
            (WordLetters::Diacetate, "N,N-diacetic acid", true),
            (WordLetters::Diacetate, "diacetat", true),
            (WordLetters::Diacetate, "diaceticacid", true),
            (WordLetters::Diacetate, "1,2-diacetate", false),
            (WordLetters::Diacetate, "diacetate)", false),
        ];
        for (letters, word, expected) in cases {
            assert_eq!(letters.accept(word), expected, "{letters:?} {word}");
        }
    }
}
