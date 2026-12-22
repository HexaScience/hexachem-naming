//! Brings the spelling of a name to one form.

use crate::options::Limits;
use crate::reading::{Limit, Refusal};

/// Greek letters between two dots, in lower case, as in `.alpha.`.
const BETWEEN_DOTS: [(&str, &str); 18] = [
    ("a", "alpha"),
    ("b", "beta"),
    ("g", "gamma"),
    ("d", "delta"),
    ("e", "epsilon"),
    ("l", "lambda"),
    ("x", "xi"),
    ("alpha", "alpha"),
    ("beta", "beta"),
    ("gamma", "gamma"),
    ("delta", "delta"),
    ("epsilon", "epsilon"),
    ("zeta", "zeta"),
    ("eta", "eta"),
    ("lambda", "lambda"),
    ("xi", "xi"),
    ("omega", "omega"),
    ("fwdarw", "->"),
];

/// Greek letters of HTML, in lower case, as in `&alpha;`.
const ENTITIES: [&str; 10] = [
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "lambda", "xi", "omega",
];

/// The letters behind a `$`, as in `$a`. Capitals have no meaning.
const AFTER_DOLLAR: [(char, &str); 6] = [
    ('a', "alpha"),
    ('b', "beta"),
    ('g', "gamma"),
    ('d', "delta"),
    ('e', "epsilon"),
    ('l', "lambda"),
];

/// The raised digits, each with the text for the first one behind a usual digit.
const RAISED: [(char, &str); 10] = [
    ('\u{2070}', "^0"),
    ('\u{b9}', "^1"),
    ('\u{b2}', "^2"),
    ('\u{b3}', "^3"),
    ('\u{2074}', "^4"),
    ('\u{2075}', "^5"),
    ('\u{2076}', "^6"),
    ('\u{2077}', "^7"),
    ('\u{2078}', "^8"),
    ('\u{2079}', "^9"),
];

/// What replaces the letters that are not ASCII: every letter of the first text gives the second.
/// `StringTools.getReplacementForNonAsciiChar`
const REPLACEMENTS: [(&str, &str); 87] = [
    // Greek. The German sharp s looks like a beta.
    ("\u{3b1}", "alpha"),
    ("\u{3b2}\u{df}", "beta"),
    ("\u{3b3}", "gamma"),
    ("\u{3b4}", "delta"),
    ("\u{3b5}", "epsilon"),
    ("\u{3b6}", "zeta"),
    ("\u{3b7}", "eta"),
    ("\u{3b8}", "theta"),
    ("\u{3b9}", "iota"),
    ("\u{3ba}", "kappa"),
    ("\u{3bb}", "lambda"),
    ("\u{3bc}", "mu"),
    ("\u{3bd}", "nu"),
    ("\u{3be}", "xi"),
    ("\u{3bf}", "omicron"),
    ("\u{3c0}", "pi"),
    ("\u{3c1}", "rho"),
    ("\u{3c2}", "stigma"),
    ("\u{3c3}", "sigma"),
    ("\u{3c4}", "tau"),
    ("\u{3c5}", "upsilon"),
    ("\u{3c6}", "phi"),
    ("\u{3c7}", "chi"),
    ("\u{3c8}", "psi"),
    ("\u{3c9}", "omega"),
    // Small capitals
    ("\u{1d05}", "D"),
    ("\u{29f}", "L"),
    // Signs and arrows
    ("\u{b1}", "+-"),
    ("\u{2213}", "-+"),
    ("\u{2192}\u{2794}\u{2799}\u{279c}", "->"),
    // Two letters in one
    ("\u{c6}", "AE"),
    ("\u{e6}", "ae"),
    ("\u{152}", "OE"),
    ("\u{153}", "oe"),
    ("\u{132}", "IJ"),
    ("\u{133}", "ij"),
    ("\u{1d6b}", "ue"),
    ("\u{fb00}", "ff"),
    ("\u{fb01}", "fi"),
    ("\u{fb02}", "fl"),
    ("\u{fb03}", "ffi"),
    ("\u{fb04}", "ffl"),
    ("\u{fb06}", "st"),
    // Letters with an accent
    ("\u{e0}\u{e1}\u{e2}\u{e3}\u{e4}\u{e5}", "a"),
    ("\u{c0}\u{c1}\u{c2}\u{c3}\u{c4}\u{c5}", "A"),
    ("\u{e7}", "c"),
    ("\u{c7}", "C"),
    ("\u{e8}\u{e9}\u{ea}\u{eb}\u{115}\u{117}", "e"),
    ("\u{c8}\u{c9}\u{ca}\u{cb}\u{114}\u{116}", "E"),
    ("\u{ec}\u{ed}\u{ee}\u{ef}", "i"),
    ("\u{cc}\u{cd}\u{ce}\u{cf}", "I"),
    ("\u{f2}\u{f3}\u{f4}\u{f5}\u{f6}", "o"),
    ("\u{d2}\u{d3}\u{d4}\u{d5}\u{d6}", "O"),
    ("\u{f9}\u{fa}\u{fb}\u{fc}", "u"),
    ("\u{d9}\u{da}\u{db}\u{dc}", "U"),
    ("\u{fd}", "y"),
    ("\u{dd}", "Y"),
    // Raised and lowered digits
    ("\u{2070}\u{2080}", "0"),
    ("\u{b9}\u{2081}", "1"),
    ("\u{b2}\u{2082}", "2"),
    ("\u{b3}\u{2083}", "3"),
    ("\u{2074}\u{2084}", "4"),
    ("\u{2075}\u{2085}", "5"),
    ("\u{2076}\u{2086}", "6"),
    ("\u{2077}\u{2087}", "7"),
    ("\u{2078}\u{2088}", "8"),
    ("\u{2079}\u{2089}", "9"),
    // Quotation marks, primes and accents that stand alone
    (
        "\u{2018}\u{2019}\u{201b}\u{2bc}\u{2032}\u{2b9}\u{2035}\u{b4}\u{2ca}\u{301}",
        "'",
    ),
    (
        "\u{201c}\u{201d}\u{2033}\u{2ba}\u{2036}\u{2dd}\u{30b}",
        "''",
    ),
    ("\u{2034}\u{2037}", "'''"),
    ("\u{2057}", "''''"),
    // Dashes and the minus sign. The em dash has a rule of its own.
    ("\u{2010}\u{2011}\u{2012}\u{2013}\u{2015}\u{2212}", "-"),
    ("\u{2dc}\u{223c}\u{301c}", "~"),
    // Signs of East Asian texts
    ("\u{ff0c}", ","),
    ("\u{ff1a}", ":"),
    ("\u{ff1b}", ";"),
    ("\u{ff08}", "("),
    ("\u{ff09}", ")"),
    ("\u{ff3b}\u{3010}", "["),
    ("\u{ff3d}\u{3011}", "]"),
    ("\u{ff5b}", "{"),
    ("\u{ff5d}", "}"),
    // Spaces
    ("\u{2000}\u{2001}\u{2002}\u{2003}\u{2004}\u{2005}", " "),
    ("\u{2006}\u{2007}\u{2008}\u{2009}\u{200a}\u{202f}", " "),
    ("\u{205f}\u{a0}\u{3000}", " "),
    // Signs that nobody sees: the soft hyphen, the joiners and the mark of byte order
    ("\u{ad}\u{200b}", ""),
    ("\u{200d}\u{feff}", ""),
];

const EM_DASH: char = '\u{2014}';

/// Checks the length and brings the name to the form that the tables use. The result is ASCII.
///
/// Refused at the first letter that has no meaning in a name. `PreProcessor.preProcess`
pub(crate) fn prepare(name: &str, limits: &Limits) -> Result<String, Refusal> {
    if name.len() > limits.max_bytes {
        return Err(Refusal::LimitReached(Limit::Length));
    }
    if !name.contains(char::is_alphanumeric) {
        return Err(Refusal::Empty);
    }
    let name = name.trim_matches(|letter: char| letter <= ' ' || letter.is_whitespace());
    to_ascii(&replace_sequences(name))
}

/// Replaces what takes several letters. `PreProcessor.performMultiCharacterReplacements`
fn replace_sequences(name: &str) -> String {
    let mut text = String::with_capacity(name.len());
    let mut before = None;
    let mut rest = name;
    while let Some(letter) = rest.chars().next() {
        let (by, length) = sequence(rest, letter, before).unwrap_or_default();
        let length = if length == 0 {
            text.push(letter);
            letter.len_utf8()
        } else {
            text.push_str(by);
            length
        };
        let (read, after) = rest.split_at_checked(length).unwrap_or((rest, ""));
        before = read.chars().next_back();
        rest = after;
    }
    text
}

/// What replaces the letters at the start of `rest`, and how many bytes they are. `None` when
/// they stay.
fn sequence(rest: &str, letter: char, before: Option<char>) -> Option<(&'static str, usize)> {
    let raised = |letter| RAISED.iter().find(|(digit, _)| *digit == letter);
    match letter {
        '$' => {
            let behind = rest.chars().nth(1)?;
            let (_, by) = AFTER_DOLLAR.iter().find(|(known, _)| *known == behind)?;
            Some((by, 2))
        }
        '.' => {
            let text = enclosed(rest, '.')?;
            let known = |(written, _): &&(&str, &str)| text.eq_ignore_ascii_case(written);
            let (_, by) = BETWEEN_DOTS.iter().find(known)?;
            Some((by, text.len() + 2))
        }
        '&' => {
            let text = enclosed(rest, ';')?;
            let mut entities = ENTITIES.iter();
            let by = entities.find(|known| text.eq_ignore_ascii_case(known))?;
            Some((by, text.len() + 2))
        }
        '<' if starts(rest, "<sup>") => Some(("^", 5)),
        '<' if starts(rest, "</sup>") => Some(("", 6)),
        // The British spelling
        's' | 'S' if starts(rest, "sulph") => Some(("sulf", 5)),
        // `1` with a raised 4 is `1^4`. A raised digit that starts a number is a mass, as in a
        // raised 2 before `H`.
        _ => {
            let (_, by) = raised(letter)?;
            let before = before?;
            if raised(before).is_some() {
                Some((by.trim_start_matches('^'), letter.len_utf8()))
            } else {
                before.is_ascii_digit().then_some((*by, letter.len_utf8()))
            }
        }
    }
}

/// The text between the first letter and `end`, which has to be near.
fn enclosed(rest: &str, end: char) -> Option<&str> {
    // The longest known word has seven letters.
    let (at, _) = rest
        .char_indices()
        .skip(1)
        .take(8)
        .find(|(_, letter)| *letter == end)?;
    rest.get(1..at)
}

fn starts(text: &str, start: &str) -> bool {
    let found = text.get(..start.len());
    found.is_some_and(|found| found.eq_ignore_ascii_case(start))
}

/// Replaces the letters that are not ASCII, and writes each gap as one space.
/// `StringTools.convertNonAsciiAndNormaliseRepresentation`
fn to_ascii(name: &str) -> Result<String, Refusal> {
    let mut text = String::with_capacity(name.len());
    let space = |text: &mut String| {
        if !text.ends_with(' ') {
            text.push(' ');
        }
    };
    for (at, letter) in name.char_indices() {
        match letter {
            '\t' | '\n' | '\u{b}' | '\u{c}' | '\r' | ' ' => space(&mut text),
            '`' => text.push('\''),
            '"' => text.push_str("''"),
            // It separates the components of an adduct.
            EM_DASH if at + letter.len_utf8() < name.len() => {
                space(&mut text);
                text.push_str("- ");
            }
            EM_DASH => text.push('-'),
            '\0'..' ' => {}
            _ if letter.is_ascii() => text.push(letter),
            _ => {
                let mut known = REPLACEMENTS.iter();
                match known.find(|(letters, _)| letters.contains(letter)) {
                    Some((_, " ")) => space(&mut text),
                    Some((_, by)) => text.push_str(by),
                    None => {
                        let rest = name.get(at..).unwrap_or_default().to_owned();
                        return Err(Refusal::Unknown { rest });
                    }
                }
            }
        }
    }
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[track_caller]
    fn gives(cases: &[(&str, &str)]) {
        for (name, expected) in cases {
            let text = prepare(name, &Limits::default());
            assert_eq!(text.as_deref(), Ok(*expected), "{name:?}");
        }
    }

    /// `PreProcessorTest`: the tests of Greek letters.
    #[test]
    fn greek_letters_become_words() {
        gives(&[
            ("$a-bromo", "alpha-bromo"),
            ("$b-bromo", "beta-bromo"),
            ("$g-bromo", "gamma-bromo"),
            ("$d-bromo", "delta-bromo"),
            ("$e-bromo", "epsilon-bromo"),
            ("$l-bromo", "lambda-bromo"),
            ("$A-bromo", "$A-bromo"),
            ("\u{3b1}-bromo", "alpha-bromo"),
            (".alpha.-methyl-toluene", "alpha-methyl-toluene"),
            (".alpha..beta..eta.", "alphabetaeta"),
            ("(1.fwdarw.4)", "(1->4)"),
            (".epsilon.-a", "epsilon-a"),
            ("a.epsilonn.", "a.epsilonn."),
            ("&alpha;-methyl-toluene", "alpha-methyl-toluene"),
            ("&BETA;-methyl-styrene", "beta-methyl-styrene"),
        ]);
    }

    /// `PreProcessorTest.testPreProcessConvertsSulphToSulf`
    #[test]
    fn the_british_spelling_is_known() {
        gives(&[("sulphur dioxide", "sulfur dioxide"), ("Sulphur", "sulfur")]);
    }

    /// `PreProcessorTest.testSuperscriptDigits` and `testHtmlSuperscripts`
    #[test]
    fn raised_digits_follow_a_sign() {
        gives(&[
            ("1\u{2074}-ol", "1^4-ol"),
            ("4\u{b9}\u{2070},5\u{b2}-diol", "4^10,5^2-diol"),
            ("3\u{b9}-yl", "3^1-yl"),
            ("\u{b2}H", "2H"),
            ("1<sup>4</sup>-ol", "1^4-ol"),
            ("1<SUP>4</SUP>-ol", "1^4-ol"),
        ]);
    }

    /// `PreProcessorTest`: the tests of dashes and spaces.
    #[test]
    fn dashes_and_spaces_have_one_form() {
        for dash in [
            "\u{2014}",
            " \u{2014}",
            "\u{2014} ",
            " \u{2014} ",
            " \t\u{2014}\u{a0} ",
        ] {
            let name = format!("benzene{dash}2-aminopyridine");
            gives(&[(&name, "benzene - 2-aminopyridine")]);
        }
        gives(&[
            (
                "sodium  \t\n\u{b}\u{c}\r \u{a0}\u{3000}chloride",
                "sodium chloride",
            ),
            ("sodium \u{ad} chloride", "sodium chloride"),
            ("ethyl\u{2014}", "ethyl-"),
            ("ethyl\u{2014} \t", "ethyl-"),
            ("\u{a0}ethane\u{a0}", "ethane"),
        ]);
        assert_eq!(to_ascii("\t \u{a0}").as_deref(), Ok(" "));
        for dash in "\u{2010}\u{2011}\u{2012}\u{2013}\u{2015}\u{2212}".chars() {
            gives(&[(&format!("2{dash}methylpyridine"), "2-methylpyridine")]);
        }
    }

    #[test]
    fn a_letter_without_a_meaning_is_refused() {
        let refused = prepare("eth\u{4e00}ane", &Limits::default());
        let rest = "\u{4e00}ane".to_owned();
        assert_eq!(refused, Err(Refusal::Unknown { rest }));
        let known = REPLACEMENTS.iter().flat_map(|(letters, _)| letters.chars());
        let mut known: Vec<_> = known.collect();
        let count = known.len();
        known.sort_unstable();
        known.dedup();
        assert_eq!(known.len(), count, "a letter is there twice");
        assert!(REPLACEMENTS.iter().all(|(_, by)| by.is_ascii()));
    }
}
