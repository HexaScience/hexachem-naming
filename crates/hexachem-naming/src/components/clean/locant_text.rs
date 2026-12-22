//! The many spellings of a position, and the one that the rest of the crate compares.

use super::look::contradiction;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// The signs that open a superscript.
const OPENING: [char; 7] = ['^', '[', '(', '{', '~', '*', '<'];
/// The signs that close one, beside those that also open one.
const CLOSING: [char; 4] = [']', ')', '}', '>'];
/// `eta` stands behind the longer words that end with it.
const GREEK: [&str; 8] = [
    "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "omega",
];

/// The text without the hyphen that joins it to the next part. `StringTools.removeDashIfPresent`
pub(super) fn without_dash(text: &str) -> &str {
    text.strip_suffix('-').unwrap_or(text)
}

/// Cuts at the commas outside of brackets: `1,2(1H,2H)` gives two.
/// `ComponentGenerator.splitIntoIndividualLocants`
pub(super) fn split_positions(text: &str) -> Vec<&str> {
    let mut is_inside = false;
    let at_comma = |letter: char| {
        if matches!(letter, '(' | '[' | '{') {
            is_inside = true;
        } else if matches!(letter, ')' | ']' | '}') {
            is_inside = false;
        }
        letter == ',' && !is_inside
    };
    text.split(at_comma).collect()
}

/// Reads one position: `3-N`, `N^3` and `N(3)` are all `N3`, and `2'a` is `2a'`.
/// `ComponentGenerator.standardizeLocantVariants`
pub(super) fn position(written: &str) -> Result<Locant, Refusal> {
    if written.is_empty() {
        return Err(contradiction("a position is missing"));
    }
    let mut text = element_first(written);
    if text.starts_with(|first: char| first.is_ascii_alphabetic()) {
        text = small_greek(&without_superscript(&text, written)?);
    }
    Ok(Locant::from_normal(&small_letter(&primes_last(&text))))
}

/// The positions of `9H` or `2H,7H`. `None` for any other text.
pub(super) fn hydrogen_places(text: &str) -> Option<Vec<Locant>> {
    let place = |one: &str| {
        let place = position(one.strip_suffix(['H', 'h'])?).ok()?;
        place.is_numeric().then_some(place)
    };
    text.split(',').map(place).collect()
}

/// `3-N` is the newer spelling of `N3`.
fn element_first(text: &str) -> String {
    if let Some((number, symbol)) = text.split_once('-') {
        let number = primes_last(number);
        let is_symbol = Locant::from_normal(symbol).is_element()
            && Element::from_symbol(symbol.trim_end_matches('\'')).is_some();
        if is_symbol && Locant::from_normal(&number).is_numeric() {
            return format!("{symbol}{number}");
        }
    }
    text.to_owned()
}

/// `2''a` is `2a''`. `ComponentGenerator.standardizeLocantPrimePosition`
fn primes_last(text: &str) -> String {
    let number = text.trim_start_matches(|digit: char| digit.is_ascii_digit());
    let letter = number.trim_start_matches('\'');
    let has_letter = letter.len() == 1 && letter.starts_with(|one: char| one.is_ascii_lowercase());
    if number.len() == text.len() || !has_letter {
        return text.to_owned();
    }
    let digits = text.strip_suffix(number).unwrap_or(text);
    let primes = number.strip_suffix(letter).unwrap_or("");
    format!("{digits}{letter}{primes}")
}

/// Drops the signs of a superscript behind an element: `N~10~` is `N10`.
fn without_superscript(text: &str, written: &str) -> Result<String, Refusal> {
    // OPSIN takes the shortest symbol, so it leaves `Se^2` as it is and finds no atom for it.
    let symbol = [1, 2].into_iter().find_map(|length| {
        let (symbol, rest) = text.split_at_checked(length)?;
        Element::from_symbol(symbol)?;
        let raised = rest.trim_start_matches('\'');
        raised
            .starts_with(OPENING)
            .then(|| text.strip_suffix(raised).map(|front| (front, raised)))?
    });
    let Some((front, raised)) = symbol else {
        return Ok(text.to_owned());
    };
    let body = raised.trim_start_matches(OPENING);
    let body = match body.split_at_checked(3) {
        Some((sup, rest)) if sup.eq_ignore_ascii_case("sup") => rest.trim_start(),
        Some(_) | None => body,
    };
    let is_sign = |letter: char| OPENING.contains(&letter) || CLOSING.contains(&letter);
    let end = body.find(is_sign).unwrap_or(body.len());
    let (mut label, mut signs) = body.split_at_checked(end).unwrap_or((body, ""));
    // `N^1^4`: the second superscript belongs to the label.
    if let Some(second) = signs.strip_prefix('^') {
        let end = second.find(is_sign).unwrap_or(second.len());
        if end > 0 {
            (label, signs) = body
                .split_at_checked(label.len() + 1 + end)
                .unwrap_or((label, signs));
        }
    }
    if label.is_empty() || !signs.chars().all(is_sign) {
        return Err(contradiction(format!(
            "\"{written}\" is not the position of an atom"
        )));
    }
    Ok(format!("{front}{label}"))
}

/// `NAlPhA` is `Nalpha`.
fn small_greek(text: &str) -> String {
    let mut small = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(letter) = rest.chars().next() {
        let word = GREEK.into_iter().find(|word| {
            let start = rest.get(..word.len());
            start.is_some_and(|start| start.eq_ignore_ascii_case(word))
        });
        let length = word.map_or_else(|| letter.len_utf8(), str::len);
        match word {
            Some(word) => small.push_str(word),
            None => small.push(letter),
        }
        rest = rest.get(length..).unwrap_or("");
    }
    small
}

/// `1A` is `1a`. `OpsinTools.fixLocantCapitalisation`
fn small_letter(text: &str) -> String {
    let base = text.trim_end_matches('\'');
    let digits = base.strip_suffix(|last: char| ('A'..='G').contains(&last));
    let is_number =
        |digits: &str| !digits.is_empty() && digits.bytes().all(|digit| digit.is_ascii_digit());
    if digits.is_some_and(is_number) {
        text.to_ascii_lowercase()
    } else {
        text.to_owned()
    }
}
