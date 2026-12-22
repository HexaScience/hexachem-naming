//! Splits the text of a configuration such as `(2R,3S)` into its terms.

use super::locant_text::{position, without_dash};
use super::look::contradiction;
use crate::reading::Refusal;
use crate::tree::arena::Node;
use crate::tree::part::Part;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{
    Axial, BridgeSide, Certainty, ChiralSymbol, CisTrans, DoubleBondSymbol, FaceSide, StereoTerm,
};

/// The spellings of `rac`, the longest first.
const RACEMIC: [&str; 5] = ["racemic", "racem.", "racem", "rac.", "rac"];

/// Reads the text of a bracket, with `rel-` or `rac-` in front of it if there is one. Each term
/// gives a part. `ComponentGenerator.processStereochemistryBracket`
pub(super) fn read_bracket(written: &str) -> Result<Vec<Node>, Refusal> {
    let mut whole = None;
    let mut rest = written;
    if let Some((word, behind)) = rest.split_at_checked(4)
        && word.eq_ignore_ascii_case("rel-")
    {
        whole = Some(Certainty::Relative);
        rest = behind;
    }
    if let Some(behind) = without_racemic(rest) {
        whole = Some(Certainty::Racemic);
        rest = behind;
    }
    let bracket = join_alternatives(without_dash(rest))?;
    let descriptors = split_descriptors(&bracket);
    if bracket.is_empty() {
        return Ok(whole
            .and_then(|worth| whole_compound(worth, written))
            .into_iter()
            .collect());
    }
    if let [only] = descriptors.as_slice() {
        let worth = if only.eq_ignore_ascii_case("rel") {
            Some(Certainty::Relative)
        } else {
            let is_racemic = without_racemic(only).is_some_and(str::is_empty);
            is_racemic.then_some(Certainty::Racemic)
        };
        if let Some(node) = worth.and_then(|worth| whole_compound(worth, written)) {
            return Ok(vec![node]);
        }
    }
    let read = |descriptor: &String| {
        let (place, term) = split_descriptor(descriptor, whole).ok_or_else(|| {
            contradiction(format!(
                "\"{descriptor}\" in \"{written}\" is no configuration"
            ))
        })?;
        let mut node = Node::new(Part::Stereo(term), descriptor);
        if !place.is_empty() {
            node.locants = vec![position(without_dash(place))?];
        }
        Ok(node)
    };
    descriptors.iter().map(read).collect()
}

fn whole_compound(worth: Certainty, written: &str) -> Option<Node> {
    let term = match worth {
        Certainty::Absolute => return None,
        Certainty::Racemic => StereoTerm::Racemic,
        Certainty::Relative => StereoTerm::Relative,
    };
    Some(Node::new(Part::Stereo(term), written))
}

/// What stands behind `rac`, `racem` or `racemic`, with or without a hyphen.
fn without_racemic(text: &str) -> Option<&str> {
    RACEMIC.into_iter().find_map(|word| {
        let (start, rest) = text.split_at_checked(word.len())?;
        let is_word = start.eq_ignore_ascii_case(word);
        is_word.then(|| rest.strip_prefix('-').unwrap_or(rest))
    })
}

/// Joins two brackets: `(R)-and(S)` is `(RS)`, `(R,R)-or(S,R)` is `(R*,R)`.
/// `ComponentGenerator.normaliseBinaryBrackets`
fn join_alternatives(text: &str) -> Result<String, Refusal> {
    let brackets = || {
        let (first, rest) = text.split_once(')')?;
        let first = first.strip_prefix(['(', '[', '{'])?;
        let rest = rest.strip_prefix('-').unwrap_or(rest).to_ascii_lowercase();
        let word = ["and", "or"]
            .into_iter()
            .find(|word| rest.starts_with(word))?;
        // The letters of the first bracket stay as they are, so the second one keeps its own too.
        let (_, second) = text.rsplit_once('(')?;
        Some((first, word, second.trim_end_matches([')', ']', '}'])))
    };
    let Some((first, word, second)) = brackets() else {
        return Ok(text.to_owned());
    };
    let differ = || {
        contradiction(format!(
            "\"{first}\" and \"{second}\" are not two forms of one compound"
        ))
    };
    if first.chars().count() != second.chars().count() {
        return Err(differ());
    }
    let mut joined = String::from("(");
    for (one, other) in first.chars().zip(second.chars()) {
        joined.push(one);
        if one == other {
            continue;
        }
        if !matches!(one, 'R' | 'S' | 'r' | 's' | 'E' | 'Z') {
            return Err(differ());
        }
        joined.push(if word == "and" { other } else { '*' });
    }
    joined.push(')');
    Ok(joined)
}

/// The terms between the brackets. A hyphen ends a term, and also joins a position to its term.
/// `ComponentGenerator.splitStereoBracketIntoDescriptors`
fn split_descriptors(bracket: &str) -> Vec<String> {
    let mut inside = bracket.chars();
    inside.next();
    inside.next_back();
    let mut descriptors = Vec::new();
    let mut current = String::new();
    for letter in inside {
        let ends = letter == ',' || letter == '-' && split_descriptor(&current, None).is_some();
        if ends {
            descriptors.push(current);
            current = String::new();
        } else {
            current.push(letter);
        }
    }
    descriptors.push(current);
    descriptors
}

/// The position and the term of `3S`. The position is as short as possible: `2EZ` is `EZ` at 2.
fn split_descriptor(text: &str, whole: Option<Certainty>) -> Option<(&str, StereoTerm)> {
    text.char_indices().find_map(|(at, _)| {
        let (place, term) = text.split_at_checked(at)?;
        Some((place, read_term(term, whole)?))
    })
}

fn read_term(text: &str, whole: Option<Certainty>) -> Option<StereoTerm> {
    if let Some((symbol, certainty)) = chirality(text) {
        // The word in front of the bracket is stronger: `rac-(R*)` is a racemate.
        let certainty = whole.unwrap_or(certainty);
        return Some(StereoTerm::Chiral { symbol, certainty });
    }
    if let Some(term) = double_bond(text) {
        return Some(term);
    }
    if let Some(symbol) = Axial::from_table(text) {
        let certainty = whole.unwrap_or(Certainty::Absolute);
        return Some(StereoTerm::Axial { symbol, certainty });
    }
    let word = text.to_ascii_lowercase();
    face(text)
        .map(StereoTerm::Face)
        .or_else(|| CisTrans::from_table(&word).map(StereoTerm::CisTrans))
        .or_else(|| BridgeSide::from_table(&word).map(StereoTerm::Bridge))
}

fn chirality(text: &str) -> Option<(ChiralSymbol, Certainty)> {
    use Certainty::{Absolute, Racemic, Relative};
    use ChiralSymbol::{R, S};

    let word = text.to_ascii_lowercase();
    match word.as_str() {
        "rands" => return Some((R, Racemic)),
        "sandr" => return Some((S, Racemic)),
        "rors" => return Some((R, Relative)),
        "sorr" => return Some((S, Relative)),
        _ => {}
    }
    // Capitals count in the short forms: `BrS` is S at bromine.
    Some(match text {
        "R" | "r" => (R, Absolute),
        "S" | "s" => (S, Absolute),
        "RS" | "Rs" | "rs" | "R/S" | "r/s" => (R, Racemic),
        "SR" | "sr" => (S, Racemic),
        "R*" | "R^*" | "r*" | "r^*" => (R, Relative),
        "S*" | "S^*" | "s*" | "s^*" => (S, Relative),
        _ => return None,
    })
}

/// `E`, `Z`, or one of the spellings that leave it open.
pub(super) fn double_bond(text: &str) -> Option<StereoTerm> {
    let word = text.to_ascii_lowercase();
    if matches!(word.as_str(), "eandz" | "eorz" | "zande" | "zore") {
        return Some(StereoTerm::OpenDoubleBond);
    }
    Some(match text {
        "E" | "e" => StereoTerm::DoubleBond(DoubleBondSymbol::E),
        "Z" | "z" => StereoTerm::DoubleBond(DoubleBondSymbol::Z),
        // `ZE` is what two brackets with `and` between them give.
        "EZ" | "ez" | "ZE" | "ze" | "E*" | "Z*" => StereoTerm::OpenDoubleBond,
        _ => return None,
    })
}

/// `a`, `beta`, `Xi`
pub(super) fn face(text: &str) -> Option<FaceSide> {
    match text {
        "a" => Some(FaceSide::Alpha),
        "b" => Some(FaceSide::Beta),
        "x" => Some(FaceSide::Xi),
        _ => FaceSide::from_table(&text.to_ascii_lowercase()),
    }
}
