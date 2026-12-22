//! Peroxy groups in which another element takes the place of one oxygen: the name has to say
//! which one, as `OS-thioperoxoic` does.

use super::locant_text::{split_positions, without_dash};
use super::look::{
    children_where, contradiction, count, group, is_locants, is_multiplier, is_suffix, next_except,
    positions, text,
};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::Notation;
use crate::tree::part::Part;
use crate::tree::suffixes::{Infix, InfixTarget};

const CHALCOGENS: [&str; 4] = ["O", "S", "Se", "Te"];

/// Two elements in a row, the one at the carbon first.
type Pair = [&'static str; 2];

/// The first steps of `ComponentGenerator.processInfixes`
pub(super) fn orient_peroxy_groups(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    let is_acid = |part: &Part| matches!(part, Part::AcidSymbols | Part::AcidWord);
    for acid in children_where(tree, holder, is_acid) {
        orient_by_acid(tree, acid)?;
    }
    for node in children_where(tree, holder, |part| matches!(part, Part::Infix(_))) {
        orient_by_ester(tree, node)?;
    }
    let is_open = |part: &Part| matches!(part, Part::StructuralOpenBracket);
    for open in children_where(tree, holder, is_open) {
        check_bracket(tree, open)?;
    }
    Ok(())
}

fn infix(tree: &Tree, node: NodeId) -> Option<&Infix> {
    if let Part::Infix(infix) = tree.part(node) {
        Some(infix)
    } else {
        None
    }
}

/// `perox` and its kin, which make the chain between carbon and hydrogen longer.
fn is_peroxo(tree: &Tree, node: NodeId) -> bool {
    infix(tree, node).is_some_and(|infix| infix.replaces == InfixTarget::SingleInChain)
}

/// `perox` itself, with two oxygen atoms.
fn is_plain_peroxo(tree: &Tree, node: NodeId) -> bool {
    is_peroxo(tree, node) && infix(tree, node).is_some_and(|infix| infix.by.as_str() == "OO")
}

/// `thi`, `selen` or `tellur`, which may replace either oxygen of an acid.
fn is_replacement(tree: &Tree, node: NodeId) -> bool {
    infix(tree, node).is_some_and(|infix| infix.replaces == InfixTarget::Either)
}

/// `OS`, with or without a hyphen.
fn pair(symbols: &str) -> Option<Pair> {
    let symbols = without_dash(symbols);
    CHALCOGENS.into_iter().find_map(|first| {
        let rest = symbols.strip_prefix(first)?;
        let last = CHALCOGENS.into_iter().find(|last| *last == rest)?;
        Some([first, last])
    })
}

/// What the parts in front of `acid` say about its peroxy group.
struct PeroxyAcid {
    peroxo: NodeId,
    replacements: Vec<NodeId>,
    /// Whether the infix has brackets of its own: `carbo(dithioperoxo)thioic`.
    is_bracketed: bool,
    /// Brackets around the whole suffix and the word `acid`.
    outer: Option<[NodeId; 2]>,
}

/// `ethane(thioperoxoic) OS-acid`: the symbols go from the carbon to the acidic atom.
/// `ComponentGenerator.orientPeroxoInfixUsingAcidSymbols`
fn orient_by_acid(tree: &mut Tree, acid: NodeId) -> Result<(), Refusal> {
    let suffix = tree
        .siblings_before(acid)
        .find(|node| is_suffix(tree.part(*node)));
    let found = find_peroxy_acid(tree, acid, suffix);
    let (Some(suffix), Some(found)) = (suffix, found) else {
        return Err(contradiction(
            "only the suffix of a peroxy acid may have a bracket in front of \"acid\"",
        ));
    };
    for bracket in found.outer.into_iter().flatten() {
        tree.detach(bracket);
    }
    if matches!(tree.part(acid), Part::AcidSymbols) {
        let written = text(tree, acid).trim().to_owned();
        let symbols = written.strip_suffix("-acid").unwrap_or(&written);
        let mut pairs = symbols.split(',').map(pair);
        let first = pairs.next().flatten().ok_or_else(|| Refusal::Unknown {
            rest: written.clone(),
        })?;
        if pairs.any(|other| other != Some(first)) {
            return Err(Refusal::NotCovered(format!(
                "different peroxy groups in one acid, as \"{written}\" says"
            )));
        }
        let [one, other] = first;
        if one != other {
            orient(tree, found.peroxo, &found.replacements, first)?;
        } else if found.is_bracketed || one != "O" || !is_plain_peroxo(tree, found.peroxo) {
            return Err(contradiction(format!(
                "\"{written}\" does not say which atom of the peroxy group is replaced"
            )));
        }
    }
    let name = format!("{} acid", text(tree, suffix));
    tree.node_mut(suffix).text = name.into();
    tree.detach(acid);
    Ok(())
}

fn find_peroxy_acid(tree: &Tree, acid: NodeId, suffix: Option<NodeId>) -> Option<PeroxyAcid> {
    let mut peroxo = None;
    let mut replacements = Vec::new();
    let mut is_bracketed = false;
    let mut outer = None;
    for node in tree.siblings_before(acid) {
        let is_other_suffix = is_suffix(tree.part(node)) && Some(node) != suffix;
        if group(tree, node).is_some() || is_other_suffix {
            break;
        }
        if matches!(tree.part(node), Part::StructuralCloseBracket) {
            is_bracketed = true;
            replacements.clear();
            peroxo = None;
        } else if matches!(tree.part(node), Part::StructuralOpenBracket) {
            let open = tree
                .previous_sibling(node)
                .filter(|open| matches!(tree.part(*open), Part::StructuralOpenBracket));
            let close = tree
                .next_sibling(acid)
                .filter(|close| matches!(tree.part(*close), Part::StructuralCloseBracket));
            outer = open.zip(close).map(<[NodeId; 2]>::from);
            break;
        } else if is_peroxo(tree, node) {
            peroxo = Some(node);
        } else if is_replacement(tree, node) {
            replacements.push(node);
        }
    }
    Some(PeroxyAcid {
        peroxo: peroxo?,
        replacements,
        is_bracketed,
        outer,
    })
}

/// Writes the pair into the infix, and takes away the infixes that it stands for.
/// `ComponentGenerator.orientPeroxoInfix`
fn orient(
    tree: &mut Tree,
    peroxo: NodeId,
    replacements: &[NodeId],
    pair: Pair,
) -> Result<(), Refusal> {
    let symbols = pair.concat();
    if !is_plain_peroxo(tree, peroxo) {
        let name = text(tree, peroxo);
        return Err(contradiction(format!(
            "\"{symbols}\" and \"{name}\" both say which atoms the peroxy group has"
        )));
    }
    let replacing = |symbol: &&str| match *symbol {
        "S" => "S".to_owned(),
        heavy => format!("[{heavy}H?]"),
    };
    let mut given: Vec<_> = pair
        .iter()
        .filter(|symbol| **symbol != "O")
        .map(replacing)
        .collect();
    let stated = replacements.iter().filter_map(|node| infix(tree, *node));
    let mut stated: Vec<_> = stated.map(|infix| infix.by.as_str().to_owned()).collect();
    given.sort_unstable();
    stated.sort_unstable();
    if given != stated {
        return Err(contradiction(format!(
            "\"{symbols}\" does not fit the elements that replace oxygen in the peroxy group"
        )));
    }
    let atom = |symbol: &str| match symbol {
        "O" | "S" => symbol.to_owned(),
        heavy => format!("[{heavy}|2]"),
    };
    let chain = Notation::new(&pair.map(atom).concat());
    if let Part::Infix(infix) = &mut tree.node_mut(peroxo).part {
        infix.by = chain;
    }
    for replacement in replacements {
        tree.detach(*replacement);
    }
    Ok(())
}

/// `ComponentGenerator.orientPeroxoInfixUsingEsterLocants`
fn orient_by_ester(tree: &mut Tree, peroxo: NodeId) -> Result<(), Refusal> {
    if !is_plain_peroxo(tree, peroxo) {
        return Ok(());
    }
    let replacements: Vec<_> = tree
        .siblings_before(peroxo)
        .take_while(|node| is_replacement(tree, *node))
        .collect();
    if replacements.is_empty() {
        return Ok(());
    }
    match ester_pair(tree, peroxo) {
        Some(pair) => orient(tree, peroxo, &replacements, pair),
        None => Ok(()),
    }
}

/// `OS-methyl ethane(thioperoxoate)`: the position of the ester names the atoms of the group. `None`
/// unless there is exactly one kind. `ComponentGenerator.findEsterChalcogenPair`
fn ester_pair(tree: &Tree, node: NodeId) -> Option<Pair> {
    let is_word = |id: &NodeId| matches!(tree.part(*id), Part::Word(_));
    let word = tree.ancestors(node).find(is_word)?;
    let words = tree
        .parent(word)
        .filter(|words| matches!(tree.part(*words), Part::Words(_)))?;
    let others = tree.children(words).iter().copied();
    let others = others.filter(|other| *other != word && is_word(other));
    let locants = others.flat_map(|other| tree.descendants(other));
    let mut found = None;
    for locants in locants.filter(|id| is_locants(tree.part(*id))) {
        for pair in pairs_of(tree, locants) {
            if found.is_some_and(|found| found != pair) {
                return None;
            }
            found = Some(pair);
        }
    }
    found
}

/// The pairs of two different elements in a list of positions, read or not: the words are cleaned
/// one after the other.
fn pairs_of(tree: &Tree, node: NodeId) -> Vec<Pair> {
    let found: Vec<_> = if let Some(at) = positions(tree, node) {
        at.iter().map(|one| pair(one.as_str())).collect()
    } else {
        let written = split_positions(text(tree, node));
        written.into_iter().map(pair).collect()
    };
    let found = found.into_iter().flatten();
    found.filter(|[one, other]| one != other).collect()
}

/// Refuses brackets around infixes that leave open which oxygen is replaced.
/// `ComponentGenerator.checkPeroxoBracket`
fn check_bracket(tree: &Tree, open: NodeId) -> Result<(), Refusal> {
    let first = next_except(tree, open, is_multiplier);
    if first.is_none_or(|first| infix(tree, first).is_none()) {
        // Brackets of another kind, as those of a spiro name.
        return Ok(());
    }
    let mut has_peroxo = false;
    let mut closes_early = false;
    let mut replaced = 0;
    let mut kinds: Vec<&str> = Vec::new();
    let mut times = 1;
    for node in tree.siblings_after(open) {
        if is_suffix(tree.part(node)) {
            break;
        }
        if matches!(tree.part(node), Part::StructuralCloseBracket) {
            closes_early = true;
            break;
        }
        if let Some(count) = count(tree, node) {
            times = usize::from(count);
        } else if let Some(infix) = infix(tree, node) {
            if is_peroxo(tree, node) {
                has_peroxo = true;
            } else if is_replacement(tree, node) {
                replaced += times;
                kinds.push(infix.by.as_str());
            }
            times = 1;
        }
    }
    let follows_infix = tree.previous_sibling(open).is_some_and(|before| {
        matches!(tree.part(before), Part::Infix(_) | Part::SuffixPrefix(_))
            || &*tree.node(before).skipped == "o"
    });
    if !has_peroxo && (closes_early || follows_infix) {
        return Err(contradiction(
            "only an infix such as \"peroxo\" may have brackets of its own",
        ));
    }
    let differ = !kinds.iter().all(|kind| kinds.first() == Some(kind));
    if has_peroxo && replaced > 0 && (replaced != 2 || differ) {
        return Err(contradiction(
            "the name does not say which oxygen of the peroxy group is replaced",
        ));
    }
    Ok(())
}
