//! Esters written as one word, such as `methylacetate` and `4-chlorophenyl-3-aminobenzoate`.

use std::collections::BTreeSet;

use super::omitted_spaces::{bonds_of_ends, drop_hyphen, is_alkyl, is_word, new_word};
use super::parts::{children, group, is_unit, last_group, letters, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence::OpenEnds;
use crate::fragment::workshop::Workshop;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::word_rules::WordRule;

/// The acid of a word that may be an ester.
#[derive(Debug, Clone, Copy)]
struct Acid {
    group: NodeId,
    fragment: FragmentId,
    copies: u16,
}

/// Makes two words of an ester that is written as one. `checkAndCorrectOmittedSpaceEster`
pub(super) fn split(draft: &mut Draft, words: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let [word] = *children(tree, words, is_word).as_slice() else {
        return Ok(());
    };
    let units = children(tree, word, is_unit);
    let Some((&root, substituents)) = units.split_last() else {
        return Ok(());
    };
    let Some(&first) = substituents.first() else {
        return Ok(());
    };
    if !ends_like_salt(&tree.node(words).text) {
        return Ok(());
    }
    let group = last_group(tree, root)?;
    let acid = Acid {
        group,
        fragment: draft.fragment_of(group)?,
        copies: tree.node(root).copies.unwrap_or(1),
    };
    let sites = draft.workshop.fragment(acid.fragment).acid_sites.len();
    let sites = sites.saturating_mul(usize::from(acid.copies));
    if sites == 0 || substituents.len() == 1 && acid.copies > 1 {
        return Ok(());
    }
    if can_make_ester(draft, first, sites)? {
        if is_ester(draft, acid, substituents, first, budget)? {
            make_ester(draft, words, &[first], budget)?;
        }
    } else if !tree.node(first).locants.is_empty()
        && let Some(alcohol) = placed_alcohol(draft, substituents)?
        && is_open(draft, acid.fragment, 1, budget)?
    {
        make_ester(draft, words, alcohol, budget)?;
    }
    Ok(())
}

/// `ate`, `ite`, `at` or `it`, with closing brackets behind.
fn ends_like_salt(text: &str) -> bool {
    let text = text.trim_end_matches([']', ')', '}']).to_ascii_lowercase();
    ["at", "it", "ate", "ite"]
        .iter()
        .any(|ending| text.ends_with(ending))
}

/// `checkSuitabilityOfSubstituentForEsterFormation`
fn can_make_ester(draft: &Draft, unit: NodeId, sites: usize) -> Result<bool, Refusal> {
    let data = draft.tree.node(unit);
    let fits = usize::from(data.copies.unwrap_or(1)) <= sites;
    Ok(data.locants.is_empty() && fits && is_alkyl(draft, unit)?)
}

/// The parts of `4-chlorophenyl` in `4-chlorophenyl-3-aminobenzoate`: up to the first one without
/// a position.
fn placed_alcohol<'units>(
    draft: &Draft,
    substituents: &'units [NodeId],
) -> Result<Option<&'units [NodeId]>, Refusal> {
    let is_free = |unit: &NodeId| draft.tree.node(*unit).locants.is_empty();
    let Some(place) = substituents.iter().position(is_free) else {
        return Ok(None);
    };
    let alcohol = substituents.get(..=place).unwrap_or_default();
    match alcohol {
        [.., last] if can_make_ester(draft, *last, 1)? => Ok(Some(alcohol)),
        _ => Ok(None),
    }
}

/// Whether an ester is more likely than a substituted acid.
fn is_ester(
    draft: &Draft,
    acid: Acid,
    substituents: &[NodeId],
    first: NodeId,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let copies = tree.node(first).copies;
    if copies == Some(1) || is_known_ester(tree, first, acid.group, substituents.len())? {
        return Ok(true);
    }
    if let [_, others @ ..] = substituents
        && !others.is_empty()
    {
        let is_placed = |unit: &NodeId| !tree.node(*unit).locants.is_empty();
        if others.iter().all(is_placed) || lacks_hydrogen(draft, acid, first, others)? {
            return Ok(true);
        }
    }
    let is_alone = substituents.len() == 1 || acid.copies > 1;
    Ok(is_alone && is_open(draft, acid.fragment, copies.unwrap_or(1), budget)?)
}

/// `ethylacetate`, and carbamates with several substituents. `specialCaseWhereEsterPreferred`
fn is_known_ester(
    tree: &Tree,
    first: NodeId,
    acid: NodeId,
    substituents: usize,
) -> Result<bool, Refusal> {
    let alkyl = last_group(tree, first)?;
    let is_alkane = group(tree, alkyl).is_some_and(|group| {
        group.kind == GroupKind::Chain && group.subkind == GroupSubkind::AlkaneStem
    });
    let whole = |node| {
        let unit = tree.parent(node);
        unit.map_or_else(String::new, |unit| letters(tree, unit))
    };
    let (name, acid) = (whole(alkyl), whole(acid));
    let is_plain = name.trim_end_matches('-') == format!("{}yl", tree.node(alkyl).text);
    let stem = acid.trim_end_matches('e');
    let stem = stem.strip_suffix("at").unwrap_or_default();
    let stem = stem.strip_suffix('o').unwrap_or(stem);
    let is_small = ["form", "methan", "acet", "ethan"]
        .iter()
        .any(|small| stem.ends_with(small));
    if is_alkane && is_plain && is_small {
        return Ok(true);
    }
    let is_carbamate = acid.ends_with("carbamate") || acid.ends_with("carbamat");
    let groups = children(tree, Tree::root(), |part| matches!(part, Part::Words(_)));
    Ok(is_carbamate && substituents >= 2 && groups.len() == 1)
}

/// Whether the acid has hydrogen for all substituents but the first one.
/// `insufficientSubstitutableHydrogenForSubstitution`
fn lacks_hydrogen(
    draft: &Draft,
    acid: Acid,
    first: NodeId,
    others: &[NodeId],
) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let needed = |unit: NodeId| {
        let fragment = draft.fragment_of(last_group(&draft.tree, unit)?)?;
        let copies = i32::from(draft.tree.node(unit).copies.unwrap_or(1));
        Ok::<_, Refusal>(bonds_of_ends(shop, fragment).saturating_mul(copies))
    };
    let places = i32::try_from(places(shop, acid.fragment).len()).unwrap_or(i32::MAX);
    let mut free = places.saturating_mul(i32::from(acid.copies));
    for unit in others {
        free = free.saturating_sub(needed(*unit)?);
    }
    Ok(free >= 0 && free < needed(first)?)
}

/// The atoms of a group that can take a substituent, each as often as it has hydrogens.
/// `getAtomForEachSubstitutableHydrogen`
fn places(shop: &Workshop, fragment: FragmentId) -> Vec<AtomId> {
    let mut places = Vec::new();
    for atom in shop.fragment(fragment).atoms() {
        if shop.is_characteristic(*atom) {
            continue;
        }
        let used =
            shop.bond_sum(*atom) + shop.open_order(*atom) + i32::from(shop.is_pending(*atom));
        let free = shop.full_valence(*atom, OpenEnds::Counted) - used;
        let free = usize::try_from(free).unwrap_or(0);
        places.extend(std::iter::repeat_n(*atom, free));
    }
    places
}

/// Whether the name would leave open where the substituents go. `substitutionWouldBeAmbiguous`
fn is_open(
    draft: &Draft,
    fragment: FragmentId,
    count: u16,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let places = places(shop, fragment);
    let count = usize::from(count);
    let has_entry = count == 1 && shop.fragment(fragment).entry.is_some();
    if has_entry || places.len() == count {
        return Ok(false);
    }
    let is_simple = count == 1 || count + 1 == places.len();
    let different: BTreeSet<_> = places.into_iter().collect();
    Ok(different.is_empty() || !is_simple || !shop.are_equivalent(&different, budget)?)
}

/// Moves the alcohol into words of its own, one for each copy. `transformToEster`
fn make_ester(
    draft: &mut Draft,
    words: NodeId,
    alcohol: &[NodeId],
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &mut draft.tree;
    let last = alcohol.last().copied();
    let last = last.ok_or_else(|| refused("an ester has no alcohol"))?;
    if let Part::Words(data) = &mut tree.node_mut(words).part {
        data.rule = WordRule::Ester;
    }
    drop_hyphen(tree, last)?;
    let word = new_word(tree, alcohol)?;
    tree.prepend(words, word)?;
    let copies = if let [only] = alcohol {
        tree.node_mut(*only).copies.take()
    } else {
        None
    };
    for _ in 1..copies.unwrap_or(1) {
        let copy = draft.copy(word, 0, budget)?;
        draft.tree.put_after(word, copy)?;
    }
    Ok(())
}
