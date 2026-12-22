//! The open ends of groups that join several others, such as `oxy`, `methylene` and `phenylene`.

use super::groups::{at_rank, draw_group};
use super::parts::{
    children, group, group_mut, group_of, is_suffix, multiplier, next_of, positions, previous_of,
    refused,
};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::fragments::{EndOrigin, FragmentId, OpenEnd};
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{AtomRank, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::MultiplierKind;
use crate::tree::word_rules::WordRule;
use crate::vocabulary::Vocabulary;
use crate::vocabulary::suffix_rules::SuffixStep;

/// Gives the group of a substituent or a root its open ends, and notes how many it will have with
/// those of its suffixes. `handleMultiRadicals`
pub(in crate::components) fn settle(
    draft: &mut Draft,
    unit: NodeId,
    rule: WordRule,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let node = group_of(&draft.tree, unit)?;
    if let Some(atom) = repeated_atom(&draft.tree.node(node).text) {
        make_chain(draft, node, atom, vocabulary, budget)?;
    }
    let fragment = draft.fragment_of(node)?;
    let ranks = group(&draft.tree, node).map_or_else(Vec::new, |group| group.open_ends.clone());
    for rank in ranks {
        let atom = at_rank(&draft.workshop, fragment, rank)?;
        let end = OpenEnd::new(atom, BondOrder::Single, EndOrigin::Named);
        draft.workshop.fragment_mut(fragment).open_ends.push(end);
    }
    let count = draft.workshop.fragment(fragment).open_ends.len();
    if count >= 2 {
        expect_no_lone_amine(draft, node)?;
        if rule == WordRule::Polymer {
            leave_two_ends(draft, fragment)?;
        }
    }
    if count == 2 {
        place_bridge(draft, unit, node, fragment);
    }
    let total = count + ends_of_suffixes(draft, unit, node, vocabulary)?;
    if total >= 2 {
        let total = u16::try_from(total);
        let total = total.map_err(|_too_many| refused("a group has too many open ends"))?;
        group_mut(&mut draft.tree, node)?.joined_ends = Some(total);
    }
    Ok(())
}

/// The notation of the atom that a multiplier repeats: `trimethylene` is a chain of three, and
/// `dithio` one of two.
fn repeated_atom(text: &str) -> Option<&'static str> {
    match text {
        "methylene" | "methylen" => Some("C"),
        "oxy" => Some("O"),
        "thio" => Some("S"),
        "seleno" => Some("[SeH?]"),
        "telluro" => Some("[TeH?]"),
        _ => None,
    }
}

fn make_chain(
    draft: &mut Draft,
    node: NodeId,
    atom: &str,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let Some(times) = tree.previous_sibling(node) else {
        return Ok(());
    };
    let Part::Multiplier(number) = *tree.part(times) else {
        return Ok(());
    };
    let is_first = tree.previous_sibling(times).is_none();
    if number.kind != MultiplierKind::Basic
        || !is_first
        || are_separate_groups(draft, node, times, number.count)?
    {
        return Ok(());
    }
    let old = draft.fragment_of(node)?;
    let text = format!("{}{}", tree.node(times).text, tree.node(node).text);
    budget.spend(u64::from(number.count))?;
    draft.tree.detach(times);
    draft.tree.node_mut(node).text = text.into();
    let data = group_mut(&mut draft.tree, node)?;
    data.structure = Notation::new(&atom.repeat(usize::from(number.count)));
    data.open_ends = [1, number.count]
        .into_iter()
        .filter_map(AtomRank::new)
        .collect();
    data.labels = Labels::Numeric;
    draft.workshop.remove_fragment(old);
    draw_group(draft, node, vocabulary, budget)?;
    let data = group_mut(&mut draft.tree, node)?;
    data.traits.retain(|it| *it != GroupTrait::Joiner);
    Ok(())
}

/// Whether the multiplier asks for several groups and not for a chain, as in
/// `nitrilotrithiotriacetic acid`. `unsuitableForFormingChainMultiradical`
fn are_separate_groups(
    draft: &Draft,
    node: NodeId,
    times: NodeId,
    count: u16,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let Some(previous) = tree.previous_group(node) else {
        return Ok(false);
    };
    let Some(data) = group(tree, previous) else {
        return Ok(false);
    };
    if let Some(ends) = data.joined_ends {
        let unit = tree.parent(previous);
        let is_inside = unit.is_some_and(|unit| tree.previous_sibling(unit).is_some());
        let is_bound = data.has(GroupTrait::AdditiveBonds) && is_inside;
        // `bis(dithio)`
        let before = tree.previous_leaf(times);
        let is_repeated = before.is_some_and(|before| multiplier(tree, before).is_some());
        return Ok(!is_bound && !is_repeated && ends == count);
    }
    if previous_of(tree, previous, |part| matches!(part, Part::Multiplier(_))).is_some() {
        return Ok(false);
    }
    // `ethylidenedioxy` is ethane-1,1-diylbis(oxy).
    let fragment = draft.fragment_of(previous)?;
    let bonds = if let [end] = draft.workshop.fragment(fragment).open_ends.as_slice() {
        match end.order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
        }
    } else {
        let suffix = next_of(tree, previous, is_suffix);
        let name = suffix.and_then(|suffix| tree.part(suffix).suffix());
        match name.map(|suffix| suffix.name) {
            Some(SuffixName::Ylidene) => 2,
            Some(SuffixName::Ylidyne) => 3,
            Some(_) | None => 0,
        }
    };
    Ok(bonds == count)
}

/// `amine` in the middle of a name is accepted between two groups, as in EDTA.
fn expect_no_lone_amine(draft: &Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    if !matches!(tree.node(node).text.as_ref(), "amine" | "amin") {
        return Ok(());
    }
    let ends = |group| {
        let fragment = draft.fragment_of(group)?;
        Ok::<_, Refusal>(draft.workshop.fragment(fragment).open_ends.len())
    };
    let before = tree.previous_group(node).map(ends).transpose()?;
    if before.is_none_or(|ends| ends < 2) || tree.next_group(node).is_none() {
        return Err(refused("amine is no substituent here"));
    }
    Ok(())
}

/// In a polymer each unit binds to two others, so `nitrilo` has one single and one double bond.
fn leave_two_ends(draft: &mut Draft, fragment: FragmentId) -> Result<(), Refusal> {
    let ends = &mut draft.workshop.fragment_mut(fragment).open_ends;
    let too_many = || refused("a unit of a polymer has too many open ends");
    if let [_, second, third] = ends.as_mut_slice() {
        second.order = match (second.order, third.order) {
            (BondOrder::Single, BondOrder::Single) => BondOrder::Double,
            (BondOrder::Single, BondOrder::Double) | (BondOrder::Double, BondOrder::Single) => {
                BondOrder::Triple
            }
            (BondOrder::Double | BondOrder::Triple, _) | (_, BondOrder::Triple) => {
                return Err(too_many());
            }
        };
        ends.truncate(2);
    } else if ends.len() > 3 {
        return Err(too_many());
    }
    Ok(())
}

/// Gives the two ends of a bridge such as `epoxy` the two positions in front of it.
fn place_bridge(draft: &mut Draft, unit: NodeId, node: NodeId, fragment: FragmentId) {
    let tree = &draft.tree;
    let is_bridge = group(tree, node).is_some_and(|it| it.subkind == GroupSubkind::EpoxyLike);
    let before = tree.previous_sibling(node).filter(|_| is_bridge);
    let Some(before) = before else {
        return;
    };
    let Some([first, second]) = positions(tree, before) else {
        return;
    };
    let at = [first.clone(), second.clone()];
    draft.tree.node_mut(unit).locants = vec![first.clone()];
    draft.tree.detach(before);
    let ends = &mut draft.workshop.fragment_mut(fragment).open_ends;
    for (end, locant) in ends.iter_mut().zip(at) {
        end.locant = Some(locant);
    }
}

/// How many open ends the suffixes will add. `calculateOutAtomsToBeAddedFromInlineSuffixes`
fn ends_of_suffixes(
    draft: &Draft,
    unit: NodeId,
    node: NodeId,
    vocabulary: &Vocabulary,
) -> Result<usize, Refusal> {
    let Some(data) = group(&draft.tree, node) else {
        return Ok(0);
    };
    let shop = &draft.workshop;
    let added = draft.suffixes(node).iter();
    let mut count: usize = added.map(|it| shop.fragment(*it).open_ends.len()).sum();
    let family = vocabulary.suffix_family(data.kind);
    for suffix in children(&draft.tree, unit, is_suffix) {
        let Part::Suffix(suffix) = draft.tree.part(suffix) else {
            continue;
        };
        let steps = vocabulary.suffix_steps(family, suffix.name, data.subkind);
        let title = suffix.name.as_table();
        let steps = steps
            .map_err(|_no_rule| refused(format!("-{title} does not go with this kind of group")))?;
        let ends = steps
            .iter()
            .filter(|step| matches!(step, SuffixStep::OpenEnd { .. }));
        count += ends.count();
    }
    Ok(count)
}
