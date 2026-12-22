//! The labels alpha, beta, gamma and so on of chains and acids.

use super::parts::{group, is_suffix, next_of, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Labels};
use crate::tree::part::Part;
use crate::tree::suffixes::SuffixShape;
use crate::tree::table_enum::TableValue as _;
use crate::vocabulary::Vocabulary;
use crate::vocabulary::suffix_rules::{AddedGroup, SuffixStep};

const NAMES: [&str; 6] = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta"];

/// `applyTraditionalAlkaneNumberingIfAppropriate`
pub(super) fn label(
    draft: &mut Draft,
    node: NodeId,
    fragment: FragmentId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(data) = group(&draft.tree, node) else {
        return Ok(());
    };
    if data.kind == GroupKind::AcidStem {
        label_from_acid(&mut draft.workshop, fragment, data)
    } else if data.kind == GroupKind::Chain && data.subkind == GroupSubkind::AlkaneStem {
        // The atom next to the acid is alpha: 2 when the suffix makes 1 the carbon of the acid.
        let first = if holds_acid_at_one(draft, node, vocabulary, budget)? {
            2
        } else {
            1
        };
        label_numbered(&mut draft.workshop, fragment, first);
        Ok(())
    } else {
        Ok(())
    }
}

/// Walks from the carbon of the acid along the chain, up to a branch, a ring or another element.
fn label_from_acid(shop: &mut Workshop, fragment: FragmentId, data: &Group) -> Result<(), Refusal> {
    let start = match data.suffix_sites.as_slice() {
        [] => shop.fragment(fragment).first_atom(),
        [site] => shop.fragment(fragment).atoms().get(site.offset()).copied(),
        _ => return Ok(()),
    };
    let mut last = start.ok_or_else(|| refused("an acid has no atoms"))?;
    let mut next = only_carbon(shop, last, None);
    for name in NAMES {
        let Some(atom) = next.filter(|atom| !shop.atom(*atom).in_ring) else {
            break;
        };
        let locant = Locant::from_normal(name);
        if !shop.has_locant(atom, &locant) {
            shop.add_locant(atom, locant);
        }
        next = only_carbon(shop, atom, Some(last));
        last = atom;
    }
    Ok(())
}

fn only_carbon(shop: &Workshop, atom: AtomId, from: Option<AtomId>) -> Option<AtomId> {
    let carbon = |atom: &AtomId| shop.atom(*atom).element.known() == Some(Element::CARBON);
    let around = shop.neighbours(atom);
    let mut carbons = around.filter(|other| Some(*other) != from && carbon(other));
    carbons.next().filter(|_| carbons.next().is_none())
}

fn label_numbered(shop: &mut Workshop, fragment: FragmentId, first: u32) {
    let atoms = shop.fragment(fragment).atoms().to_vec();
    if atoms.len() == 1 {
        return;
    }
    for atom in atoms {
        let data = shop.atom(atom);
        let mut digits = data.locants().first().map_or("", Locant::as_str).chars();
        let (Some(digit), None, false) = (digits.next(), digits.next(), data.in_ring) else {
            continue;
        };
        let place = digit
            .to_digit(10)
            .and_then(|number| number.checked_sub(first));
        let place = place.and_then(|place| usize::try_from(place).ok());
        if let Some(name) = place.and_then(|place| NAMES.get(place)) {
            shop.add_locant(atom, Locant::from_normal(name));
        }
    }
}

/// Whether the first suffix makes the atom at 1 the centre of an acid. `-carboxylic acid` and
/// `-sultone` bring a centre of their own, and position 1 is then alpha to it.
fn holds_acid_at_one(
    draft: &Draft,
    group_node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let Some(data) = group(&draft.tree, group_node) else {
        return Ok(false);
    };
    let Some(node) = next_of(&draft.tree, group_node, is_suffix) else {
        return Ok(false);
    };
    let Part::Suffix(suffix) = draft.tree.part(node) else {
        return Ok(false);
    };
    if suffix.prefix.is_some() {
        return Ok(false);
    }
    match suffix.shape {
        SuffixShape::Usual => Ok(false),
        SuffixShape::Terminal => Ok(true),
        SuffixShape::CycleFormer => {
            // OPSIN looks for a rule with the letters of the name, and `lactone` is one where
            // `lacton` is not.
            let has_rule = suffix.name.as_table() == draft.tree.node(node).text.as_ref();
            let family = vocabulary.suffix_family(data.kind);
            let steps = vocabulary.suffix_steps(family, suffix.name, data.subkind);
            let steps = steps.unwrap_or_default();
            let mut added = steps.iter().filter_map(|step| {
                if let SuffixStep::AddGroup(added) = step {
                    Some(added)
                } else {
                    None
                }
            });
            match added.next() {
                Some(added) if has_rule => starts_with_acid(added, budget),
                Some(_) | None => Ok(false),
            }
        }
    }
}

/// Whether the first atom of a suffix, which stands for the atom of the group, has a double bond
/// to an element other than carbon. `suffixPlacesAcidGroupOnAttachedAtom`
fn starts_with_acid(added: &AddedGroup, budget: &mut Budget) -> Result<bool, Refusal> {
    let mut aside = Workshop::default();
    let kind = FragmentKind::Suffix;
    let drawn = draw::fragment(&mut aside, kind, &added.structure, &Labels::None, budget)?;
    let first = aside.fragment(drawn).first_atom();
    let first = first.ok_or_else(|| refused("a suffix has no atoms"))?;
    Ok(aside.atom(first).bonds().iter().any(|bond| {
        let bond = aside.bond(*bond);
        let other = aside.atom(bond.other_end(first)).element.known();
        bond.order != BondOrder::Single && other != Some(Element::CARBON)
    }))
}
