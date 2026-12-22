//! Substituents in front of one atom of silicon or a metal, such as `triethoxyoctylsilane`.

use super::alkyls::first_part;
use super::parts::{children, first_child, is_locants, is_suffix, multiplier};
use crate::draft::Draft;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::suffixes::capacity::capacity_after_suffixes;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

const CENTRES: [Element; 5] = [
    Element::SILICON,
    Element::GERMANIUM,
    Element::TIN,
    Element::LEAD,
    Element::BORON,
];
/// How the names of their hydrides start. `tin` is the element and no hydride.
const HYDRIDES: [&str; 5] = ["sil", "germ", "stann", "plumb", "bor"];

/// Whether a multiplied substituent belongs to the hydride after the next group and not to that
/// group: `triethoxyoctylsilane` is triethoxy(octyl)silane, as in the names of CAS.
/// `multipliedPrefixBelongsToMononuclearParent`
pub(super) fn belongs_to_hydride(
    draft: &Draft,
    before: NodeId,
    joiner: NodeId,
    after: Option<NodeId>,
    vocabulary: &Vocabulary,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let is_open = |id: &NodeId| matches!(tree.part(*id), Part::Root | Part::Substituent);
    let Some(after) = after.filter(is_open) else {
        return Ok(false);
    };
    // The hyphen of `trichloromethyl-silane` keeps the two in front together.
    let last = tree.previous_leaf(first_part(tree, after)?);
    let has_hyphen = last.is_some_and(|last| *tree.part(last) == Part::Hyphen);
    let count = first_child(tree, before).and_then(|first| multiplier(tree, first));
    if has_hyphen || count.is_none_or(|count| count < 2) || !is_of_carbon(draft, joiner)? {
        return Ok(false);
    }
    let Some(centre) = tree
        .group_in(after)
        .filter(|id| has_hydride_name(tree, *id))
    else {
        return Ok(false);
    };
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(centre)?).atoms();
    let is_centre = |atom| {
        let element = shop.atom(atom).element.known();
        element.is_some_and(|element| CENTRES.contains(&element))
    };
    if !matches!(*atoms, [only] if is_centre(only)) {
        return Ok(false);
    }
    // `trimethyltrifluoromethylsilane` would need seven bonds of silicon.
    let units = tree
        .siblings_before(after)
        .filter(|id| matches!(tree.part(*id), Part::Bracket(_) | Part::Substituent));
    let counts = units.map(|unit| {
        let first = first_child(tree, unit);
        i32::from(first.and_then(|first| multiplier(tree, first)).unwrap_or(1))
    });
    let wanted: i32 = counts.fold(0, i32::saturating_add);
    let suffixes = children(tree, after, is_suffix);
    let capacity = capacity_after_suffixes(draft, centre, &suffixes, vocabulary)?;
    Ok(capacity.is_some_and(|capacity| wanted <= capacity))
}

/// Only plain hydrocarbons are meant. `diethylaminosilyl` stays (diethylamino)silyl.
fn is_of_carbon(draft: &Draft, joiner: NodeId) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let atoms = shop.fragment(draft.fragment_of(joiner)?).atoms();
    let carbon = Some(Element::CARBON);
    Ok(atoms
        .iter()
        .all(|atom| shop.atom(*atom).element.known() == carbon))
}

fn has_hydride_name(tree: &Tree, node: NodeId) -> bool {
    let text = tree.node(node).text.to_ascii_lowercase();
    HYDRIDES.iter().any(|start| text.starts_with(start))
}

/// The first part of the bracket that `silyl` or `phosphoryl` needs, so that it gets as many
/// substituents as it takes: `ethoxydimethylsilylpropyl` is (ethoxydimethylsilyl)propyl. The
/// nearest part when the numbers do not fit. `determineSubstituentForMultiSubstituent...`
pub(super) fn start_for(tree: &Tree, nearest: NodeId, mut wanted: i32) -> NodeId {
    let before = std::iter::once(nearest).chain(tree.siblings_before(nearest));
    for unit in before {
        if !matches!(tree.part(unit), Part::Substituent | Part::Bracket(_)) {
            break;
        }
        let mut inside = tree.children(unit).iter().copied().peekable();
        let is_position = |id: &NodeId| is_locants(tree.part(*id));
        let has_position = inside.next_if(is_position).is_some();
        let count = inside.peek().and_then(|next| multiplier(tree, *next));
        if count.is_some() {
            inside.next();
        }
        let is_known = inside.next().is_some_and(|next| {
            matches!(
                tree.part(next),
                Part::Group(_) | Part::Substituent | Part::Bracket(_)
            )
        });
        wanted = wanted.saturating_sub(i32::from(count.unwrap_or(1)));
        if is_known && wanted == 0 {
            return unit;
        }
        // Only the first one of all may have a position.
        if !is_known || wanted < 0 || has_position {
            break;
        }
    }
    nearest
}
