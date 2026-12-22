//! Prefixes that replace oxygen: `thio` in `thioacetic acid` is no substituent.

use super::on_acids::{replace_by_chalcogen, replace_by_peroxy, replace_on_acid};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::suffixes::parts::{fragment_of, group_at, refused};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, Notation};
use crate::tree::part::Part;
use crate::tree::terms::{LocantStyle, StereoTerm};

/// The prefixes that can replace oxygen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PrefixKind {
    /// It can be a substituent as well.
    Chalcogen,
    /// It replaces only on an acid without carbon chain, such as phosphoric acid.
    Halide,
    /// It has no other meaning, as `imido`.
    Dedicated,
    /// Like [`Self::Halide`].
    Hydrazono,
    /// It can be a substituent as well, and it can lengthen an ether.
    Peroxy,
}

/// What stands in front of a prefix.
pub(super) struct Request {
    /// How many oxygens the name wants to replace.
    pub(super) count: usize,
    multiplier: Option<NodeId>,
    /// The positions, when there are as many as oxygens.
    pub(super) positions: Option<(NodeId, Vec<Locant>)>,
}

/// Applies the prefixes of a word that replace oxygen. They leave the tree and both lists, and the
/// function says whether there was one.
///
/// Rings should be limited to pyran, morpholine and a few others by the rules. OPSIN does not do
/// this either. `processPrefixFunctionalReplacementNomenclature`
pub(crate) fn replace_by_prefixes(
    draft: &mut Draft,
    groups: &mut Vec<NodeId>,
    substituents: &mut Vec<NodeId>,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let before = groups.len();
    for group in groups.clone().into_iter().rev() {
        budget.spend(1)?;
        let Some(kind) = kind_of(draft, group)? else {
            continue;
        };
        let Some(substituent) = draft.tree.parent(group) else {
            continue;
        };
        let replaced = try_prefix(draft, (group, substituent), kind, budget)?;
        if replaced {
            groups.retain(|other| *other != group);
            substituents.retain(|other| *other != substituent);
        } else if kind == PrefixKind::Dedicated {
            let name = &draft.tree.node(group).text;
            return Err(refused(format!("{name} has no oxygen to replace here")));
        }
    }
    Ok(groups.len() != before)
}

/// Replaces the oxygens when the prefix means that, and takes it out of the tree.
fn try_prefix(
    draft: &mut Draft,
    (group, substituent): (NodeId, NodeId),
    kind: PrefixKind,
    budget: &mut Budget,
) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let Some(next) = tree.next_sibling(substituent) else {
        return Ok(false);
    };
    if !matches!(tree.part(next), Part::Root | Part::Substituent) {
        return Ok(false);
    }
    let mut parts = tree.children(next).iter().copied();
    let Some(target) = parts.find(|node| matches!(tree.part(*node), Part::Group(_))) else {
        return Ok(false);
    };
    // Not in `2,2'-thiodipyran`.
    if is_blocked(tree, target) {
        return Ok(false);
    }
    let Some(request) = read_request(tree, group) else {
        return Ok(false);
    };
    let structure = group_at(draft, group)?.structure.clone();
    let is_acid = group_at(draft, target)?.kind == GroupKind::NonCarboxylicAcid;
    let count = match kind {
        PrefixKind::Chalcogen => replace_by_chalcogen(draft, target, &request, &structure, budget)?,
        PrefixKind::Peroxy
            if matches!(draft.tree.part(next), Part::Substituent)
                || is_peroxy_substituent(&draft.tree, substituent, target) =>
        {
            0
        }
        PrefixKind::Peroxy => replace_by_peroxy(draft, target, &request, budget)?,
        PrefixKind::Dedicated => {
            let is_imidoform = is_imido(draft, group) && &*draft.tree.node(target).text == "form";
            if is_acid || is_imidoform {
                replace_on_acid(draft, target, &request, &structure, budget)?
            } else {
                0
            }
        }
        // `chlorophosphonic acid` has a hydrogen on phosphorus that chlorine can replace.
        PrefixKind::Hydrazono | PrefixKind::Halide
            if !is_acid || has_room(draft, group, target, &request)? =>
        {
            0
        }
        PrefixKind::Hydrazono | PrefixKind::Halide => {
            replace_on_acid(draft, target, &request, &structure, budget)?
        }
    };
    if count == 0 {
        return Ok(false);
    }
    let fragment = fragment_of(draft, group)?;
    draft.workshop.remove_fragment(fragment);
    draft.tree.detach(group);
    if count > 1
        && let Some(multiplier) = request.multiplier
    {
        draft.tree.detach(multiplier);
    }
    // A position can be left that belongs to the next part.
    for child in draft.tree.children(substituent).to_vec().into_iter().rev() {
        draft.tree.prepend(next, child)?;
    }
    draft.tree.detach(substituent);
    Ok(true)
}

/// `2-butylperoxyglucopyranose` has a group at 2. The oxygen of its ring stays as it is.
fn is_peroxy_substituent(tree: &Tree, substituent: NodeId, target: NodeId) -> bool {
    let is_sugar = tree
        .part(target)
        .group()
        .is_some_and(|group| group.kind == GroupKind::Carbohydrate);
    is_sugar && tree.previous_sibling(substituent).is_some()
}

fn kind_of(draft: &Draft, group: NodeId) -> Result<Option<PrefixKind>, Refusal> {
    let subkind = group_at(draft, group)?.subkind;
    Ok(match &*draft.tree.node(group).text {
        "thiono" => Some(PrefixKind::Chalcogen),
        "thio" | "seleno" | "telluro" if !is_chalcogen_substituent(draft, group)? => {
            Some(PrefixKind::Chalcogen)
        }
        _ if subkind == GroupSubkind::HalideOrPseudoHalide => Some(PrefixKind::Halide),
        _ if subkind == GroupSubkind::DedicatedReplacementPrefix => Some(PrefixKind::Dedicated),
        "hydrazono" => Some(PrefixKind::Hydrazono),
        "peroxy" => Some(PrefixKind::Peroxy),
        _ => None,
    })
}

/// Whether a prefix is bound to the carbon group in front of it, as in `methylthio-`.
/// `isChalcogenSubstituent`
fn is_chalcogen_substituent(draft: &Draft, group: NodeId) -> Result<bool, Refusal> {
    let tree = &draft.tree;
    let next = tree.next_sibling(group).map(|next| tree.part(next));
    if !matches!(next, Some(Part::Hyphen)) || tree.previous_sibling(group).is_some() {
        return Ok(false);
    }
    let Some(previous) = tree.previous_group(group) else {
        return Ok(false);
    };
    let mut suffixes = tree.siblings_after(previous);
    let suffix = suffixes.find(|node| tree.part(*node).suffix().is_some());
    if suffix.is_some_and(|suffix| draft.suffix_fragment(suffix).is_some()) {
        return Ok(false);
    }
    let shop = &draft.workshop;
    let atoms = shop.fragment(fragment_of(draft, previous)?).atoms();
    Ok(atoms
        .iter()
        .any(|atom| shop.atom(*atom).element == Element::CARBON))
}

fn is_imido(draft: &Draft, group: NodeId) -> bool {
    &*draft.tree.node(group).text == "imido"
}

/// Whether something stands in front of the group that belongs to it. Only prefixes such as
/// `gluco` and `deoxy` may be there.
/// `groupPrecededByElementThatBlocksPrefixReplacementInterpetation`
fn is_blocked(tree: &Tree, group: NodeId) -> bool {
    let mut before = tree.siblings_before(group);
    before.any(|node| {
        !matches!(
            tree.part(node),
            Part::Subtraction(_) | Part::Stereo(StereoTerm::SugarPrefix(_))
        )
    })
}

/// Reads the multiplier and the positions. `None` when they do not fit together, so that the
/// prefix is a substituent.
fn read_request(tree: &Tree, group: NodeId) -> Option<Request> {
    let mut before = tree.siblings_before(group).peekable();
    let multiplier = before.next_if(|node| matches!(tree.part(*node), Part::Multiplier(_)));
    let count = match multiplier.map(|node| tree.part(node)) {
        Some(Part::Multiplier(multiplier)) => usize::from(multiplier.count),
        _ => 1,
    };
    let positions = before.next().and_then(|node| {
        if let Part::Locants {
            style: LocantStyle::Plain,
            at,
        } = tree.part(node)
        {
            Some((node, at.clone()))
        } else {
            None
        }
    });
    let agrees = positions.as_ref().is_none_or(|(_, at)| at.len() == count);
    (agrees || count == 1).then_some(Request {
        count,
        multiplier,
        positions: positions.filter(|_| agrees),
    })
}

/// Whether the acid has hydrogens for a real substituent.
/// `acidHasSufficientHydrogenForSubstitutionInterpretation`
fn has_room(
    draft: &Draft,
    prefix: NodeId,
    acid: NodeId,
    request: &Request,
) -> Result<bool, Refusal> {
    let shop = &draft.workshop;
    let ends = &shop.fragment(fragment_of(draft, prefix)?).open_ends;
    let end = ends
        .first()
        .ok_or_else(|| refused("a prefix has no open end"))?;
    let needed = shop.open_order(end.atom);
    let acid = fragment_of(draft, acid)?;
    let named = request.positions.iter().flat_map(|(_, at)| at);
    let named: Option<Vec<AtomId>> = named.map(|locant| shop.atom_at(acid, locant)).collect();
    let atoms = match named {
        Some(atoms) if !atoms.is_empty() => atoms,
        Some(_) | None => shop.fragment(acid).entry_or_first().into_iter().collect(),
    };
    let mut atoms = atoms.into_iter();
    Ok(atoms.all(|atom| i32::from(shop.substitutable_hydrogens(atom)) >= needed))
}

/// The bond in front of a replacement in the tables, and the atoms after it.
pub(super) fn without_bond(structure: &Notation) -> (Option<char>, Notation) {
    let text = structure.as_str();
    let mut letters = text.chars();
    match letters.next() {
        Some(bond @ ('-' | '=' | '#')) => (Some(bond), Notation::new(letters.as_str())),
        Some(_) | None => (None, structure.clone()),
    }
}
