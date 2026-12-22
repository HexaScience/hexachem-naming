//! What a trivial name has more than its structure, as the methyl groups of `p-xylene`.

use super::groups::find;
use super::parts::{group, group_mut, positions, refused};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::replace::{ElementLabel, Replacement};
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{
    Added, Addition, AdditionPlace, AtomPlace, Group, GroupSubkind, Labels, Notation,
};

/// Where an addition goes, once the positions of the name are known.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Target {
    atom: AtomId,
    source: Source,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Source {
    Name,
    Table,
}

/// Adds everything that the tables list for a group. `processXyleneLikeNomenclature`
pub(super) fn add(
    draft: &mut Draft,
    node: NodeId,
    fragment: FragmentId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let Some(data) = group(&draft.tree, node) else {
        return Ok(());
    };
    // The rules for rings use the bond of a Hantzsch-Widman ending such as `-oline`.
    let is_for_ring = |addition: &Addition| {
        data.subkind == GroupSubkind::HantzschWidman && matches!(addition.what, Added::Bond(_))
    };
    if data.additions.iter().all(is_for_ring) {
        return Ok(());
    }
    let data = data.clone();
    let named = named_places(draft, node, &data, fragment)?;
    let title = draft.tree.node(node).text.clone();
    let mut is_usual = false;

    // OPSIN makes all new groups before it joins the first one, so their atoms are in this order.
    let mut groups = Vec::new();
    for addition in &data.additions {
        if let Added::Group(text) = &addition.what {
            let label = |label: &Locant| Labels::Listed(vec![vec![label.clone()]]);
            let labels = addition.label.as_ref().map_or(Labels::None, label);
            let kind = FragmentKind::Group(data.kind, data.subkind);
            groups.push(draw::fragment(
                &mut draft.workshop,
                kind,
                text,
                &labels,
                budget,
            )?);
        }
    }
    let mut groups = groups.into_iter();
    for (addition, name) in data.additions.iter().zip(named) {
        budget.spend(1)?;
        let shop = &mut draft.workshop;
        is_usual |= name.is_none() && matches!(addition.place, AdditionPlace::Usual(_));
        let target = target(shop, fragment, addition, name, &title)?;
        match &addition.what {
            Added::Group(_) => {
                let new = groups.next();
                let new = new.ok_or_else(|| refused("a group to add is missing"))?;
                join(shop, new, target.atom)?;
            }
            Added::Heteroatom(text) => replace(shop, target.atom, text, budget)?,
            Added::Bond(order) => raise(shop, fragment, target, *order)?,
        }
    }
    if is_usual {
        let reason = format!("{title} describes multiple structures");
        draft.doubt(reason);
    }
    Ok(())
}

/// The positions in front of the group that say where the additions go, one for each. They leave
/// the tree. `None` for each addition when the positions are about something else.
fn named_places(
    draft: &mut Draft,
    node: NodeId,
    data: &Group,
    fragment: FragmentId,
) -> Result<Vec<Option<Locant>>, Refusal> {
    let count = data.additions.len();
    let nothing = vec![None; count];
    let Some(before) = draft.tree.previous_sibling(node) else {
        return Ok(nothing);
    };
    let Some(at) = positions(&draft.tree, before) else {
        return Ok(nothing);
    };
    // `3-sulfanilylurea`: the acyl group binds at 3. Its amino group is always at 4.
    let next = draft.tree.next_sibling(node);
    let is_acyl = next.is_some_and(|next| draft.tree.node(next).text.as_ref() == "yl");
    if is_acyl && draft.tree.node(node).text.as_ref() == "sulfanil" {
        group_mut(&mut draft.tree, node)?.front_locants.clear();
        return Ok(nothing);
    }
    let Some(implied) = count.checked_sub(at.len()) else {
        return Ok(nothing);
    };
    let first = data.additions.first();
    let may_leave_one = first.is_some_and(|first| matches!(first.what, Added::Group(_)));
    if implied > usize::from(may_leave_one) {
        return Ok(nothing);
    }
    if data.front_locants.is_empty() {
        let title = &draft.tree.node(node).text;
        return Err(refused(format!("{title} takes no position in front of it")));
    }
    let are_allowed = at.iter().all(|locant| data.front_locants.contains(locant));
    // `4-xylene` leaves the first methyl group at 1, where it is anyway.
    let starts_at_one = || first.map_or(Ok(false), |first| is_at_one(draft, fragment, first));
    if !are_allowed || implied == 1 && !starts_at_one()? {
        return Ok(nothing);
    }
    let mut named = vec![None; implied];
    named.extend(at.iter().cloned().map(Some));
    draft.tree.detach(before);
    group_mut(&mut draft.tree, node)?.front_locants.clear();
    Ok(named)
}

fn is_at_one(draft: &Draft, fragment: FragmentId, first: &Addition) -> Result<bool, Refusal> {
    let (AdditionPlace::Fixed(place) | AdditionPlace::Usual(place)) = &first.place else {
        return Err(refused("a group takes one position more"));
    };
    let atom = find(&draft.workshop, fragment, place)?;
    let label = draft.workshop.atom(atom).locants().first();
    Ok(label.is_some_and(|label| label.as_str() == "1"))
}

fn target(
    shop: &Workshop,
    fragment: FragmentId,
    addition: &Addition,
    name: Option<Locant>,
    title: &str,
) -> Result<Target, Refusal> {
    let source = if name.is_some() {
        Source::Name
    } else {
        Source::Table
    };
    let atom = match (name, &addition.place) {
        (Some(locant), _) => find(shop, fragment, &AtomPlace::Locant(locant))?,
        (None, AdditionPlace::Fixed(place) | AdditionPlace::Usual(place)) => {
            find(shop, fragment, place)?
        }
        (None, AdditionPlace::Required | AdditionPlace::Unstated) => {
            return Err(refused(format!("{title} requires an allowed locant")));
        }
    };
    Ok(Target { atom, source })
}

fn join(shop: &mut Workshop, new: FragmentId, target: AtomId) -> Result<(), Refusal> {
    let data = shop.fragment(new);
    let (from, order) = match data.open_ends.as_slice() {
        [] => (data.entry_or_first(), BondOrder::Single),
        [end] => (Some(end.atom), end.order),
        _ => return Err(refused("a group to add has too many open ends")),
    };
    let from = from.ok_or_else(|| refused("a group to add has no atoms"))?;
    shop.fragment_mut(new).open_ends.clear();
    shop.absorb_with_bond(from, target, order)?;
    Ok(())
}

/// `FragmentManager.replaceAtomWithSmiles`
fn replace(
    shop: &mut Workshop,
    target: AtomId,
    text: &Notation,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut aside = Workshop::default();
    let drawn = draw::fragment(&mut aside, FragmentKind::Other, text, &Labels::None, budget)?;
    let [atom] = *aside.fragment(drawn).atoms() else {
        return Err(refused("an atom is replaced by one atom only"));
    };
    let new = Replacement::from(aside.atom(atom));
    shop.change_element(target, new, ElementLabel::None)
}

/// The double bond of a ring of five atoms can still move when the name does not place it, as in
/// `imidazoline`.
fn raise(
    shop: &mut Workshop,
    fragment: FragmentId,
    target: Target,
    order: BondOrder,
) -> Result<(), Refusal> {
    let bond = shop.raise_next_bond(target.atom, order)?;
    let data = *shop.bond(bond);
    let ends = data.ends();
    let is_loose = target.source == Source::Table
        && data.order == BondOrder::Double
        && shop.fragment(fragment).atoms().len() == 5
        && ends.iter().all(|end| shop.atom(*end).in_ring);
    if is_loose {
        shop.bond_mut(bond).order = BondOrder::Single;
        for end in ends {
            shop.atom_mut(end).conjugation = Conjugation::Pending;
        }
    }
    Ok(())
}
