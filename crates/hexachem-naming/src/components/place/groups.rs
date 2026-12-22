//! The atoms of a group, from the tables and from the name.

use super::parts::{group, refused};
use super::{additions, greek};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::{AtomId, Hydrogens};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::workshop::Workshop;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::groups::{AtomPlace, AtomRank, GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

/// Gives a group its fragment. `ComponentProcessor.resolveGroup`
///
/// What the tables add to the structure comes right after its own atoms, so their ranks hold.
pub(in crate::components) fn draw_group(
    draft: &mut Draft,
    node: NodeId,
    vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let missing = || refused("a group was expected");
    let data = group(&draft.tree, node).ok_or_else(missing)?.clone();
    let kind = FragmentKind::Group(data.kind, data.subkind);
    let shop = &mut draft.workshop;
    let fragment = draw::fragment(shop, kind, &data.structure, &data.labels, budget)?;
    draft.set_fragment(node, fragment);
    additions::add(draft, node, fragment, budget)?;

    let shop = &mut draft.workshop;
    if let Some(entry) = &data.entry {
        shop.fragment_mut(fragment).entry = Some(find(shop, fragment, entry)?);
    }
    for rank in &data.acid_sites {
        let site = at_rank(shop, fragment, *rank)?;
        shop.fragment_mut(fragment).acid_sites.push(site);
    }
    if has_usual_configuration(data.kind, &draft.tree.node(node).text) {
        let atoms = draft.workshop.fragment(fragment).atoms();
        draft.assumed.extend(atoms);
    }
    greek::label(draft, node, fragment, vocabulary, budget)?;

    let shop = &mut draft.workshop;
    let atoms = shop.fragment(fragment).atoms().to_vec();
    if let (Some(states), 1) = (&data.oxidation, atoms.len()) {
        shop.fragment_mut(fragment).usual_oxidation = states.common.last().copied();
    }
    if data.kind == GroupKind::ElementaryAtom {
        // Phosphorus is one atom of phosphorus, and phosphane has the hydrogens.
        for atom in atoms {
            shop.atom_mut(atom).hydrogens = Hydrogens::AsWritten;
        }
    }
    Ok(())
}

/// Whether a table holds the most usual form of a compound with several. `Proline` stands for the
/// L form and for all of them, and muconic acid has three forms with names of their own.
fn has_usual_configuration(kind: GroupKind, text: &str) -> bool {
    kind == GroupKind::AminoAcid || text == "mucon"
}

/// The atom at a place that a table names.
pub(super) fn find(
    shop: &Workshop,
    fragment: FragmentId,
    place: &AtomPlace,
) -> Result<AtomId, Refusal> {
    match place {
        AtomPlace::Rank(rank) => at_rank(shop, fragment, *rank),
        AtomPlace::Locant(locant) => {
            let atom = shop.atom_at(fragment, locant);
            atom.ok_or_else(|| refused(format!("a group has no position {locant}")))
        }
    }
}

pub(super) fn at_rank(
    shop: &Workshop,
    fragment: FragmentId,
    rank: AtomRank,
) -> Result<AtomId, Refusal> {
    let atom = shop.atom_of_rank(fragment, rank);
    atom.ok_or_else(|| refused("a table names an atom that its group does not have"))
}

/// Uses `(2+)` or `(II)` behind a metal, and the state that a name such as `ferrous` has.
/// `processChargeAndOxidationNumberSpecification`
pub(in crate::components) fn set_charge(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let fragment = draft.fragment_of(node)?;
    let atom = draft.workshop.fragment(fragment).first_atom();
    let Some(data) = group(&draft.tree, node) else {
        return Ok(());
    };
    let is_named = data.subkind == GroupSubkind::OusIcAtom;
    let named = data.oxidation.as_ref().filter(|_| is_named);
    let named = named.and_then(|states| states.common.first().copied());
    if let (Some(state), Some(atom)) = (named, atom) {
        draft.workshop.atom_mut(atom).oxidation = Some(state);
    }
    let (Some(next), Some(atom)) = (draft.tree.next_sibling(node), atom) else {
        return Ok(());
    };
    let atom = draft.workshop.atom_mut(atom);
    if let Part::Charge(charge) = draft.tree.part(next) {
        atom.charge = *charge;
    } else if let Part::OxidationNumber(state) = draft.tree.part(next) {
        atom.oxidation = Some(*state);
    } else {
        return Ok(());
    }
    draft.tree.detach(next);
    Ok(())
}
