//! Names of rings that are used in more than one way.

use super::look::{
    contradiction, is_locants, is_suffix, joined, position_count, positions, suffix, text,
};
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Added, Addition, AdditionPlace, Notation};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::terms::LocantStyle;

/// `thiophenol` is phenol with sulfur for oxygen, not a hydroxy group on thiophene.
pub(super) fn refuse_thiophenol(tree: &Tree, node: NodeId) -> Result<(), Refusal> {
    let Some(ending) = tree.next_sibling(node) else {
        return Ok(());
    };
    let before = tree.previous_sibling(node);
    let positions = before.and_then(|before| position_count(tree, before));
    let is_phenol = &*tree.node(node).skipped != "e"
        && is_suffix(tree.part(ending))
        && text(tree, ending).starts_with("ol");
    if is_phenol && positions != Some(1) {
        let name = joined(tree, node, ending);
        return Err(contradiction(format!(
            "\"{name}\" is a phenol, not a ring with sulfur"
        )));
    }
    Ok(())
}

/// `2-chromene` often means a double bond at 2 in a ring that has only this one outside of the
/// benzene ring.
pub(super) fn correct_chromene(tree: &mut Tree, node: NodeId) {
    let before = tree.previous_sibling(node);
    let place = before.and_then(|before| positions(tree, before));
    let is_double_bond = matches!(place, Some([place]) if matches!(place.as_str(), "2" | "3"));
    // In front of a suffix the position belongs to the suffix.
    let is_open = tree
        .next_sibling(node)
        .is_none_or(|next| is_locants(tree.part(next)));
    if !is_double_bond || !is_open {
        return;
    }
    if let Some(ring) = tree.node_mut(node).part.group_mut() {
        ring.structure = Notation::new("O1CCCc2ccccc12");
        ring.additions = vec![Addition {
            what: Added::Bond(BondOrder::Double),
            place: AdditionPlace::Required,
            label: None,
        }];
        ring.front_locants = vec![Locant::from_normal("2"), Locant::from_normal("3")];
    }
}

/// The ketone of `anthrone` and its kin is at 9 when the name gives no position. Rule C-315.2.
pub(super) fn correct_middle_ring(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let has_position = tree
        .previous_sibling(node)
        .is_some_and(|before| is_locants(tree.part(before)));
    let Some(ending) = tree.next_sibling(node).filter(|_| !has_position) else {
        return Ok(());
    };
    let Some(name) = suffix(tree, ending).map(|suffix| suffix.name) else {
        return Ok(());
    };
    let is_xanthene = matches!(
        text(tree, node),
        "xanth" | "thioxanth" | "selenoxanth" | "telluroxanth"
    );
    if name == SuffixName::One {
        // The atom 10 of xanthone is the oxygen, and has no hydrogen.
        let is_carbocycle = !is_xanthene && text(tree, node) != "xanthen";
        let hydrogen = is_carbocycle.then(|| {
            let mut hydrogen = Node::added(Part::AddedHydrogen);
            hydrogen.locants = vec![Locant::from_normal("10")];
            hydrogen
        });
        let nine = Part::Locants {
            style: LocantStyle::Plain,
            at: vec![Locant::from_normal("9")],
        };
        for new in hydrogen.into_iter().chain([Node::added(nine)]) {
            let new = tree.add(new);
            tree.put_before(ending, new)?;
        }
        return Ok(());
    }
    // `xanthic acid` is an acid of carbon, oxygen and sulfur.
    if is_xanthene && matches!(name, SuffixName::Ic | SuffixName::Ate) {
        let name = joined(tree, node, ending);
        return Err(contradiction(format!(
            "\"{name}\" does not come from xanthene"
        )));
    }
    Ok(())
}
