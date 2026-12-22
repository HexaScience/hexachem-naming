//! Gives each configuration a part of its own, with its position.

use super::locant_text::{position, without_dash};
use super::look::{children_where, contradiction, count, group, is_group, positions, suffix, text};
use super::stereo_text::{double_bond, face, read_bracket};
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::terms::{LocantStyle, StereoTerm, WrittenStereo};

/// `ComponentGenerator.processStereochemistry`
pub(super) fn read_stereo(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    let mut placed_double_bonds = Vec::new();
    for node in children_where(tree, holder, |part| matches!(part, Part::Stereo(_))) {
        let Part::Stereo(term) = tree.part(node) else {
            continue;
        };
        match term {
            StereoTerm::Written(WrittenStereo::Bracket) => {
                let terms = read_bracket(text(tree, node))?;
                put_before(tree, node, terms)?;
                tree.detach(node);
            }
            StereoTerm::Written(WrittenStereo::EOrZ) => {
                let written = text(tree, node).to_owned();
                let term = double_bond(&written).ok_or(Refusal::Unknown { rest: written })?;
                tree.node_mut(node).part = Part::Stereo(term);
                if take_position(tree, node) {
                    placed_double_bonds.push(node);
                }
            }
            StereoTerm::Written(WrittenStereo::AlphaOrBeta) => read_faces(tree, node)?,
            StereoTerm::Written(WrittenStereo::RelativeCisTrans) => read_relative(tree, node)?,
            StereoTerm::CisTrans(_) => {
                take_position(tree, node);
            }
            StereoTerm::Bridge(_) => place_bridge_side(tree, node),
            StereoTerm::OpticalRotation => read_rotation(tree, node)?,
            StereoTerm::Chiral { .. }
            | StereoTerm::DoubleBond(_)
            | StereoTerm::OpenDoubleBond
            | StereoTerm::Face(_)
            | StereoTerm::Axial { .. }
            | StereoTerm::SugarPrefix(_)
            | StereoTerm::Handed(_)
            | StereoTerm::Racemic
            | StereoTerm::Relative => {}
        }
    }
    repeat_positions(tree, &placed_double_bonds)
}

fn put_before(tree: &mut Tree, node: NodeId, new: Vec<Node>) -> Result<(), Refusal> {
    for one in new {
        let one = tree.add(one);
        tree.put_before(node, one)?;
    }
    Ok(())
}

fn plain(at: Vec<Locant>) -> Node {
    let style = LocantStyle::Plain;
    Node::added(Part::Locants { style, at })
}

/// The part before a term, when it is one position. It may stand in the substituent before.
fn position_before(tree: &Tree, node: NodeId) -> Option<(NodeId, Locant)> {
    let before = tree.previous_leaf(node)?;
    if let [one] = positions(tree, before)? {
        Some((before, one.clone()))
    } else {
        None
    }
}

/// Moves the position in front of a term into the term.
/// `ComponentGenerator.assignLocantUsingPreviousElementIfPresent`
fn take_position(tree: &mut Tree, node: NodeId) -> bool {
    let Some((before, place)) = position_before(tree, node) else {
        return false;
    };
    tree.node_mut(node).locants = vec![place];
    tree.detach(before);
    true
}

/// The position of `3-exo-amino` is also the one of the amine, so it stays, unless the term
/// belongs to a bridged ring. `ComponentGenerator.processLocantAssigningForEndoExoSynAnti`
fn place_bridge_side(tree: &mut Tree, node: NodeId) {
    let Some((before, place)) = position_before(tree, node) else {
        return;
    };
    tree.node_mut(node).locants = vec![place];
    let ring = tree
        .siblings_after(node)
        .find(|after| is_group(tree.part(*after)));
    let Some(ring) = ring else {
        return;
    };
    let is_bridged = group(tree, ring)
        .is_some_and(|ring| ring.subkind == GroupSubkind::CyclicUnsaturableHydrocarbon)
        || tree
            .previous_sibling(ring)
            .is_some_and(|before| matches!(tree.part(before), Part::WrittenBicycle));
    if is_bridged {
        tree.detach(before);
    }
}

/// Reads `3beta,4,12alpha-`. The positions are also those of substituents, unless a compound with
/// two known faces follows. `ComponentGenerator.processUnbracketedAlphaBetaStereochemistry`
fn read_faces(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let written = text(tree, node).to_owned();
    let mut terms = Vec::new();
    let mut at = Vec::new();
    for one in without_dash(&written).split(',') {
        let word = one.trim_start_matches(|digit: char| digit.is_ascii_digit());
        let digits = one.strip_suffix(word).unwrap_or(one);
        if let Some(side) = face(word).filter(|_| !digits.is_empty()) {
            let place = position(digits)?;
            let mut term = Node::new(Part::Stereo(StereoTerm::Face(side)), one);
            term.locants = vec![place.clone()];
            terms.push(term);
            at.push(place);
        } else {
            at.push(position(one)?);
        }
    }
    let has_faces =
        |after: NodeId| group(tree, after).is_some_and(|group| !group.face_order.is_empty());
    let is_mixed = terms.len() != at.len();
    let needs_positions = is_mixed || !tree.siblings_after(node).any(has_faces);
    put_before(tree, node, terms)?;
    if needs_positions {
        let at = tree.add(plain(at));
        tree.put_after(node, at)?;
    }
    tree.detach(node);
    Ok(())
}

/// Reads the positions of `r-1,t-2,c-4-`, which are those of the substituents. The term stays as
/// it is written: no rule uses it yet. `ComponentGenerator.processRelativeCisTrans`
fn read_relative(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let written = text(tree, node).to_owned();
    let place = |one: &str| {
        let place = ["c-", "t-", "r-"]
            .iter()
            .find_map(|word| one.strip_prefix(word));
        position(place.ok_or_else(|| Refusal::Unknown {
            rest: written.clone(),
        })?)
    };
    let at = without_dash(&written).split(',').map(place);
    let at = at.collect::<Result<_, Refusal>>()?;
    let at = tree.add(plain(at));
    tree.put_after(node, at)
}

/// `(+/-)` says that both mirror images are there. `ComponentGenerator.processOpticalRotation`
fn read_rotation(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let written = text(tree, node);
    // OPSIN knows the spellings `(+/-)` and `(+-)` only, and drops the others that it accepts.
    if written.contains('+') && without_dash(written).contains('-') {
        let term = Node::new(Part::Stereo(StereoTerm::Racemic), written);
        put_before(tree, node, vec![term])?;
    }
    Ok(())
}

/// `2E,4Z-diene` has the positions of the double bonds in the terms only, so they are written
/// again. `ComponentGenerator.duplicateLocantFromStereoTermIfAdjacentToEneOrYlidene`
fn repeat_positions(tree: &mut Tree, terms: &[NodeId]) -> Result<(), Refusal> {
    for row in terms
        .chunk_by(|one, other| tree.next_sibling(*one) == Some(*other))
        .collect::<Vec<_>>()
    {
        let Some(last) = row.last() else {
            continue;
        };
        let mut next = tree.next_sibling(*last);
        if row.len() > 1 {
            let times = next.and_then(|next| count(tree, next));
            if times.map(usize::from) != Some(row.len()) {
                continue;
            }
            next = next.and_then(|multiplier| tree.next_sibling(multiplier));
        }
        let Some(next) = next else {
            continue;
        };
        let is_double = if let Part::Unsaturation(order) = tree.part(next) {
            *order == BondOrder::Double
        } else if let Some(suffix) = suffix(tree, next) {
            suffix.name == SuffixName::Ylidene
        } else {
            continue;
        };
        if !is_double {
            let (term, next) = (text(tree, *last), text(tree, next));
            return Err(contradiction(format!(
                "\"{term}\" needs a double bond, and \"{next}\" follows"
            )));
        }
        let at = row.iter().flat_map(|term| tree.node(*term).locants.clone());
        let at = plain(at.collect());
        let at = tree.add(at);
        tree.put_after(*last, at)?;
    }
    Ok(())
}
