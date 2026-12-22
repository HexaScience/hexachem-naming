//! The lambda convention: `1lambda4,3-` says that the atom at 1 has four bonds.

use super::locant_text::{position, without_dash};
use super::look::{
    children_where, contradiction, count, group, is_group, is_locants, is_multiplier, pay, text,
};
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::terms::{LocantStyle, PolySpiro};

/// One entry of the list. At least one of the two is there.
struct Entry {
    place: Option<Locant>,
    bonds: Option<u8>,
}

/// What the entries are about.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Target {
    /// The atoms that follow, one for each entry.
    Atoms,
    /// The whole ring system. Its first component takes the positions as well, as in
    /// `1lambda4,3-benzothiazole`.
    SystemWithPositions,
    /// The group or the ring system.
    System,
}

/// `ComponentGenerator.processLambdaConvention`
pub(super) fn read_lambda(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_fused = children_where(tree, holder, is_group).len() > 1;
    for node in children_where(tree, holder, |part| matches!(part, Part::WrittenLambda)) {
        let written = text(tree, node).to_owned();
        let entries = without_dash(&written).split(',').map(read_entry);
        let entries = entries.collect::<Result<Vec<_>, Refusal>>()?;
        match target(tree, node, entries.len(), is_fused) {
            Target::Atoms => {
                let atoms = multiply_atoms(tree, node, budget)?;
                give_to_atoms(tree, &atoms, entries, &written)?;
                tree.detach(node);
            }
            Target::System => {
                put_before(tree, node, &entries)?;
                if let Some(place) = entries.iter().find(|entry| entry.bonds.is_none()) {
                    let place = place.place.as_ref().map_or("", Locant::as_str);
                    return Err(contradiction(format!(
                        "\"{written}\" gives no number of bonds for position {place}"
                    )));
                }
                tree.detach(node);
            }
            Target::SystemWithPositions => {
                put_before(tree, node, &entries)?;
                let at: Option<Vec<_>> = entries.into_iter().map(|entry| entry.place).collect();
                let at = at.ok_or_else(|| {
                    contradiction(format!(
                        "\"{written}\" gives no position in the ring system"
                    ))
                })?;
                let style = LocantStyle::Plain;
                tree.node_mut(node).part = Part::Locants { style, at };
            }
        }
    }
    Ok(())
}

/// Reads `1lambda4`, `lambda^5`, `N`.
fn read_entry(written: &str) -> Result<Entry, Refusal> {
    let lower = written.to_ascii_lowercase();
    let Some(start) = lower.rfind("lambda") else {
        let place = Some(position(written)?);
        return Ok(Entry { place, bonds: None });
    };
    let digits = lower.trim_end_matches(|sign: char| !sign.is_ascii_digit());
    let digits = digits.get(start..).unwrap_or("");
    let number = digits.trim_start_matches(|sign: char| !sign.is_ascii_digit());
    let bonds = number.parse().map_err(|_error| Refusal::Unknown {
        rest: written.to_owned(),
    })?;
    let place = written.get(..start).filter(|place| !place.is_empty());
    Ok(Entry {
        place: place.map(position).transpose()?,
        bonds: Some(bonds),
    })
}

fn target(tree: &Tree, node: NodeId, entries: usize, is_fused: bool) -> Target {
    let mut atoms = 0;
    let mut times = 1;
    let mut follower = None;
    for next in tree.siblings_after(node) {
        if matches!(tree.part(next), Part::Heteroatom(_)) {
            atoms += times;
            times = 1;
        } else if let Some(count) = count(tree, next) {
            times = usize::from(count);
        } else {
            follower = Some(next);
            break;
        }
    }
    let ring = follower.and_then(|next| group(tree, next));
    if entries == atoms {
        // In a fused system the positions are those of the whole system, not of this ring.
        let is_ring =
            is_fused && ring.is_some_and(|ring| ring.subkind == GroupSubkind::HantzschWidman);
        return if is_ring {
            Target::System
        } else {
            Target::Atoms
        };
    }
    let Some(follower) = follower else {
        return Target::System;
    };
    let is_benzo = is_fused
        && tree.next_sibling(node) == Some(follower)
        && ring.is_some()
        && matches!(text(tree, follower), "benzo" | "benz")
        && tree.next_sibling(follower).is_some_and(|next| {
            !is_locants(tree.part(next)) && !matches!(tree.part(next), Part::WrittenFusion)
        });
    let is_same_spiro = matches!(
        tree.part(follower),
        Part::PolySpiro(PolySpiro::Spirobi | PolySpiro::Spiroter)
    );
    if is_benzo || is_same_spiro {
        Target::SystemWithPositions
    } else {
        Target::System
    }
}

/// The atoms behind the term, one part for each: `dithia` becomes `thia` twice.
fn multiply_atoms(
    tree: &mut Tree,
    node: NodeId,
    budget: &mut Budget,
) -> Result<Vec<NodeId>, Refusal> {
    let is_atom_or_number =
        |part: &Part| is_multiplier(part) || matches!(part, Part::Heteroatom(_));
    let row = tree.siblings_after(node);
    let row: Vec<_> = row
        .take_while(|next| is_atom_or_number(tree.part(*next)))
        .collect();
    let mut atoms = Vec::new();
    let mut multiplier = None;
    for next in row {
        if let Some(count) = count(tree, next) {
            if multiplier.is_some() {
                break;
            }
            multiplier = Some((next, usize::from(count)));
            continue;
        }
        if let Some((multiplier, times)) = multiplier.take() {
            pay(budget, times)?;
            for _ in 1..times {
                let copy = tree.copy(next, budget)?.first().map(|(_, copy)| *copy);
                if let Some(copy) = copy {
                    tree.put_before(next, copy)?;
                    atoms.push(copy);
                }
            }
            tree.detach(multiplier);
        }
        // Behind its copies, so that the positions follow the order of the tree.
        atoms.push(next);
    }
    Ok(atoms)
}

fn give_to_atoms(
    tree: &mut Tree,
    atoms: &[NodeId],
    entries: Vec<Entry>,
    written: &str,
) -> Result<(), Refusal> {
    if atoms.len() != entries.len() {
        return Err(contradiction(format!(
            "\"{written}\" does not fit the atoms that follow"
        )));
    }
    for (atom, entry) in atoms.iter().zip(entries) {
        let node = tree.node_mut(*atom);
        node.locants = entry.place.into_iter().collect();
        if let Part::Heteroatom(atom) = &mut node.part {
            atom.lambda = entry.bonds;
        }
    }
    Ok(())
}

/// Adds a part for each entry with a number of bonds.
fn put_before(tree: &mut Tree, node: NodeId, entries: &[Entry]) -> Result<(), Refusal> {
    for entry in entries {
        if let Some(bonds) = entry.bonds {
            let mut lambda = Node::added(Part::Lambda(bonds));
            lambda.locants = entry.place.iter().cloned().collect();
            let lambda = tree.add(lambda);
            tree.put_before(node, lambda)?;
        }
    }
    Ok(())
}
