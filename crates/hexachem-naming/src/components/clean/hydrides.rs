//! Chains of atoms other than carbon: `tetraphosph`, `disilox`.

use super::look::{
    children_where, contradiction, count, group, is_group, is_locants, is_multiplier, is_suffix,
    joined, next_except, pay, position_count, suffix, text,
};
use crate::budget::Budget;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::suffixes::SuffixKind;
use crate::tree::terms::MultiplierKind;

/// The elements of Hantzsch-Widman names, the first to be named first. `AtomProperties`
const RING_ORDER: [&str; 23] = [
    "F", "Cl", "Br", "I", "O", "S", "Se", "Te", "N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb",
    "B", "Al", "Ga", "In", "Tl", "Hg",
];
/// The last elements for which a ring in `-ane` keeps this ending with six atoms.
const RING_ENDS_IN_ANE: [&str; 6] = ["O", "S", "Se", "Te", "Bi", "Hg"];
/// With one of these the name is read as a chain, as in `disiloxane`.
const USUAL_IN_CHAINS: [&str; 4] = ["Si", "Ge", "Sn", "Pb"];

/// `ComponentGenerator.processHeterogenousHydrides`
pub(super) fn build_hydrides(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_number = |part: &Part| matches!(part, Part::Multiplier(multiplier) if multiplier.kind != MultiplierKind::Group);
    for multiplier in children_where(tree, holder, is_number) {
        repeat_atom(tree, multiplier, budget)?;
    }
    for multiplier in children_where(tree, holder, is_number) {
        alternate_atoms(tree, multiplier, budget)?;
    }
    Ok(())
}

/// `tetraphosph` is a chain of four phosphorus atoms.
fn repeat_atom(tree: &mut Tree, multiplier: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    let (Some(times), Some(atom)) = (count(tree, multiplier), tree.next_sibling(multiplier)) else {
        return Ok(());
    };
    let Some(group) = group(tree, atom).filter(|atom| atom.subkind == GroupSubkind::HeteroStem)
    else {
        return Ok(());
    };
    if has_a_position_for_each(tree, multiplier, atom) {
        return Ok(());
    }
    let atoms = group.structure.as_str();
    let is_ane = |after: NodeId| matches!(tree.part(after), Part::Unsaturation(order) if *order == BondOrder::Single);
    if atoms == "B"
        && tree.previous_sibling(multiplier).is_none()
        && tree.next_sibling(atom).is_some_and(is_ane)
    {
        // A borane has bonds with three centres, and its name counts hydrogens too.
        let name = joined(tree, multiplier, atom);
        return Err(Refusal::NotCovered(format!("the cage of \"{name}ane\"")));
    }
    pay(budget, atoms.len().saturating_mul(usize::from(times)))?;
    let chain = Notation::new(&atoms.repeat(usize::from(times)));
    if let Some(group) = tree.node_mut(atom).part.group_mut() {
        group.structure = chain;
    }
    tree.detach(multiplier);
    Ok(())
}

/// `1,2-disulfanylpropane` has two groups, not a chain of two atoms.
fn has_a_position_for_each(tree: &Tree, multiplier: NodeId, atom: NodeId) -> bool {
    let before = tree.previous_sibling(multiplier);
    let positions = before.and_then(|before| position_count(tree, before));
    if positions != count(tree, multiplier).map(usize::from) {
        return false;
    }
    let mut after = tree.siblings_after(atom);
    let Some(ending) = after.find(|after| is_suffix(tree.part(*after))) else {
        return false;
    };
    // `3,3'-diselane-1,2-diyl` has a multiplier of its own for the suffix.
    let is_multiplied = tree
        .previous_sibling(ending)
        .is_some_and(|before| is_multiplier(tree.part(before)));
    let is_inline = suffix(tree, ending).is_some_and(|ending| ending.kind == SuffixKind::Inline);
    is_inline && !is_multiplied
}

/// `disilox` is silicon, oxygen, silicon.
fn alternate_atoms(
    tree: &mut Tree,
    multiplier: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_atom = |node: &NodeId| matches!(tree.part(*node), Part::Heteroatom(_));
    let Some(first) = tree.next_sibling(multiplier).filter(is_atom) else {
        return Ok(());
    };
    let Some(second) = tree.next_sibling(first).filter(is_atom) else {
        return Ok(());
    };
    let passed = |part: &Part| is_locants(part) || is_multiplier(part);
    let Some(ending) = next_except(tree, second, passed) else {
        return Ok(());
    };
    if let Part::Unsaturation(order) = tree.part(ending) {
        if *order == BondOrder::Single {
            refuse_ring(tree, first, second)?;
        }
        return build_alternating(tree, multiplier, (first, second), budget);
    }
    let is_ring = is_group(tree.part(ending))
        && text(tree, ending) == "an"
        && group(tree, ending).is_some_and(|ring| ring.subkind == GroupSubkind::HantzschWidman);
    let before = tree.previous_sibling(multiplier);
    let positions = before.and_then(|before| position_count(tree, before));
    let atoms = count(tree, multiplier).map(|times| usize::from(times) + 1);
    // A ring in the wrong order of elements is accepted when each atom has a position.
    if is_ring && positions != atoms {
        refuse_chain(tree, first, second)?;
    }
    Ok(())
}

fn build_alternating(
    tree: &mut Tree,
    multiplier: NodeId,
    (first, second): (NodeId, NodeId),
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let name = format!("{}{}", text(tree, multiplier), joined(tree, first, second));
    let times = usize::from(count(tree, multiplier).unwrap_or(1));
    let one = atom_text(tree, first);
    let other = atom_text(tree, second);
    pay(budget, (one.len() + other.len()).saturating_mul(times))?;
    let will_close = tree.previous_sibling(multiplier).is_some_and(|before| {
        matches!(
            tree.part(before),
            Part::Cyclo | Part::WrittenBicycle | Part::WrittenSpiro
        )
    });
    let structure = if will_close {
        format!("{other}{one}").repeat(times)
    } else {
        format!(
            "{}{one}",
            format!("{one}{other}").repeat(times.saturating_sub(1))
        )
    };
    let structure = Notation::new(&structure);
    let mut chain = Group::new(GroupKind::Chain, GroupSubkind::HeteroStem, structure);
    chain.labels = Labels::Numeric;
    if !will_close {
        chain.traits = vec![GroupTrait::Joiner];
    }
    let chain = tree.add(Node::new(Part::Group(Box::new(chain)), &name));
    tree.replace(second, chain)?;
    tree.detach(first);
    tree.detach(multiplier);
    Ok(())
}

fn structure_of(tree: &Tree, node: NodeId) -> &str {
    if let Part::Heteroatom(atom) = tree.part(node) {
        atom.structure.as_str()
    } else {
        ""
    }
}

/// The text of an atom inside a chain: `[SiH4]` is `[SiH?]`, since the neighbours decide how many
/// hydrogens are left.
fn atom_text(tree: &Tree, node: NodeId) -> String {
    let written = structure_of(tree, node);
    let Some((before, after)) = written.split_once('H') else {
        return written.to_owned();
    };
    match after.strip_prefix(|digit: char| digit.is_ascii_digit()) {
        Some(rest) => format!("{before}H?{rest}"),
        None => written.to_owned(),
    }
}

/// The symbol of the element, and its place in the order of ring names.
fn element_of(tree: &Tree, node: NodeId) -> Result<(&'static str, usize), Refusal> {
    let letters = structure_of(tree, node).trim_start_matches('[');
    let symbol = [2, 1].into_iter().find_map(|length| {
        let symbol = letters.get(..length)?;
        Element::from_symbol(symbol).map(Element::symbol)
    });
    let known = symbol.and_then(|symbol| {
        let place = RING_ORDER.iter().position(|known| *known == symbol)?;
        Some((symbol, place))
    });
    known.ok_or_else(|| {
        let name = text(tree, node);
        Refusal::NotCovered(format!("\"{name}\" in a chain of two elements in turn"))
    })
}

/// `ComponentGenerator.checkForAmbiguityWithHWring`
fn refuse_ring(tree: &Tree, first: NodeId, second: NodeId) -> Result<(), Refusal> {
    let (one, one_place) = element_of(tree, first)?;
    let (other, other_place) = element_of(tree, second)?;
    let is_chain_element = |symbol| USUAL_IN_CHAINS.contains(&symbol);
    if one_place < other_place
        && RING_ENDS_IN_ANE.contains(&other)
        && !is_chain_element(one)
        && !is_chain_element(other)
    {
        let name = joined(tree, first, second);
        return Err(contradiction(format!(
            "\"{name}\" names the atoms of a ring here, not of a chain"
        )));
    }
    Ok(())
}

/// `ComponentGenerator.checkForAmbiguityWithHeterogenousHydride`
fn refuse_chain(tree: &Tree, first: NodeId, second: NodeId) -> Result<(), Refusal> {
    let (_, one_place) = element_of(tree, first)?;
    let (_, other_place) = element_of(tree, second)?;
    if other_place < one_place {
        let name = joined(tree, first, second);
        return Err(contradiction(format!(
            "\"{name}\" names the atoms of a chain here, not of a ring"
        )));
    }
    Ok(())
}
