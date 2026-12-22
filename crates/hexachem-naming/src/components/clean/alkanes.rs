//! Chains of carbon: `dodec`, `tert-but`, `isoprop`.

use super::look::{children_where, contradiction, is_suffix, lose_trait, pay, text};
use crate::budget::Budget;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, GroupTrait, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{AlkaneShape, LocantStyle};

/// Adds up the numbers of a name such as `do-dec`.
/// `ComponentGenerator.formAlkaneStemsFromComponents`
pub(super) fn add_chains(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let mut length = 0;
    let mut name = String::new();
    for node in children_where(tree, holder, |part| matches!(part, Part::AlkaneCount(_))) {
        let Part::AlkaneCount(count) = tree.part(node) else {
            continue;
        };
        length += usize::from(*count);
        name.push_str(text(tree, node));
        let next = tree.next_sibling(node);
        if next.is_some_and(|next| matches!(tree.part(next), Part::AlkaneCount(_))) {
            tree.detach(node);
            continue;
        }
        pay(budget, length)?;
        let structure = Notation::new(&"C".repeat(length));
        let mut chain = Group::new(GroupKind::Chain, GroupSubkind::AlkaneStem, structure);
        chain.labels = Labels::Numeric;
        chain.traits = vec![GroupTrait::Joiner];
        let chain = tree.add(Node::new(Part::Group(Box::new(chain)), &name));
        tree.replace(node, chain)?;
        length = 0;
        name.clear();
    }
    Ok(())
}

/// Branches the chain behind `iso`, `sec`, `tert` or `neo`.
/// `ComponentGenerator.processAlkaneStemModifications`
pub(super) fn shape_chains(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::AlkaneShape(_))) {
        let written = text(tree, node).to_owned();
        let shape = shape_of(tree, node)?;
        let chain = tree.next_sibling(node);
        tree.detach(node);
        let chain = chain.ok_or_else(|| no_chain(&written))?;
        let has_suffix = tree
            .children(holder)
            .iter()
            .any(|child| is_suffix(tree.part(*child)));
        let Part::Group(group) = &mut tree.node_mut(chain).part else {
            return Err(no_chain(&written));
        };
        let is_amyl = group.subkind == GroupSubkind::Amyl;
        let is_chain = group.kind == GroupKind::Chain && group.subkind == GroupSubkind::AlkaneStem;
        if !is_amyl && !is_chain {
            return Err(no_chain(&written));
        }
        let length = if is_amyl {
            5
        } else {
            group.structure.as_str().len()
        };
        if shape == AlkaneShape::Normal {
            // A methyl or ethyl group has one shape only, so the letter is the position N.
            if length <= 2 && written == "n-" {
                let nitrogen = Part::Locants {
                    style: LocantStyle::Plain,
                    at: vec![Locant::from_normal("N")],
                };
                let nitrogen = tree.add(Node::new(nitrogen, &written));
                tree.put_before(chain, nitrogen)?;
            }
            continue;
        }
        let (branched, labels) = branch(shape, length, is_amyl || has_suffix)?;
        // The first sign of `-CCCCC` says how amyl binds.
        let bond = group.structure.as_str().get(..1).filter(|_| is_amyl);
        group.structure = Notation::new(&format!("{}{branched}", bond.unwrap_or("")));
        group.labels = labels;
        lose_trait(group, GroupTrait::Joiner);
    }
    Ok(())
}

fn no_chain(written: &str) -> Refusal {
    contradiction(format!("no chain follows \"{written}\""))
}

fn shape_of(tree: &Tree, node: NodeId) -> Result<AlkaneShape, Refusal> {
    let Part::AlkaneShape(shape) = tree.part(node) else {
        return Err(no_chain(text(tree, node)));
    };
    let by_letter = || match text(tree, node) {
        "n-" => Some(AlkaneShape::Normal),
        "i-" => Some(AlkaneShape::Iso),
        "s-" => Some(AlkaneShape::Secondary),
        _ => None,
    };
    shape.or_else(by_letter).ok_or_else(|| Refusal::Unknown {
        rest: text(tree, node).to_owned(),
    })
}

/// The structure of a branched chain and its labels. The chain binds at the first atom.
fn branch(
    shape: AlkaneShape,
    length: usize,
    has_suffix: bool,
) -> Result<(String, Labels), Refusal> {
    let word = shape.as_table();
    let shortest = match shape {
        AlkaneShape::Normal => 1,
        AlkaneShape::Iso | AlkaneShape::Secondary => 3,
        AlkaneShape::Tertiary => 4,
        AlkaneShape::Neo => 5,
    };
    let Some(longer) = length.checked_sub(shortest) else {
        return Err(contradiction(format!(
            "\"{word}\" needs a chain of at least {shortest} atoms, and this one has {length}"
        )));
    };
    let rest = "C".repeat(longer);
    let unclear = |reason: &str| Err(contradiction(format!("\"{word}\" {reason}")));
    let structure = match shape {
        AlkaneShape::Normal => rest,
        AlkaneShape::Tertiary if length > 8 => {
            return unclear("has no agreed meaning on a chain of more than eight atoms");
        }
        // The common compounds of this name have two branched ends.
        AlkaneShape::Tertiary if length == 8 => "C(C)(C)CC(C)(C)C".to_owned(),
        AlkaneShape::Tertiary => format!("C(C)(C)C{rest}"),
        AlkaneShape::Iso if length == 3 && !has_suffix => {
            return unclear("has no meaning on propane alone");
        }
        AlkaneShape::Iso if length == 8 && !has_suffix => "C(C)(C)CC(C)(C)C".to_owned(),
        AlkaneShape::Iso => {
            let mut labels: Vec<_> = (1..length - 1)
                .map(|number| vec![Locant::from_normal(&number.to_string())])
                .collect();
            labels.extend([Vec::new(), Vec::new()]);
            return Ok((format!("{rest}C(C)C"), Labels::Listed(labels)));
        }
        AlkaneShape::Secondary if !has_suffix => {
            return unclear("has no meaning on a chain without a suffix");
        }
        AlkaneShape::Secondary => format!("C(C)C{rest}"),
        AlkaneShape::Neo => format!("{rest}CC(C)(C)C"),
    };
    Ok((structure, Labels::None))
}
