//! Rings of carbon whose name counts them: `[10]annulen`, `pentacen`, `hexahelicen`.

use super::look::{children_where, contradiction, count, joined, pay, text};
use super::skeleton::ring_number;
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::{Group, GroupKind, GroupSubkind, Labels, Notation};
use crate::tree::part::Part;
use crate::tree::terms::HydrocarbonRings;

/// `ComponentGenerator.processHydroCarbonRings`
pub(super) fn build_hydrocarbons(
    tree: &mut Tree,
    holder: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::Annulen)) {
        let name = text(tree, node).to_owned();
        let structure = annulene(&name, budget)?;
        put_ring(tree, node, (&name, structure), Labels::Numeric)?;
    }
    for node in children_where(tree, holder, |part| {
        matches!(part, Part::HydrocarbonRings(_))
    }) {
        let Part::HydrocarbonRings(family) = tree.part(node) else {
            continue;
        };
        let family = *family;
        let multiplier = tree.previous_sibling(node);
        let counted = multiplier.and_then(|before| Some((before, count(tree, before)?)));
        let Some((multiplier, count)) = counted else {
            let name = text(tree, node);
            return Err(contradiction(format!("\"{name}\" needs a number of rings")));
        };
        let name = joined(tree, multiplier, node);
        let count = usize::from(count);
        if count < fewest(family) {
            return Err(contradiction(format!("\"{name}\" has too few rings")));
        }
        // The largest unit, of a polynaphthylene, has fourteen letters.
        pay(budget, count.saturating_mul(14))?;
        let structure = family_text(family, count)?;
        put_ring(tree, node, (&name, structure), Labels::FusedRing)?;
        tree.detach(multiplier);
    }
    Ok(())
}

fn put_ring(
    tree: &mut Tree,
    node: NodeId,
    (name, structure): (&str, String),
    labels: Labels,
) -> Result<(), Refusal> {
    let structure = Notation::new(&structure);
    let mut ring = Group::new(GroupKind::Ring, GroupSubkind::Ring, structure);
    ring.labels = labels;
    let ring = tree.add(Node::new(Part::Group(Box::new(ring)), name));
    tree.replace(node, ring)
}

/// `[10]annulen` is a ring of ten atoms with alternating bonds, `[10]annulyn` has a triple bond.
fn annulene(name: &str, budget: &mut Budget) -> Result<String, Refusal> {
    let unknown = || Refusal::Unknown {
        rest: name.to_owned(),
    };
    let inside = name.strip_prefix(['[', '(', '{']);
    let (size, word) = inside
        .and_then(|rest| rest.split_once([']', ')', '}']))
        .ok_or_else(unknown)?;
    let size = size.parse::<u32>().map_err(|_error| unknown())?;
    if size < 3 {
        return Err(contradiction(format!("\"{name}\" is too small for a ring")));
    }
    budget.spend(u64::from(size))?;
    let rest = usize::try_from(size - 2).map_err(|_error| unknown())?;
    let start = if word.eq_ignore_ascii_case("annulyn") {
        "C1#C"
    } else {
        "c1c"
    };
    Ok(format!("{start}{}1", "c".repeat(rest)))
}

/// With fewer rings the compound has another name, as anthracene has.
const fn fewest(family: HydrocarbonRings) -> usize {
    match family {
        HydrocarbonRings::Acene | HydrocarbonRings::Aphene | HydrocarbonRings::Helicene => 4,
        HydrocarbonRings::Alene => 5,
        HydrocarbonRings::Naphthylene => 3,
        HydrocarbonRings::Phenylene => 2,
    }
}

/// The rings in the order of the atoms that OPSIN uses. The rules for fused rings label them.
fn family_text(family: HydrocarbonRings, count: usize) -> Result<String, Refusal> {
    Ok(match family {
        HydrocarbonRings::Acene => {
            let forth = shared(2..=count, "c", "c")?;
            let back = shared((3..=count).rev(), "c", "c")?;
            format!("c1ccc{forth}ccc{back}c12")
        }
        HydrocarbonRings::Aphene => {
            let above = (count - 1) / 2;
            let forth = shared(2..=above + 1, "c", "c")?;
            let level = shared(above + 2..=count, "cc", "")?;
            let level_back = shared((above + 2..=count).rev(), "cc", "")?;
            let back = shared((3..=above + 1).rev(), "c", "c")?;
            // The last bond of the first row closes ring 2 at the end of the text.
            format!("c1ccc{forth}{level}ccc{level_back}{back}c12")
        }
        HydrocarbonRings::Alene => {
            let first = "c".repeat(count - 3);
            let second = "c".repeat(count - 2);
            format!("c1{first}c2{second}c12")
        }
        HydrocarbonRings::Phenylene => {
            format!("c1cccc2{}c12", "c3ccccc3".repeat(count - 1))
        }
        HydrocarbonRings::Naphthylene => {
            format!("c1cccc2cc3{}c3cc12", "c4cc5ccccc5cc4".repeat(count - 1))
        }
        HydrocarbonRings::Helicene => {
            let forth = shared(2..=count, "ccc", "")?;
            let back = shared((3..=count).rev(), "c", "")?;
            format!("c1c{forth}cccc{back}c12")
        }
    })
}

/// Atoms with one ring number each, and other atoms before and behind them.
fn shared(
    numbers: impl Iterator<Item = usize>,
    before: &str,
    behind: &str,
) -> Result<String, Refusal> {
    let one = |number| Ok(format!("{before}{}{behind}", ring_number(number)?));
    numbers.map(one).collect()
}
