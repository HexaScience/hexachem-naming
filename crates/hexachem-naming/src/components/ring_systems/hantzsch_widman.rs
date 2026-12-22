//! Names such as `1,3-oxazole`: heteroatoms in front of an ending for the size of the ring.

use crate::budget::Budget;
use crate::components::place::parts::{children, group, is_group, previous_of, refused};
use crate::draft::Draft;
use crate::fragment::fragments::FragmentId;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::rings::hantzsch_widman::{
    NameRule, NamedHeteroatom, RingName, RingPart, known_name, place_heteroatoms,
};
use crate::rings::positions::Positions;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::suffixes::SuffixKind;

/// Puts the heteroatoms of all these names into their rings. `processHW`
pub(in crate::components) fn build(
    draft: &mut Draft,
    unit: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let groups = children(&draft.tree, unit, is_group);
    let place = if groups.len() > 1 {
        RingPart::Fused
    } else {
        RingPart::Alone
    };
    for node in groups {
        budget.spend(1)?;
        let subkind = group(&draft.tree, node).map(|group| group.subkind);
        if subkind == Some(GroupSubkind::HantzschWidman) {
            build_one(draft, unit, node, place)?;
        }
    }
    Ok(())
}

fn build_one(
    draft: &mut Draft,
    unit: NodeId,
    node: NodeId,
    place: RingPart,
) -> Result<(), Refusal> {
    let ring = draft.fragment_of(node)?;
    let tree = &draft.tree;
    let is_heteroatom = |id: &NodeId| matches!(tree.part(*id), Part::Heteroatom(_));
    let mut prefixes: Vec<_> = tree
        .siblings_before(node)
        .take_while(is_heteroatom)
        .collect();
    prefixes.reverse();
    let heteroatoms = prefixes
        .iter()
        .map(|prefix| read(tree, *prefix))
        .collect::<Result<Vec<_>, _>>()?;

    let ending = tree.node(node).text.to_string();
    let mut name = String::new();
    for prefix in &prefixes {
        let text = &tree.node(*prefix).text;
        name.push_str(text.strip_suffix('a').unwrap_or(text));
    }
    name.push_str(&ending);
    if heteroatoms.iter().all(|atom| atom.position.is_none()) && !heteroatoms.is_empty() {
        refuse_other_meaning(tree, node, &name)?;
    }
    let ring_name = RingName {
        name: &name,
        ending: &ending,
        place,
    };
    let positions = place_heteroatoms(&mut draft.workshop, ring, ring_name, &heteroatoms)?;
    if positions == Positions::Assumed && !is_clear_in_fusion(&draft.tree, node) {
        let doubt = format!("the positions of the heteroatoms in {name}");
        draft.doubt(doubt);
    }
    // `benzoxazole` and `benzodioxin` have one usual meaning, `benzazepine` has several.
    let has_custom = match (draft.workshop.fragment(ring).atoms().len(), &*heteroatoms) {
        (5, atoms) => {
            atoms.len() <= 2 || atoms.iter().all(|atom| atom.element == Element::NITROGEN)
        }
        (6, [first, second]) => {
            let is_usual = [Element::OXYGEN, Element::SULFUR].contains(&first.element);
            is_usual && first.element == second.element
        }
        _ => false,
    };
    if heteroatoms.iter().any(|atom| atom.position.is_none()) && !has_custom {
        draft.open_benzo_rings.insert(node);
    }
    for prefix in prefixes {
        draft.tree.detach(prefix);
    }
    place_double_bonds(draft, unit, node, ring)?;
    if name == "thithiazol" {
        charge_sulfur(draft, node, ring);
    }
    draft.tree.node_mut(node).text = name.into();
    Ok(())
}

/// The element, the position and the valence of `1lambda4-thia`.
fn read(tree: &Tree, node: NodeId) -> Result<NamedHeteroatom, Refusal> {
    let data = tree.node(node);
    let Part::Heteroatom(heteroatom) = &data.part else {
        return Err(refused("a heteroatom was expected"));
    };
    let symbol = heteroatom.structure.as_str();
    let symbol = symbol.trim_matches(['[', ']']);
    let end = symbol.find(|letter: char| !letter.is_ascii_alphabetic());
    let symbol = end.map_or(symbol, |end| symbol.split_at(end).0);
    // `[SiH4]` has the symbol before its hydrogens.
    let bare = symbol.strip_suffix('H').filter(|bare| !bare.is_empty());
    let element = Element::from_symbol(bare.unwrap_or(symbol));
    let missing = || refused(format!("{} is no single heteroatom", data.text));
    Ok(NamedHeteroatom {
        element: element.ok_or_else(missing)?,
        position: data.locants.first().cloned(),
        valence: heteroatom.lambda,
    })
}

/// `seleninic` is the class name of acids, and `thiol` alone is a suffix.
fn refuse_other_meaning(tree: &Tree, node: NodeId, name: &str) -> Result<(), Refusal> {
    let Some(known) = known_name(name) else {
        return Ok(());
    };
    if !tree.node(node).skipped.is_empty() {
        return Ok(());
    }
    let next = tree.next_sibling(node);
    let suffix = next.filter(|next| tree.node(*next).locants.is_empty());
    let suffix = suffix.and_then(|next| tree.part(next).suffix());
    let ends_in = |wanted| suffix.is_some_and(|suffix| suffix.name == wanted);
    let is_other = match known.rule {
        NameRule::NotAcid => ends_in(SuffixName::Ic),
        NameRule::NotBare => next.is_none() || ends_in(SuffixName::Ate),
        NameRule::Usual | NameRule::Blocked | NameRule::Saturated | NameRule::Alone => false,
    };
    if is_other {
        return Err(refused(format!("{name} is probably not meant as a ring")));
    }
    Ok(())
}

/// The heteroatoms of `benzothiazine` are found by the fusion, and a prefix such as `oxazolo` is
/// clear by convention.
fn is_clear_in_fusion(tree: &Tree, node: NodeId) -> bool {
    let before = previous_of(tree, node, is_group);
    let is_benzo = before.is_some_and(|before| is_benzo(tree, before));
    is_benzo || tree.node(node).skipped.as_ref() == "o"
}

/// Whether a group is the `benzo` of a fusion name.
pub(super) fn is_benzo(tree: &Tree, node: NodeId) -> bool {
    matches!(tree.node(node).text.as_ref(), "benz" | "benzo")
}

/// `delta2-oxazoline` has its double bond at 2. Without a position it is an ordinary one.
fn place_double_bonds(
    draft: &mut Draft,
    unit: NodeId,
    node: NodeId,
    ring: FragmentId,
) -> Result<(), Refusal> {
    for delta in children(&draft.tree, unit, |part| *part == Part::Delta) {
        if let Some(locant) = draft.tree.node(delta).locants.first() {
            let atom = draft.workshop.atom_at(ring, locant);
            let missing = || refused(format!("the ring has no position {locant}"));
            let atom = atom.ok_or_else(missing)?;
            draft.workshop.raise_next_bond(atom, BondOrder::Double)?;
        } else {
            let part = Node::added(Part::Unsaturation(BondOrder::Double));
            let part = draft.tree.add(part);
            draft.tree.put_after(node, part)?;
        }
        draft.tree.detach(delta);
    }
    Ok(())
}

/// `dithiazolium` has its charge on sulfur and not on nitrogen.
fn charge_sulfur(draft: &mut Draft, node: NodeId, ring: FragmentId) {
    let tree = &draft.tree;
    let suffix = tree.next_sibling(node).filter(|next| {
        let suffix = tree.part(*next).suffix();
        let is_charge = suffix.is_some_and(|suffix| suffix.kind == SuffixKind::Charge);
        is_charge && tree.node(*next).locants.is_empty()
    });
    let shop = &draft.workshop;
    let mut atoms = shop.fragment(ring).atoms().iter();
    let sulfur = atoms.find(|atom| shop.atom(**atom).element == Element::SULFUR);
    let locant = sulfur.and_then(|atom| shop.atom(*atom).locants().first().cloned());
    if let (Some(suffix), Some(locant)) = (suffix, locant) {
        draft.tree.node_mut(suffix).locants = vec![locant];
    }
}
