//! Words that replace the hydroxy group of an acid, as in `phosphoric acid diamide` and `acetic acid
//! hydrazide`.

use super::exchange::{put_in_place, take_acid_site};
use super::oxygens::{acid_oxygens, take_at};
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentKind;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::suffixes::parts::{fragment_of, refused};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::functions::FunctionalGroup;
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};

/// Applies the words behind an acid. `acid` is the last root or substituent of `word`, the word of
/// the acid. Nothing happens when the words follow another rule.
///
/// It comes early, so that prefixes and labels such as `N` see the new atoms.
/// `processAcidReplacingFunctionalClassNomenclature`
pub(crate) fn replace_by_words(
    draft: &mut Draft,
    acid: NodeId,
    word: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let rule = tree.word_group_of(word).map(|group| tree.part(group));
    let replaces =
        matches!(rule, Some(Part::Words(words)) if words.rule == WordRule::AcidReplacingGroup);
    if !replaces || tree.previous_sibling(word).is_some() {
        return Ok(());
    }
    let others: Vec<_> = tree.siblings_after(word).collect();
    for other in others {
        let Part::Word(data) = draft.tree.part(other) else {
            return Err(refused("a word was expected behind the acid"));
        };
        match data.kind {
            WordKind::Full => replace_by_group(draft, acid, other)?,
            WordKind::FunctionalTerm => replace_by_term(draft, acid, other, budget)?,
            WordKind::Substituent | WordKind::Polymer => {
                return Err(refused("this word cannot replace the oxygen of an acid"));
            }
        }
    }
    Ok(())
}

/// A word with substituents of its own, as `ethylamide`. The words are read from right to left, so
/// its atoms are ready. `processAcidReplacingFunctionalClassNomenclatureFullWord`
fn replace_by_group(draft: &mut Draft, acid: NodeId, word: NodeId) -> Result<(), Refusal> {
    let group = last_group(&draft.tree, word);
    let group = group.ok_or_else(|| refused("a word behind the acid has no group"))?;
    let name = draft.tree.node(group).text.clone();
    let parent = draft.tree.parent(group);
    if parent.is_none_or(|parent| draft.tree.children(parent).len() != 1) {
        return Err(refused(format!("{name} stands with something unexpected")));
    }
    let added = fragment_of(draft, group)?;
    let target = target_of(draft, acid)?;
    let mut oxygens = acid_oxygens(draft, target)?;
    let shop = &mut draft.workshop;
    let first = shop.fragment(added).first_atom();
    let first = first.ok_or_else(|| refused(format!("{name} has no atoms")))?;
    if is_amide(&name) {
        if shop.fragment(added).atoms().len() != 1 {
            return Err(refused(format!("{name} is not a single nitrogen")));
        }
        shop.atom_mut(first).neutralise();
        shop.set_locant(first, Locant::from_element(Element::NITROGEN, 0));
    }
    let oxygen = match draft.tree.node(word).locants.as_slice() {
        [] => oxygens.first().copied().ok_or_else(|| too_few(&name))?,
        [locant] => take_at(shop, &mut oxygens, locant)?,
        _ => return Err(refused(format!("{name} has more than one position"))),
    };
    shop.take_place_of(first, oxygen)?;
    take_acid_site(shop, oxygen)
}

/// What a word such as `1,2-dihydrazide` says.
struct Term {
    group: FunctionalGroup,
    name: Box<str>,
    count: usize,
    /// One for each oxygen, or none.
    positions: Vec<Locant>,
}

/// A word that is only the name of a function.
/// `processAcidReplacingFunctionalClassNomenclatureFunctionalWord`
fn replace_by_term(
    draft: &mut Draft,
    acid: NodeId,
    word: NodeId,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let term = read_term(draft, word)?;
    let target = target_of(draft, acid)?;
    let mut oxygens = acid_oxygens(draft, target)?;
    if term.count > oxygens.len() {
        return Err(too_few(&term.name));
    }
    let acid = fragment_of(draft, target)?;
    let shop = &mut draft.workshop;
    let chosen: Vec<AtomId> = if term.positions.is_empty() {
        oxygens.truncate(term.count);
        oxygens
    } else {
        let positions = term.positions.iter();
        positions
            .map(|locant| take_at(shop, &mut oxygens, locant))
            .collect::<Result<_, _>>()?
    };
    if is_amide(&term.name) {
        for oxygen in chosen {
            take_acid_site(shop, oxygen)?;
            shop.atom_mut(oxygen).element = Element::NITROGEN.into();
        }
        return Ok(());
    }
    let (structure, labels) = (&term.group.structure, &term.group.labels);
    let original = draw::fragment(shop, FragmentKind::Suffix, structure, labels, budget)?;
    if shop.atom_at(acid, &Locant::from_normal("2")).is_some() {
        // The numbers of the acid count, not those of the hydrazide.
        for atom in shop.fragment(original).atoms().to_vec() {
            shop.remove_locants(atom, |_| true);
        }
    }
    let mut parts = Vec::new();
    for primes in 1..term.count {
        parts.push(shop.copy_fragment(original, primes, budget)?);
    }
    // The original is for the first oxygen, and its atoms come last.
    parts.push(original);
    let (first, others) = chosen.split_first().ok_or_else(|| too_few(&term.name))?;
    for (oxygen, part) in others.iter().chain([first]).zip(parts) {
        let atom = shop.fragment(part).first_atom();
        let atom = atom.ok_or_else(|| refused(format!("{} has no atoms", term.name)))?;
        put_in_place(shop, *oxygen, (part, atom))?;
        take_acid_site(shop, *oxygen)?;
    }
    Ok(())
}

/// Takes the parts of the word apart. The multiplier and the positions leave the tree.
fn read_term(draft: &mut Draft, word: NodeId) -> Result<Term, Refusal> {
    let tree = &mut draft.tree;
    let odd = || refused("a word behind the acid has an unexpected part");
    let is_term = |tree: &Tree, node: &NodeId| matches!(tree.part(*node), Part::FunctionalTerm);
    let mut children = tree.children(word).iter().copied();
    let term = children.find(|node| is_term(tree, node)).ok_or_else(odd)?;
    let mut parts = tree.children(term).iter().rev().copied();
    let last = parts.next().ok_or_else(odd)?;
    let Part::FunctionalGroup(group) = tree.part(last) else {
        return Err(odd());
    };
    let group = group.clone();
    let mut before = parts.next();
    let mut used = Vec::new();
    let mut count = 1;
    if let Some(node) = before
        && let Part::Multiplier(multiplier) = tree.part(node)
    {
        count = usize::from(multiplier.count);
        used.push(node);
        before = parts.next();
    }
    let mut positions = Vec::new();
    if let Some(node) = before {
        let Part::Locants { at, .. } = tree.part(node) else {
            return Err(odd());
        };
        positions.clone_from(at);
        used.push(node);
        if positions.len() != count {
            return Err(refused(format!(
                "{} positions for {count}",
                positions.len()
            )));
        }
    }
    if parts.next().is_some() {
        return Err(odd());
    }
    for node in used {
        tree.detach(node);
    }
    let name = tree.node(last).text.clone();
    Ok(Term {
        group,
        name,
        count,
        positions,
    })
}

fn target_of(draft: &Draft, acid: NodeId) -> Result<NodeId, Refusal> {
    let mut parts = draft.tree.children(acid).iter().copied();
    let group = parts.find(|node| matches!(draft.tree.part(*node), Part::Group(_)));
    group.ok_or_else(|| refused("the acid has no group"))
}

/// The last group of the last part, going into brackets. `findRightMostGroupInBracket`
fn last_group(tree: &Tree, word: NodeId) -> Option<NodeId> {
    let mut place = word;
    loop {
        let mut children = tree.children(place).iter().rev().copied();
        place = children.find(|node| {
            matches!(
                tree.part(*node),
                Part::Bracket(_) | Part::Substituent | Part::Root
            )
        })?;
        if !matches!(tree.part(place), Part::Bracket(_)) {
            break;
        }
    }
    let mut parts = tree.children(place).iter().rev().copied();
    parts.find(|node| matches!(tree.part(*node), Part::Group(_)))
}

fn is_amide(name: &str) -> bool {
    matches!(name, "amide" | "amid")
}

fn too_few(name: &str) -> Refusal {
    refused(format!("the acid has too few oxygens for {name}"))
}
