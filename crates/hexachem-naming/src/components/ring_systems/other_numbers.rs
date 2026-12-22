//! Ring systems that databases number in another way than the rules.

use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::rings::fusion::benzo::{BenzoNumbers, benzo_numbers};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;

/// Two benzene rings on a ring of seven atoms, with one atom between them at 5 and two atoms at 10
/// and 11.
const RING_OF_SEVEN: [&str; 4] = ["4a", "5a", "9a", "11a"];

/// The same with a ring of eight atoms, three of them at 5 to 7 and one at 12.
const RING_OF_EIGHT: [&str; 4] = ["4a", "7a", "11a", "12a"];

/// `benzo[b][1]benzazepine` has its nitrogen at 5: heteroatoms get low numbers, FR-5.4. The
/// programs that write such names give the numbers in the other direction, with nitrogen at 11.
/// Only the fusion of `benzo` to a benzo ring is written so; `dibenzo[b,f]azepine` has the usual
/// numbers everywhere.
pub(super) fn doubt(draft: &mut Draft, ring: NodeId) -> Result<(), Refusal> {
    let name = draft.tree.node(ring).text.clone();
    if !name.starts_with("benzo[") || !name.contains("]benz") {
        return Ok(());
    }
    let fragment = draft.workshop.fragment(draft.fragment_of(ring)?);
    let atoms = fragment.atoms().iter();
    let labels = atoms.filter_map(|atom| draft.workshop.atom(*atom).locants().first());
    let mut fused: Vec<_> = labels
        .map(Locant::as_str)
        .filter(|label| label.ends_with(|last: char| last.is_ascii_lowercase()))
        .collect();
    fused.sort_unstable_by_key(|label| (label.len(), *label));
    if fused == RING_OF_SEVEN || fused == RING_OF_EIGHT {
        draft.doubt(format!("the direction of the numbers of {name}"));
    }
    Ok(())
}

/// `3-benzothiophene` is 1-benzothiophene with the numbers of the other direction. The ring is
/// clear, but in `4-chloro-3-benzothiophene` nobody knows which direction the 4 follows. In
/// `4-benzofuran` the oxygen would leave its ring for the benzene ring, so the 4 is rather about
/// something else. OPSIN takes both as they are.
pub(super) fn doubt_benzo(draft: &mut Draft, at: NodeId, ring: NodeId) -> Result<(), Refusal> {
    let system = draft.fragment_of(ring)?;
    let is_clear = match benzo_numbers(&draft.workshop, system) {
        BenzoNumbers::Lowest => true,
        BenzoNumbers::OtherDirection => !has_other_position(&draft.tree, at),
        BenzoNumbers::OutsideRing => false,
    };
    if !is_clear {
        // The hydrogen of `4H-4,1-benzoxazine` would be on oxygen, so the numbers or the hydrogen
        // are of another ring.
        for hydrogen in draft.tree.siblings_before(at) {
            let node = draft.tree.node(hydrogen);
            let atom = node.locants.first();
            let atom = atom.and_then(|locant| draft.workshop.atom_at(system, locant));
            if node.part == Part::IndicatedHydrogen
                && atom.is_some_and(|atom| draft.workshop.has_no_hydrogen_place(atom))
            {
                let reason = "a hydrogen is at the number of an oxygen or sulfur";
                return Err(refused(reason));
            }
        }
        let numbers = &draft.tree.node(at).text;
        let name = &draft.tree.node(ring).text;
        draft.doubt(format!("the numbers {numbers} before benzo and {name}"));
    }
    Ok(())
}

/// Whether the word of a node has a position besides this one.
fn has_other_position(tree: &Tree, at: NodeId) -> bool {
    let is_word = |node: &NodeId| matches!(tree.part(*node), Part::Word(_));
    let mut above = std::iter::successors(Some(at), |node| tree.parent(*node));
    let word = above.find(is_word).unwrap_or(at);
    tree.descendants(word).any(|node| {
        let has_position = matches!(tree.part(node), Part::Locants { .. });
        node != at && (has_position || !tree.node(node).locants.is_empty())
    })
}
