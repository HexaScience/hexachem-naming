//! Ring systems that databases number in another way than the rules.

use crate::draft::Draft;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;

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
