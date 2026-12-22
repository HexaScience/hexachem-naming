//! The two hydrogens inside the ring of porphyrin.

use super::parts::{children, refused};
use crate::draft::Draft;
use crate::fragment::atoms::Conjugation;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

/// Each nitrogen and the one across the ring.
const OPPOSITE: [(&str, &str); 4] = [("21", "23"), ("22", "24"), ("23", "21"), ("24", "22")];

/// The hydrogens are on 21 and 23, unless the name puts them on other nitrogens. The second one of
/// `22H-porphyrin` is on 24. `porphyrin-21,24-diide` is what is left when the hydrogens at 21 and
/// 24 are gone; OPSIN takes the hydrogens of 21 and 23 all the same.
pub(super) fn place_hydrogens(draft: &mut Draft, node: NodeId) -> Result<(), Refusal> {
    let tree = &draft.tree;
    let written = nitrogens(tree, node, |part| *part == Part::IndicatedHydrogen);
    let added = nitrogens(tree, node, |part| matches!(part, Part::Hydro(_)));
    if written.is_empty() && !added.is_empty() {
        return Ok(());
    }
    let is_ide = |part: &Part| part.suffix().is_some_and(|it| it.name == SuffixName::Ide);
    let ions = nitrogens(tree, node, is_ide);
    let named = if written.is_empty() { &ions } else { &written };
    let places = match named.as_slice() {
        [] => vec!["21", "23"],
        [only] => {
            let pair = OPPOSITE.iter().find(|(from, _)| from == only);
            pair.map_or_else(Vec::new, |(from, to)| vec![*from, *to])
        }
        several => several.to_vec(),
    };
    let fragment = draft.fragment_of(node)?;
    // The drawing has them at 21 and 23.
    let shop = &mut draft.workshop;
    shop.fragment_mut(fragment).indicated_hydrogens.clear();
    for place in places.into_iter().filter(|place| !written.contains(place)) {
        let atom = shop.atom_at(fragment, &Locant::from_normal(place));
        let atom = atom.ok_or_else(|| refused("porphyrin has no nitrogen at its place"))?;
        shop.atom_mut(atom).conjugation = Conjugation::None;
    }
    Ok(())
}

/// The inner nitrogens that parts of one kind beside the ring are about.
fn nitrogens(tree: &Tree, node: NodeId, kind: impl Fn(&Part) -> bool) -> Vec<&'static str> {
    let Some(unit) = tree.parent(node) else {
        return Vec::new();
    };
    let parts = children(tree, unit, kind).into_iter();
    let locants = parts.flat_map(|part| &tree.node(part).locants);
    locants
        .filter_map(|at| {
            let mut names = OPPOSITE.iter().map(|(name, _)| *name);
            names.find(|name| *name == at.as_str())
        })
        .collect()
}
