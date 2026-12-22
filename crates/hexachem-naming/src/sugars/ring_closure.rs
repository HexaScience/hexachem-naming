//! The ring of a sugar: a hydroxy group of the chain adds to the carbonyl group.

use super::anomers::{self, Anomer};
use super::parts::{atom_at, contradiction, end_oxygen, not_covered, positions};
use super::stems::Stem;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;

/// The numbers of the two carbons that the oxygen of the ring joins, the anomeric one first.
#[derive(Debug, Clone, Copy)]
struct RingEnds {
    anomeric: u32,
    other: u32,
}

impl Stem {
    /// Closes the ring of a part such as `pyran`, and takes the part out of the tree. The name can
    /// give both ends, as in `hexodialdo-1,5-pyranose`.
    /// `ComponentProcessor.cycliseCarbohydrateAndApplyAlphaBetaStereo`
    pub(super) fn close_named_ring(
        &mut self,
        draft: &mut Draft,
        node: NodeId,
        size: u8,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let before = draft.tree.previous_sibling(node);
        let is_double = |id| {
            let part = draft.tree.part(id);
            matches!(part, Part::Multiplier(_) | Part::WrittenLocantSets)
        };
        if before.is_some_and(is_double) {
            return Err(not_covered("a sugar with two rings, as in difuranose"));
        }
        let named = before.and_then(|id| Some((id, positions(&draft.tree, id)?)));
        let ends = match named {
            None => self.usual_ends(draft, size)?,
            Some((id, at)) => {
                let ends = named_ends(at, size)?;
                draft.tree.detach(id);
                ends
            }
        };
        self.close(draft, ends, budget)?;
        draft.tree.detach(node);
        Ok(())
    }

    /// Closes the ring that is meant when the name gives no size: six atoms, and five for ribose,
    /// fructose and chains without a carbon 5.
    /// `ComponentProcessor.applyUnspecifiedRingSizeCyclisationIfPresent`
    pub(super) fn close_usual_ring(
        &mut self,
        draft: &mut Draft,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let fifth = Locant::from_normal("5");
        let has_fifth = draft.workshop.atom_at(self.fragment, &fifth).is_some();
        let stem = draft.tree.node(self.group).text.as_ref();
        let size = if has_fifth && !["rib", "fruct"].contains(&stem) {
            6
        } else {
            5
        };
        let ends = self.usual_ends(draft, size)?;
        self.close(draft, ends, budget)
    }

    fn usual_ends(&self, draft: &Draft, size: u8) -> Result<RingEnds, Refusal> {
        let missing = || contradiction("the carbonyl group of a sugar has no number");
        let anomeric = anomers::number(&draft.workshop, self.carbonyl).ok_or_else(missing)?;
        let other = (anomeric + u32::from(size)).saturating_sub(2);
        Ok(RingEnds { anomeric, other })
    }

    fn close(
        &mut self,
        draft: &mut Draft,
        ends: RingEnds,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let term = anomers::term(&draft.tree, self.group);
        let is_reversed = ends.anomeric > ends.other;
        if is_reversed && term.is_some_and(|(_, anomer)| anomer != Anomer::Unspecified) {
            let reason = "alpha or beta of a sugar whose ring starts at its other end";
            return Err(not_covered(reason));
        }
        let shop = &mut draft.workshop;
        let anomeric = Locant::from_normal(&ends.anomeric.to_string());
        let carbon = atom_at(shop, self.fragment, &anomeric)?;
        // OPSIN goes on without a carbonyl group, and the oxygen of the ring then oxidises the
        // carbon.
        let missing = || contradiction(format!("the sugar has no carbonyl group at {anomeric}"));
        let double = end_oxygen(shop, carbon, BondOrder::Double);
        let (carbonyl, _) = double.ok_or_else(missing)?;
        let other = Locant::from_normal(&format!("O{}", ends.other));
        let oxygen = shop.atom_at(self.fragment, &other);
        let oxygen = oxygen.filter(|atom| shop.has_room_for(*atom, BondOrder::Single));
        let missing = || {
            let other = ends.other;
            contradiction(format!(
                "the sugar has no hydroxy group at {other} for its ring"
            ))
        };
        let oxygen = oxygen.ok_or_else(missing)?;
        shop.bond_mut(carbonyl).order = BondOrder::Single;
        shop.add_bond(carbon, oxygen, BondOrder::Single)?;
        // OPSIN binds a glycoside to the usual carbon even when the name gives the ring another.
        self.carbonyl = carbon;
        anomers::apply(draft, self.group, self.fragment, carbon, budget)
    }
}

fn named_ends(at: &[Locant], size: u8) -> Result<RingEnds, Refusal> {
    let numbers = at.iter().map(|locant| locant.as_str().parse::<u32>().ok());
    let [Some(anomeric), Some(other)] = numbers.collect::<Vec<_>>()[..] else {
        let reason = "a ring size of a sugar needs the numbers of two carbons or none";
        return Err(contradiction(reason));
    };
    if anomeric.abs_diff(other) + 2 != u32::from(size) {
        let reason = format!("a sugar ring from {anomeric} to {other} does not have {size} atoms");
        return Err(contradiction(reason));
    }
    Ok(RingEnds { anomeric, other })
}
