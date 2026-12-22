//! What stands behind the stem of a sugar: suffixes that change its chain, and the ring.

use std::mem;

use super::anomers;
use super::parts::{contradiction, sugar};
use crate::budget::Budget;
use crate::draft::{Draft, Sites};
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::GroupSubkind;
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::table_enum::TableValue as _;
use crate::tree::word_rules::WordRule;

/// The sugars whose table text is an open chain, with what is known about it so far.
#[derive(Debug)]
pub(super) struct Stem {
    pub(super) group: NodeId,
    pub(super) fragment: FragmentId,
    pub(super) family: Family,
    /// The carbon of the carbonyl group, which a ring makes the anomeric one.
    pub(super) carbonyl: AtomId,
    ring: Ring,
}

/// Where the carbonyl group is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Family {
    Aldose,
    Ketose,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ring {
    Open,
    Closed,
}

/// Settles the sugars of a substituent or a root: the suffixes that change the chain, the ring, and
/// alpha or beta. Suffixes that stay get their position. `ComponentProcessor.processCarbohydrates`
///
/// It comes after `D` and `L`, and before the meaning of the other positions is looked for, because
/// those rules would not know alpha and beta.
pub(crate) fn settle(draft: &mut Draft, part: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    for group in draft.tree.children(part).to_vec() {
        budget.spend(1)?;
        let Some(subkind) = sugar(&draft.tree, group).map(|sugar| sugar.subkind) else {
            continue;
        };
        let missing = || contradiction("a sugar has no fragment");
        let fragment = draft.fragment(group).ok_or_else(missing)?;
        let anomeric = take_anomeric(draft, group, fragment)?;
        let aldoses = [
            GroupSubkind::CarbohydrateStemAldose,
            GroupSubkind::SystematicAldose,
        ];
        let family = if aldoses.contains(&subkind) {
            Family::Aldose
        } else if subkind == GroupSubkind::CarbohydrateStemKetose {
            Family::Ketose
        } else {
            if let Some(carbon) = anomeric {
                settle_fixed(draft, (group, subkind), (fragment, carbon), budget)?;
            }
            continue;
        };
        let missing = || contradiction("the stem of a sugar has no carbonyl group");
        let mut stem = Stem {
            group,
            fragment,
            family,
            carbonyl: anomeric.ok_or_else(missing)?,
            ring: Ring::Open,
        };
        stem.settle(draft, budget)?;
    }
    Ok(())
}

/// The atom that the table names for the suffixes. No later rule may use it for them.
fn take_anomeric(
    draft: &mut Draft,
    group: NodeId,
    fragment: FragmentId,
) -> Result<Option<AtomId>, Refusal> {
    let Some(sugar) = draft.tree.node_mut(group).part.group_mut() else {
        return Ok(None);
    };
    let sites = mem::take(&mut sugar.suffix_sites);
    let wrong = || contradiction("a sugar does not have the one anomeric carbon of its table");
    match sites[..] {
        [] => Ok(None),
        [rank] => {
            let atom = draft.workshop.atom_of_rank(fragment, rank);
            atom.map(Some).ok_or_else(wrong)
        }
        _ => Err(wrong()),
    }
}

/// A sugar that the tables draw with its ring. It has no suffix, apart from the furanoses of apiose,
/// whose alpha or beta is in the table.
fn settle_fixed(
    draft: &mut Draft,
    (group, subkind): (NodeId, GroupSubkind),
    (fragment, carbon): (FragmentId, AtomId),
    budget: &mut Budget,
) -> Result<(), Refusal> {
    if subkind != GroupSubkind::ApioFuranose {
        return anomers::apply(draft, group, fragment, carbon, budget);
    }
    let next = draft.tree.next_sibling(group);
    if let Some(suffix) = next.filter(|id| draft.tree.part(*id).suffix().is_some()) {
        draft.set_sites(suffix, Sites::Fixed(vec![carbon]));
    }
    Ok(())
}

impl Stem {
    /// Goes through the parts behind the stem in the order of the name, as OPSIN does. The first
    /// part that does not belong to a sugar ends it.
    fn settle(&mut self, draft: &mut Draft, budget: &mut Budget) -> Result<(), Refusal> {
        let mut next = draft.tree.next_sibling(self.group);
        while let Some(node) = next {
            budget.spend(1)?;
            next = draft.tree.next_sibling(node);
            let part = draft.tree.part(node);
            if let Some(suffix) = part.suffix() {
                let name = suffix.name;
                self.apply_suffix(draft, node, name, budget)?;
            } else if let Part::SugarRing(size) = *part {
                if self.ring == Ring::Closed {
                    return Err(contradiction("a sugar has two rings"));
                }
                self.close_named_ring(draft, node, size, budget)?;
                self.ring = Ring::Closed;
            } else if !may_stand_behind_stem(part) {
                break;
            }
        }
        if self.ring == Ring::Open && self.needs_ring(&draft.tree) {
            self.close_usual_ring(draft, budget)?;
        }
        Ok(())
    }

    fn apply_suffix(
        &mut self,
        draft: &mut Draft,
        node: NodeId,
        name: SuffixName,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        use SuffixName as S;
        if matches!(name, S::Dialdose | S::AricAcid | S::Arate) {
            if self.family != Family::Aldose || self.ring == Ring::Closed {
                let name = name.as_table();
                let reason = format!("{name} needs an aldose whose ring is not closed yet");
                return Err(contradiction(reason));
            }
            self.change_both_ends(draft, name, budget)?;
            draft.tree.detach(node);
        } else if is_uronic(name) {
            let end = draft.workshop.chain_length(self.fragment);
            draft.tree.node_mut(node).locants = vec![Locant::from_normal(&end.to_string())];
        } else if matches!(name, S::Ulose | S::Osulose) {
            // Behind a ring the suffix itself makes the ketone.
            if self.ring == Ring::Open {
                self.make_ketones(draft, node, name, budget)?;
                draft.tree.detach(node);
            }
        } else if matches!(name, S::Itol | S::Yl | S::Glycoside) {
            if name == S::Glycoside && is_alone(&draft.tree, self.group) {
                let reason = "a glycoside needs a word before it, as in methyl glucopyranoside";
                return Err(contradiction(reason));
            }
            let carbonyl = draft.workshop.atom(self.carbonyl).locants().first();
            let missing = || contradiction("the anomeric carbon of a sugar has no number");
            let carbonyl = carbonyl.cloned().ok_or_else(missing)?;
            draft.tree.node_mut(node).locants = vec![carbonyl];
        }
        Ok(())
    }

    /// Whether a name without a ring size means a ring: with alpha or beta, and in `glucosyl` and
    /// `glucuronosyl`.
    fn needs_ring(&self, tree: &Tree) -> bool {
        let suffix = |id| tree.part(id).suffix().map(|suffix| suffix.name);
        let mut after = tree.siblings_after(self.group).map(suffix);
        let first = after.next().flatten();
        let is_glycosyl = first == Some(SuffixName::Yl)
            || (first.is_some() && after.next().flatten() == Some(SuffixName::Yl));
        is_glycosyl || anomers::term(tree, self.group).is_some()
    }
}

/// The suffixes at the other end of the chain. In practice they stand behind ketoses too.
const fn is_uronic(name: SuffixName) -> bool {
    matches!(
        name,
        SuffixName::Uronamide
            | SuffixName::Uronate
            | SuffixName::UronicAcid
            | SuffixName::Urononitrile
            | SuffixName::Uronoyl
    )
}

const fn may_stand_behind_stem(part: &Part) -> bool {
    matches!(
        part,
        Part::Locants { .. }
            | Part::WrittenLocants(_)
            | Part::WrittenLocantSets
            | Part::Multiplier(_)
            | Part::Unsaturation(_)
    )
}

/// Whether no other word goes with the word of this group.
fn is_alone(tree: &Tree, group: NodeId) -> bool {
    let words = tree.word_group_of(group).map(|words| tree.part(words));
    matches!(words, Some(Part::Words(words)) if words.rule == WordRule::Simple)
}
