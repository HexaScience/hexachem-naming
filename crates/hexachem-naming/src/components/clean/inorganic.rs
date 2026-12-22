//! `tetrafluoroborate`, `hexafluorophosphoric acid` and the like: the substituents are around one
//! charged atom, and the oxygen atoms of the acid are not there.

use super::look::{count, group, lose_trait, suffix, text};
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, GroupTrait, Notation};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;

/// The atom of the acid. Several names have the same one.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Centre {
    Boron,
    Antimony,
    Arsenic,
    Phosphorus,
    Silicon,
}

impl Centre {
    fn of_name(name: &str) -> Option<Self> {
        match name {
            "bor" => Some(Self::Boron),
            "antimon" => Some(Self::Antimony),
            "arsen" => Some(Self::Arsenic),
            _ if name.starts_with("phosph") => Some(Self::Phosphorus),
            _ if name.starts_with("silic") => Some(Self::Silicon),
            _ => None,
        }
    }

    const fn ion(self) -> &'static str {
        match self {
            Self::Boron => "[B-]",
            Self::Antimony => "[Sb-]",
            Self::Arsenic => "[As-]",
            Self::Phosphorus => "[P-]",
            Self::Silicon => "[Si|6-2]",
        }
    }

    /// The ion of `fluoroborate`, whose name leaves out the number of fluorine atoms. The names
    /// with arsenic and phosphorus are not used in this way.
    const fn fluoride(self) -> Option<&'static str> {
        match self {
            Self::Boron => Some("F[B-](F)(F)F"),
            Self::Antimony => Some("F[Sb-](F)(F)(F)(F)F"),
            Self::Silicon => Some("F[Si|6-2](F)(F)(F)(F)F"),
            Self::Arsenic | Self::Phosphorus => None,
        }
    }

    const fn hydrogens(self) -> &'static str {
        match self {
            Self::Boron | Self::Antimony | Self::Arsenic | Self::Phosphorus => ".[H+]",
            Self::Silicon => ".[H+].[H+]",
        }
    }
}

/// The end of the name: the acid or the anion.
struct Ending {
    is_acid: bool,
    /// The suffix, when the group does not hold it.
    suffix: Option<NodeId>,
}

pub(super) fn correct_centre(tree: &mut Tree, node: NodeId) {
    let Some(centre) = Centre::of_name(text(tree, node)) else {
        return;
    };
    let Some(ending) = ending(tree, node) else {
        return;
    };
    let holder = tree.parent(node);
    let before = holder.and_then(|holder| tree.previous_sibling(holder));
    let Some(before) = before else {
        return;
    };
    if !matches!(tree.part(before), Part::Substituent | Part::Bracket(_)) {
        return;
    }
    let parts = tree.children(before);
    let Some(first) = parts.first().copied() else {
        return;
    };
    let is_fluoro = group(tree, first).is_some() && matches!(text(tree, first), "fluoro" | "fluor");
    let ion = if parts.len() == 1 && is_fluoro {
        let ion = centre.fluoride();
        if ion.is_some() {
            tree.detach(before);
        }
        ion
    } else {
        let has_others = tree.previous_sibling(before).is_some();
        let is_complete = match (centre, count(tree, first)) {
            // `phenyltrifluoroborate` has its fourth bond at phenyl.
            (Centre::Boron, Some(4)) => true,
            (Centre::Boron, Some(3)) => has_others,
            (Centre::Boron, _) => false,
            (_, times) => times == Some(6),
        };
        is_complete.then(|| centre.ion())
    };
    let Some(ion) = ion else {
        return;
    };
    let hydrogens = if ending.is_acid {
        centre.hydrogens()
    } else {
        ""
    };
    if let Some(group) = tree.node_mut(node).part.group_mut() {
        group.structure = Notation::new(&format!("{ion}{hydrogens}"));
        group.kind = GroupKind::SimpleGroup;
        group.subkind = GroupSubkind::SimpleGroup;
        group.acid_sites.clear();
        lose_trait(group, GroupTrait::Joiner);
        lose_trait(group, GroupTrait::AdditiveBonds);
    }
    if let Some(suffix) = ending.suffix {
        tree.detach(suffix);
    }
}

/// `None` when the name goes on, as an ester or a longer suffix does.
fn ending(tree: &Tree, node: NodeId) -> Option<Ending> {
    let name = text(tree, node);
    let is_acid = name.ends_with("acid");
    if is_acid || name.ends_with("ate") || name.ends_with("at") {
        let suffix = None;
        return tree
            .next_leaf(node)
            .is_none()
            .then_some(Ending { is_acid, suffix });
    }
    let next = tree.next_sibling(node)?;
    let ending = suffix(tree, next).filter(|suffix| suffix.infixes.is_empty())?;
    if tree.next_leaf(next).is_some() {
        return None;
    }
    let is_acid = ending.name == SuffixName::Ic;
    (is_acid || ending.name == SuffixName::Ate).then_some(Ending {
        is_acid,
        suffix: Some(next),
    })
}
