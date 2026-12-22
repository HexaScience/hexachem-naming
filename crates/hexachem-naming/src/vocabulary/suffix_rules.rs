//! What each suffix does to the group before it.

use std::collections::HashMap;

use super::tables::{Row, SUFFIX_RULES, SUFFIX_USES, Table, wrong};
use super::values::{bond_order, labels, notation, number, ranks};
use crate::molecule::{BondOrder, Element};
use crate::reading::LoadError;
use crate::tree::groups::{AtomRank, GroupKind, GroupSubkind, Labels, Notation};
use crate::tree::suffix_names::SuffixName;
use crate::tree::table_enum::TableValue as _;

/// The kinds of group that `suffixApplicability.xml` tells apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum SuffixFamily {
    /// The groups of a kind that has rules of its own, such as an acid.
    Of(GroupKind),
    /// All the others. The type `standardGroup`.
    Standard,
}

/// One thing that a suffix does. A suffix does them in the order of the list.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum SuffixStep {
    /// `addgroup`
    AddGroup(AddedGroup),
    /// Puts this atom between the group and the suffix when the group is a ring and nothing else
    /// stands there. `addSuffixPrefixIfNonePresentAndCyclic`
    PrefixOnRing(Notation),
    /// Makes an open end with this number of bonds. `setOutAtom`
    OpenEnd { bonds: u8 },
    /// `changecharge`
    Charge { charge: i8, protons: i8 },
    /// Makes an acid site of each hydroxy group. `addFunctionalAtomsToHydroxyGroups`
    HydroxyToAcidSites,
    /// Takes the hydrogen of each hydroxy group away. `chargeHydroxyGroups`
    HydroxyToAnions,
    /// Makes an open end in the place of each hydroxy group. `convertHydroxyGroupsToOutAtoms`
    HydroxyToOpenEnds,
    /// Makes a positive charge in the place of each hydroxy group.
    /// `convertHydroxyGroupsToPositiveCharge`
    HydroxyToCations,
    /// Removes an oxygen that binds with this order. `removeTerminalOxygen`
    RemoveOxygen(BondOrder),
    /// Moves the acid hydrogen to this element. `None` when the letters of the suffix say to which
    /// ones, as in `ic s,s-acid`. `setAcidicElement`
    AcidicElement(Option<Element>),
}

/// The atoms that a suffix adds. In the notation `[*]` is the atom that takes the suffix.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct AddedGroup {
    pub(crate) structure: Notation,
    pub(crate) labels: Labels,
    pub(crate) acid_sites: Vec<AtomRank>,
    pub(crate) open_ends: Vec<AtomRank>,
    /// Whether the suffix needs a carbon with two bonds in the chain or ring, as `-one` does. The
    /// attribute `ketoneLocant`.
    pub(crate) is_ketone: bool,
}

/// Why no rule was found for a suffix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NoSuffixRule {
    /// The suffix does not go with this kind of group.
    Family,
    /// The suffix goes with some groups of this kind, and not with this one.
    Subkind,
}

/// Every rule, and when each one applies.
#[derive(Debug)]
pub(super) struct SuffixRules {
    rules: Vec<Vec<SuffixStep>>,
    uses: HashMap<(SuffixFamily, SuffixName), Vec<Use>>,
}

#[derive(Debug, Clone, Copy)]
struct Use {
    /// `None` when the rule is for every group of the family.
    only: Option<GroupSubkind>,
    /// The place in [`SuffixRules::rules`].
    rule: usize,
}

impl SuffixRules {
    pub(super) fn load() -> Result<Self, LoadError> {
        let table = Table::open(SUFFIX_RULES)?;
        let mut names = HashMap::new();
        let mut rules = Vec::new();
        for row in table.root().rows() {
            row.only(&["value"])?;
            let name = row.needed("value")?;
            if names.insert(name, rules.len()).is_some() {
                return Err(row.wrong("a second rule with this name"));
            }
            rules.push(
                row.rows()
                    .map(|step| step_of(&step))
                    .collect::<Result<_, _>>()?,
            );
        }
        let table = Table::open(SUFFIX_USES)?;
        let mut uses: HashMap<_, Vec<Use>> = HashMap::new();
        for group in table.root().rows() {
            group.only(&["type"])?;
            let family = group.needed_typed("type", family)?;
            for row in group.rows() {
                row.only(&["value", "subType"])?;
                let name = row.needed_typed("value", SuffixName::from_table)?;
                let only = row.typed("subType", GroupSubkind::from_table)?;
                let rule = names.get(row.text()).copied();
                let rule = rule.ok_or_else(|| row.wrong("no rule has this name"))?;
                let known = uses.entry((family, name)).or_default();
                // OPSIN finds this out when it reads a name.
                let clash =
                    |known: &Use| known.only.is_none() || only.is_none() || known.only == only;
                if known.iter().any(clash) {
                    return Err(row.wrong("two rules for the same group"));
                }
                known.push(Use { only, rule });
            }
        }
        if uses.is_empty() {
            return Err(wrong(SUFFIX_USES, "no rows"));
        }
        Ok(Self { rules, uses })
    }

    pub(super) fn family(&self, kind: GroupKind) -> SuffixFamily {
        let own = SuffixFamily::Of(kind);
        if self.uses.keys().any(|(family, _)| *family == own) {
            own
        } else {
            SuffixFamily::Standard
        }
    }

    pub(super) fn steps(
        &self,
        family: SuffixFamily,
        name: SuffixName,
        subkind: GroupSubkind,
    ) -> Result<&[SuffixStep], NoSuffixRule> {
        let uses = self.uses.get(&(family, name)).ok_or(NoSuffixRule::Family)?;
        let fits = |known: &&Use| known.only.is_none_or(|only| only == subkind);
        let found = uses.iter().find(fits).ok_or(NoSuffixRule::Subkind)?;
        let steps = self.rules.get(found.rule).ok_or(NoSuffixRule::Family)?;
        Ok(steps)
    }

    /// The number of rules, and the number of rows that say when they apply.
    #[cfg(test)]
    pub(super) fn counts(&self) -> (usize, usize) {
        (self.rules.len(), self.uses.values().map(Vec::len).sum())
    }
}

fn family(text: &str) -> Option<SuffixFamily> {
    if text == "standardGroup" {
        Some(SuffixFamily::Standard)
    } else {
        GroupKind::from_table(text).map(SuffixFamily::Of)
    }
}

fn step_of(row: &Row<'_>) -> Result<SuffixStep, LoadError> {
    let columns: &[&str] = match row.kind() {
        "addgroup" => &[
            "SMILES",
            "labels",
            "functionalIDs",
            "outIDs",
            "ketoneLocant",
        ],
        "addSuffixPrefixIfNonePresentAndCyclic" => &["SMILES"],
        "setOutAtom" => &["outValency"],
        "changecharge" => &["charge", "protons"],
        "removeTerminalOxygen" => &["order"],
        "setAcidicElement" => &["element"],
        _ => &[],
    };
    row.only(columns)?;
    Ok(match row.kind() {
        "addgroup" => SuffixStep::AddGroup(AddedGroup {
            structure: row.needed_typed("SMILES", notation)?,
            labels: labels(row)?,
            acid_sites: ranks(row, "functionalIDs")?,
            open_ends: ranks(row, "outIDs")?,
            is_ketone: row.yes("ketoneLocant")?,
        }),
        "addSuffixPrefixIfNonePresentAndCyclic" => {
            SuffixStep::PrefixOnRing(row.needed_typed("SMILES", notation)?)
        }
        "setOutAtom" => SuffixStep::OpenEnd {
            bonds: row.typed("outValency", number)?.unwrap_or(1),
        },
        "changecharge" => SuffixStep::Charge {
            charge: row.needed_typed("charge", number)?,
            protons: row.needed_typed("protons", number)?,
        },
        "addFunctionalAtomsToHydroxyGroups" => SuffixStep::HydroxyToAcidSites,
        "chargeHydroxyGroups" => SuffixStep::HydroxyToAnions,
        "removeTerminalOxygen" => SuffixStep::RemoveOxygen(row.needed_typed("order", bond_order)?),
        "convertHydroxyGroupsToOutAtoms" => SuffixStep::HydroxyToOpenEnds,
        "convertHydroxyGroupsToPositiveCharge" => SuffixStep::HydroxyToCations,
        "setAcidicElement" => {
            SuffixStep::AcidicElement(row.typed("element", Element::from_symbol)?)
        }
        _ => return Err(row.wrong("unknown step")),
    })
}
