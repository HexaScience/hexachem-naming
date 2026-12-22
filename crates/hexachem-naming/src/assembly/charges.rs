//! Makes the charges of a salt cancel, as in `magnesium chloride`.

use super::results::Results;
use super::words::children_are;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::fragment::atoms::AtomId;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::groups::{GroupKind, GroupSubkind, OxidationStates};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};

/// Whether the name says how often each compound is there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Ratio {
    /// `(1:2)`
    Written,
    /// The charges decide.
    Open,
}

/// A compound of the name, which may be an ion.
#[derive(Debug)]
struct Compound {
    node: NodeId,
    results: Results,
    charge: i32,
}

/// A metal without a charge in the name, such as `magnesium`.
#[derive(Debug)]
struct Metal {
    atom: AtomId,
    states: OxidationStates,
}

/// The charges that a metal may take.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AllowedCharge {
    Common,
    Any,
}

impl Draft {
    /// Takes the hydrogens of acids whose name says that they are a salt of a metal.
    /// `StructureBuilder.deprotonateAcidIfSaltWithMetal`
    pub(super) fn deprotonate_for_metal(&mut self) {
        let compounds = self.compounds();
        let has_cation = compounds.iter().any(|compound| compound.charge > 0);
        let has_anion = compounds.iter().any(|compound| compound.charge < 0);
        if has_anion || !has_cation && self.free_metals().is_empty() {
            return;
        }
        for compound in compounds.iter().filter(|compound| compound.charge == 0) {
            for fragment in compound.results.fragments() {
                for site in self.workshop.fragment(*fragment).acid_sites.clone() {
                    if !self.workshop.holds(site) {
                        continue;
                    }
                    if self.workshop.atom(site).charge == 0 && self.workshop.bond_sum(site) == 1 {
                        self.workshop.atom_mut(site).add_charge(-1, -1);
                    }
                }
            }
        }
    }

    /// Notes that the ions of a name do not cancel. `sodium benzoic acid` has a metal beside a whole
    /// acid, and `trizinc diphosphate` does not fit the acid with two phosphorus atoms. An
    /// alcoholate beside neutral compounds is clear, as in `ethanol ethanolate`.
    pub(super) fn doubt_charges(&mut self) {
        let charge = self.workshop.total_charge();
        let has_metal = !self.free_metals().is_empty();
        if self.tree.word_groups().len() < 2 || charge == 0 && !has_metal {
            return;
        }
        let compounds = self.compounds();
        let mut ions = compounds.iter().filter(|compound| compound.charge != 0);
        let is_alcoholate = |ion: &Compound| {
            let letters = self.letters(ion.node);
            ion.charge < 0 && ["olate", "olat"].iter().any(|end| letters.ends_with(end))
        };
        if has_metal || !ions.all(is_alcoholate) {
            self.doubt("the charges of the compounds do not cancel".to_owned());
            self.has_open_charge = true;
        }
    }

    /// Changes the charges of metals and the numbers of the ions until the whole is neutral. When
    /// no rule fits, the charge stays: the name may leave out an ion.
    ///
    /// The order of the rules is that of `StructureBuilder.balanceChargeIfPossible`.
    pub(super) fn balance_charge(
        &mut self,
        charge: i32,
        has_ratio: bool,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if let [only] = *self.tree.word_groups() {
            if charge == 1 {
                self.make_zwitterion(only);
            }
            return Ok(());
        }
        let metals = self.free_metals();
        let charge = charge + self.charge_metals(&metals);
        if charge == 0 || charge == -2 && self.join_trihalide()? {
            return Ok(());
        }
        let compounds = self.compounds();
        let cations: Vec<_> = compounds.iter().filter(|ion| ion.charge > 0).collect();
        let anions: Vec<_> = compounds.iter().filter(|ion| ion.charge < 0).collect();
        let only_metal = match metals.as_slice() {
            [metal] => Some(metal),
            _ => None,
        };
        if let Some(metal) = only_metal.filter(|_| charge < 0) {
            // `silver oxide` needs a common charge, `manganese tetrachloride` any that can be.
            let is_simple = matches!(*anions, [ion] if self.count_words(ion.node) == 1);
            let allowed = if is_simple {
                AllowedCharge::Common
            } else {
                AllowedCharge::Any
            };
            if self.fit_metal(metal, charge, allowed) {
                return Ok(());
            }
        }
        let can_multiply = cations.len() == 1 && metals.is_empty() && !anions.is_empty()
            || !cations.is_empty() && anions.len() == 1;
        if !has_ratio && can_multiply && self.multiply_ions(&cations, &anions, charge, budget)? {
            return Ok(());
        }
        // `magnesium monochloride`
        if let Some(metal) = only_metal
            && self.fit_metal(metal, charge, AllowedCharge::Any)
        {
            return Ok(());
        }
        if charge < 0 && !(charge == -1 && self.protonate_acetylide()) {
            self.protonate_acids(&compounds, charge);
        }
        Ok(())
    }

    fn compounds(&self) -> Vec<Compound> {
        let nodes = self.tree.word_groups().into_iter();
        nodes
            .map(|node| {
                let results = Results::new(self, node);
                let charge = results.charge(&self.workshop);
                Compound {
                    node,
                    results,
                    charge,
                }
            })
            .collect()
    }

    /// `StructureBuilder.getMetalsThatCanBeImplicitlyCations`
    fn free_metals(&self) -> Vec<Metal> {
        let groups = self.tree.groups(Tree::root());
        groups
            .filter_map(|node| {
                let group = self.tree.part(node).group()?;
                let states = group.oxidation.clone()?;
                let fragment = self.fragment(node)?;
                let atom = self.workshop.fragment(fragment).first_atom()?;
                let data = self.workshop.atom(atom);
                let highest_common = usize::from(*states.common.last()?);
                let is_free = group.kind == GroupKind::ElementaryAtom
                    && data.charge == 0
                    && data.oxidation.is_none()
                    && highest_common > data.bonds().len();
                is_free.then_some(Metal { atom, states })
            })
            .collect()
    }

    /// Gives each metal its most common charge, and returns the sum.
    /// `StructureBuilder.setCationicElementsToTypicalCharge`
    fn charge_metals(&mut self, metals: &[Metal]) -> i32 {
        let mut sum = 0;
        for metal in metals {
            let used = self.workshop.bond_sum(metal.atom);
            let states = metal.states.common.iter();
            let mut charges = states.map(|state| i32::from(*state) - used);
            if let Some(charge) = charges.find(|charge| *charge >= 0) {
                self.set_charge(metal.atom, charge);
                sum += charge;
            }
        }
        sum
    }

    fn set_charge(&mut self, atom: AtomId, charge: i32) -> bool {
        let Ok(charge) = i8::try_from(charge) else {
            return false;
        };
        self.workshop.atom_mut(atom).charge = charge;
        true
    }

    /// Gives a metal the charge that makes the whole neutral.
    /// `StructureBuilder.setChargeOnCationicElementAppropriately`
    fn fit_metal(&mut self, metal: &Metal, charge: i32, allowed: AllowedCharge) -> bool {
        let needed = i32::from(self.workshop.atom(metal.atom).charge) - charge;
        let is_allowed = match allowed {
            AllowedCharge::Common => {
                let mut common = metal.states.common.iter();
                common.any(|state| i32::from(*state) == needed)
            }
            AllowedCharge::Any => (0..=i32::from(metal.states.highest)).contains(&needed),
        };
        is_allowed && self.set_charge(metal.atom, needed)
    }

    /// Repeats the ions of one kind, or of both. Returns whether that was possible.
    /// `StructureBuilder.multiplyChargedComponents`
    fn multiply_ions(
        &mut self,
        cations: &[&Compound],
        anions: &[&Compound],
        charge: i32,
        budget: &mut Budget,
    ) -> Result<bool, Refusal> {
        let repeated = if charge > 0 { anions } else { cations };
        let [ion] = repeated else {
            return Ok(false);
        };
        let count = |number: i32| usize::try_from(number.abs()).unwrap_or(usize::MAX);
        if charge % ion.charge == 0 {
            // `magnesium chloride`
            if !self.can_repeat(ion.node) {
                return Ok(false);
            }
            let more = count(charge / ion.charge);
            self.multiply_compound(ion.node, more.saturating_add(1), budget)?;
            return Ok(true);
        }
        // `iron(3+) sulfate`: two of one and three of the other.
        let ([cation], [anion]) = (cations, anions) else {
            return Ok(false);
        };
        if !self.can_repeat(cation.node) || !self.can_repeat(anion.node) {
            return Ok(false);
        }
        self.multiply_compound(anion.node, count(cation.charge), budget)?;
        self.multiply_compound(cation.node, count(anion.charge), budget)?;
        Ok(true)
    }

    /// Whether the name leaves open how often a compound is there. `dichloride` and
    /// `monochloride` do not. `StructureBuilder.componentCanBeMultiplied`
    fn can_repeat(&self, compound: NodeId) -> bool {
        let tree = &self.tree;
        let is_simple = matches!(
            tree.part(compound),
            Part::Words(words) if words.rule == WordRule::Simple
        );
        let words = tree.words(compound);
        let mut full = words
            .iter()
            .filter(|word| children_are(tree, &[**word], WordKind::Full));
        let is_repeated = is_simple && full.nth(1).is_some();
        let first = tree.part(tree.first_leaf(compound));
        !is_repeated && !matches!(first, Part::Multiplier(_) | Part::Fraction(_))
    }

    fn count_words(&self, compound: NodeId) -> usize {
        let children = self.tree.children(compound).iter();
        children
            .filter(|child| matches!(self.tree.part(**child), Part::Word(_)))
            .count()
    }

    /// Makes one ion of `triiodide`, which the components read as three iodides.
    /// `StructureBuilder.triHalideSpecialCase`
    fn join_trihalide(&mut self) -> Result<bool, Refusal> {
        for compound in self.tree.word_groups() {
            let words = self.tree.words(compound);
            let is_trihalide = |word: &NodeId| {
                ["tribromide", "tribromid", "triiodide", "triiodid"].contains(&self.title(*word))
            };
            let title_fits = is_trihalide(&compound) || words.iter().all(is_trihalide);
            let atoms = words.iter().map(|word| self.lone_atom(*word));
            let atoms: Option<Vec<_>> = atoms.collect();
            if let (true, Some([center, others @ ..])) = (title_fits, atoms.as_deref())
                && others.len() == 2
            {
                for other in others {
                    self.workshop.atom_mut(*other).charge = 0;
                    self.workshop.add_bond(*center, *other, BondOrder::Single)?;
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The first atom of the only group of a word.
    fn lone_atom(&self, word: NodeId) -> Option<AtomId> {
        let mut groups = self.tree.groups(word);
        let (group, None) = (groups.next()?, groups.next()) else {
            return None;
        };
        self.workshop.fragment(self.fragment(group)?).first_atom()
    }

    /// Takes a hydrogen from the only `phospho` of a cation, as in phosphocholine.
    /// `StructureBuilder.phosphoZwitterionSpecialCase`
    fn make_zwitterion(&mut self, compound: NodeId) {
        let is_phospho = |node: &NodeId| {
            let group = self.tree.part(*node).group();
            group.is_some_and(|group| group.subkind == GroupSubkind::Phospho)
                && self.title(*node).ends_with("phospho")
        };
        let mut groups = self.tree.groups(compound).filter(is_phospho);
        let (Some(group), None) = (groups.next(), groups.next()) else {
            return;
        };
        drop(groups);
        let Some(fragment) = self.fragment(group) else {
            return;
        };
        let shop = &mut self.workshop;
        let atoms = shop.fragment(fragment).atoms();
        let oxygens = shop.single_ends(atoms, Element::OXYGEN).into_iter();
        let mut on_phosphorus = oxygens.filter(|oxygen| {
            let mut around = shop.neighbours(*oxygen);
            around.any(|other| shop.atom(other).element == Element::PHOSPHORUS)
        });
        if let Some(oxygen) = on_phosphorus.next() {
            shop.atom_mut(oxygen).add_charge(-1, -1);
        }
    }

    /// Makes `acetylide` an anion with one charge. `StructureBuilder.acetylideSpecialCase`
    fn protonate_acetylide(&mut self) -> bool {
        for compound in self.tree.word_groups() {
            if !["acetylide", "acetylid"].contains(&self.letters(compound).as_str()) {
                continue;
            }
            let Some(atom) = self.lone_atom(compound) else {
                continue;
            };
            let fragment = self.workshop.atom(atom).fragment();
            if self.workshop.charge_of(fragment) == -2 && self.workshop.atom(atom).charge == -1 {
                self.workshop.atom_mut(atom).add_charge(1, 1);
                return true;
            }
        }
        false
    }

    /// Gives acids their hydrogens back when they are the only reason for the charge.
    fn protonate_acids(&mut self, compounds: &[Compound], charge: i32) {
        let sites: Vec<_> = compounds
            .iter()
            .flat_map(|compound| {
                let sites = compound.results.acid_sites(&self.workshop);
                sites.into_iter().rev()
            })
            .collect();
        let charge_of = |draft: &Self, site| i32::from(draft.workshop.atom(site).charge);
        let sum: i32 = sites.iter().map(|site| charge_of(self, *site)).sum();
        if sum > charge {
            return;
        }
        let mut left = charge;
        for site in sites {
            if left == 0 {
                return;
            }
            left -= charge_of(self, site);
            self.workshop.atom_mut(site).neutralise();
            self.workshop.drop_acid_site(site);
        }
    }
}
