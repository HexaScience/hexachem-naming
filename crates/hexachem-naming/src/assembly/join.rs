//! The order of the steps, and the rule for each kind of word group. `StructureBuilder`

use super::charges::Ratio;
use super::words::children_are;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, Valence};
use crate::fragment::fragments::FragmentId;
use crate::molecule::Element;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordKind, WordRule};

/// Joins every fragment of the name. Afterwards all double bonds are placed, no atom has too many
/// bonds, and the charges of a salt cancel where the name allows it. The fragments stay apart, so
/// that a stereochemical term finds the group that it is about.
///
/// The order of the steps is that of `StructureBuilder.buildFragment`.
pub(crate) fn join(draft: &mut Draft, budget: &mut Budget) -> Result<(), Refusal> {
    let word_groups = draft.tree.word_groups();
    if word_groups.is_empty() {
        return Err(refused("the name has no words"));
    }
    for rule in rules_from_inside(&draft.tree) {
        budget.spend(1)?;
        draft.join_words(rule, budget)?;
    }
    let groups: Vec<_> = draft.tree.groups(Tree::root()).collect();
    draft.settle_special_groups(&groups, budget)?;
    draft.settle_oxidation_numbers(&groups)?;
    let fragments: Vec<_> = draft.workshop.fragments().collect();
    for fragment in &fragments {
        if let Some(atom) = draft.workshop.place_and_tell(*fragment, budget)? {
            draft.doubt_atom("the hydrogen", atom);
        }
        draft.doubt_ring_sulfur(*fragment);
    }
    for fragment in fragments {
        draft.workshop.check_valences(fragment)?;
    }
    draft.balance(budget)
}

/// All groups of words, with those inside another one before it.
/// `StructureBuilder.processWordRuleChildrenThenRule`
fn rules_from_inside(tree: &Tree) -> Vec<NodeId> {
    let mut found = Vec::new();
    let mut waiting = tree.word_groups();
    // A list that has each group before its inner ones, the last one first, is the wanted order
    // read backwards.
    while let Some(node) = waiting.pop() {
        found.push(node);
        let children = tree.children(node).iter().copied();
        waiting.extend(children.filter(|child| matches!(tree.part(*child), Part::Words(_))));
    }
    found.reverse();
    found
}

impl Draft {
    /// Notes a choice about one atom of a ring.
    fn doubt_atom(&mut self, what: &str, atom: AtomId) {
        let at = self.workshop.atom(atom).locants().first();
        let at = at.map_or_else(String::new, ToString::to_string);
        self.doubt(format!("{what} at {at}"));
    }

    /// Notes a sulfur of a ring with one group on it and no charge. The sulfur of thiophene has no
    /// hydrogen that a group could replace, so the position is rather one of other numbers, or a
    /// charge is missing. Two groups as in `1,1-dihydroxy` can only mean a higher valence.
    fn doubt_ring_sulfur(&mut self, fragment: FragmentId) {
        let shop = &self.workshop;
        let elements = [Element::SULFUR, Element::SELENIUM, Element::TELLURIUM];
        let is_odd = |atom: &AtomId| {
            let data = shop.atom(*atom);
            elements.iter().any(|element| data.element == *element)
                && data.charge == 0
                && data.valence == Valence::Usual
                && shop.neighbours_inside(*atom).count() == 2
                && shop.neighbours(*atom).count() == 3
                && shop.bond_sum(*atom) == 3
        };
        let atoms = shop.fragment(fragment).atoms().iter().copied();
        for atom in atoms.filter(is_odd).collect::<Vec<_>>() {
            self.doubt_atom("the group on the sulfur", atom);
        }
    }

    /// `StructureBuilder.processWordRule`
    fn join_words(&mut self, node: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
        let Part::Words(words) = self.tree.part(node) else {
            return Ok(());
        };
        let rule = words.rule;
        let words = self.tree.words(node);
        if words.is_empty() {
            return Err(refused("a group of words is empty"));
        }
        match rule {
            WordRule::Simple | WordRule::Substituent => {
                let kind = if rule == WordRule::Simple {
                    WordKind::Full
                } else {
                    WordKind::Substituent
                };
                if !children_are(&self.tree, &words, kind) {
                    return Err(refused(format!("\"{}\" is no compound", self.title(node))));
                }
                self.join_each(&words, budget)
            }
            // The components have already replaced the acid.
            WordRule::AcidReplacingGroup => self.join_each(&words, budget),
            WordRule::Ester | WordRule::MultiEster => self.join_ester(&words, budget),
            WordRule::DivalentGroup => self.join_divalent(&words, budget),
            WordRule::MonovalentGroup => self.join_monovalent(&words, budget),
            WordRule::FunctionalClassEster => self.join_class_ester(&words, budget),
            WordRule::Oxide => self.join_oxide(&words, budget),
            WordRule::CarbonylDerivative => self.join_carbonyl_derivative(&words, budget),
            WordRule::Anhydride => self.join_anhydride(&words, budget),
            WordRule::AcidHalide => self.join_acid_halide(&words, budget),
            WordRule::AdditionCompound => self.join_addition_compound(&words, budget),
            WordRule::Glycol => self.join_glycol(&words, budget),
            WordRule::GlycolEther => self.join_glycol_ether(&words, budget),
            WordRule::Acetal => self.join_acetal(&words, budget),
            WordRule::PotentialAlcoholEster => self.join_alcohol_ester(node, &words, budget),
            WordRule::CyclicPeptide => self.join_cyclic_peptide(&words, budget),
            WordRule::AmineDiConjunctiveSuffix => self.join_amine_diacid(&words, budget),
            WordRule::FunctionalGroupAsGroup => {
                let reason = "a functional group that stands for a compound was not replaced";
                Err(refused(reason))
            }
            WordRule::Polymer => {
                let title = self.title(node);
                Err(Refusal::NotCovered(format!("\"{title}\" is a polymer")))
            }
        }
    }

    fn join_each(&mut self, words: &[NodeId], budget: &mut Budget) -> Result<(), Refusal> {
        for word in words {
            self.join_parts(*word, budget)?;
        }
        Ok(())
    }

    /// Makes the copies that the ratio of the compounds and their charges ask for.
    fn balance(&mut self, budget: &mut Budget) -> Result<(), Refusal> {
        let ratio = self.apply_amounts(budget)?;
        let fractions = self.apply_fractions(ratio, budget)?;
        if *self.tree.part(Tree::root()) == (Part::Name { is_salt: true }) {
            self.deprotonate_for_metal();
        }
        let charge = self.workshop.total_charge();
        if charge != 0 {
            self.balance_charge(charge, ratio == Ratio::Written, budget)?;
        }
        self.double_for_fractions(&fractions, budget)?;
        self.doubt_charges();
        Ok(())
    }
}
