//! The order of the steps, and the rule for each kind of word group. `StructureBuilder`

use super::charges::Ratio;
use super::words::children_are;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Surroundings, Tree};
use crate::tree::groups::GroupSubkind;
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
        draft.place_with_doubts(*fragment, budget)?;
        draft.doubt_raised_valences(*fragment, budget)?;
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
    /// Notes a choice about one atom.
    fn doubt_atom(&mut self, what: &str, atom: AtomId) {
        let at = self.workshop.atom(atom).locants().first();
        let at = at.map_or_else(String::new, ToString::to_string);
        self.doubt_structure(format!("{what} at {at}"));
    }

    /// Notes an atom that takes a hydrogen because it has more bonds than is usual, as in
    /// `thiophen-1-ol` and `3-thiaoct-2-ene`. By the lambda convention the name has to say such a
    /// valence, so a position is rather wrong, or a charge is missing. Without a hydrogen, as in
    /// `1,1-dihydroxy`, the bonds alone say it. A group of the tables has its valence from there.
    fn doubt_raised_valences(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for atom in self.workshop.fragment(fragment).atoms().to_vec() {
            budget.spend(1)?;
            if let Some(element) = self.workshop.raised_with_hydrogen(atom) {
                self.doubt_atom(&format!("the valence of {element}"), atom);
            }
        }
        Ok(())
    }

    /// Places the double bonds of a fragment, with a doubt for each hydrogen that is a choice.
    ///
    /// In `2,6-dimethyl-phenylpyridin-4-one` the phenyl group can be at 3 or on the nitrogen, whose
    /// hydrogen comes by custom only.
    pub(super) fn place_with_doubts(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let choices = self.workshop.place_double_bonds(fragment, budget)?;
        for atom in choices.hydrogens {
            self.doubt_atom("the hydrogen", atom);
        }
        for atom in choices.crowded {
            self.doubt_atom("two groups", atom);
        }
        if self.loosely_joined.contains(&fragment) {
            for atom in choices.by_custom {
                self.doubt_atom("the hydrogen or a group", atom);
            }
        }
        Ok(())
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
        if ratio == Ratio::Open {
            self.note_unexplained_compounds(budget)?;
        }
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

    /// Notes the compounds that stand side by side when no word says why. A sign such as `; ` says
    /// it, and so do the words `salt` and `hydrate`.
    ///
    /// It comes before the copies for `hemi`, and before the acids get their hydrogens back.
    fn note_unexplained_compounds(&mut self, budget: &mut Budget) -> Result<(), Refusal> {
        let tree = &self.tree;
        let is_explained = tree.is_list
            || tree.surroundings == Surroundings::InSalt
            || *tree.part(Tree::root()) == (Part::Name { is_salt: true });
        let mut compounds = tree.word_groups();
        compounds.retain(|compound| !self.is_hydrate(*compound));
        // `bis(ethanol) hydrate` says how often its only compound is there.
        let is_one = if let [only] = compounds[..]
            && let Part::Words(words) = tree.part(only)
        {
            words.rule == WordRule::Simple
        } else {
            false
        };
        if is_explained || is_one {
            return Ok(());
        }
        self.open_compounds.unexplained = compounds;
        for fragment in self.workshop.fragments() {
            budget.spend(1)?;
            let sites = self.workshop.fragment(fragment).acid_sites.iter().copied();
            let sites = sites.filter(|site| self.workshop.is_acid_site(*site));
            self.open_compounds.acid_sites.extend(sites);
        }
        Ok(())
    }

    /// Whether a group of words is `hydrate`, and not `water`.
    fn is_hydrate(&self, compound: NodeId) -> bool {
        let Some(group) = self.tree.main_group(compound) else {
            return false;
        };
        let subkind = self.tree.part(group).group().map(|group| group.subkind);
        subkind == Some(GroupSubkind::SaltComponent)
            && self.title(group).to_lowercase().starts_with("hydrat")
    }
}
