//! `uridine 5'-phosphate`, which may be an ester or two compounds side by side.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId};
use crate::tree::part::Part;
use crate::tree::word_rules::{WordGroup, WordKind, WordRule};

/// The acids of inorganic salts that commonly form an ester, without `ortho`.
const ESTER_ACIDS: [&str; 11] = [
    "carbam",
    "carbon",
    "sulfur",
    "sulfat",
    "sulfate",
    "sulfit",
    "sulfite",
    "diphosphat",
    "diphosphate",
    "triphosphat",
    "triphosphate",
];

/// The same for those that can have `ortho` before them.
const ORTHO_ACIDS: [&str; 6] = [
    "bor",
    "phosphor",
    "phosphat",
    "phosphate",
    "phosphit",
    "phosphite",
];

/// Acids whose `di` or `tri` can also count whole acids, and the hydroxy groups that these bind.
const COUNTED_ACIDS: [(&str, usize); 4] = [
    ("diphosphat", 2),
    ("diphosphate", 2),
    ("triphosphat", 3),
    ("triphosphate", 3),
];

/// Acids that make a salt or a complex and no ester. The acid oxygen of picric and ascorbic acid is
/// that of a phenol or an enol, so OPSIN writes an ether for the last two.
const SALT_ACIDS: [&str; 6] = [
    "trifluoroacetat",
    "trifluoroacetate",
    "picrat",
    "picrate",
    "ascorbat",
    "ascorbate",
];

/// The oxygens of an alcohol that bind the acids.
#[derive(Debug)]
struct Oxygens {
    atoms: Vec<AtomId>,
    /// Whether the name says which ones: by a position as in `uridine 5'-phosphate`, or by custom
    /// as in `adenosine triphosphate`.
    are_said: bool,
}

impl Draft {
    /// Makes an ester, or else two compounds of the words.
    ///
    /// The number of compounds decides below what happens to the charges, so the new group of words
    /// is put into the tree at once. `StructureBuilder.buildAlcoholEster`
    pub(super) fn join_alcohol_ester(
        &mut self,
        node: NodeId,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        for word in words {
            self.expect_kind(*word, WordKind::Full)?;
            self.join_parts(*word, budget)?;
        }
        let (Some((alcohol, acids)), true) = (words.split_first(), words.len() > 1) else {
            return Err(refused("an ester needs an alcohol and an acid"));
        };
        let group = self.main_group_of(*alcohol)?;
        let fragment = self.fragment_of(group)?;
        let results: Vec<_> = acids.iter().map(|acid| Results::new(self, *acid)).collect();
        let is_cation = self.is_written_cation(*alcohol);
        let mut can_be_ester = true;
        for (acid, results) in acids.iter().zip(&results) {
            can_be_ester = can_be_ester && self.forms_ester(*acid, results)?;
            let is_usual = self.is_usual_ester_acid(*acid)?;
            can_be_ester = can_be_ester && (is_usual || !is_cation);
        }
        let oxygens = if can_be_ester {
            self.oxygens_for(fragment, acids, budget)?
        } else {
            None
        };
        let Some(oxygens) = oxygens else {
            return self.split_words(node, acids);
        };
        if !oxygens.are_said {
            // `codeine phosphate` is a salt, and `ethanolamine phosphate` an ester. OPSIN takes the
            // ester for both.
            self.open_compounds.alcohols.push(*alcohol);
            if let [acid] = acids {
                self.doubt_counted_acid(*alcohol, *acid, budget)?;
            }
        }
        let is_alone = self.tree.word_groups().len() == 1;
        for ((acid, results), oxygen) in acids.iter().zip(&results).zip(oxygens.atoms) {
            let group = self.main_group_of(*acid)?;
            let lost = self.tree.part(group).group();
            let says_charge = lost.is_some_and(|group| group.acid_sites_lost > 0);
            let sites = results.acid_sites(&self.workshop);
            let others = sites.iter().skip(1);
            if !says_charge && self.title(group).eq_ignore_ascii_case("carbon") {
                // `catechol carbonate` is a ring, and `ethanol carbonate` has one ethyl or two.
                self.open_compounds.carbonates.extend(others.clone());
            }
            if is_alone && !says_charge {
                // A phosphate that is bound has hydroxy groups. With other compounds in the name,
                // the balance of the charges decides.
                for site in others {
                    self.workshop.drop_acid_site(*site);
                    self.workshop.atom_mut(*site).neutralise();
                }
            }
            let site = results.take_acid_site(&mut self.workshop)?;
            self.workshop.atom_mut(site).neutralise();
            self.workshop.take_place_of(oxygen, site)?;
        }
        Ok(())
    }

    /// The oxygen of the alcohol for each acid. `None` when the name does not say it.
    fn oxygens_for(
        &self,
        alcohol: FragmentId,
        acids: &[NodeId],
        budget: &mut Budget,
    ) -> Result<Option<Oxygens>, Refusal> {
        let shop = &self.workshop;
        let mut free = shop.hydroxy_groups(alcohol);
        let mut chosen = Vec::new();
        for acid in acids {
            if let Some(locant) = self.word_position(*acid)? {
                let beside = Locant::from_normal(&format!("O{locant}"));
                let direct = shop.atom_at(alcohol, &locant);
                let direct = direct.filter(|atom| free.contains(atom));
                let atom = direct.or_else(|| shop.atom_at(alcohol, &beside));
                let atom = atom.filter(|atom| free.contains(atom));
                let atom = atom.ok_or_else(|| {
                    let title = self.title_of(alcohol);
                    refused(format!("{title} has no free hydroxy group at {locant}"))
                })?;
                free.retain(|other| *other != atom);
                chosen.push(atom);
            }
        }
        if let (true, [_]) = (chosen.is_empty(), acids) {
            // `adenosine triphosphate`
            let usual = shop.atom_at(alcohol, &Locant::from_normal("O5'"));
            chosen.extend(usual.filter(|atom| free.contains(atom)));
        }
        if chosen.len() == acids.len() {
            return Ok(Some(Oxygens {
                atoms: chosen,
                are_said: true,
            }));
        }
        if !chosen.is_empty() {
            return Err(refused("only some of the esters have a position"));
        }
        let different = free.iter().copied().collect();
        let is_clear = free.len() == acids.len()
            || free.len() > acids.len()
                && (shop.are_equivalent(&different, budget)?
                    || self.title_of(alcohol) == "glycerol");
        free.truncate(acids.len());
        Ok(is_clear.then_some(Oxygens {
            atoms: free,
            are_said: false,
        }))
    }

    /// `hydroquinone diphosphate` is one acid with two phosphorus atoms, or two phosphates. OPSIN
    /// takes the one acid.
    fn doubt_counted_acid(
        &mut self,
        alcohol: NodeId,
        acid: NodeId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let title = self.title(self.main_group_of(acid)?).to_lowercase();
        let Some((_, needed)) = COUNTED_ACIDS.iter().find(|(name, _)| *name == title) else {
            return Ok(());
        };
        // Each ring of `4,4'-(propane-2,2-diyl)diphenol` has one of the two hydroxy groups.
        let mut count = 0;
        for fragment in Results::new(self, alcohol).fragments() {
            budget.spend(1)?;
            count += self.workshop.hydroxy_groups(*fragment).len();
        }
        if count >= *needed {
            self.doubt_structure(format!("{title} is one acid here or several"));
        }
        Ok(())
    }

    /// Whether an acid is rather an ester than a salt of its own.
    /// `StructureBuilder.isAppropriateAteGroupForAlcoholEster`
    fn forms_ester(&self, acid: NodeId, results: &Results) -> Result<bool, Refusal> {
        let sites = results.acid_sites(&self.workshop).len();
        if sites == 0 || !self.tree.node(acid).locants.is_empty() {
            return Ok(sites > 0);
        }
        let first = self.tree.part(self.tree.first_leaf(acid));
        if matches!(first, Part::Fraction(_)) {
            // `adenosine hemisulfate` has one acid for two of the others. OPSIN forgets the `hemi`
            // and binds a whole acid.
            return Ok(false);
        }
        if sites == 1 {
            let word = self.letters(acid).to_lowercase().replace('-', "");
            return Ok(!SALT_ACIDS.iter().any(|salt| word.ends_with(salt)));
        }
        self.is_usual_ester_acid(acid)
    }

    fn is_usual_ester_acid(&self, acid: NodeId) -> Result<bool, Refusal> {
        let title = self.title(self.main_group_of(acid)?).to_lowercase();
        let short = title.strip_prefix("ortho").unwrap_or(&title);
        let short = short.strip_prefix('-').unwrap_or(short);
        Ok(ESTER_ACIDS.contains(&title.as_str()) || ORTHO_ACIDS.contains(&short))
    }

    /// `2-(pyridin-1-ium-1-yl)ethanol mesylate`: the anion goes with the charge that the name
    /// gives. OPSIN makes an ester, which would need another anion. `choline` names no charge.
    fn is_written_cation(&self, alcohol: NodeId) -> bool {
        let letters = self.letters(alcohol).to_lowercase();
        let has_word = ["ium", "ammonio"].iter().any(|part| letters.contains(part));
        has_word && Results::new(self, alcohol).charge(&self.workshop) > 0
    }

    /// `StructureBuilder.splitAlcoholEsterRuleIntoTwoSimpleWordRules`
    fn split_words(&mut self, node: NodeId, acids: &[NodeId]) -> Result<(), Refusal> {
        if let Part::Words(words) = &mut self.tree.node_mut(node).part {
            words.rule = WordRule::Simple;
        }
        let new = Node::added(Part::Words(WordGroup {
            rule: WordRule::Simple,
            amount: None,
        }));
        let new = self.tree.add(new);
        self.tree.put_after(node, new)?;
        for acid in acids {
            if let Some(locant) = self.word_position(*acid)? {
                let letters = self.letters(*acid);
                let reason = format!("no ester can be made at {locant} with \"{letters}\"");
                return Err(refused(reason));
            }
            self.tree.detach(*acid);
            self.tree.append(new, *acid)?;
        }
        Ok(())
    }
}
