//! `uridine 5'-phosphate`, which may be an ester or two compounds side by side.

use std::collections::HashSet;

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::locant::Locant;
use crate::molecule::Element;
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
        let has_amine = self.has_amine(fragment);
        let mut can_be_ester = true;
        let mut may_be_salt = false;
        for (acid, results) in acids.iter().zip(&results) {
            can_be_ester = can_be_ester && self.forms_ester(*acid, results)?;
            let is_usual = self.is_usual_ester_acid(*acid)?;
            can_be_ester = can_be_ester && (is_usual || !is_cation);
            // `codeine phosphate` is a salt, and `ethanolamine phosphate` an ester. OPSIN takes the
            // ester for both. A position such as `5'-phosphate` leaves only the ester.
            may_be_salt = may_be_salt || has_amine && self.word_position(*acid)?.is_none();
        }
        let oxygens = if can_be_ester {
            self.oxygens_for(fragment, acids, budget)?
        } else {
            None
        };
        let Some(oxygens) = oxygens else {
            return self.split_words(node, acids);
        };
        if may_be_salt {
            let letters = self.letters(*alcohol);
            self.doubt(format!("{letters} forms an ester or a salt here"));
        }
        let is_alone = self.tree.word_groups().len() == 1;
        let mut is_open_carbonate = false;
        for ((acid, results), oxygen) in acids.iter().zip(&results).zip(oxygens) {
            let group = self.main_group_of(*acid)?;
            let lost = self.tree.part(group).group();
            let says_charge = lost.is_some_and(|group| group.acid_sites_lost > 0);
            let sites = results.acid_sites(&self.workshop);
            if is_alone && !says_charge {
                let is_carbonate = self.title(group).eq_ignore_ascii_case("carbon");
                is_open_carbonate = is_open_carbonate || is_carbonate && sites.len() > 1;
                // A phosphate that is bound has hydroxy groups. With other compounds in the name,
                // the balance of the charges decides.
                for site in sites.iter().skip(1) {
                    self.workshop.drop_acid_site(*site);
                    self.workshop.atom_mut(*site).neutralise();
                }
            }
            let site = results.take_acid_site(&mut self.workshop)?;
            self.workshop.atom_mut(site).neutralise();
            self.workshop.take_place_of(oxygen, site)?;
        }
        if is_open_carbonate {
            // `catechol carbonate` is a ring, and `ethanol carbonate` may have one ethyl or two.
            // The name does not say it.
            self.doubt("the carbonate binds one oxygen or two".to_owned());
        }
        Ok(())
    }

    /// The oxygen of the alcohol for each acid. `None` when the name does not say it.
    fn oxygens_for(
        &self,
        alcohol: FragmentId,
        acids: &[NodeId],
        budget: &mut Budget,
    ) -> Result<Option<Vec<AtomId>>, Refusal> {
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
            return Ok(Some(chosen));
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
        Ok(is_clear.then_some(free))
    }

    /// Whether an acid is rather an ester than a salt of its own.
    /// `StructureBuilder.isAppropriateAteGroupForAlcoholEster`
    fn forms_ester(&self, acid: NodeId, results: &Results) -> Result<bool, Refusal> {
        let sites = results.acid_sites(&self.workshop).len();
        if sites == 0 || !self.tree.node(acid).locants.is_empty() {
            return Ok(sites > 0);
        }
        if sites == 1 {
            let word = self.letters(acid).to_lowercase().replace('-', "");
            let is_salt = ["trifluoroacetat", "trifluoroacetate"]
                .iter()
                .any(|salt| word.ends_with(salt));
            return Ok(!is_salt);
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

    /// Whether an alcohol has a nitrogen that takes the proton of an acid, as in triethanolamine.
    /// It may be far from the main group, as in `2-(2-aminoethoxy)ethanol`. The acids are not bound
    /// yet, so the bonds lead to the atoms of the alcohol only.
    fn has_amine(&self, alcohol: FragmentId) -> bool {
        let shop = &self.workshop;
        let mut atoms = shop.fragment(alcohol).atoms().to_vec();
        let mut seen: HashSet<AtomId> = atoms.iter().copied().collect();
        let mut next = 0;
        while let Some(atom) = atoms.get(next).copied() {
            next += 1;
            atoms.extend(shop.neighbours(atom).filter(|other| seen.insert(*other)));
        }
        atoms.into_iter().any(|atom| {
            let data = shop.atom(atom);
            let is_single = shop.bond_sum(atom) == i32::try_from(data.bonds().len()).unwrap_or(0);
            data.element == Element::NITROGEN
                && data.charge == 0
                && is_single
                && !shop.is_pending(atom)
                && shop
                    .neighbours(atom)
                    .all(|other| self.is_saturated_carbon(other))
        })
    }

    fn is_saturated_carbon(&self, atom: AtomId) -> bool {
        let shop = &self.workshop;
        let data = shop.atom(atom);
        let bonds = i32::try_from(data.bonds().len()).unwrap_or(0);
        data.element == Element::CARBON && !shop.is_pending(atom) && shop.bond_sum(atom) == bonds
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
