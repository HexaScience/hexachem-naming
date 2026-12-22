//! `ethyl ethanoate` and `ethanoic acid ethyl ester`.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::BondOrder;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;
use crate::tree::word_rules::WordKind;

/// The acid part of an ester.
#[derive(Debug)]
struct Acid {
    results: Results,
    /// The position on the alcohol, as in `dodecamethylene 1,12-bis(chloroformate)`.
    place: Option<Locant>,
}

impl Draft {
    /// `StructureBuilder.buildEster`
    pub(super) fn join_ester(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut alcohols = Results::default();
        let mut acids: Vec<Acid> = Vec::new();
        for word in words {
            let results = self.join_word(*word, budget)?;
            let sites = results.acid_sites(&self.workshop).len();
            if acids.is_empty() && sites == 0 {
                self.add_alcohol(*word, &results)?;
                alcohols.merge(&results);
            } else if sites == 0 {
                let letters = self.letters(*word);
                return Err(refused(format!(
                    "\"{letters}\" has no acid to make an ester of"
                )));
            } else {
                acids.push(Acid {
                    results,
                    place: self.word_position(*word)?,
                });
            }
        }
        let ends = alcohols.ends(&self.workshop).len();
        let sites = acids
            .iter()
            .map(|acid| acid.results.acid_sites(&self.workshop).len());
        let sites: usize = sites.sum();
        if acids.is_empty() || ends == 0 {
            return Err(refused("an ester needs an alcohol and an acid"));
        }
        if ends > sites || sites > ends && !ends.is_multiple_of(acids.len()) {
            let reason = format!("{ends} open ends do not fit {sites} places for an ester");
            return Err(refused(reason));
        }
        for acid in acids.iter().cycle().take(ends) {
            budget.spend(1)?;
            self.join_ester_bond(&alcohols, acid, budget)?;
        }
        Ok(())
    }

    /// Prepares the word of an alcohol, such as `ethyl` or `ethylene`.
    fn add_alcohol(&mut self, word: NodeId, results: &Results) -> Result<(), Refusal> {
        if matches!(self.tree.part(word), Part::Word(_)) {
            self.expect_kind(word, WordKind::Substituent)?;
        }
        // `ethylidene dipropanoate`
        self.split_ends(results);
        let ends = results.ends(&self.workshop);
        let Some(first) = ends.first() else {
            let letters = self.letters(word);
            return Err(refused(format!(
                "\"{letters}\" has no open end for an ester"
            )));
        };
        if ends.len() == 1 {
            let place = self.word_position(word)?;
            if let Some(end) = self.workshop.end_mut(*first).filter(|_| place.is_some()) {
                end.locant = place;
            }
        }
        Ok(())
    }

    fn join_ester_bond(
        &mut self,
        alcohols: &Results,
        acid: &Acid,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let (_, end) = alcohols.end(&self.workshop, 0)?;
        let site = match &end.locant {
            Some(locant) => self.take_acid_site_at(&acid.results, locant)?,
            None => acid.results.take_acid_site(&mut self.workshop)?,
        };
        let atom = match &acid.place {
            None => self.take_end(alcohols, 0, budget)?,
            Some(locant) => {
                let ends = alcohols.ends(&self.workshop);
                let place = ends.into_iter().find(|place| {
                    let end = self.workshop.end(*place);
                    end.is_some_and(|end| self.workshop.has_locant(end.atom, locant))
                });
                let end = place.and_then(|place| Some((place, self.workshop.end(place)?.atom)));
                let missing = || refused(format!("no open end has the position {locant}"));
                let (place, atom) = end.ok_or_else(missing)?;
                self.workshop.remove_end(place);
                atom
            }
        };
        self.workshop.add_bond(site, atom, BondOrder::Single)?;
        self.workshop.atom_mut(site).neutralise();
        Ok(())
    }

    /// `StructureBuilder.buildFunctionalClassEster`
    pub(super) fn join_class_ester(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let (Some((acid, others)), true) = (words.split_first(), words.len() > 2) else {
            return Err(refused("an ester needs an acid and an alcohol"));
        };
        let Some((last, alcohols)) = others.split_last() else {
            return Err(refused("an ester needs an acid and an alcohol"));
        };
        self.expect_kind(*acid, WordKind::Full)?;
        self.expect_kind(*last, WordKind::FunctionalTerm)?;
        let acid = self.join_word(*acid, budget)?;
        for word in alcohols {
            let is_ester = self.title(*word).eq_ignore_ascii_case("ester");
            if is_ester && self.tree.word_kind(*word) == Some(WordKind::FunctionalTerm) {
                continue;
            }
            self.expect_kind(*word, WordKind::Substituent)?;
            let alcohol = self.join_word(*word, budget)?;
            let place = self.word_position(*word)?;
            for _ in alcohol.ends(&self.workshop) {
                let (_, end) = alcohol.end(&self.workshop, 0)?;
                if end.order != BondOrder::Single {
                    let letters = self.letters(*word);
                    let reason = format!("\"{letters}\" cannot make a single bond to an acid");
                    return Err(refused(reason));
                }
                let site = match &place {
                    Some(locant) => self.take_acid_site_at(&acid, locant)?,
                    None => acid.take_acid_site(&mut self.workshop)?,
                };
                self.join_acid_site(site, &alcohol, budget)?;
            }
        }
        Ok(())
    }

    fn join_acid_site(
        &mut self,
        site: AtomId,
        alcohol: &Results,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atom = self.take_end(alcohol, 0, budget)?;
        self.workshop.add_bond(site, atom, BondOrder::Single)?;
        if self.workshop.atom(site).charge == -1 {
            self.workshop.atom_mut(site).neutralise();
        }
        Ok(())
    }

    /// The position of a word as a whole, as `O` in `acetic acid O-ethyl ester`.
    pub(super) fn word_position(&self, word: NodeId) -> Result<Option<Locant>, Refusal> {
        match self.tree.node(word).locants.as_slice() {
            [] => Ok(None),
            [locant] => Ok(Some(locant.clone())),
            _ => {
                let letters = self.letters(word);
                Err(refused(format!("\"{letters}\" has more than one position")))
            }
        }
    }
}
