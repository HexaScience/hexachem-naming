//! `acetic anhydride` and `acetic propanoic thioanhydride`.

use super::results::Results;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::AtomId;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::functions::FunctionalGroup;
use crate::tree::groups::{GroupKind, Labels};
use crate::tree::part::Part;

impl Draft {
    /// `StructureBuilder.buildAnhydride`
    pub(super) fn join_anhydride(
        &mut self,
        words: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let (first, second, function) = match *words {
            [first, function] => (first, None, function),
            [first, second, function] => (first, Some(second), function),
            _ => return Err(refused("an anhydride needs one or two acids")),
        };
        let (_, link) = self.functional_group(function)?;
        let count = self.take_multiplier_of(function)?.unwrap_or(1);
        let places = self.take_locant_sets(function)?;
        let acid = self.join_word(first, budget)?;
        let sites = acid.acid_sites(&self.workshop);
        let unclear = || refused("the acids and the number of anhydrides do not fit");
        if let Some(second) = second {
            let other = self.join_word(second, budget)?;
            let is_unclear = sites.len() != 1 && other.acid_sites(&self.workshop).len() != 1;
            if !places.is_empty() || count == 1 && is_unclear {
                return Err(unclear());
            }
            // `diacetic phthalic dianhydride`: one copy of the first acid for each link.
            for _ in 1..count {
                let copy = self.copy(first, 0, budget)?;
                self.tree.put_after(first, copy)?;
                self.join_acids(&link, [&Results::new(self, copy), &other], budget)?;
            }
            return self.join_acids(&link, [&acid, &other], budget);
        }
        match sites.len() {
            0 => {
                let letters = self.letters(first);
                Err(refused(format!(
                    "\"{letters}\" has no acid for an anhydride"
                )))
            }
            1 | 2 if count != 1 || !places.is_empty() => Err(unclear()),
            1 => {
                if self.has_free_amine(first) {
                    let letters = self.letters(first);
                    let reason = format!("{letters} anhydride is often the cyclic dipeptide");
                    self.doubt(reason);
                }
                let copy = self.copy(first, 0, budget)?;
                self.tree.put_after(first, copy)?;
                self.join_acids(&link, [&acid, &Results::new(self, copy)], budget)
            }
            2 => self.join_acids(&link, [&acid, &acid], budget),
            _ => self.join_at_places(&link, &places, sites, count, budget),
        }
    }

    /// Whether a word is an amino acid alone, whose nitrogen could form amides.
    fn has_free_amine(&self, word: NodeId) -> bool {
        let shop = &self.workshop;
        let is_plain = self.tree.groups(word).count() == 1;
        let group = self.tree.main_group(word).filter(|_| is_plain);
        let group = group.filter(|group| {
            let data = self.tree.part(*group).group();
            data.is_some_and(|data| data.kind == GroupKind::AminoAcid)
        });
        let fragment = group.and_then(|group| self.fragment(group));
        fragment.is_some_and(|fragment| {
            let mut atoms = shop.fragment(fragment).atoms().iter();
            atoms.any(|atom| {
                shop.atom(*atom).element == Element::NITROGEN
                    && shop.substitutable_hydrogens(*atom) > 0
            })
        })
    }

    /// Makes rings between the acid sites that the name pairs, as in `1,2:3,4-dianhydride`.
    fn join_at_places(
        &mut self,
        link: &FunctionalGroup,
        places: &[Vec<Locant>],
        mut sites: Vec<AtomId>,
        count: usize,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        if places.len() != count || sites.len() < count * 2 {
            let reason = "the name does not say which acids of the anhydride belong together";
            return Err(refused(reason));
        }
        for pair in places {
            let [from, to] = pair.as_slice() else {
                return Err(refused("an anhydride needs two positions"));
            };
            let from = self.take_site_beside(&mut sites, from, budget)?;
            let to = self.take_site_beside(&mut sites, to, budget)?;
            self.link_acids(link, [from, to], budget)?;
        }
        Ok(())
    }

    /// Takes the last of the acid sites that is beside a position.
    fn take_site_beside(
        &self,
        sites: &mut Vec<AtomId>,
        locant: &Locant,
        budget: &mut Budget,
    ) -> Result<AtomId, Refusal> {
        for index in (0..sites.len()).rev() {
            let Some(site) = sites.get(index).copied() else {
                continue;
            };
            let backbone = self.workshop.numbered_atom_near(site, budget)?;
            if backbone.is_some_and(|atom| self.workshop.has_locant(atom, locant)) {
                sites.remove(index);
                return Ok(site);
            }
        }
        Err(refused(format!(
            "no acid at {locant} is left for the anhydride"
        )))
    }

    fn join_acids(
        &mut self,
        link: &FunctionalGroup,
        acids: [&Results; 2],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let [first, second] = acids;
        let first = first.take_acid_site(&mut self.workshop)?;
        let second = second.take_acid_site(&mut self.workshop)?;
        self.link_acids(link, [first, second], budget)
    }

    /// Replaces two hydroxy groups by one link. `StructureBuilder.formAnhydrideLink`
    fn link_acids(
        &mut self,
        link: &FunctionalGroup,
        oxygens: [AtomId; 2],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let [first, second] = oxygens;
        for oxygen in oxygens {
            let atom = self.workshop.atom(oxygen);
            if atom.element != Element::OXYGEN || atom.bonds().len() != 1 {
                return Err(refused("an anhydride needs two hydroxy groups"));
            }
        }
        let parent = self.workshop.atom(first).fragment();
        let other = self.workshop.neighbours(second).next();
        let other = other.ok_or_else(|| refused("an acid has no atom but its oxygen"))?;
        let link = self.draw(&link.structure, &Labels::None, budget)?;
        let shop = &mut self.workshop;
        let atoms = shop.fragment(link).atoms();
        let (Some(start), Some(end)) = (atoms.first().copied(), atoms.last().copied()) else {
            return Err(refused("the word anhydride has no atom"));
        };
        for oxygen in oxygens {
            shop.drop_acid_site(oxygen);
        }
        shop.remove_atom(second);
        shop.take_place_of(start, first)?;
        shop.add_bond(end, other, BondOrder::Single)?;
        shop.absorb(link, parent)
    }

    /// Takes the positions of the links. `1,2-` is one pair, and `1,2:3,4-` two.
    fn take_locant_sets(&mut self, word: NodeId) -> Result<Vec<Vec<Locant>>, Refusal> {
        let mut nodes = self.tree.descendants(word);
        let sets = nodes.find(|node| *self.tree.part(*node) == Part::WrittenLocantSets);
        let Some(sets) = sets else {
            let locants = self.take_locants_of(word)?;
            return Ok(if locants.is_empty() {
                Vec::new()
            } else {
                vec![locants]
            });
        };
        let text = self.title(sets).trim_end_matches('-').to_owned();
        self.tree.detach(sets);
        let read = |set: &str| set.split(',').map(Locant::from_normal).collect();
        Ok(text.split([':', ';']).map(read).collect())
    }
}
