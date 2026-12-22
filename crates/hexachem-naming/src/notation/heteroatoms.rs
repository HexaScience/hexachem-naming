//! `oxa`, `aza` and the others that replace an atom of a chain or a ring.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::open_ends::is_chain_stem;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, AtomRole, Valence};
use crate::fragment::fragments::{FragmentId, FragmentKind};
use crate::fragment::replace::{ElementLabel, Replacement};
use crate::locant::Locant;
use crate::molecule::Element;
use crate::notation::draw;
use crate::reading::Refusal;
use crate::tree::groups::Labels;
use crate::tree::terms::Heteroatom;

impl Draft {
    /// Replaces the atom at a position. A part of `resolveLocantedFeatures`
    pub(crate) fn replace_at(
        &mut self,
        fragment: FragmentId,
        locant: &Locant,
        new: &Heteroatom,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atom = self.atom_at(fragment, locant)?;
        let (sample, heteroatom) = self.draw_heteroatom(new, budget)?;
        if self.is_same(atom, heteroatom) {
            let title = self.title_of(fragment);
            let reason = format!("the atom at {locant} of {title} is replaced by the same one");
            return Err(refused(reason));
        }
        self.replace_atom(atom, heteroatom, new)?;
        self.workshop.remove_fragment(sample);
        Ok(())
    }

    /// Replaces atoms for which the name gives no position, the kinds in the order of the name.
    /// OPSIN walks a hash map there, so its order is by chance.
    /// `StructureBuildingMethods.applyUnlocantedHeteroatoms`
    pub(crate) fn replace_somewhere(
        &mut self,
        fragment: FragmentId,
        heteroatoms: &[Heteroatom],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let mut kinds: Vec<(&Heteroatom, usize)> = Vec::new();
        for heteroatom in heteroatoms {
            match kinds.iter_mut().find(|(other, _)| *other == heteroatom) {
                Some((_, count)) => *count += 1,
                None => kinds.push((heteroatom, 1)),
            }
        }
        for (new, count) in kinds {
            let (sample, heteroatom) = self.draw_heteroatom(new, budget)?;
            let data = self.workshop.fragment(fragment);
            let atoms = data.atoms().iter().copied();
            let found: Vec<_> = atoms
                .filter(|atom| self.is_replaceable(*atom, heteroatom))
                .collect();
            if found.len() < count {
                let title = self.title_of(fragment);
                return Err(refused(format!("{title} has too few atoms to replace")));
            }
            // One heteroatom goes to the first position of a ring.
            let first = data.first_atom();
            let in_ring = first.is_some_and(|atom| self.workshop.atom(atom).in_ring);
            let is_usual = count == 1
                && is_chain_stem(data.kind)
                && in_ring
                && found.first() == first.as_ref();
            if found.len() > count && !is_usual {
                let all_or_one = count == 1 || count + 1 == found.len();
                let different = found.iter().copied().collect();
                if !(all_or_one && self.workshop.are_equivalent(&different, budget)?) {
                    let title = self.title_of(fragment);
                    self.doubt(format!("the replaced atoms of {title}"));
                }
            }
            for atom in found.into_iter().take(count) {
                self.replace_atom(atom, heteroatom, new)?;
            }
            self.workshop.remove_fragment(sample);
        }
        Ok(())
    }

    /// Draws the new atom in a fragment of its own. `FragmentManager.getHeteroatom`
    fn draw_heteroatom(
        &mut self,
        new: &Heteroatom,
        budget: &mut Budget,
    ) -> Result<(FragmentId, AtomId), Refusal> {
        let kind = FragmentKind::Other;
        let shop = &mut self.workshop;
        let sample = draw::fragment(shop, kind, &new.structure, &Labels::None, budget)?;
        let [atom] = *shop.fragment(sample).atoms() else {
            return Err(refused("a replacement prefix has more than one atom"));
        };
        Ok((sample, atom))
    }

    fn replace_atom(
        &mut self,
        atom: AtomId,
        heteroatom: AtomId,
        new: &Heteroatom,
    ) -> Result<(), Refusal> {
        let replacement = Replacement::from(self.workshop.atom(heteroatom));
        self.workshop
            .change_element(atom, replacement, ElementLabel::Next)?;
        if let Some(lambda) = new.lambda {
            self.workshop.atom_mut(atom).valence = Valence::Exactly(lambda);
        }
        Ok(())
    }

    fn is_same(&self, atom: AtomId, heteroatom: AtomId) -> bool {
        let [old, new] = [atom, heteroatom].map(|atom| self.workshop.atom(atom));
        old.element == new.element && old.charge == new.charge
    }

    /// Whether a replacement without a position may take this atom. Only carbon is replaced, and
    /// oxygen by another chalcogen.
    fn is_replaceable(&self, atom: AtomId, heteroatom: AtomId) -> bool {
        let [old, new] = [atom, heteroatom].map(|atom| self.workshop.atom(atom));
        let is_oxygen = old.element == Element::OXYGEN && new.element.is_chalcogen();
        old.role != AtomRole::Suffix
            && !self.is_same(atom, heteroatom)
            && (old.element == Element::CARBON || new.element == Element::CARBON || is_oxygen)
            && self.workshop.can_become(atom, heteroatom)
    }
}
