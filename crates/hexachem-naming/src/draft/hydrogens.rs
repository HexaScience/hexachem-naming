//! `hydro` and the hydrogens that a ring name mentions, as in `1H-indole`.

use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, AtomMark, AtomRole, Conjugation};
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence::BondsCounted;
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::NodeId;
use crate::tree::part::Part;
use crate::tree::terms::Hydro;

impl Draft {
    /// Adds a hydrogen at a position. A part of `resolveLocantedFeatures`
    pub(crate) fn hydrogenate_at(
        &mut self,
        group: NodeId,
        fragment: FragmentId,
        locant: &Locant,
    ) -> Result<(), Refusal> {
        let atom = self.atom_at(fragment, locant)?;
        if self.workshop.has_no_hydrogen_place(atom) {
            // `1H-thiophene`. OPSIN says nothing.
            self.doubt(format!(
                "the hydrogen at {locant}, where the ring has no place for one"
            ));
        }
        let atom = self.workshop.atom_mut(atom);
        if atom.conjugation == Conjugation::Pending {
            atom.conjugation = Conjugation::None;
        } else if !self.is_spiro_with_suffix(group, locant) {
            let title = self.title(group);
            let reason = format!("{title} has no double bond at {locant} for a hydrogen");
            return Err(refused(reason));
        }
        Ok(())
    }

    /// Some programs write the hydrogen of a spiro name twice, at the position of a suffix.
    /// `StructureBuildingMethods.acdNameSpiroIndicatedHydrogenBug`
    fn is_spiro_with_suffix(&self, group: NodeId, locant: &Locant) -> bool {
        let parent = self.tree.parent(group);
        let siblings = parent.map_or(&[][..], |parent| self.tree.children(parent));
        self.title(group).starts_with("spiro")
            && siblings.iter().any(|sibling| {
                let node = self.tree.node(*sibling);
                node.part.suffix().is_some() && node.locants.first() == Some(locant)
            })
    }

    /// Adds hydrogens for which the name gives no position. The atoms that need one come first,
    /// then those where the name could have left it out.
    /// `StructureBuildingMethods.applyUnlocantedHydro`
    pub(crate) fn hydrogenate(
        &mut self,
        fragment: FragmentId,
        hydrogens: &[NodeId],
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atoms = self.workshop.fragment(fragment).atoms().to_vec();
        budget.spend(atoms.len().try_into().unwrap_or(u64::MAX))?;
        // Atoms that can take a hydrogen, and whether they still have a double bond to lose when
        // the suffixes are counted.
        let mut able = Vec::new();
        for atom in atoms {
            if self.workshop.atom(atom).role == AtomRole::Suffix {
                continue;
            }
            self.workshop
                .settle_conjugation(atom, BondsCounted::InFragment)?;
            if self.workshop.is_pending(atom) {
                self.workshop.settle_conjugation(atom, BondsCounted::All)?;
                able.push((atom, self.workshop.is_pending(atom)));
            }
        }
        let is_perhydro = |node: &NodeId| *self.tree.part(*node) == Part::Hydro(Hydro::Perhydro);
        if hydrogens.iter().any(is_perhydro) {
            if hydrogens.len() != 1 {
                let reason = "perhydro leaves no place for the other hydrogens of the name";
                return Err(refused(reason));
            }
            for (atom, _) in able {
                self.saturate(atom);
            }
            return Ok(());
        }
        let needs_one = |(atom, is_open): &(AtomId, bool)| {
            let mut around = self.workshop.neighbours_inside(*atom);
            *is_open && around.any(|other| self.workshop.is_pending(other))
        };
        let (mut first, last): (Vec<_>, Vec<_>) = able.into_iter().partition(needs_one);
        let sure = first.len();
        first.extend(last);
        let atoms: Vec<_> = first.into_iter().map(|(atom, _)| atom).collect();
        let count = hydrogens.len();
        if count > atoms.len() {
            let title = self.title_of(fragment);
            let places = atoms.len();
            let reason = format!("{count} hydrogens do not fit on the {places} places of {title}");
            return Err(refused(reason));
        }
        // One atom that is left alone gets its hydrogen anyway.
        if sure > count + 1 {
            let sure_atoms = atoms.iter().take(sure).copied().collect();
            if count != 1 || !self.workshop.are_equivalent(&sure_atoms, budget)? {
                let title = self.title_of(fragment);
                self.doubt(format!("the positions of the hydrogens on {title}"));
            }
        }
        for atom in atoms.into_iter().take(count) {
            self.saturate(atom);
        }
        Ok(())
    }

    fn saturate(&mut self, atom: AtomId) {
        let atom = self.workshop.atom_mut(atom);
        atom.conjugation = Conjugation::None;
        atom.marks.push(AtomMark::HydroSomewhere);
    }
}
