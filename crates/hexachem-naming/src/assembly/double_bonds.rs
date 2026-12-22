//! Places the double bonds of conjugated rings, such as the three of benzene.

use crate::budget::Budget;
use crate::draft::open_ends::order_of;
use crate::draft::titles::refused;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::FragmentId;
use crate::fragment::valence::{BondsCounted, pairs};
use crate::fragment::workshop::Workshop;
use crate::molecule::Element;
use crate::reading::Refusal;

impl Workshop {
    /// Pairs the atoms of a fragment that still need a double bond. An atom that is left over gets
    /// a hydrogen, the one that the name of the ring mentions if it can be.
    /// `FragmentTools.convertSpareValenciesToDoubleBonds`
    pub(super) fn place_double_bonds(
        &mut self,
        fragment: FragmentId,
        budget: &mut Budget,
    ) -> Result<(), Refusal> {
        let atoms = self.fragment(fragment).atoms().to_vec();
        let steps = u64::try_from(atoms.len()).unwrap_or(u64::MAX);
        budget.spend(steps)?;
        for atom in &atoms {
            self.settle_conjugation(*atom, BondsCounted::All)?;
        }
        for atom in &atoms {
            if self.is_pending(*atom) && self.pending_beside(*atom).next().is_none() {
                self.fill(*atom);
            }
        }
        let mentioned = self.use_mentioned_hydrogens(fragment);
        let mut left = atoms.iter().filter(|atom| self.is_pending(**atom)).count();
        if !left.is_multiple_of(2) {
            if let Some(atom) = mentioned.or_else(|| self.best_to_fill(&atoms)) {
                self.fill(atom);
            }
            left -= 1;
        }
        while left > 0 {
            budget.spend(steps)?;
            let pairs = self.place_round(&atoms)?;
            if pairs == 0 {
                let reason = "the hydrogens of a ring leave no place for its double bonds";
                return Err(refused(reason));
            }
            left = left.saturating_sub(pairs * 2);
        }
        Ok(())
    }

    /// Places every double bond that has only one place. When there is none, it places one: at an
    /// atom with two neighbours if it can. Returns how many were placed.
    fn place_round(&mut self, atoms: &[AtomId]) -> Result<usize, Refusal> {
        let mut placed = 0;
        for atom in atoms {
            if !self.is_pending(*atom) {
                continue;
            }
            let mut beside = self.pending_beside(*atom);
            let (first, second) = (beside.next(), beside.next());
            drop(beside);
            if let (Some(other), None) = (first, second) {
                self.pair(*atom, other)?;
                placed += 1;
            }
        }
        if placed > 0 {
            return Ok(placed);
        }
        let is_bridgehead = |atom: AtomId| self.neighbours_inside(atom).nth(2).is_some();
        let partner = |atom: AtomId| {
            let atom = Some(atom).filter(|atom| self.is_pending(*atom))?;
            Some((atom, self.pending_beside(atom).next()?))
        };
        let mut outer = atoms.iter().filter(|atom| !is_bridgehead(**atom));
        let found = outer.find_map(|atom| partner(*atom));
        let found = found.or_else(|| atoms.iter().find_map(|atom| partner(*atom)));
        let Some((atom, other)) = found else {
            return Ok(0);
        };
        self.pair(atom, other)?;
        Ok(1)
    }

    fn pair(&mut self, atom: AtomId, other: AtomId) -> Result<(), Refusal> {
        for end in [atom, other] {
            self.fill(end);
        }
        let bond = self.bond_between(atom, other);
        let bond = bond.ok_or_else(|| refused("a double bond has no place"))?;
        self.bond_mut(bond).order = order_of(pairs(self.bond(bond).order) + 1)?;
        Ok(())
    }

    /// Uses the hydrogens of a name such as `1H-purine`. Gives the atom when there is only one,
    /// which counts only if an atom is left over.
    fn use_mentioned_hydrogens(&mut self, fragment: FragmentId) -> Option<AtomId> {
        let mentioned = self.fragment(fragment).indicated_hydrogens.clone();
        let is_open = |shop: &Self, atom: AtomId| {
            shop.holds(atom) && shop.is_pending(atom) && shop.atom(atom).charge == 0
        };
        let open: Vec<_> = mentioned
            .iter()
            .copied()
            .filter(|atom| is_open(self, *atom))
            .collect();
        if let [only] = *open {
            return Some(only);
        }
        for atom in open {
            // In `8-oxoguanine` the hydrogen has nowhere else to go, and the double bond stays.
            let could_move = self.nitrogen_across(atom, |shop, other, _| {
                let is_free = !mentioned.contains(&other);
                is_free && shop.atom(other).in_ring
            });
            let can_move = self.nitrogen_across(atom, |shop, other, carbon| {
                let data = shop.atom(other);
                shop.is_pending(carbon)
                    && shop.is_pending(other)
                    && data.in_ring
                    && data.charge == 0
            });
            if !could_move || can_move {
                self.fill(atom);
            }
        }
        None
    }

    /// Whether a ring nitrogen has another nitrogen behind a ring carbon, as in `NH-C=N`, that
    /// `accepts` takes. It gets the nitrogen and the carbon.
    /// `FragmentTools.detectSimpleNitrogenTautomer`
    fn nitrogen_across(
        &self,
        nitrogen: AtomId,
        accepts: impl Fn(&Self, AtomId, AtomId) -> bool,
    ) -> bool {
        let is_in_ring = |atom: AtomId, element: Element| {
            let atom = self.atom(atom);
            atom.element == element && atom.in_ring
        };
        is_in_ring(nitrogen, Element::NITROGEN)
            && self.neighbours(nitrogen).any(|carbon| {
                let mut behind = self.neighbours(carbon);
                is_in_ring(carbon, Element::CARBON)
                    && behind.any(|other| {
                        other != nitrogen
                            && self.atom(other).element == Element::NITROGEN
                            && accepts(self, other, carbon)
                    })
            })
    }

    /// The atom that gets a hydrogen when their number is odd.
    /// `FragmentTools.findBestAtomToRemoveSpareValencyFrom`
    fn best_to_fill(&self, atoms: &[AtomId]) -> Option<AtomId> {
        let pending = || atoms.iter().copied().filter(|atom| self.is_pending(*atom));
        let has_one = |atom: &AtomId| self.pending_beside(*atom).count() == 1;
        // `10H-phenoxastibinine`
        let is_between_bridgeheads = |atom: &AtomId| {
            let mut around = self.neighbours_inside(*atom);
            self.neighbours_inside(*atom).count() == 2
                && around.all(|other| self.neighbours_inside(other).count() >= 3)
        };
        let is_hetero = |atom: &AtomId| self.atom(*atom).element != Element::CARBON;
        let is_neutral = |atom: &AtomId| is_hetero(atom) && self.atom(*atom).charge == 0;
        pending()
            .find(has_one)
            .or_else(|| pending().find(is_between_bridgeheads))
            .or_else(|| pending().find(is_neutral))
            .or_else(|| pending().find(is_hetero))
            .or_else(|| pending().next())
    }

    fn fill(&mut self, atom: AtomId) {
        self.atom_mut(atom).conjugation = Conjugation::None;
    }

    fn is_pending(&self, atom: AtomId) -> bool {
        self.atom(atom).conjugation == Conjugation::Pending
    }

    fn pending_beside(&self, atom: AtomId) -> impl Iterator<Item = AtomId> {
        let around = self.neighbours_inside(atom);
        around.filter(|other| self.is_pending(*other))
    }
}
