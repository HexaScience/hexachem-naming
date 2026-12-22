//! The double bonds of rings, which find their places when everything else is known.

use super::atoms::{AtomId, Conjugation};
use super::workshop::Workshop;

impl Workshop {
    pub(crate) fn is_pending(&self, atom: AtomId) -> bool {
        self.atom(atom).conjugation == Conjugation::Pending
    }
}
