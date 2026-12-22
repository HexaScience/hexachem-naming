//! The acid sites that a fragment loses when a bond or a charge uses them.

use crate::fragment::atoms::AtomId;
use crate::fragment::workshop::Workshop;

impl Workshop {
    /// Takes one entry of an atom from the acid sites of its fragment, and says whether there was one.
    /// `Fragment.removeFunctionalAtom`
    pub(crate) fn drop_acid_site(&mut self, atom: AtomId) -> bool {
        let fragment = self.atom(atom).fragment();
        let sites = &mut self.fragment_mut(fragment).acid_sites;
        let index = sites.iter().position(|site| *site == atom);
        index.map(|index| sites.remove(index)).is_some()
    }
}
