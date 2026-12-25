//! The doubts about what the words of a name leave open: an ester or a salt, and compounds side by
//! side. OPSIN reads such a name in one way and says nothing.

use std::collections::BTreeSet;
use std::mem;

use super::piece::{Graph, Piece};
use super::rule::are_acid_and_base;
use crate::assembly::output::Numbering;
use crate::budget::Budget;
use crate::draft::Draft;
use crate::draft::open_compounds::OpenCompounds;
use crate::fragment::atoms::AtomId;
use crate::molecule::{AtomIndex, Molecule};
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Surroundings};

/// Gives a doubt for each fact in [`Draft::open_compounds`] that the finished molecule leaves open.
pub(crate) fn doubt_compounds(
    draft: &mut Draft,
    molecule: &Molecule,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let open = mem::take(&mut draft.open_compounds);
    let OpenCompounds {
        alcohols,
        carbonates,
        unexplained,
        acid_sites: _,
    } = &open;
    // An earlier interpretation of the name left so many compounds side by side.
    let before = draft.side_by_side.take();
    // The atoms of `ethanol triarsenate` have an odd valence when `tri` makes a chain of them.
    let is_odd = draft.structure_doubts > 0;
    let is_open = !(alcohols.is_empty() && carbonates.is_empty() && unexplained.is_empty());
    if !is_open && before.is_none() {
        return Ok(());
    }
    let size = molecule.atoms().len() + molecule.bonds().len();
    budget.spend(u64::try_from(size).unwrap_or(u64::MAX))?;
    let finished = Finished::new(draft, molecule, &open);
    for alcohol in alcohols {
        if finished.may_be_salt(draft, *alcohol) {
            // Another way to read the words would be no better.
            let letters = draft.letters(*alcohol);
            draft.doubt_structure(format!("{letters} forms an ester or a salt here"));
        }
    }
    // A metal or another cation takes the proton of the second oxygen, and closes the question.
    let has_proton = |site: &AtomId| draft.workshop.atom(*site).charge == 0;
    if carbonates.iter().any(has_proton) {
        draft.doubt_structure("the carbonate binds one oxygen or two".to_owned());
    }
    let is_loose = finished.are_side_by_side(draft, &open);
    let count = finished.pieces.len();
    let reason = || "the compounds are bound to each other or stand side by side".to_owned();
    match before {
        None if is_loose => {
            draft.doubt_structure(reason());
            draft.side_by_side = Some(count);
        }
        None => {}
        // `disulfate` is one acid beside an alcohol, or two that are bound to it.
        Some(before) if count < before && !is_loose && !is_odd => draft.doubt_structure(reason()),
        // The earlier interpretation stays.
        Some(_) => draft.doubt(reason()),
    }
    Ok(())
}

/// The finished molecule, and where the atoms of the name are in it.
struct Finished<'molecule> {
    molecule: &'molecule Molecule,
    pieces: Vec<Piece>,
    graph: Graph<'molecule>,
    places: Numbering,
    acid_sites: BTreeSet<AtomIndex>,
}

impl<'molecule> Finished<'molecule> {
    fn new(draft: &Draft, molecule: &'molecule Molecule, open: &OpenCompounds) -> Self {
        let places = Numbering::new(&draft.workshop);
        let sites = open.acid_sites.iter();
        Self {
            molecule,
            pieces: Piece::all(molecule),
            graph: Graph::new(molecule),
            acid_sites: sites.filter_map(|site| places.place(*site)).collect(),
            places,
        }
    }

    /// The atoms of a word or of a group of words.
    fn atoms_of(&self, draft: &Draft, words: NodeId) -> Vec<AtomIndex> {
        let groups = draft.tree.groups(words);
        let fragments = groups.filter_map(|group| draft.fragment(group));
        let atoms = fragments.flat_map(|fragment| draft.workshop.fragment(fragment).atoms());
        atoms.filter_map(|atom| self.places.place(*atom)).collect()
    }

    /// Whether the alcohol of an ester could be a part of a salt instead: it takes the proton of
    /// the acid, or it is a cation such as choline, and no other ion cancels its charge.
    fn may_be_salt(&self, draft: &Draft, alcohol: NodeId) -> bool {
        let atoms = self.atoms_of(draft, alcohol);
        let charge_of = |atom: AtomIndex| {
            let data = self.molecule.atoms().get(atom.0);
            data.map_or(0, |data| i32::from(data.charge))
        };
        let own: i32 = atoms.iter().map(|atom| charge_of(*atom)).sum();
        let all = (0..self.molecule.atoms().len()).map(AtomIndex);
        // The other parts of `choline acetate;chloride` are read by themselves.
        let is_whole = draft.tree.surroundings == Surroundings::Alone;
        is_whole && own > 0 && all.map(charge_of).sum::<i32>() > 0
            || atoms.iter().any(|atom| self.takes_proton(*atom))
    }

    fn takes_proton(&self, atom: AtomIndex) -> bool {
        self.graph.takes_proton(atom) || self.graph.is_free_anion(atom)
    }

    /// An oxime is no base beside an acid, because its acetate is an ester more often than a salt.
    fn is_base(&self, atom: AtomIndex) -> bool {
        self.takes_proton(atom) && !self.graph.is_oxime(atom)
    }

    /// Picric acid is one by its name only. Its methyl ether has no proton left.
    fn is_acid(&self, atom: AtomIndex) -> bool {
        let is_known = self.acid_sites.contains(&atom);
        self.graph.gives_proton(atom) || is_known && self.graph.hydrogens(atom) > 0
    }

    /// Whether compounds stand side by side without a reason, as in `iodobenzene diacetate`. An
    /// ion, a hydrohalide and a metal are reasons, and so is an acid beside a base.
    fn are_side_by_side(&self, draft: &Draft, open: &OpenCompounds) -> bool {
        if open.unexplained.is_empty() {
            return false;
        }
        let is_hydrohalide = |atom: &AtomIndex| self.graph.is_hydrohalide(*atom);
        let has_reason = |piece: &Piece| {
            let is_ion = piece.charge != 0 || !piece.metals.is_empty();
            is_ion || piece.atoms.iter().any(is_hydrohalide)
        };
        if self.pieces.iter().any(has_reason) {
            return false;
        }
        let compounds = open.unexplained.iter();
        let compounds: Vec<_> = compounds
            .map(|words| self.atoms_of(draft, *words))
            .collect();
        if let [atoms] = &compounds[..] {
            // Words that belong together can leave a compound over, as one ethanol of
            // `bis(ethanol) hydrogen carbonate`.
            let own: BTreeSet<_> = atoms.iter().collect();
            let is_own = |piece: &&Piece| piece.atoms.iter().any(|atom| own.contains(atom));
            return self.pieces.iter().filter(is_own).count() > 1;
        }
        let has_acid = |atoms: &Vec<_>| atoms.iter().any(|atom| self.is_acid(*atom));
        let has_base = |atoms: &Vec<_>| atoms.iter().any(|atom| self.is_base(*atom));
        if !are_acid_and_base(&compounds, has_acid, has_base) {
            return true;
        }
        // The acid of `tryptamine hydroquinone phosphate` may belong to the amine, and the alcohol
        // may be a third compound.
        let alcohols = open.alcohols.iter();
        let esters = alcohols.filter_map(|alcohol| draft.tree.word_group_of(*alcohol));
        let esters: BTreeSet<_> = esters.collect();
        let behind = open.unexplained.iter().zip(&compounds);
        let mut behind = behind.skip_while(|(_, atoms)| !has_base(atoms)).skip(1);
        behind.any(|(words, _)| esters.contains(words))
    }
}
