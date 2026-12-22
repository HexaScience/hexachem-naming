//! The labels `N`, `N'`, `O` and so on that the atoms of a group and its suffixes get.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use super::atoms::AtomId;
use super::fragments::{FragmentId, FragmentKind};
use super::valence::OpenEnds;
use super::workshop::{Workshop, broken};
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;
use crate::tree::groups::GroupKind;

/// How far the labels of one group are.
#[derive(Debug, Default)]
struct Labelling {
    /// How many labels each symbol has already.
    counts: BTreeMap<String, usize>,
    /// The atoms that get no label.
    left_out: BTreeSet<AtomId>,
    seen: BTreeSet<AtomId>,
}

impl Workshop {
    /// Labels the atoms by their elements, beside the numbers that they have. A carbon gets one
    /// only when it is alone.
    ///
    /// An element that a suffix has gets no label in the group. Around the centre of an acid such
    /// as phosphoric acid the atoms are labelled like those of a suffix. `assignElementLocants`
    pub(crate) fn label_elements(
        &mut self,
        group: FragmentId,
        suffixes: &[FragmentId],
    ) -> Result<(), Refusal> {
        let mut labelling = self.labels_so_far(group, suffixes);
        let around_a_centre = matches!(
            self.fragment(group).kind,
            FragmentKind::Group(
                GroupKind::NonCarboxylicAcid | GroupKind::ChalcogenAcidStem,
                _
            )
        );
        if around_a_centre {
            if !suffixes.is_empty() {
                return Err(broken("an acid without carbon takes no suffix here"));
            }
            self.label_around_centre(group, &mut labelling);
            return Ok(());
        }
        if !suffixes.is_empty() {
            self.label_suffixes(suffixes, &mut labelling);
            if labelling.counts.get("N").is_some_and(|count| *count > 1) {
                self.correct_hydrazones(suffixes);
            }
        }
        self.label_group(group, &mut labelling);
        Ok(())
    }

    /// The labels that the tables or an earlier step gave go first, and their elements get no
    /// others.
    fn labels_so_far(&self, group: FragmentId, suffixes: &[FragmentId]) -> Labelling {
        let mut labelling = Labelling::default();
        let fragments = || suffixes.iter().copied().chain([group]);
        let atoms = || fragments().flat_map(|fragment| self.fragment(fragment).atoms());
        for atom in atoms() {
            for label in self.atom(*atom).locants() {
                if label.is_element() {
                    let count = labelling.counts.entry(label.base().to_owned()).or_default();
                    *count = (*count).max(label.primes() + 1);
                    labelling.left_out.insert(*atom);
                }
            }
        }
        for atom in atoms() {
            let element = self.atom(*atom).element.known();
            if element.is_some_and(|element| labelling.counts.contains_key(element.symbol())) {
                labelling.left_out.insert(*atom);
            }
        }
        labelling
    }

    /// `processSuffixLabelling`
    fn label_suffixes(&mut self, suffixes: &[FragmentId], labelling: &mut Labelling) {
        let mut starts = Vec::new();
        for suffix in suffixes {
            if let Some(first) = self.fragment(*suffix).first_atom() {
                starts.extend(self.bonds_inside(first));
            }
        }
        labelling.seen.extend(starts.iter().map(|(_, atom)| *atom));
        self.label_from(starts, labelling);
    }

    /// `processNonCarboxylicAcidLabelling`
    fn label_around_centre(&mut self, group: FragmentId, labelling: &mut Labelling) {
        let Some(centre) = self.fragment(group).first_atom() else {
            return;
        };
        labelling.seen.insert(centre);
        self.label_from(self.bonds_inside(centre), labelling);
        // The carbon of `carbonimidoyl` is the position `C`.
        let has_room = self.full_valence(centre, OpenEnds::Counted) > self.bond_sum(centre);
        if has_room && !labelling.left_out.contains(&centre) {
            self.label(centre, labelling);
        }
    }

    /// Labels these atoms and all behind them, each branch to its end before the next one.
    /// `assignLocantsAndExploreNeighbours`
    fn label_from(&mut self, mut starts: Vec<(BondOrder, AtomId)>, labelling: &mut Labelling) {
        self.sort_by_preference(&mut starts);
        let mut waiting: VecDeque<_> = starts.into_iter().map(|(_, atom)| atom).collect();
        while let Some(atom) = waiting.pop_front() {
            labelling.seen.insert(atom);
            if !labelling.left_out.contains(&atom) {
                self.label(atom, labelling);
            }
            let mut next = self.bonds_inside(atom);
            next.retain(|(_, other)| !labelling.seen.contains(other));
            self.sort_by_preference(&mut next);
            for (_, other) in next.into_iter().rev() {
                waiting.push_front(other);
            }
        }
    }

    /// The bonds to atoms of the same fragment. `getIntraFragmentNeighboursAndSetVisitedBondOrder`
    fn bonds_inside(&self, atom: AtomId) -> Vec<(BondOrder, AtomId)> {
        let fragment = self.atom(atom).fragment();
        let bonds = self.atom(atom).bonds().iter().map(|bond| self.bond(*bond));
        bonds
            .map(|bond| (bond.order, bond.other_end(atom)))
            .filter(|(_, other)| self.atom(*other).fragment() == fragment)
            .collect()
    }

    /// `assignLocant`
    fn label(&mut self, atom: AtomId, labelling: &mut Labelling) {
        // A place for another atom has no element, and nobody can name it.
        let Some(element) = self.atom(atom).element.known() else {
            return;
        };
        let symbol = element.symbol().to_owned();
        let count = labelling.counts.entry(symbol).or_default();
        self.add_locant(atom, Locant::from_element(element, *count));
        *count += 1;
    }

    /// `N` and `N'` are used for the nitrogens of `=(N)=(NN)` that can take a substituent, although
    /// the rules count the one between them too. So its label goes to the last one, which then has
    /// two. `detectAndCorrectHydrazoneDerivativeViolation`
    fn correct_hydrazones(&mut self, suffixes: &[FragmentId]) {
        for suffix in suffixes {
            let mut atoms = self.fragment(*suffix).atoms().iter().copied();
            let found = atoms.find_map(|atom| {
                let is_nitrogen = |id: AtomId, bonds| {
                    self.atom(id).element == Element::NITROGEN && self.bond_sum(id) == bonds
                };
                let [label] = self.atom(atom).locants() else {
                    return None;
                };
                if !is_nitrogen(atom, 3) || !label.is_element() {
                    return None;
                }
                let last = self.neighbours(atom).find(|other| is_nitrogen(*other, 1))?;
                Some((atom, label.clone(), last))
            });
            if let Some((atom, label, last)) = found {
                self.remove_locants(atom, |_| true);
                self.add_locant(last, label);
            }
        }
    }

    /// `processMainGroupLabelling`
    fn label_group(&mut self, group: FragmentId, labelling: &mut Labelling) {
        let known: BTreeSet<_> = labelling.counts.keys().cloned().collect();
        let mut atoms = self.fragment(group).atoms().to_vec();
        // `SortAtomsForMainGroupElementSymbols`: by element, then those that can be substituted,
        // then those without a label.
        atoms.sort_by_key(|id| {
            let atom = self.atom(*id);
            let has_hydrogen = self.substitutable_hydrogens(*id) > 0;
            let element = atom.element.known();
            (element, Reverse(has_hydrogen), !atom.locants().is_empty())
        });
        let mut carbons = Vec::new();
        for atom in atoms {
            let element = self.atom(atom).element.known();
            let taken = element.is_some_and(|element| known.contains(element.symbol()));
            if taken || labelling.left_out.contains(&atom) {
                continue;
            }
            if element == Some(Element::CARBON) {
                carbons.push(atom);
            } else {
                self.label(atom, labelling);
            }
        }
        if let [only] = carbons[..] {
            self.add_locant(only, Locant::from_element(Element::CARBON, 0));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::samples::locant;
    use super::super::symmetry::drawings::draw;
    use super::*;
    use crate::fragment::atoms::{AtomRole, WorkElement};
    use crate::fragment::fragments::{EndOrigin, OpenEnd};
    use crate::tree::groups::GroupSubkind;

    /// The places in the text, from 1 as in OPSIN, of the atoms with these labels. The texts of
    /// `suffixes` begin with the atom of the group, written `C`, which is left away.
    fn found(kind: GroupKind, group: &str, suffixes: &[&str], labels: &[&str]) -> Vec<usize> {
        let mut shop = Workshop::default();
        let (main, atoms) = group_of(&mut shop, kind, group);
        shop.label_elements_with(main, atoms, suffixes, labels)
    }

    fn group_of(shop: &mut Workshop, kind: GroupKind, text: &str) -> (FragmentId, Vec<AtomId>) {
        let atoms = draw(shop, text);
        let main = shop.atom(atoms[0]).fragment();
        shop.fragment_mut(main).kind = FragmentKind::Group(kind, GroupSubkind::None);
        (main, atoms)
    }

    impl Workshop {
        fn label_elements_with(
            &mut self,
            main: FragmentId,
            mut atoms: Vec<AtomId>,
            suffixes: &[&str],
            labels: &[&str],
        ) -> Vec<usize> {
            let mut fragments = Vec::new();
            for text in suffixes {
                let new = draw(self, text);
                let fragment = self.atom(new[0]).fragment();
                self.fragment_mut(fragment).kind = FragmentKind::Suffix;
                for atom in &new {
                    self.atom_mut(*atom).role = AtomRole::Suffix;
                }
                self.atom_mut(new[0]).element = WorkElement::Any;
                fragments.push(fragment);
                atoms.extend(new);
            }
            self.label_elements(main, &fragments).unwrap();
            for fragment in fragments {
                self.absorb(fragment, main).unwrap();
            }
            let place = |label: &&str| {
                let atom = self.atom_at(main, &locant(label));
                atom.map_or(0, |atom| {
                    atoms.iter().position(|own| *own == atom).unwrap() + 1
                })
            };
            labels.iter().map(place).collect()
        }
    }

    // The cases of `FragmentTest`, each with the name of its Java test.

    #[test]
    fn a_group_without_suffix_labels_its_heteroatoms() {
        let plain = GroupKind::SimpleGroup;
        // testRelabelSuffixLocants
        assert_eq!(found(plain, "C(N)N", &[], &["N", "N'"]), [2, 3]);
        // testLabelPiperazine
        let labels = ["N", "N'", "C"];
        assert_eq!(found(GroupKind::Ring, "N1CCNCC1", &[], &labels), [1, 4, 0]);
        // testLabelPyridine
        assert_eq!(
            found(GroupKind::Ring, "N1=CC=CC=C1", &[], &["N", "C"]),
            [1, 0]
        );
    }

    #[test]
    fn an_acid_without_carbon_chain_is_labelled_from_its_centre() {
        let acid = GroupKind::NonCarboxylicAcid;
        // testLabelCarbamimidamido, whose last nitrogen has an open end
        let mut shop = Workshop::default();
        let (main, atoms) = group_of(&mut shop, acid, "C(N)(=N)N");
        let end = OpenEnd::new(atoms[3], BondOrder::Single, EndOrigin::Named);
        shop.fragment_mut(main).open_ends.push(end);
        let labels = ["N", "N'", "N''"];
        assert_eq!(
            shop.label_elements_with(main, atoms, &[], &labels),
            [4, 2, 3]
        );
        // testLabelHydrazonoHydrazide
        let labels = ["N", "N'", "N''", "N'''"];
        assert_eq!(found(acid, "C(=NN)NN", &[], &labels), [4, 5, 2, 3]);
        // testLabelCarbonicDihydrazide
        let labels = ["N", "N'", "N''", "N'''", "C"];
        assert_eq!(found(acid, "C(=O)(NN)NN", &[], &labels), [3, 4, 5, 6, 0]);
    }

    #[test]
    fn a_carbon_that_is_alone_is_a_position() {
        // testLabelCarbonimidoyl
        let mut shop = Workshop::default();
        let (main, atoms) = group_of(&mut shop, GroupKind::AcidStem, "C(=N)");
        for _ in 0..2 {
            let end = OpenEnd::new(atoms[0], BondOrder::Single, EndOrigin::Named);
            shop.fragment_mut(main).open_ends.push(end);
        }
        assert_eq!(
            shop.label_elements_with(main, atoms, &[], &["N", "C"]),
            [2, 1]
        );
    }

    #[test]
    fn suffixes_are_labelled_before_the_group() {
        let stem = GroupKind::AcidStem;
        // testLabelHydrazonicAmide
        let labels = ["N", "N'", "N''"];
        assert_eq!(found(stem, "C", &["C(N)=NN"], &labels), [3, 5, 5]);
        // testLabelHydrazonate
        assert_eq!(found(stem, "C", &["C([O-])=NN"], &["N", "N'"]), [5, 5]);
        // testLabelHexanDiamide
        let two = found(GroupKind::Chain, "CCCCCC", &["CN", "CN"], &["N", "N'"]);
        assert_eq!(two, [8, 10]);
        // testLabelDiimidooxalicDiamide
        let labels = ["N", "N'", "N''", "N'''"];
        assert_eq!(
            found(stem, "CC", &["C(N)=N", "C(N)=N"], &labels),
            [4, 7, 5, 8]
        );
        // testLabelAcetoanilide
        let anilide = found(GroupKind::SimpleGroup, "CC", &["C(=O)NC1=CC=CC=C1"], &["N"]);
        assert_eq!(anilide, [5]);
    }

    #[test]
    fn a_label_from_the_table_goes_first() {
        let mut shop = Workshop::default();
        let (main, atoms) = group_of(&mut shop, GroupKind::SimpleGroup, "NCN");
        shop.add_locant(atoms[2], locant("N"));
        shop.label_elements(main, &[]).unwrap();
        assert_eq!(shop.atom(atoms[0]).locants(), []);
        assert_eq!(shop.atom(atoms[1]).locants(), [locant("C")]);
    }

    #[test]
    fn an_acid_without_carbon_with_a_suffix_is_refused() {
        let mut shop = Workshop::default();
        let (main, _) = group_of(&mut shop, GroupKind::NonCarboxylicAcid, "P");
        let suffix = shop.add_fragment(FragmentKind::Suffix);
        shop.label_elements(main, &[suffix]).unwrap_err();
    }
}
