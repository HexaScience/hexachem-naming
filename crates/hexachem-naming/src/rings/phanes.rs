//! `1,4(1,4)-dibenzenacyclohexaphane`: rings in the place of single atoms of a larger ring or a
//! chain, P-26.

use std::collections::BTreeMap;

use super::positions::{atom_at, broken, number, units};
use crate::budget::Budget;
use crate::fragment::atoms::{AtomId, Conjugation};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::{BondOrder, Element};
use crate::reading::Refusal;

/// An atom of the skeleton that a ring takes the place of.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Site {
    node: usize,
    /// The positions of the ring that are joined to the neighbours of the atom, in the order of the
    /// numbers of these neighbours.
    attachments: Vec<Locant>,
}

/// A ring and the atoms that it replaces.
#[derive(Debug, Clone)]
pub(crate) struct Amplificant {
    pub(crate) ring: FragmentId,
    pub(crate) sites: Vec<Site>,
    /// The number in front of the ring, 2 for `dibenzena`.
    pub(crate) count: usize,
}

/// Reads the positions in front of a ring, such as `1,4(1,4)` or `3(2,5),7(1)`.
/// `PhaneAmplifier.parseAmplifications`
pub(crate) fn read_sites(text: &str) -> Result<Vec<Site>, Refusal> {
    let wrong = || broken(format!("{text} does not say where the rings are"));
    let mut sites = Vec::new();
    let mut rest = text.trim_end_matches('-');
    while !rest.is_empty() {
        let (nodes, after) = rest.split_once('(').ok_or_else(wrong)?;
        let (attachments, after) = after.split_once(')').ok_or_else(wrong)?;
        let attachments: Vec<_> = attachments.split(',').map(Locant::from_normal).collect();
        for node in nodes.split(',') {
            sites.push(Site {
                node: number(node)?,
                attachments: attachments.clone(),
            });
        }
        rest = match after.strip_prefix(',') {
            Some(next) if !next.is_empty() => next,
            None if after.is_empty() => after,
            Some(_) | None => return Err(wrong()),
        };
    }
    if sites.is_empty() {
        return Err(wrong());
    }
    Ok(sites)
}

/// Puts the rings into the skeleton, whose atoms have the labels 1, 2, 3 and so on.
///
/// The atom 4 of the ring at 1 gets the label `1^4`. It also gets `14`, as many names write it,
/// unless that is the number of an atom of the skeleton or of another ring. These unclear labels
/// are the result: a name that uses one of them, and writes no superscript anywhere, is ambiguous.
/// `PhaneAmplifier.processPhaneAmplification`
pub(crate) fn amplify(
    shop: &mut Workshop,
    skeleton: FragmentId,
    amplificants: &[Amplificant],
    budget: &mut Budget,
) -> Result<Vec<Locant>, Refusal> {
    let mut nodes = Nodes::read(shop, skeleton, budget)?;
    for amplificant in amplificants {
        if amplificant.sites.len() != amplificant.count {
            return Err(broken("a phane has not as many rings as places for them"));
        }
        // The copies are made before the labels change.
        for (rank, site) in amplificant.sites.iter().enumerate() {
            let ring = if rank == 0 {
                amplificant.ring
            } else {
                shop.copy_fragment(amplificant.ring, 0, budget)?
            };
            nodes.put(shop, site, ring)?;
        }
    }
    let unclear = nodes.label(shop, budget)?;
    nodes.join(shop, skeleton)?;
    Ok(unclear)
}

/// An atom of the skeleton.
struct Node {
    atom: AtomId,
    /// The numbers of the atoms beside it, the lowest first.
    neighbours: Vec<usize>,
    ring: Option<PlacedRing>,
}

struct PlacedRing {
    ring: FragmentId,
    attachments: Vec<AtomId>,
}

/// The atoms of the skeleton by their numbers.
struct Nodes(BTreeMap<usize, Node>);

impl Nodes {
    fn read(shop: &Workshop, skeleton: FragmentId, budget: &mut Budget) -> Result<Self, Refusal> {
        let count = shop.fragment(skeleton).atoms().len();
        budget.spend(units(count))?;
        let mut numbers = BTreeMap::new();
        for number in 1..=count {
            let label = Locant::from_normal(&number.to_string());
            numbers.insert(atom_at(shop, skeleton, &label)?, number);
        }
        let node = |(atom, number): (&AtomId, &usize)| {
            let around = shop.neighbours(*atom);
            let mut neighbours: Vec<_> = around
                .filter_map(|other| numbers.get(&other).copied())
                .collect();
            neighbours.sort_unstable();
            let node = Node {
                atom: *atom,
                neighbours,
                ring: None,
            };
            (*number, node)
        };
        Ok(Self(numbers.iter().map(node).collect()))
    }

    fn put(&mut self, shop: &Workshop, site: &Site, ring: FragmentId) -> Result<(), Refusal> {
        let Site { node, attachments } = site;
        let place = self.0.get_mut(node);
        let place = place.ok_or_else(|| broken(format!("the phane has no position {node}")))?;
        if place.ring.is_some() {
            return Err(broken(format!("two rings of a phane are at {node}")));
        }
        if place.neighbours.len() != attachments.len() {
            return Err(broken(format!(
                "the ring at {node} needs {} positions and has {}",
                place.neighbours.len(),
                attachments.len()
            )));
        }
        let attachments = attachments
            .iter()
            .map(|label| atom_at(shop, ring, label))
            .collect::<Result<Vec<_>, _>>()?;
        for atom in &attachments {
            let new = attachments.iter().filter(|other| *other == atom).count();
            let new = i32::try_from(new).unwrap_or(i32::MAX);
            let data = shop.atom(*atom);
            let waits = data.element == Element::CARBON && data.conjugation == Conjugation::Pending;
            if waits && shop.bond_sum(*atom).saturating_add(new) > 3 {
                let reason = format!("the ring at {node} has no room for its bonds");
                return Err(broken(reason));
            }
        }
        place.ring = Some(PlacedRing { ring, attachments });
        Ok(())
    }

    /// Labels the atoms of the rings, and gives back the labels that could mean two atoms.
    fn label(&self, shop: &mut Workshop, budget: &mut Budget) -> Result<Vec<Locant>, Refusal> {
        let mut plain: BTreeMap<String, Vec<AtomId>> = BTreeMap::new();
        for (number, node) in &self.0 {
            let Some(placed) = &node.ring else {
                continue;
            };
            let atoms = shop.fragment(placed.ring).atoms().to_vec();
            budget.spend(units(atoms.len()))?;
            for atom in atoms {
                let old = shop.atom(atom).locants().to_vec();
                shop.remove_locants(atom, |_| true);
                for label in old {
                    let new = Locant::from_normal(&format!("{number}^{label}"));
                    shop.add_locant(atom, new);
                    if label.is_numeric() {
                        let owners = plain.entry(format!("{number}{label}")).or_default();
                        owners.push(atom);
                    }
                }
            }
        }
        let stays = |label: &str| {
            let node = label.parse().ok().and_then(|number| self.0.get(&number));
            node.is_some_and(|node| node.ring.is_none())
        };
        let mut unclear = Vec::new();
        for (label, atoms) in plain {
            let locant = Locant::from_normal(&label);
            match atoms.as_slice() {
                [atom] if !stays(&label) => shop.add_locant(*atom, locant),
                _ => unclear.push(locant),
            }
        }
        Ok(unclear)
    }

    /// The atom of a node that binds to the node `other`.
    fn binding_atom(&self, number: usize, other: usize) -> Result<AtomId, Refusal> {
        let missing = || broken(format!("the phane has no bond at {number}"));
        let node = self.0.get(&number).ok_or_else(missing)?;
        let Some(ring) = &node.ring else {
            return Ok(node.atom);
        };
        let place = node.neighbours.iter().position(|next| *next == other);
        let atom = place.and_then(|place| ring.attachments.get(place));
        atom.copied().ok_or_else(missing)
    }

    fn join(&self, shop: &mut Workshop, skeleton: FragmentId) -> Result<(), Refusal> {
        for node in self.0.values() {
            if let Some(placed) = &node.ring {
                shop.absorb(placed.ring, skeleton)?;
            }
        }
        for (number, node) in &self.0 {
            for other in &node.neighbours {
                let beside = self.0.get(other).is_some_and(|other| other.ring.is_some());
                if other > number && (node.ring.is_some() || beside) {
                    let from = self.binding_atom(*number, *other)?;
                    let to = self.binding_atom(*other, *number)?;
                    shop.add_bond(from, to, BondOrder::Single)?;
                }
            }
        }
        for node in self.0.values() {
            if node.ring.is_some() {
                shop.remove_atom(node.atom);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::chains::close_chain;
    use super::super::samples::{
        assert_skeleton, atom, budget, chain, draw, draw_labelled, draw_numbered, draw_ring,
    };
    use super::*;

    const BENZENE: &str = "c1ccccc1";

    /// A ring of `nodes` atoms, or a chain, with rings at the places that the texts say.
    fn phane(
        nodes: usize,
        is_ring: bool,
        rings: &[(&str, &str, usize)],
    ) -> Result<(Workshop, FragmentId, Vec<Locant>), Refusal> {
        let mut shop = Workshop::default();
        let skeleton = chain(&mut shop, nodes);
        if is_ring {
            close_chain(&mut shop, skeleton, &mut budget())?;
        }
        let mut amplificants = Vec::new();
        for (sites, ring, count) in rings {
            amplificants.push(Amplificant {
                ring: draw_numbered(&mut shop, ring),
                sites: read_sites(sites)?,
                count: *count,
            });
        }
        let unclear = amplify(&mut shop, skeleton, &amplificants, &mut budget())?;
        Ok((shop, skeleton, unclear))
    }

    /// Names and InChI of `phanes.txt` of OPSIN.
    #[test]
    fn phanes_of_opsin() {
        let pyridine = "n1ccccc1";
        let cases = [
            (
                6,
                true,
                vec![("1,4(1,4)-", BENZENE, 2)],
                "InChI=1S/C16H16/c1-2-14-4-3-13(1)9-10-15-5-7-16(8-6-15)12-11-14/h1-8H,9-12H2",
            ),
            (
                7,
                true,
                vec![("1(1,3),4(1,4)-", BENZENE, 2)],
                "InChI=1S/C17H18/c1-3-14-7-9-15(10-8-14)11-12-17-6-2-5-16(4-1)13-17/h2,5-10,13H,1,3-4,11-12H2",
            ),
            (
                7,
                false,
                vec![("3(2,5)-", pyridine, 1), ("1,7(1),5(1,4)-", BENZENE, 3)],
                "InChI=1S/C26H23N/c1-3-7-21(8-4-1)17-23-11-13-24(14-12-23)18-25-15-16-26(27-20-25)19-22-9-5-2-6-10-22/h1-16,20H,17-19H2",
            ),
            (
                9,
                false,
                vec![("1(4)-", "n1cnccc1", 1), ("3,6(5,2),9(3)-", pyridine, 3)],
                "InChI=1S/C24H23N5/c1-2-19(15-25-12-1)3-7-22-8-4-20(16-27-22)5-9-23-10-6-21(17-28-23)14-24-11-13-26-18-29-24/h1-2,4,6,8,10-13,15-18H,3,5,7,9,14H2",
            ),
        ];
        for (nodes, is_ring, rings, inchi) in cases {
            let (shop, id, _) = phane(nodes, is_ring, &rings).unwrap();
            assert_skeleton(&shop, id, inchi);
        }
    }

    /// `1(2,7)-naphthalena-4(1,4)-benzenacycloheptaphane` of `phanes.txt`.
    #[test]
    fn a_ring_keeps_its_labels_behind_the_number_of_its_place() {
        let mut shop = Workshop::default();
        let skeleton = chain(&mut shop, 7);
        close_chain(&mut shop, skeleton, &mut budget()).unwrap();
        let naphthalene = draw_ring(&mut shop, "c1cccc2ccccc12");
        let benzene = draw_numbered(&mut shop, BENZENE);
        let rings = [
            Amplificant {
                ring: naphthalene,
                sites: read_sites("1(2,7)-").unwrap(),
                count: 1,
            },
            Amplificant {
                ring: benzene,
                sites: read_sites("4(1,4)-").unwrap(),
                count: 1,
            },
        ];
        amplify(&mut shop, skeleton, &rings, &mut budget()).unwrap();
        let expected = "InChI=1S/C21H20/c1-2-16-4-6-17(7-5-16)8-9-19-11-13-20-12-10-18(3-1)14-21(20)15-19/h4-7,10-15H,1-3,8-9H2";
        assert_skeleton(&shop, skeleton, expected);
        assert_eq!(atom(&shop, skeleton, "1^8a"), atom(&shop, skeleton, "18a"));
        // 2 is the lower neighbour of 1, so the first position of the ring binds to it.
        let first = atom(&shop, skeleton, "1^2");
        assert!(
            shop.bond_between(first, atom(&shop, skeleton, "2"))
                .is_some()
        );
        assert_eq!(shop.atom_at(skeleton, &Locant::from_normal("1")), None);
    }

    #[test]
    fn a_label_without_superscript_can_mean_two_atoms() {
        // 12 is an atom of the skeleton, and `1^2` in the ring at 1.
        let (shop, id, unclear) = phane(14, true, &[("1,8(1,4)-", BENZENE, 2)]).unwrap();
        let expected = ["11", "12", "13", "14"].map(Locant::from_normal);
        assert_eq!(unclear, expected);
        let twelve = atom(&shop, id, "12");
        assert_eq!(shop.atom(twelve).locants().len(), 1);
        assert_eq!(atom(&shop, id, "85"), atom(&shop, id, "8^5"));
    }

    /// Names of the list `uninterpretable.txt` of OPSIN.
    #[test]
    fn wrong_phanes_are_refused() {
        for (sites, count) in [
            ("1,7(1,4)-", 2),
            ("1(1,4)-", 2),
            ("1,1(1,4)-", 2),
            ("1(1,1)-", 1),
            ("1(1)-", 1),
            ("1(1,4,7)-", 1),
            ("1,4(1,4)-", 3),
            ("1,4(1,4)-", 1),
            ("1(1,9)-", 1),
        ] {
            assert!(
                phane(6, true, &[(sites, BENZENE, count)]).is_err(),
                "{sites}"
            );
        }
        for text in ["", "1,4", "1(1", "1(1,4),", "x(1)", "1(1)2(1)"] {
            assert!(read_sites(text).is_err(), "{text}");
        }
    }

    #[test]
    fn a_saturated_atom_can_hold_two_bonds() {
        let mut shop = Workshop::default();
        let skeleton = chain(&mut shop, 6);
        close_chain(&mut shop, skeleton, &mut budget()).unwrap();
        let hexane = draw_labelled(&mut shop, "C1CCCCC1", "1/2/3/4/5/6");
        let ring = Amplificant {
            ring: hexane,
            sites: read_sites("1(1,1)-").unwrap(),
            count: 1,
        };
        amplify(&mut shop, skeleton, &[ring], &mut budget()).unwrap();
        let spiro = draw(&mut shop, "C1CCCCC12CCCCC2");
        let sizes = [skeleton, spiro].map(|id| shop.fragment(id).bonds().len());
        assert_eq!(sizes, [12, 12]);
    }
}
