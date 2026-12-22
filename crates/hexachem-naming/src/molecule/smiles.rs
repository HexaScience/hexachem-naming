//! Writes a [`Molecule`] as SMILES, after the specification `OpenSMILES`.
//!
//! The atoms keep their order as far as SMILES allows, and double bonds are written where they
//! are: nothing is aromatic. The text is not canonical.

use std::collections::BTreeSet;

use thiserror::Error;

use super::graph::{Atom, AtomIndex, BondOrder, Molecule};
use super::stereo::{Centre, Neighbour, Side, StereoGroup, Turn};

/// What a [`Molecule`] says and SMILES cannot.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum NotInSmiles {
    /// The centre is racemic, or known relative to others only.
    #[error("SMILES cannot write that atom {} is racemic or relative", .0.0)]
    StereoGroup(AtomIndex),
    /// The structure is a part of a molecule.
    #[error("SMILES cannot write the free valence of atom {}", .0.0)]
    FreeValence(AtomIndex),
    /// The neighbours of the centre are not the ones that it is bound to.
    #[error("the configuration of atom {} does not fit its bonds", .0.0)]
    Centre(AtomIndex),
    /// The marks of the double bonds beside this one would give it a configuration that nobody
    /// stated, or do not fit together.
    #[error("SMILES cannot write what is known about the double bond at atom {}", .0.0)]
    DoubleBond(AtomIndex),
    /// More than 99 rings are open at the same place of the text.
    #[error("SMILES cannot write that many rings")]
    Rings,
}

impl Molecule {
    /// The structure as SMILES, with its charges, isotopes and configurations.
    ///
    /// ```
    /// use hexachem_naming::{NameReader, Options, Reading};
    ///
    /// let reader = NameReader::new()?;
    /// let reading = reader.read("(R)-butan-2-ol", &Options::default());
    /// let Reading::Certain(molecule) = reading else {
    ///     panic!("{reading:?}");
    /// };
    /// assert_eq!(molecule.to_smiles()?, "C[C@H](CC)O");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// When the text would say less than the molecule, or something else.
    pub fn to_smiles(&self) -> Result<String, NotInSmiles> {
        let racemic = |centre: &&Centre| centre.group != StereoGroup::Absolute;
        if let Some(centre) = self.centres().iter().find(racemic) {
            return Err(NotInSmiles::StereoGroup(centre.atom));
        }
        if let Some(free) = self.free_valences().first() {
            return Err(NotInSmiles::FreeValence(free.atom));
        }
        let bonds = Bonds::of(self);
        let marks = marks(self, &bonds)?;
        let writer = Writer {
            molecule: self,
            walk: Walk::through(&bonds),
            bonds,
            marks,
            open: Vec::new(),
            text: String::new(),
        };
        writer.write()
    }
}

/// The bonds of each atom, with the atom at the other end.
struct Bonds(Vec<Vec<(usize, usize)>>);

impl Bonds {
    fn of(molecule: &Molecule) -> Self {
        let mut all = vec![Vec::new(); molecule.atoms().len()];
        for (bond, data) in molecule.bonds().iter().enumerate() {
            let [from, to] = data.ends;
            for (atom, other) in [(from, to), (to, from)] {
                if let Some(list) = all.get_mut(atom.0) {
                    list.push((bond, other.0));
                }
            }
        }
        Self(all)
    }

    fn at(&self, atom: usize) -> &[(usize, usize)] {
        self.0.get(atom).map_or(&[], Vec::as_slice)
    }

    fn between(&self, atom: AtomIndex, other: AtomIndex) -> Option<usize> {
        let mut bonds = self.at(atom.0).iter();
        bonds
            .find(|(_, end)| *end == other.0)
            .map(|(bond, _)| *bond)
    }
}

/// The marks `/` and `\` beside double bonds: whether the second end of a bond is above the first.
type Marks = Vec<Option<bool>>;

/// Two bonds, and whether their marks are different.
type Link = (usize, usize, bool);

/// Chooses the marks. Each configuration links two bonds, and one bond can be beside two of them,
/// as in a diene.
fn marks(molecule: &Molecule, bonds: &Bonds) -> Result<Marks, NotInSmiles> {
    let mut links: Vec<Link> = Vec::new();
    // Whether the first end of a bond is another atom than the one that asks.
    let is_turned = |bond: usize, atom: AtomIndex| {
        let data = molecule.bonds().get(bond);
        data.is_some_and(|data| data.ends[0] != atom)
    };
    let mut known = BTreeSet::new();
    let mut ends = BTreeSet::new();
    for double in molecule.double_bonds() {
        let [first, from, to, last] = double.path;
        let wrong = NotInSmiles::DoubleBond(from);
        let single = |atom, other| {
            let bond = bonds.between(atom, other)?;
            let order = molecule.bonds().get(bond)?.order;
            (order == BondOrder::Single).then_some(bond)
        };
        let left = single(from, first).ok_or(wrong)?;
        let right = single(to, last).ok_or(wrong)?;
        let is_opposite = double.side == Side::Opposite;
        let turned = is_turned(left, from) ^ is_turned(right, to);
        links.push((left, right, is_opposite ^ turned));
        known.insert(bonds.between(from, to).ok_or(wrong)?);
        ends.extend([from, to]);
    }
    let marked: BTreeSet<_> = links.iter().flat_map(|link| [link.0, link.1]).collect();
    let marked_at = |atom: AtomIndex| {
        let bonds = bonds.at(atom.0).iter().map(|(bond, _)| *bond);
        bonds
            .filter(|bond| marked.contains(bond))
            .collect::<Vec<_>>()
    };
    // Two marked neighbours of one end stand on different sides.
    for atom in ends {
        if let [one, other] = *marked_at(atom).as_slice() {
            links.push((one, other, !(is_turned(one, atom) ^ is_turned(other, atom))));
        }
    }
    for (bond, data) in molecule.bonds().iter().enumerate() {
        let is_unknown = data.order == BondOrder::Double && !known.contains(&bond);
        if is_unknown && data.ends.iter().all(|end| !marked_at(*end).is_empty()) {
            return Err(NotInSmiles::DoubleBond(data.ends[0]));
        }
    }
    settle(molecule, &links)
}

/// Gives each linked bond a mark, so that every link holds.
fn settle(molecule: &Molecule, links: &[Link]) -> Result<Marks, NotInSmiles> {
    let mut marks: Marks = vec![None; molecule.bonds().len()];
    let mut linked = vec![Vec::new(); marks.len()];
    for (one, other, differ) in links {
        for (from, to) in [(*one, *other), (*other, *one)] {
            if let Some(list) = linked.get_mut(from) {
                list.push((to, *differ));
            }
        }
    }
    for (first, _, _) in links {
        let mut open = Vec::new();
        if let Some(mark @ None) = marks.get_mut(*first) {
            *mark = Some(false);
            open.push((*first, false));
        }
        while let Some((bond, is_up)) = open.pop() {
            for (other, differ) in linked.get(bond).into_iter().flatten() {
                let expected = is_up ^ differ;
                match marks.get_mut(*other) {
                    Some(mark @ None) => {
                        *mark = Some(expected);
                        open.push((*other, expected));
                    }
                    Some(Some(found)) if *found == expected => {}
                    Some(Some(_)) | None => {
                        let bond = molecule.bonds().get(*other);
                        let atom = bond.map_or(AtomIndex(0), |bond| bond.ends[0]);
                        return Err(NotInSmiles::DoubleBond(atom));
                    }
                }
            }
        }
    }
    Ok(marks)
}

/// What stands behind each atom in the text. Each entry is a bond and the atom at its other end.
struct Walk {
    /// The first atom of each separate part.
    starts: Vec<usize>,
    /// The atom that each atom comes from.
    parents: Vec<Option<usize>>,
    /// The bonds back to an atom that was written before.
    closings: Vec<Vec<(usize, usize)>>,
    /// The bonds to an atom that comes later, but not directly behind.
    openings: Vec<Vec<(usize, usize)>>,
    children: Vec<Vec<(usize, usize)>>,
}

impl Walk {
    fn through(bonds: &Bonds) -> Self {
        let size = bonds.0.len();
        let mut walk = Self {
            starts: Vec::new(),
            parents: vec![None; size],
            closings: vec![Vec::new(); size],
            openings: vec![Vec::new(); size],
            children: vec![Vec::new(); size],
        };
        let mut seen = vec![false; size];
        let mut used = BTreeSet::new();
        for start in 0..size {
            if seen.get(start) != Some(&false) {
                continue;
            }
            walk.starts.push(start);
            // The atoms on the way, and how many of their bonds were looked at.
            let mut way = vec![(start, 0)];
            while let Some((atom, looked_at)) = way.last_mut() {
                let atom = *atom;
                if let Some(mark) = seen.get_mut(atom) {
                    *mark = true;
                }
                let Some((bond, other)) = bonds.at(atom).get(*looked_at).copied() else {
                    way.pop();
                    continue;
                };
                *looked_at += 1;
                if !used.insert(bond) {
                    continue;
                }
                if seen.get(other) == Some(&true) {
                    // Without a second path, the other end is on the way to this atom.
                    push(&mut walk.closings, atom, (bond, other));
                    push(&mut walk.openings, other, (bond, atom));
                } else {
                    push(&mut walk.children, atom, (bond, other));
                    if let Some(parent) = walk.parents.get_mut(other) {
                        *parent = Some(atom);
                    }
                    way.push((other, 0));
                }
            }
        }
        walk
    }
}

fn push(lists: &mut [Vec<(usize, usize)>], atom: usize, entry: (usize, usize)) {
    if let Some(list) = lists.get_mut(atom) {
        list.push(entry);
    }
}

fn at(lists: &[Vec<(usize, usize)>], atom: usize) -> &[(usize, usize)] {
    lists.get(atom).map_or(&[], Vec::as_slice)
}

/// What is left to write, the next one last. A list instead of a recursion, for long chains.
enum Step {
    Atom(usize),
    Bond { bond: usize, from: usize },
    Sign(char),
}

struct Writer<'molecule> {
    molecule: &'molecule Molecule,
    bonds: Bonds,
    marks: Marks,
    walk: Walk,
    /// The bond that each ring number stands for.
    open: Vec<Option<usize>>,
    text: String,
}

impl Writer<'_> {
    fn write(mut self) -> Result<String, NotInSmiles> {
        for (part, start) in self.walk.starts.clone().into_iter().enumerate() {
            if part > 0 {
                self.text.push('.');
            }
            let mut steps = vec![Step::Atom(start)];
            while let Some(step) = steps.pop() {
                match step {
                    Step::Sign(sign) => self.text.push(sign),
                    Step::Bond { bond, from } => self.write_bond(bond, from),
                    Step::Atom(atom) => {
                        self.write_atom(atom)?;
                        self.write_rings(atom)?;
                        let children = at(&self.walk.children, atom).iter().enumerate();
                        // The last one goes on without brackets.
                        for (rank, (bond, child)) in children.rev() {
                            let is_last = rank + 1 == at(&self.walk.children, atom).len();
                            steps.extend((!is_last).then_some(Step::Sign(')')));
                            steps.push(Step::Atom(*child));
                            steps.push(Step::Bond {
                                bond: *bond,
                                from: atom,
                            });
                            steps.extend((!is_last).then_some(Step::Sign('(')));
                        }
                    }
                }
            }
        }
        Ok(self.text)
    }

    fn write_bond(&mut self, bond: usize, from: usize) {
        let Some(data) = self.molecule.bonds().get(bond) else {
            return;
        };
        match data.order {
            BondOrder::Double => self.text.push('='),
            BondOrder::Triple => self.text.push('#'),
            BondOrder::Single => {
                if let Some(Some(is_up)) = self.marks.get(bond) {
                    let is_up = *is_up == (data.ends[0].0 == from);
                    self.text.push(if is_up { '/' } else { '\\' });
                }
            }
        }
    }

    /// The numbers of the rings that end at an atom, then of those that begin there.
    fn write_rings(&mut self, atom: usize) -> Result<(), NotInSmiles> {
        let mut closed = Vec::new();
        for (bond, _) in at(&self.walk.closings, atom).to_vec() {
            let place = self.open.iter().position(|open| *open == Some(bond));
            let place = place.ok_or(NotInSmiles::Rings)?;
            closed.push(place);
            self.write_number(place);
        }
        for (bond, _) in at(&self.walk.openings, atom).to_vec() {
            let free = self.open.iter().position(Option::is_none);
            let place = free.unwrap_or(self.open.len());
            if place >= 99 {
                return Err(NotInSmiles::Rings);
            }
            self.open.resize(self.open.len().max(place + 1), None);
            if let Some(open) = self.open.get_mut(place) {
                *open = Some(bond);
            }
            self.write_bond(bond, atom);
            self.write_number(place);
        }
        // A number is free behind the atom, so that `C11` is never written.
        for place in closed {
            if let Some(open) = self.open.get_mut(place) {
                *open = None;
            }
        }
        Ok(())
    }

    fn write_number(&mut self, place: usize) {
        let number = place + 1;
        if number > 9 {
            self.text.push('%');
        }
        self.text.push_str(&number.to_string());
    }

    fn write_atom(&mut self, index: usize) -> Result<(), NotInSmiles> {
        let Some(atom) = self.molecule.atoms().get(index) else {
            return Ok(());
        };
        let centres = self.molecule.centres();
        let centre = centres.iter().find(|centre| centre.atom.0 == index);
        let symbol = atom.element.symbol();
        if centre.is_none() && atom.charge == 0 && atom.isotope.is_none() {
            let bonds = self.bonds.at(index).iter();
            let orders = bonds.filter_map(|(bond, _)| self.molecule.bonds().get(*bond));
            let sum = orders.map(|bond| pairs(bond.order)).sum();
            if implied_hydrogens(symbol, sum) == Some(atom.hydrogens) {
                self.text.push_str(symbol);
                return Ok(());
            }
        }
        let turn = centre.map(|centre| self.turn(centre)).transpose()?;
        self.text.push('[');
        if let Some(isotope) = atom.isotope {
            self.text.push_str(&isotope.to_string());
        }
        self.text.push_str(symbol);
        self.text.push_str(match turn {
            None => "",
            Some(Turn::Anticlockwise) => "@",
            Some(Turn::Clockwise) => "@@",
        });
        write_counts(&mut self.text, atom);
        self.text.push(']');
        Ok(())
    }

    /// The turn of the neighbours of a centre in the order of the text.
    fn turn(&self, centre: &Centre) -> Result<Turn, NotInSmiles> {
        let atom = centre.atom.0;
        let parent = self.walk.parents.get(atom).copied().flatten();
        // The hydrogen or the lone pair stands right behind the atom before.
        let implicit = centre.neighbours.contains(&Neighbour::Implicit);
        let behind = [
            &self.walk.closings,
            &self.walk.openings,
            &self.walk.children,
        ];
        let behind = behind.into_iter().flat_map(|lists| at(lists, atom));
        let written: Vec<_> = parent
            .map(|parent| Neighbour::Atom(AtomIndex(parent)))
            .into_iter()
            .chain(implicit.then_some(Neighbour::Implicit))
            .chain(behind.map(|(_, other)| Neighbour::Atom(AtomIndex(*other))))
            .collect();
        let place = |wanted| written.iter().position(|found| *found == wanted);
        let places: Option<Vec<_>> = centre.neighbours.into_iter().map(place).collect();
        let places = places.filter(|_| written.len() == 4);
        let places = places.ok_or(NotInSmiles::Centre(centre.atom))?;
        let later = |(rank, place): (usize, &usize)| {
            let behind = places.iter().skip(rank + 1);
            behind.filter(|other| *other < place).count()
        };
        let swaps: usize = places.iter().enumerate().map(later).sum();
        Ok(match centre.turn {
            turn if swaps.is_multiple_of(2) => turn,
            Turn::Clockwise => Turn::Anticlockwise,
            Turn::Anticlockwise => Turn::Clockwise,
        })
    }
}

/// The hydrogens and the charge inside of brackets.
fn write_counts(text: &mut String, atom: &Atom) {
    if atom.hydrogens > 0 {
        text.push('H');
    }
    if atom.hydrogens > 1 {
        text.push_str(&atom.hydrogens.to_string());
    }
    let sign = if atom.charge < 0 { '-' } else { '+' };
    match atom.charge.unsigned_abs() {
        0 => {}
        1 => text.push(sign),
        count => {
            text.push(sign);
            text.push_str(&count.to_string());
        }
    }
}

const fn pairs(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    }
}

/// The hydrogens of an atom that stands without brackets. `None` when it always needs them.
fn implied_hydrogens(symbol: &str, bonds: u8) -> Option<u8> {
    let valences: &[u8] = match symbol {
        "C" => &[4],
        "B" | "N" => &[3],
        "P" => &[3, 5],
        "O" => &[2],
        "S" => &[2, 4, 6],
        "F" | "Cl" | "Br" | "I" => &[1],
        _ => return None,
    };
    valences
        .iter()
        .find_map(|valence| valence.checked_sub(bonds))
}
