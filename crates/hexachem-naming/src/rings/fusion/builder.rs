//! The order in which the components of a name are fused.

use std::collections::BTreeMap;

use super::super::numbering::choice::{Numbering, number_fused_rings};
use super::super::positions::{Positions, broken, inside_brackets};
use super::bracket::{Joint, Sides, split};
use super::component::{Component, SearchFrom};
use super::joints::Joints;
use crate::budget::Budget;
use crate::fragment::atoms::AtomId;
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::reading::Refusal;

/// Whether the atoms of a ring are in the order of its outside, or have to be sorted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AtomOrder {
    /// The tables give the ring its own labels for fusions (`fusedRingNumbering`).
    AsDrawn,
    ByNumber,
}

/// A ring system of the name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct FusedPart {
    pub(crate) ring: FragmentId,
    pub(crate) order: AtomOrder,
}

/// A component in front of the parent, with the bracket after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Prefix<'name> {
    pub(crate) part: FusedPart,
    /// The number in front of it: 2 for `difuro`.
    pub(crate) count: usize,
    /// `[2,3-b]`
    pub(crate) bracket: Option<&'name str>,
}

/// A fusion name from left to right.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FusionName<'name> {
    pub(crate) prefixes: &'name [Prefix<'name>],
    pub(crate) parent: FusedPart,
    /// 2 for the `bis` or `di` right in front of the parent.
    pub(crate) parents: usize,
}

/// The result. The whole system is in the fragment of the parent.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use]
pub(crate) struct FusedSystem {
    pub(crate) numbering: Numbering,
    /// [`Positions::Assumed`] when the name left out the position of a fusion and more than one
    /// bond is possible, as in `thienopyridine`.
    pub(crate) positions: Positions,
    /// The number in front of the first component when it is about the whole system, as in
    /// `1,1'-bifuro[2,3-b]pyridine`. Otherwise 1.
    pub(crate) copies: usize,
}

/// Fuses the components of a name from right to left, and numbers the result.
/// `FusedRingBuilder.buildFusedRing`
pub(crate) fn fuse(
    shop: &mut Workshop,
    name: &FusionName<'_>,
    budget: &mut Budget,
) -> Result<FusedSystem, Refusal> {
    if name.prefixes.is_empty() || name.parents == 0 {
        return Err(broken("a fusion needs two rings"));
    }
    let parent = Component::read(shop, name.parent, budget)?;
    let mut system = System {
        parents: vec![parent.clone()],
        parts: Vec::new(),
        scope: BTreeMap::new(),
        joints: Joints::default(),
        level: 0,
        positions: Positions::Known,
        shop,
        budget,
    };
    for _ in 1..name.parents {
        let copy = parent.copy(system.shop, system.budget)?;
        system.parts.push(copy.fragment);
        system.parents.push(copy);
    }
    let mut prefixes = name.prefixes.to_vec();
    system.join_parents(&mut prefixes)?;
    let mut copies = 1;
    while let Some(prefix) = prefixes.pop() {
        copies = system.add(prefix, prefixes.is_empty())?;
    }
    let System {
        parts, positions, ..
    } = system;
    for part in parts {
        shop.absorb(part, parent.fragment)?;
    }
    Ok(FusedSystem {
        numbering: number_fused_rings(shop, parent.fragment, budget)?,
        positions,
        copies,
    })
}

struct System<'work> {
    shop: &'work mut Workshop,
    budget: &'work mut Budget,
    /// The parent component and its copies.
    parents: Vec<Component>,
    /// Every other fragment, to be merged in the end.
    parts: Vec<FragmentId>,
    /// The component that a component of each order is fused to. Order 0 is fused to the parent.
    scope: BTreeMap<usize, Component>,
    joints: Joints,
    /// The order of the next component, which is the number of primes on its numbers.
    level: usize,
    positions: Positions,
}

impl System<'_> {
    /// Fuses the component between two parents, and the ones on it, until one component holds all
    /// parents together, as in `benzo[1,2-b:4,5-b']difuran`.
    /// `FusedRingBuilder.processMultiParentSystem`
    fn join_parents(&mut self, prefixes: &mut Vec<Prefix<'_>>) -> Result<(), Refusal> {
        let mut last = self.parents.clone();
        while last.len() > 1 {
            let incomplete = || broken("nothing holds the parent rings of a fusion together");
            let prefix = prefixes.pop().ok_or_else(incomplete)?;
            let parts = split(prefix.bracket.ok_or_else(incomplete)?)?;
            if parts.len() != last.len() || (prefix.count > 1 && prefix.count != last.len()) {
                return Err(broken("a fusion has not as many positions as parent rings"));
            }
            let components = self.copies(prefix)?;
            for (rank, (part, parent)) in parts.into_iter().zip(&last).enumerate() {
                let own = components.get(rank).or_else(|| components.first());
                let own = own.ok_or_else(incomplete)?;
                match Joint::read(part)? {
                    Joint::Atoms { own: from, other } => {
                        self.fuse_atoms(own, &from, parent, &other)?;
                    }
                    Joint::Sides {
                        numbers,
                        sides,
                        primes,
                    } => {
                        let is_own = sides.is_none() || primes == rank;
                        if self.level > 0 || !is_own {
                            return Err(broken(format!("{part} is not about its parent ring")));
                        }
                        self.fuse_sides(own, &numbers, parent, sides)?;
                    }
                }
            }
            self.level += components.len();
            last = components;
        }
        self.scope
            .extend(last.into_iter().map(|one| (self.level, one)));
        Ok(())
    }

    /// A component as often as its number says. The first one has the primes of the order, and each
    /// other one has one more than the one before.
    fn copies(&mut self, prefix: Prefix<'_>) -> Result<Vec<Component>, Refusal> {
        let mut first = Component::read(self.shop, prefix.part, self.budget)?;
        first.add_primes(self.level);
        let mut all = vec![first.clone()];
        for primes in 1..prefix.count {
            let mut copy = first.copy(self.shop, self.budget)?;
            copy.add_primes(primes);
            all.push(copy);
        }
        self.parts.extend(all.iter().map(|one| one.fragment));
        Ok(all)
    }

    /// Fuses the next component to the left. The result is the number of copies of the whole
    /// system.
    fn add(&mut self, prefix: Prefix<'_>, is_first: bool) -> Result<usize, Refusal> {
        let mut prefix = prefix;
        let mut copies = 1;
        let mut joints = Vec::new();
        if let Some(bracket) = prefix.bracket {
            let parts = split(bracket)?;
            if prefix.count == 1 {
                joints.push(Joint::read(inside_brackets(bracket)?)?);
            } else if parts.len() == prefix.count {
                for part in parts {
                    joints.push(Joint::read(part)?);
                }
            } else if parts.len() == 1 && is_first {
                copies = prefix.count;
                prefix.count = 1;
                joints.push(Joint::read(inside_brackets(bracket)?)?);
            } else {
                return Err(broken(format!(
                    "{bracket} is not for {} rings",
                    prefix.count
                )));
            }
        }
        // The primes of the order come later, when the bracket has shown which order it is.
        let level = std::mem::take(&mut self.level);
        let components = self.copies(prefix)?;
        self.level = level;
        let positions = self.positions;
        let has_one_place = joints.is_empty()
            && prefix.count == 2
            && components
                .iter()
                .all(|one| one.is_uniform(self.shop, &self.joints))
            && self
                .target()?
                .has_one_place_for_two(self.shop, &self.joints, self.budget)?;
        let mut joints = joints.into_iter();
        let mut last = None;
        for (rank, mut component) in components.into_iter().enumerate() {
            if let Some(joint) = joints.next() {
                self.attach(&mut component, rank, joint)?;
            } else {
                component.add_primes(self.level);
                let target = self.target()?;
                self.fuse_sides(&component, &[], &target, None)?;
            }
            last = Some(component);
        }
        if has_one_place {
            self.positions = positions;
        }
        self.level += 1;
        self.scope.retain(|level, _| *level < self.level);
        // Nothing can be fused to one of several equal components.
        if let Some(component) = last.filter(|_| prefix.count == 1) {
            self.scope.insert(self.level, component);
        }
        Ok(copies)
    }

    /// The component that one of the present order is fused to.
    fn target(&self) -> Result<Component, Refusal> {
        let target = if self.level == 0 {
            self.parents.first()
        } else {
            self.scope.get(&self.level)
        };
        let missing = || broken("a bracket is about a ring that is not in front of it");
        target.cloned().ok_or_else(missing)
    }

    /// Goes back to the order that the primes of a bracket show, one step at most.
    fn return_to(&mut self, level: usize) -> Result<(), Refusal> {
        if self.level != level && self.level != level + 1 {
            return Err(broken("a fusion has a wrong number of primes"));
        }
        self.level = level;
        Ok(())
    }

    fn attach(
        &mut self,
        component: &mut Component,
        rank: usize,
        joint: Joint,
    ) -> Result<(), Refusal> {
        match joint {
            Joint::Atoms { own, other } => {
                let primes = own.first().map_or(0, Locant::primes);
                let level = primes.checked_sub(rank);
                self.return_to(level.ok_or_else(|| broken("a fusion has too few primes"))?)?;
                component.add_primes(self.level);
                let target = self.target()?;
                self.fuse_atoms(component, &own, &target, &other)
            }
            Joint::Sides {
                numbers,
                sides: None,
                ..
            } if component.is_uniform(self.shop, &self.joints)
                && numbers.first().map_or(0, Locant::primes) != self.level =>
            {
                // `cyclopenta[4,5]pyrrolo[2,3-c]pyridine`: the numbers are those of pyrrole.
                let primes = numbers.first().map_or(0, Locant::primes);
                self.return_to(primes + 1)?;
                component.add_primes(self.level);
                let target = self.target()?;
                let on_target = target.between(&numbers, None)?;
                let own = self.free(component, on_target.len() - 1, SearchFrom::Start)?;
                self.joints.fuse(self.shop, &own, &on_target)
            }
            Joint::Sides {
                numbers,
                sides,
                primes,
            } => {
                self.level = 0;
                let parent = self.parents.get(primes).cloned();
                let parent = parent.ok_or_else(|| broken("a fusion has too many primes"))?;
                self.fuse_sides(component, &numbers, &parent, sides)
            }
        }
    }

    /// `FusedRingBuilder.performHigherOrderFusion`
    fn fuse_atoms(
        &mut self,
        own: &Component,
        from: &[Locant],
        target: &Component,
        to: &[Locant],
    ) -> Result<(), Refusal> {
        let from = own.between(from, None)?;
        let to = target.between(to, Some(from.len()))?;
        self.joints.fuse(self.shop, &from, &to)
    }

    /// `FusedRingBuilder.performSimpleFusion`
    fn fuse_sides(
        &mut self,
        own: &Component,
        numbers: &[Locant],
        parent: &Component,
        sides: Option<Sides>,
    ) -> Result<(), Refusal> {
        let bonds = match sides {
            Some(sides) => sides.count,
            None if numbers.is_empty() => 1,
            None => own.between(numbers, None)?.len() - 1,
        };
        let from = if numbers.is_empty() {
            self.free(own, bonds, SearchFrom::Start)?
        } else {
            own.between(numbers, Some(bonds + 1))?
        };
        let to = match sides {
            Some(sides) => parent.at_sides(sides)?,
            None => self.free(parent, bonds, SearchFrom::End)?,
        };
        self.joints.fuse(self.shop, &from, &to)
    }

    fn free(
        &mut self,
        component: &Component,
        bonds: usize,
        from: SearchFrom,
    ) -> Result<Vec<AtomId>, Refusal> {
        let row = component.free_row(self.shop, &self.joints, bonds, from, self.budget)?;
        if row.is_assumed {
            self.positions = Positions::Assumed;
        }
        Ok(row.atoms)
    }
}
