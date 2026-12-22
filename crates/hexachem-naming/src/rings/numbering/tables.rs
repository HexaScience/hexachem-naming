//! Every way to lay the rings out: a shape for each ring and a direction for each shared bond.

use std::collections::BTreeSet;

use super::directions::{Bend, Direction, Shape, WideRings};
use super::system::{RingId, RingSystem, Spot};
use super::unsure::{Stop, Unsure};
use crate::budget::Budget;
use crate::fragment::workshop::Workshop;

/// More ways than this are not looked at. Real ring systems stay far below it.
const MOST_TABLES: usize = 4096;

/// A step from one ring to a neighbour, in the order of a walk over all rings. Both directions of
/// a shared bond are in the list.
#[derive(Debug, Clone, Copy)]
pub(super) struct Link {
    pub(super) from: RingId,
    pub(super) to: RingId,
    /// The size of the ring `from`.
    pub(super) size: usize,
    way: Way,
}

/// How the direction of a link is found.
#[derive(Debug, Clone, Copy)]
enum Way {
    /// The only neighbour of the first ring. It stands to the right, because nothing says where.
    First,
    /// Back to the ring before.
    Back,
    /// To a neighbour at this distance from the bond where the ring was entered.
    Side(usize),
}

/// What the walk does next.
#[derive(Debug, Clone)]
enum Step {
    /// Goes into a ring by the link with this number. The first ring has none.
    Enter {
        by: Option<usize>,
        shapes: Vec<Shape>,
    },
    /// Looks at the next link.
    Look(Link),
}

/// The walk over all rings from one of them. It does not depend on the shapes.
#[derive(Debug)]
pub(super) struct Walk {
    steps: Vec<Step>,
    pub(super) links: Vec<Link>,
}

/// One way to lay the rings out: the direction of each link of the walk.
#[derive(Debug, Clone)]
pub(super) struct Table {
    /// The number of its walk.
    pub(super) walk: usize,
    pub(super) directions: Vec<Direction>,
}

/// The longest rows of rings in a line.
#[derive(Debug)]
pub(super) struct Row {
    pub(super) table: Table,
    pub(super) direction: Direction,
    pub(super) rings: Vec<RingId>,
}

/// A ring that the walk is in.
struct Visit {
    ring: RingId,
    entered_at: Spot,
    before: Option<RingId>,
    next: usize,
}

impl Walk {
    /// Goes through the rings from `first`, each neighbour to its end before the next one.
    /// `buildRingConnectionTables`, without the shapes
    pub(super) fn from(shop: &Workshop, system: &RingSystem, first: RingId) -> Result<Self, Stop> {
        let mut walk = Self {
            steps: Vec::new(),
            links: Vec::new(),
        };
        let mut seen = BTreeSet::from([first]);
        let entered_at = system.starting_spot(shop, first)?;
        walk.enter(system, first, entered_at, None)?;
        let mut open = vec![Visit {
            ring: first,
            entered_at,
            before: None,
            next: 0,
        }];
        while let Some(visit) = open.last_mut() {
            let ring = system.ring(visit.ring)?;
            let Some(fusion) = ring.fusions.get(visit.next) else {
                open.pop();
                continue;
            };
            visit.next += 1;
            let spot = ring.spot(fusion.bond).ok_or(Unsure::NotFlat)?;
            let way = if visit.before == Some(fusion.ring) {
                Way::Back
            } else if visit.before.is_none() && ring.fusions.len() == 1 {
                Way::First
            } else {
                Way::Side(ring.distance(visit.entered_at, spot))
            };
            let link = Link {
                from: visit.ring,
                to: fusion.ring,
                size: ring.size(),
                way,
            };
            walk.steps.push(Step::Look(link));
            walk.links.push(link);
            if seen.insert(fusion.ring) {
                let next = system.ring(fusion.ring)?;
                let back = next.fusion_with(visit.ring);
                let entered_at = back.and_then(|back| next.spot(back.bond));
                let entered_at = entered_at.ok_or(Unsure::NotFlat)?;
                let before = Some(visit.ring);
                let by = Some(walk.links.len() - 1);
                walk.enter(system, fusion.ring, entered_at, by)?;
                open.push(Visit {
                    ring: fusion.ring,
                    entered_at,
                    before,
                    next: 0,
                });
            }
        }
        if seen.len() != system.len() {
            return Err(Unsure::NotFlat.into());
        }
        Ok(walk)
    }

    fn enter(
        &mut self,
        system: &RingSystem,
        ring: RingId,
        entered_at: Spot,
        by: Option<usize>,
    ) -> Result<(), Stop> {
        let ring = system.ring(ring)?;
        if ring.size() > 8 && ring.fusions.len() > 2 {
            return Err(Unsure::LargeRing.into());
        }
        let spots = ring
            .fusions
            .iter()
            .filter_map(|fusion| ring.spot(fusion.bond));
        let distances: Vec<_> = spots.map(|spot| ring.distance(entered_at, spot)).collect();
        let shapes = Shape::allowed(ring.size(), &distances);
        self.steps.push(Step::Enter { by, shapes });
        Ok(())
    }

    /// The directions for every choice of shapes.
    fn tables(
        &self,
        number: usize,
        wide: WideRings,
        budget: &mut Budget,
    ) -> Result<Vec<Table>, Stop> {
        /// A table on the way, with the shape and the direction of the rings that are not left yet.
        #[derive(Clone)]
        struct Draft {
            directions: Vec<Direction>,
            /// For each link, the shape of the ring that it leaves.
            rings: Vec<(RingId, Shape, Direction)>,
            entered: Option<(Shape, Direction)>,
        }
        let mut drafts = vec![Draft {
            directions: Vec::new(),
            rings: Vec::new(),
            entered: None,
        }];
        for step in &self.steps {
            budget.spend(u64::try_from(drafts.len()).unwrap_or(u64::MAX))?;
            match step {
                Step::Enter { by, shapes } => {
                    if drafts.len() * shapes.len() > MOST_TABLES {
                        return Err(Unsure::TooManyLayouts.into());
                    }
                    let with_shape = |draft: &Draft| {
                        let by = by.and_then(|by| draft.directions.get(by).copied());
                        let previous = by.unwrap_or(Direction::RIGHT);
                        let draft = draft.clone();
                        shapes.clone().into_iter().map(move |shape| Draft {
                            entered: Some((shape, previous)),
                            ..draft.clone()
                        })
                    };
                    drafts = drafts.iter().flat_map(with_shape).collect();
                }
                Step::Look(link) => {
                    for draft in &mut drafts {
                        if let Some((shape, previous)) = draft.entered.take() {
                            draft.rings.push((link.from, shape, previous));
                        }
                        let mut rings = draft.rings.iter();
                        let ring = rings.find(|(ring, ..)| *ring == link.from);
                        let (_, shape, previous) = *ring.ok_or(Unsure::NotFlat)?;
                        let direction = link.direction(shape, previous, wide);
                        draft.directions.push(direction.ok_or(Unsure::NotFlat)?);
                    }
                }
            }
        }
        let table = |draft: Draft| Table {
            walk: number,
            directions: draft.directions,
        };
        Ok(drafts.into_iter().map(table).collect())
    }

    /// How many shared bonds look in two directions that do not fit, because a ring had to be
    /// pulled out of shape.
    fn distortions(&self, table: &Table) -> usize {
        let numbered = || self.links.iter().zip(&table.directions);
        let bad = numbered().enumerate().filter(|(place, (link, there))| {
            let mut later = numbered().skip(place + 1);
            let back = later.find(|(other, _)| other.from == link.to && other.to == link.from);
            back.is_some_and(|(_, back)| *back != there.opposite())
        });
        bad.count()
    }

    /// The row of rings that starts with a link and goes on in the same direction.
    fn row(
        &self,
        table: &Table,
        first: &Link,
        direction: Direction,
        rings: usize,
    ) -> Result<Vec<RingId>, Stop> {
        let mut row = vec![first.from, first.to];
        let mut last = first.to;
        let numbered = || self.links.iter().zip(&table.directions);
        while let Some((link, _)) =
            numbered().find(|(link, own)| link.from == last && **own == direction)
        {
            last = link.to;
            row.push(last);
            if row.len() > rings {
                return Err(Unsure::Overlap.into());
            }
        }
        Ok(row)
    }
}

impl Link {
    fn direction(self, shape: Shape, previous: Direction, wide: WideRings) -> Option<Direction> {
        match self.way {
            Way::First => Some(Direction::RIGHT),
            Way::Back => Some(previous.opposite()),
            Way::Side(distance) => {
                let bend = Bend {
                    size: self.size,
                    distance,
                };
                let side = shape.side(bend, wide)?;
                Some(side.after(previous, self.size))
            }
        }
    }
}

/// The least distorted ways to lay the rings out, FR-5.1.1 and FR-5.1.2, and in them the longest
/// rows of rings in a line, FR-5.2a.
///
/// OPSIN also starts from every ring at an end, because the shape of a ring can depend on the bond
/// where it is entered. `removeCTsWithDistortedRingShapes`, `findLongestChainDirections`
pub(super) fn longest_rows(
    system: &RingSystem,
    walks: &[Walk],
    wide: WideRings,
    budget: &mut Budget,
) -> Result<Vec<Row>, Stop> {
    let mut tables = Vec::new();
    for (number, walk) in walks.iter().enumerate() {
        let links = u64::try_from(walk.links.len()).unwrap_or(u64::MAX);
        for table in walk.tables(number, wide, budget)? {
            budget.spend(links.saturating_mul(links))?;
            tables.push((walk.distortions(&table), walk, table));
        }
        if tables.len() > MOST_TABLES {
            return Err(Unsure::TooManyLayouts.into());
        }
    }
    let fewest = tables.iter().map(|(count, ..)| *count).min();
    tables.retain(|(count, ..)| Some(*count) == fewest);
    let mut rows: Vec<Row> = Vec::new();
    for (_, walk, table) in tables {
        let links = u64::try_from(walk.links.len()).unwrap_or(u64::MAX);
        budget.spend(links.saturating_mul(links))?;
        let mut own: Vec<Row> = Vec::new();
        for (link, direction) in walk.links.iter().zip(&table.directions) {
            let rings = walk.row(&table, link, *direction, system.len())?;
            if own.iter().any(|row| row.is_same(*direction, &rings)) {
                continue;
            }
            own.push(Row {
                table: table.clone(),
                direction: *direction,
                rings,
            });
        }
        rows.append(&mut own);
        let longest = rows.iter().map(|row| row.rings.len()).max();
        rows.retain(|row| Some(row.rings.len()) == longest);
    }
    Ok(rows)
}

impl Row {
    /// Whether these rings are the same row, from either end. `containsEquivalentHorizontalChain`
    fn is_same(&self, direction: Direction, rings: &[RingId]) -> bool {
        (self.direction == direction && self.rings == rings)
            || (self.direction == direction.opposite() && self.rings.iter().rev().eq(rings))
    }
}
