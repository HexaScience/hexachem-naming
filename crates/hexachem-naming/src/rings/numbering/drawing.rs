//! The rings on a grid, and the orientation that is preferred.

use std::collections::BTreeMap;

use super::system::{RingId, RingSystem};
use super::tables::{Row, Walk};
use super::unsure::{Stop, Unsure};

/// The place of a ring on paper. A ring is two wide and one high.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Place {
    pub(super) across: i32,
    pub(super) up: i32,
}

/// All rings with their places.
#[derive(Debug, Clone)]
pub(super) struct Drawing {
    places: BTreeMap<RingId, Place>,
}

/// A quarter of the drawing around the middle of its row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Quadrant {
    UpperRight,
    UpperLeft,
    LowerLeft,
    LowerRight,
}

/// The rings in each quarter, times four. A ring on a line between two quarters counts one half in
/// both, the one in the middle a quarter in all four.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Counts {
    upper_right: u32,
    upper_left: u32,
    lower_left: u32,
    lower_right: u32,
}

/// A drawing, and the quarter that will be turned to the upper right.
#[derive(Debug)]
struct Orientation {
    drawing: usize,
    corner: Quadrant,
    counts: Counts,
}

impl Quadrant {
    const ALL: [Self; 4] = [
        Self::UpperRight,
        Self::UpperLeft,
        Self::LowerLeft,
        Self::LowerRight,
    ];

    const fn opposite(self) -> Self {
        match self {
            Self::UpperRight => Self::LowerLeft,
            Self::UpperLeft => Self::LowerRight,
            Self::LowerLeft => Self::UpperRight,
            Self::LowerRight => Self::UpperLeft,
        }
    }

    /// The other quarter on the same side of the row.
    const fn beside(self) -> Self {
        match self {
            Self::UpperRight => Self::UpperLeft,
            Self::UpperLeft => Self::UpperRight,
            Self::LowerLeft => Self::LowerRight,
            Self::LowerRight => Self::LowerLeft,
        }
    }

    /// Whether turning this quarter to the upper right makes a mirror image.
    pub(super) const fn mirrors(self) -> bool {
        matches!(self, Self::UpperLeft | Self::LowerRight)
    }
}

impl Counts {
    const fn of(self, quadrant: Quadrant) -> u32 {
        match quadrant {
            Quadrant::UpperRight => self.upper_right,
            Quadrant::UpperLeft => self.upper_left,
            Quadrant::LowerLeft => self.lower_left,
            Quadrant::LowerRight => self.lower_right,
        }
    }

    /// Adds a ring at this place, seen from the middle of the row. `countQuadrants`
    const fn add(&mut self, from_middle: Place) {
        let Place { across, up } = from_middle;
        let share = match (across, up) {
            (0, 0) => 1,
            (0, _) | (_, 0) => 2,
            _ => 4,
        };
        if across >= 0 && up >= 0 {
            self.upper_right += share;
        }
        if across <= 0 && up >= 0 {
            self.upper_left += share;
        }
        if across <= 0 && up <= 0 {
            self.lower_left += share;
        }
        if across >= 0 && up <= 0 {
            self.lower_right += share;
        }
    }
}

impl Drawing {
    pub(super) fn place(&self, ring: RingId) -> Option<Place> {
        self.places.get(&ring).copied()
    }

    /// The ring farthest to the right in the highest row.
    pub(super) fn upper_right(&self) -> Option<RingId> {
        let highest = self
            .places
            .iter()
            .max_by_key(|(_, place)| (place.up, place.across));
        highest.map(|(ring, _)| *ring)
    }

    /// Puts the rings of the row on a line, and the others where the directions say. `None` when
    /// two rings would get the same place. `generateRingMap`
    fn of(row: &Row, walk: &Walk) -> Result<Option<Self>, Stop> {
        let mut placed: Vec<(RingId, Place)> = Vec::new();
        let mut across = 0;
        for ring in &row.rings {
            placed.push((*ring, Place { across, up: 0 }));
            across += 2;
        }
        let mut rings: BTreeMap<_, _> = placed.iter().copied().collect();
        if rings.len() != placed.len() {
            return Err(Unsure::Overlap.into());
        }
        let level = row.direction.mirrored();
        let mut next = 0;
        while let Some((ring, place)) = placed.get(next).copied() {
            next += 1;
            for (link, direction) in walk.links.iter().zip(&row.table.directions) {
                if link.from != ring || rings.contains_key(&link.to) {
                    continue;
                }
                let (across, up) = direction.after(level, link.size).step();
                let place = Place {
                    across: place.across + across,
                    up: place.up + up,
                };
                rings.insert(link.to, place);
                placed.push((link.to, place));
            }
        }
        let mut taken: Vec<_> = rings.values().collect();
        taken.sort_unstable();
        taken.dedup();
        Ok((taken.len() == rings.len()).then_some(Self { places: rings }))
    }

    /// The longest rows of neighbours on a level line, as their first place and their length.
    /// `findChainsOfMaximumLengthInHorizontalDir`
    fn level_rows(&self, system: &RingSystem) -> Result<(usize, Vec<Place>), Stop> {
        let rings: BTreeMap<Place, RingId> =
            self.places.iter().map(|(ring, at)| (*at, *ring)).collect();
        let mut longest = 0;
        let mut starts = Vec::new();
        for (start, ring) in &rings {
            let (mut place, mut ring, mut length) = (*start, *ring, 1);
            loop {
                place.across += 2;
                let Some(next) = rings.get(&place) else {
                    break;
                };
                if system.ring(ring)?.fusion_with(*next).is_none() {
                    break;
                }
                ring = *next;
                length += 1;
            }
            if length > longest {
                starts.clear();
                longest = length;
            }
            if length == longest {
                starts.push(*start);
            }
        }
        Ok((longest, starts))
    }

    fn counts(&self, middle: Place) -> Counts {
        let mut counts = Counts::default();
        for place in self.places.values() {
            counts.add(Place {
                across: place.across - middle.across,
                up: place.up - middle.up,
            });
        }
        counts
    }

    /// The drawing with this quarter turned to the upper right.
    /// `transformQuadrantToUpperRightOfRingMap`
    fn turned(&self, corner: Quadrant) -> Self {
        let (across, up) = match corner {
            Quadrant::UpperRight => (1, 1),
            Quadrant::UpperLeft => (-1, 1),
            Quadrant::LowerLeft => (-1, -1),
            Quadrant::LowerRight => (1, -1),
        };
        let turn = |place: &Place| Place {
            across: place.across * across,
            up: place.up * up,
        };
        let places = self.places.iter();
        Self {
            places: places.map(|(ring, place)| (*ring, turn(place))).collect(),
        }
    }
}

/// The drawings with the best quarter at the upper right, FR-5.2b to FR-5.2d: most rings there,
/// then fewest at the lower left, then most above the row. `rulesBCD`
pub(super) fn best_orientations(
    system: &RingSystem,
    walks: &[Walk],
    rows: &[Row],
) -> Result<Vec<(Drawing, Quadrant)>, Stop> {
    let mut drawings = Vec::new();
    let mut candidates: Vec<Orientation> = Vec::new();
    for row in rows {
        let walk = walks.get(row.table.walk).ok_or(Unsure::NotFlat)?;
        let Some(drawing) = Drawing::of(row, walk)? else {
            continue;
        };
        if drawing.places.len() != system.len() {
            return Err(Unsure::NotFlat.into());
        }
        let (longest, starts) = drawing.level_rows(system)?;
        if longest != row.rings.len() {
            return Err(Unsure::Row.into());
        }
        let half = i32::try_from(longest).unwrap_or(i32::MAX) - 1;
        for start in starts {
            let middle = Place {
                across: start.across + half,
                up: start.up,
            };
            let counts = drawing.counts(middle);
            candidates.extend(Quadrant::ALL.map(|corner| Orientation {
                drawing: drawings.len(),
                corner,
                counts,
            }));
        }
        drawings.push(drawing);
    }
    if drawings.is_empty() {
        return Err(Unsure::Overlap.into());
    }
    keep_highest(&mut candidates, |one| i64::from(one.counts.of(one.corner)));
    keep_highest(&mut candidates, |one| {
        -i64::from(one.counts.of(one.corner.opposite()))
    });
    keep_highest(&mut candidates, |one| {
        i64::from(one.counts.of(one.corner)) + i64::from(one.counts.of(one.corner.beside()))
    });
    let drawing = |one: &Orientation| {
        let drawing = drawings.get(one.drawing)?;
        Some((drawing.turned(one.corner), one.corner))
    };
    Ok(candidates.iter().filter_map(drawing).collect())
}

fn keep_highest(candidates: &mut Vec<Orientation>, score: impl Fn(&Orientation) -> i64) {
    let highest = candidates.iter().map(&score).max();
    candidates.retain(|one| Some(score(one)) == highest);
}
