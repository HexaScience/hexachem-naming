//! To which side of a ring its neighbours stand.

/// The direction from one ring to the next on paper, in eighths of a turn: 0 is to the right,
/// 1 to 3 go up from right to left, 4 is to the left, and -1 to -3 go down from right to left.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Direction(i8);

/// How a ring with an odd number of sides is drawn, named by the side of the ring before it.
/// `FusionRingShape`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Shape {
    FiveFromLeft,
    FiveFromTopLeft,
    FiveFromTopRight,
    FiveFromRight,
    SevenFromLeft,
    SevenFromTop,
    SevenFromRight,
    SevenFromBottomRight,
    SevenFromBottomLeft,
    /// Every other size.
    Standard,
}

/// What to do with a neighbour far to one side of a ring with ten atoms or more.
///
/// OPSIN draws it on the other side. That looks like a mistake in a sign, so the numbers of such a
/// system count only when both ways give the same.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum WideRings {
    AsOpsin,
    OnTheirSide,
}

/// The distance from the bond where a ring was entered to another bond, and the size of the ring.
#[derive(Debug, Clone, Copy)]
pub(super) struct Bend {
    pub(super) size: usize,
    pub(super) distance: usize,
}

impl Direction {
    pub(super) const RIGHT: Self = Self(0);

    /// The way back. `getOppositeDirection`
    pub(super) const fn opposite(self) -> Self {
        let sign = self.0.signum();
        Self(match self.0.unsigned_abs() {
            0 => 4,
            1 => -3 * sign,
            2 => -2 * sign,
            3 => -sign,
            _ => 0,
        })
    }

    /// The same direction below the row instead of above it.
    pub(super) const fn mirrored(self) -> Self {
        Self(-self.0)
    }

    /// The direction on paper of a neighbour that stands to this side of a ring, when the ring
    /// itself was reached in the direction `previous`.
    /// `determineAbsoluteDirectionUsingPreviousDirection`
    pub(super) fn after(self, previous: Self, size: usize) -> Self {
        let sum = match (previous.0.abs(), self.0) {
            (4, 0) => 4,
            (4, own) => own - 4 * own.signum(),
            (_, own) => own + previous.0,
        };
        let turned = if sum.abs() > 4 {
            (sum.abs() - 8) * sum.signum()
        } else {
            sum
        };
        // A hexagon has no neighbour straight above it.
        let has_no_top = size.is_multiple_of(2) || size == 5 || size == 7;
        let turned = if turned.abs() == 2 && has_no_top {
            match (self.0.abs(), previous.0.abs()) {
                (1, 3) | (3, 1) => turned.signum(),
                (1, 1) | (3, 3) => 3 * turned.signum(),
                _ => turned,
            }
        } else {
            turned
        };
        Self(if turned == -4 { 4 } else { turned })
    }

    /// The step on a grid in which a ring is two wide and one high. `countDX`, `countDY`
    pub(super) const fn step(self) -> (i32, i32) {
        let across = match self.0.unsigned_abs() {
            0 => 2,
            1 => 1,
            2 => 0,
            3 => -1,
            _ => -2,
        };
        let up = match self.0 {
            1..=3 => 1,
            -3..=-1 => -1,
            _ => 0,
        };
        (across, up)
    }
}

impl Shape {
    /// The directions of the bonds of a ring after the one where it was entered.
    const fn sides(self) -> Option<&'static [i8]> {
        match self {
            Self::FiveFromLeft => Some(&[-2, 0, 1, 3]),
            Self::FiveFromTopLeft | Self::FiveFromTopRight => Some(&[-3, -1, 1, 3]),
            Self::FiveFromRight => Some(&[-3, -1, 0, 2]),
            Self::SevenFromLeft | Self::SevenFromBottomLeft => Some(&[-3, -1, 0, 1, 2, 3]),
            Self::SevenFromTop => Some(&[-3, -2, -1, 1, 2, 3]),
            Self::SevenFromRight | Self::SevenFromBottomRight => Some(&[-3, -2, -1, 0, 1, 3]),
            Self::Standard => None,
        }
    }

    /// The side to which a bond of the ring looks, when the ring was entered from the left.
    /// `getDirectionFromDist`
    pub(super) fn side(self, bend: Bend, wide: WideRings) -> Option<Direction> {
        let Bend { size, distance } = bend;
        if distance == 0 || distance >= size {
            return None;
        }
        if let Some(sides) = self.sides() {
            return sides.get(distance - 1).copied().map(Direction);
        }
        let half = size / 2;
        let to_the_top = distance > half;
        let side = match size {
            3 => {
                if distance == 1 {
                    -1
                } else {
                    1
                }
            }
            4 => match distance {
                1 => -2,
                2 => 0,
                _ => 2,
            },
            _ if distance == 1 => -3,
            _ if distance == size - 1 => 3,
            _ if size.is_multiple_of(2) => {
                let from_half = distance.abs_diff(half);
                // OPSIN turns the sides that only a ring of ten or more atoms has.
                let is_turned = from_half > 2 && wide == WideRings::AsOpsin;
                let sign = if to_the_top == is_turned { -1 } else { 1 };
                sign * match from_half {
                    0 => 0,
                    1 => 1,
                    _ => 2,
                }
            }
            // An odd ring is drawn as an even one with one more atom, FR-5.1.1.
            _ if distance == half || distance == half + 1 => 0,
            _ if to_the_top => 2,
            _ => -2,
        };
        Some(Direction(side))
    }

    /// The ways to draw a ring that shares bonds at these distances from the one where it was
    /// entered. A shared bond does not become a long side when that can be avoided.
    /// `getAllowedShapesForRing`
    pub(super) fn allowed(size: usize, distances: &[usize]) -> Vec<Self> {
        let none_at = |places: &[usize]| !distances.iter().any(|place| places.contains(place));
        let mut shapes = Vec::new();
        let mut allow = |shape, allowed: bool| {
            if allowed {
                shapes.push(shape);
            }
        };
        match (size, distances.len()) {
            (5, 0 | 1) => allow(Self::FiveFromLeft, true),
            (5, 5) => {
                allow(Self::FiveFromLeft, true);
                allow(Self::FiveFromRight, true);
                allow(Self::FiveFromTopLeft, true);
                return shapes;
            }
            (5, _) => {
                allow(Self::FiveFromLeft, none_at(&[1]));
                allow(Self::FiveFromRight, none_at(&[4]));
                allow(Self::FiveFromTopLeft, none_at(&[2]));
                allow(Self::FiveFromTopRight, !none_at(&[2]) && none_at(&[3]));
            }
            (7, 0 | 1) => allow(Self::SevenFromLeft, true),
            (7, _) => {
                allow(Self::SevenFromLeft, none_at(&[4, 6]));
                allow(Self::SevenFromTop, none_at(&[1, 6]));
                allow(Self::SevenFromRight, none_at(&[1, 3]));
                allow(Self::SevenFromBottomRight, none_at(&[2, 4]));
                allow(Self::SevenFromBottomLeft, none_at(&[3, 5]));
            }
            _ => allow(Self::Standard, true),
        }
        without_doubles(&shapes, size, distances)
    }
}

/// Leaves out a shape that puts every neighbour where an earlier one puts it.
/// `removeDegenerateRingShapes`
fn without_doubles(shapes: &[Shape], size: usize, distances: &[usize]) -> Vec<Shape> {
    let sides = |shape: &Shape| -> Vec<_> {
        let bends = distances.iter().map(|&distance| Bend { size, distance });
        // The bond where the ring was entered has no side.
        bends
            .filter_map(|bend| shape.side(bend, WideRings::AsOpsin))
            .collect()
    };
    let earlier = |place: usize| shapes.iter().take(place);
    let numbered = shapes.iter().enumerate();
    let new = numbered.filter(|(place, shape)| {
        let own = sides(shape);
        !earlier(*place).any(|other| sides(other) == own)
    });
    new.map(|(_, shape)| *shape).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `FusedRingNumbererFunctionsTest.testGetOppositeDirection`
    #[test]
    fn every_direction_has_a_way_back() {
        let pairs = [
            (0, 4),
            (1, -3),
            (2, -2),
            (3, -1),
            (4, 0),
            (-4, 0),
            (-3, 1),
            (-2, 2),
            (-1, 3),
        ];
        for (there, back) in pairs {
            assert_eq!(Direction(there).opposite(), Direction(back), "{there}");
        }
    }

    /// In a row of hexagons every ring stands to the right of the one before it, and in a zigzag
    /// of hexagons the direction comes back after two rings.
    #[test]
    fn a_hexagon_turns_by_its_side() {
        let side = |distance| {
            let bend = Bend { size: 6, distance };
            Shape::Standard.side(bend, WideRings::AsOpsin).unwrap()
        };
        let straight = side(3);
        assert_eq!(straight.after(Direction::RIGHT, 6), Direction(0));
        let up = side(4).after(Direction::RIGHT, 6);
        assert_eq!(up, Direction(1));
        assert_eq!(side(2).after(up, 6), Direction(0));
        assert_eq!(side(4).after(up, 6), Direction(3));
        assert_eq!(straight.after(Direction(4), 6), Direction(4));
        assert_eq!(side(4).after(Direction(4), 6), Direction(-3));
    }

    #[test]
    fn only_a_wide_ring_has_a_doubtful_side() {
        let side = |size, distance, wide| {
            let bend = Bend { size, distance };
            Shape::Standard.side(bend, wide).unwrap()
        };
        let both = [WideRings::AsOpsin, WideRings::OnTheirSide];
        for size in [3, 4, 6, 8, 9, 11] {
            for distance in 1..size {
                let [one, other] = both.map(|wide| side(size, distance, wide));
                assert_eq!(one, other, "{distance} in {size}");
            }
        }
        assert_eq!(both.map(|wide| side(10, 3, wide)), [Direction(-2); 2]);
        assert_eq!(both.map(|wide| side(10, 2, wide)), [2, -2].map(Direction));
        assert_eq!(both.map(|wide| side(12, 9, wide)), [-2, 2].map(Direction));
    }

    #[test]
    fn a_ring_with_one_neighbour_has_one_shape() {
        assert_eq!(Shape::allowed(5, &[0]), [Shape::FiveFromLeft]);
        assert_eq!(Shape::allowed(7, &[0]), [Shape::SevenFromLeft]);
        assert_eq!(Shape::allowed(6, &[0, 2, 4]), [Shape::Standard]);
        // The bond at distance 2 is no long side from the left, and is one from the top left.
        let shapes = [Shape::FiveFromLeft, Shape::FiveFromRight];
        assert_eq!(Shape::allowed(5, &[0, 2]), shapes);
    }
}
