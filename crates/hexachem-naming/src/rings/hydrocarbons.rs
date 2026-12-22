//! Families of hydrocarbons: `pentacene`, `hexaphene`, `[10]annulene`.

use super::positions::broken;
use crate::reading::Refusal;
use crate::tree::groups::Notation;
use crate::tree::terms::HydrocarbonRings;

/// The ring numbers of a text have two digits at most.
const MOST_RINGS: usize = 99;

/// Whether an annulene has a triple bond.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Annulene {
    /// `annulene`
    Ene,
    /// `annulyne`
    Yne,
}

/// A ring with this many atoms, to draw with a number on each atom.
/// `ComponentGenerator.processHydroCarbonRings`
pub(crate) fn annulene(size: usize, kind: Annulene) -> Result<Notation, Refusal> {
    if size < 3 {
        return Err(broken(format!("a ring cannot have {size} atoms")));
    }
    let start = match kind {
        Annulene::Ene => "c1c",
        Annulene::Yne => "C1#C",
    };
    Ok(Notation::new(&format!("{start}{}1", "c".repeat(size - 2))))
}

/// A ring system of a family, to draw with the labels of a fused ring system. `count` is the number
/// in front: the rings in `pentacene`, the atoms of each ring in `heptalene`, the parts around the
/// middle in `triphenylene`. `ComponentGenerator.processHydroCarbonRings`
pub(crate) fn hydrocarbon_rings(
    family: HydrocarbonRings,
    count: usize,
) -> Result<Notation, Refusal> {
    let smallest = match family {
        HydrocarbonRings::Acene | HydrocarbonRings::Aphene | HydrocarbonRings::Helicene => 4,
        HydrocarbonRings::Alene => 5,
        HydrocarbonRings::Phenylene => 2,
        HydrocarbonRings::Naphthylene => 3,
    };
    if count < smallest || count >= MOST_RINGS {
        return Err(broken(format!(
            "no such ring system has the number {count}"
        )));
    }
    let text = match family {
        HydrocarbonRings::Acene => {
            let there: String = (2..=count).map(fused).collect();
            let back: String = (3..=count).rev().map(fused).collect();
            format!("c1ccc{there}ccc{back}c12")
        }
        HydrocarbonRings::Aphene => aphene(count),
        HydrocarbonRings::Alene => {
            format!("c1{}c2{}c12", "c".repeat(count - 3), "c".repeat(count - 2))
        }
        HydrocarbonRings::Phenylene => format!("c1cccc2{}c12", "c3ccccc3".repeat(count - 1)),
        HydrocarbonRings::Naphthylene => {
            format!("c1cccc2cc3{}c3cc12", "c4cc5ccccc5cc4".repeat(count - 1))
        }
        HydrocarbonRings::Helicene => {
            let there: String = (2..=count).map(|ring| after("ccc", ring)).collect();
            let back: String = (3..=count).rev().map(|ring| after("c", ring)).collect();
            format!("c1c{there}cccc{back}c12")
        }
    };
    Ok(Notation::new(&text))
}

/// Two straight arms with an angle between them. The arm on top is the shorter one.
fn aphene(rings: usize) -> String {
    let above = (rings - 1) / 2;
    let there: String = (2..above + 2).map(fused).collect();
    let arm: String = (above + 2..=rings).map(|ring| after("cc", ring)).collect();
    let arm_back: String = (above + 2..=rings)
        .rev()
        .map(|ring| after("cc", ring))
        .collect();
    let back: String = (3..above + 2).rev().map(fused).collect();
    format!("c1ccc{there}{arm}ccc{arm_back}{back}c12")
}

/// A fused atom that opens or closes a ring, and the atom after it.
fn fused(ring: usize) -> String {
    format!("c{}c", label(ring))
}

/// Some atoms and a ring number.
fn after(atoms: &str, ring: usize) -> String {
    format!("{atoms}{}", label(ring))
}

/// `ComponentGenerator.ringClosure`
fn label(ring: usize) -> String {
    if ring > 9 {
        format!("%{ring}")
    } else {
        ring.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::super::numbering::choice::{Numbering, number_fused_rings};
    use super::super::samples::{bonds, budget, draw_numbered, draw_ring};
    use super::*;
    use crate::fragment::workshop::Workshop;

    /// The labels that the table of a family gives and the ones of the numbering rules are the
    /// same. Trinaphthylene and the helicenes are left out: the rules here cannot draw the ones
    /// that overlap.
    #[test]
    fn the_families_follow_the_numbering_rules() {
        let families = [
            (HydrocarbonRings::Acene, 4..=11),
            (HydrocarbonRings::Aphene, 4..=11),
            (HydrocarbonRings::Phenylene, 2..=3),
            (HydrocarbonRings::Alene, 5..=8),
        ];
        for (family, counts) in families {
            for count in counts {
                let text = hydrocarbon_rings(family, count).unwrap();
                let mut shop = Workshop::default();
                let ring = draw_ring(&mut shop, text.as_str());
                let given = bonds(&shop, ring);
                let numbering = number_fused_rings(&mut shop, ring, &mut budget()).unwrap();
                assert_eq!(numbering, Numbering::Given, "{family:?} {count}");
                assert_eq!(bonds(&shop, ring), given, "{family:?} {count}");
            }
        }
    }

    /// The largest system that can be written, and one whose ends lie on each other on paper.
    #[test]
    fn large_and_overlapping_systems_end() {
        let number = |family, count| {
            let text = hydrocarbon_rings(family, count).unwrap();
            let mut shop = Workshop::default();
            let ring = draw_ring(&mut shop, text.as_str());
            number_fused_rings(&mut shop, ring, &mut budget()).unwrap()
        };
        assert_eq!(number(HydrocarbonRings::Acene, 98), Numbering::Given);
        let helicene = number(HydrocarbonRings::Helicene, 7);
        assert!(matches!(helicene, Numbering::Unsure(_)));
    }

    #[test]
    fn a_family_has_the_right_size() {
        let cases = [
            (HydrocarbonRings::Acene, 5, 22, 5),
            (HydrocarbonRings::Aphene, 6, 26, 6),
            (HydrocarbonRings::Alene, 7, 12, 2),
            (HydrocarbonRings::Phenylene, 3, 18, 4),
            (HydrocarbonRings::Naphthylene, 3, 30, 7),
            (HydrocarbonRings::Helicene, 6, 26, 6),
            (HydrocarbonRings::Helicene, 12, 50, 12),
        ];
        for (family, count, atoms, rings) in cases {
            let text = hydrocarbon_rings(family, count).unwrap();
            let mut shop = Workshop::default();
            let id = draw_ring(&mut shop, text.as_str());
            let found = shop.smallest_rings(id, &mut budget()).unwrap().len();
            let size = shop.fragment(id).atoms().len();
            assert_eq!((size, found), (atoms, rings), "{family:?} {count}");
        }
        for (family, count) in [
            (HydrocarbonRings::Acene, 3),
            (HydrocarbonRings::Alene, 4),
            (HydrocarbonRings::Phenylene, 1),
            (HydrocarbonRings::Helicene, 100),
        ] {
            hydrocarbon_rings(family, count).unwrap_err();
        }
    }

    #[test]
    fn an_annulene_is_one_ring() {
        for kind in [Annulene::Ene, Annulene::Yne] {
            let text = annulene(10, kind).unwrap();
            let mut shop = Workshop::default();
            let ring = draw_numbered(&mut shop, text.as_str());
            assert_eq!(bonds(&shop, ring).len(), 10);
            assert_eq!(shop.fragment(ring).atoms().len(), 10);
        }
        annulene(2, Annulene::Ene).unwrap_err();
    }
}
