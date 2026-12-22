//! `1,3-thiazole`, `1,4-dioxane`: heteroatoms in a ring whose ending gives its size.

use super::positions::{Positions, atom_at, broken};
use crate::fragment::atoms::{AtomId, Conjugation, Valence};
use crate::fragment::fragments::FragmentId;
use crate::fragment::workshop::Workshop;
use crate::locant::Locant;
use crate::molecule::Element;
use crate::reading::Refusal;

/// What is special about a name without positions. `HwRingInstruction`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum NameRule {
    /// Nothing but the usual positions.
    Usual,
    /// The name means something else: `oxine` is quinolin-8-ol.
    Blocked,
    /// The ring has no double bonds, against its ending.
    Saturated,
    /// With the ending `ic` it is the class name of acids, as in `seleninic`. The caller looks at
    /// the suffix.
    NotAcid,
    /// Alone or with the ending `ate` it is a suffix, as `thiol`. The caller looks at the suffix.
    NotBare,
    /// The positions count only for a ring that is not part of a fused system.
    Alone,
}

/// A name whose heteroatoms have usual positions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct KnownName {
    /// Without the last `e`.
    name: &'static str,
    pub(crate) rule: NameRule,
    /// The elements from position 1 on.
    elements: &'static str,
}

/// A heteroatom of the name, in the order of the name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct NamedHeteroatom {
    pub(crate) element: Element,
    pub(crate) position: Option<Locant>,
    /// The valence that the lambda convention gives.
    pub(crate) valence: Option<u8>,
}

/// The name of a ring and what stands around it.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RingName<'name> {
    /// The heteroatoms and the ending together, without a last `e`: `oxazol`.
    pub(crate) name: &'name str,
    /// The ending alone: `ol`.
    pub(crate) ending: &'name str,
    pub(crate) place: RingPart,
}

/// Whether other rings are fused to the ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RingPart {
    Alone,
    Fused,
}

const fn known(name: &'static str, rule: NameRule, elements: &'static str) -> KnownName {
    KnownName {
        name,
        rule,
        elements,
    }
}

/// `ComponentProcessor.specialHwRings`
const KNOWN_NAMES: [KnownName; 32] = [
    known("oxin", NameRule::Blocked, ""),
    known("azin", NameRule::Blocked, ""),
    known("selenin", NameRule::NotAcid, "Se C C C C C"),
    known("tellurin", NameRule::NotAcid, "Te C C C C C"),
    known("thiol", NameRule::NotBare, "S C C C C"),
    known("selenol", NameRule::NotBare, "Se C C C C"),
    known("tellurol", NameRule::NotBare, "Te C C C C"),
    known("oxazol", NameRule::Usual, "O C N C C"),
    known("thiazol", NameRule::Usual, "S C N C C"),
    known("selenazol", NameRule::Usual, "Se C N C C"),
    known("tellurazol", NameRule::Usual, "Te C N C C"),
    known("oxazolidin", NameRule::Usual, "O C N C C"),
    known("thiazolidin", NameRule::Usual, "S C N C C"),
    known("selenazolidin", NameRule::Usual, "Se C N C C"),
    known("tellurazolidin", NameRule::Usual, "Te C N C C"),
    known("oxazolid", NameRule::Usual, "O C N C C"),
    known("thiazolid", NameRule::Usual, "S C N C C"),
    known("selenazolid", NameRule::Usual, "Se C N C C"),
    known("tellurazolid", NameRule::Usual, "Te C N C C"),
    known("oxazolin", NameRule::Usual, "O C N C C"),
    known("thiazolin", NameRule::Usual, "S C N C C"),
    known("selenazolin", NameRule::Usual, "Se C N C C"),
    known("tellurazolin", NameRule::Usual, "Te C N C C"),
    known("azazazin", NameRule::Alone, "N C N C N C"),
    known("oxoxolan", NameRule::Usual, "O C O C C"),
    known("oxoxol", NameRule::Usual, "O C O C C"),
    known("oxoxan", NameRule::Usual, "O C C O C C"),
    known("oxoxin", NameRule::Usual, "O C C O C C"),
    known("oxoxoxan", NameRule::Alone, "O C O C O C"),
    known("boroxin", NameRule::Saturated, "O B O B O B"),
    known("borazin", NameRule::Saturated, "N B N B N B"),
    known("borthiin", NameRule::Saturated, "S B S B S B"),
];

/// The usual positions of a name, when it has some.
pub(crate) fn known_name(name: &str) -> Option<KnownName> {
    KNOWN_NAMES.into_iter().find(|known| known.name == name)
}

/// Puts the heteroatoms of a name into its ring of carbon atoms, whose labels are 1, 2, 3 and so
/// on. First come the ones with a position, then the others on the first carbon atoms.
///
/// OPSIN forgets the lambda convention of a heteroatom without a position in a name with usual
/// positions. Here such a name is refused. `ComponentProcessor.processHW`
pub(crate) fn place_heteroatoms(
    shop: &mut Workshop,
    ring: FragmentId,
    name: RingName<'_>,
    heteroatoms: &[NamedHeteroatom],
) -> Result<Positions, Refusal> {
    refuse_blocked(shop, ring, name, heteroatoms)?;
    let has_positions = heteroatoms.iter().any(|atom| atom.position.is_some());
    let usual = known_name(name.name).filter(|_| !has_positions && !heteroatoms.is_empty());
    if let Some(usual) = usual {
        match usual.rule {
            NameRule::Blocked => {
                return Err(broken(format!("{} is no ring name", name.name)));
            }
            NameRule::Saturated => {
                for atom in shop.fragment(ring).atoms().to_vec() {
                    shop.atom_mut(atom).conjugation = Conjugation::None;
                }
            }
            NameRule::Usual | NameRule::NotAcid | NameRule::NotBare | NameRule::Alone => {}
        }
        if usual.rule != NameRule::Alone || name.place == RingPart::Alone {
            if heteroatoms.iter().any(|atom| atom.valence.is_some()) {
                return Err(broken("a valence needs the position of its atom"));
            }
            place_usual(shop, ring, usual)?;
            return Ok(Positions::Known);
        }
    }
    for heteroatom in heteroatoms {
        let Some(position) = &heteroatom.position else {
            continue;
        };
        let atom = atom_at(shop, ring, position)?;
        if shop.atom(atom).element != Element::CARBON {
            return Err(broken(format!(
                "two heteroatoms have the position {position}"
            )));
        }
        heteroatom.put(shop, atom);
    }
    place_the_others(shop, ring, heteroatoms)
}

impl NamedHeteroatom {
    fn put(&self, shop: &mut Workshop, atom: AtomId) {
        let atom = shop.atom_mut(atom);
        atom.element = self.element.into();
        if let Some(valence) = self.valence {
            atom.valence = Valence::Exactly(valence);
        }
    }
}

/// A saturated ring of six with silicon, germanium, tin or lead and without nitrogen has a longer
/// ending: `silinane`, not `silane`.
fn refuse_blocked(
    shop: &Workshop,
    ring: FragmentId,
    name: RingName<'_>,
    heteroatoms: &[NamedHeteroatom],
) -> Result<(), Refusal> {
    let atoms = shop.fragment(ring).atoms();
    let is_saturated = atoms
        .iter()
        .all(|atom| shop.atom(*atom).conjugation == Conjugation::None);
    let has = |symbols: &[&str]| {
        let mut elements = heteroatoms.iter().map(|atom| atom.element.symbol());
        elements.any(|symbol| symbols.contains(&symbol))
    };
    let is_blocked = atoms.len() == 6
        && name.ending == "an"
        && is_saturated
        && has(&["Si", "Ge", "Sn", "Pb"])
        && !has(&["N"]);
    if is_blocked {
        return Err(broken(format!(
            "{}e has the ending of another ring",
            name.name
        )));
    }
    Ok(())
}

fn place_usual(shop: &mut Workshop, ring: FragmentId, usual: KnownName) -> Result<(), Refusal> {
    for (symbol, number) in usual.elements.split(' ').zip(1_usize..) {
        let atom = atom_at(shop, ring, &Locant::from_normal(&number.to_string()))?;
        let element = Element::from_symbol(symbol);
        let element = element.ok_or_else(|| broken(format!("{symbol} is no element")))?;
        shop.atom_mut(atom).element = element.into();
    }
    Ok(())
}

fn place_the_others(
    shop: &mut Workshop,
    ring: FragmentId,
    heteroatoms: &[NamedHeteroatom],
) -> Result<Positions, Refusal> {
    let atoms = shop.fragment(ring).atoms().iter().copied();
    let is_carbon = |atom| shop.atom(atom).element == Element::CARBON;
    let free: Vec<_> = atoms.filter(|atom| is_carbon(*atom)).collect();
    let others: Vec<_> = heteroatoms
        .iter()
        .filter(|atom| atom.position.is_none())
        .collect();
    if others.len() > free.len() {
        return Err(broken("a ring has more heteroatoms than atoms"));
    }
    // One heteroatom alone is always at 1. When only one atom stays carbon, every place is the
    // same, unless the elements are different.
    let is_first = others.len() == heteroatoms.len();
    let same = others.windows(2).all(|pair| match pair {
        [first, second] => first.element == second.element && first.valence == second.valence,
        _ => true,
    });
    let is_clear = match others.len() {
        0 => true,
        1 => is_first || free.len() == 1,
        count => count == free.len() || (is_first && same && count + 1 == free.len()),
    };
    for (heteroatom, atom) in others.iter().zip(free) {
        heteroatom.put(shop, atom);
    }
    Ok(if is_clear {
        Positions::Known
    } else {
        Positions::Assumed
    })
}

#[cfg(test)]
mod tests {
    use super::super::samples::{atom, draw_numbered, element};
    use super::*;

    fn named(atoms: &[(&str, Option<&str>)]) -> Vec<NamedHeteroatom> {
        let named = |(symbol, position): &(&str, Option<&str>)| NamedHeteroatom {
            element: Element::from_symbol(symbol).unwrap(),
            position: position.map(Locant::from_normal),
            valence: None,
        };
        atoms.iter().map(named).collect()
    }

    fn elements(shop: &Workshop, ring: FragmentId) -> String {
        let atoms = shop.fragment(ring).atoms().iter();
        let symbols: Vec<_> = atoms.map(|atom| element(shop, *atom)).collect();
        symbols.join(" ")
    }

    fn place(
        ring: &str,
        name: &str,
        ending: &str,
        atoms: &[(&str, Option<&str>)],
    ) -> Result<(String, Positions), Refusal> {
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, ring);
        let name = RingName {
            name,
            ending,
            place: RingPart::Alone,
        };
        let positions = place_heteroatoms(&mut shop, ring, name, &named(atoms))?;
        Ok((elements(&shop, ring), positions))
    }

    /// `oxazole`, `trioxane` and `triazine` of `hwRings.txt`, and dioxane.
    #[test]
    fn names_without_positions_have_usual_ones() {
        let oxygen = ("O", None);
        let nitrogen = ("N", None);
        let cases = [
            (
                "c1cccc1",
                "oxazol",
                "ol",
                vec![oxygen, nitrogen],
                "O C N C C",
            ),
            ("C1CCCCC1", "oxoxoxan", "an", vec![oxygen; 3], "O C O C O C"),
            (
                "c1ccccc1",
                "azazazin",
                "in",
                vec![nitrogen; 3],
                "N C N C N C",
            ),
            ("C1CCCCC1", "oxoxan", "an", vec![oxygen; 2], "O C C O C C"),
        ];
        for (ring, name, ending, atoms, expected) in cases {
            let placed = place(ring, name, ending, &atoms);
            assert_eq!(
                placed,
                Ok((expected.to_owned(), Positions::Known)),
                "{name}"
            );
        }
    }

    /// `1,2,3-dithiazole` of `hwRings.txt`.
    #[test]
    fn positions_are_followed() {
        let atoms = [("S", Some("1")), ("S", Some("2")), ("N", Some("3"))];
        let placed = place("c1cccc1", "ththiazol", "ol", &atoms);
        assert_eq!(placed, Ok(("S S N C C".to_owned(), Positions::Known)));
        let twice = [("S", Some("1")), ("N", Some("1"))];
        place("c1cccc1", "thiazol", "ol", &twice).unwrap_err();
        let outside = [("S", Some("6"))];
        place("c1cccc1", "thiol", "ol", &outside).unwrap_err();
    }

    #[test]
    fn a_name_without_positions_can_be_unclear() {
        let assumed = Ok(("O N C C C C".to_owned(), Positions::Assumed));
        let atoms = [("O", None), ("N", None)];
        assert_eq!(place("c1ccccc1", "oxazin", "in", &atoms), assumed);
        // Four nitrogen atoms in a ring of five leave one place for carbon.
        let four = [("N", None); 4];
        let tetrazole = Ok(("N N N N C".to_owned(), Positions::Known));
        assert_eq!(place("c1cccc1", "azazazazol", "ol", &four), tetrazole);
        let six = [("N", None); 6];
        place("c1cccc1", "x", "ol", &six).unwrap_err();
    }

    #[test]
    fn some_names_mean_something_else() {
        place("c1ccccc1", "oxin", "in", &[("O", None)]).unwrap_err();
        place("C1CCCCC1", "silan", "an", &[("Si", None)]).unwrap_err();
        let with_nitrogen = [("Si", Some("1")), ("N", Some("2"))];
        let placed = place("C1CCCCC1", "silazan", "an", &with_nitrogen);
        assert_eq!(placed, Ok(("Si N C C C C".to_owned(), Positions::Known)));
        assert_eq!(
            known_name("thiol").map(|known| known.rule),
            Some(NameRule::NotBare)
        );
        assert_eq!(known_name("pyrrol"), None);
    }

    #[test]
    fn a_fused_ring_does_not_take_the_positions_of_triazine() {
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, "c1ccccc1");
        let name = RingName {
            name: "azazazin",
            ending: "in",
            place: RingPart::Fused,
        };
        let placed = place_heteroatoms(&mut shop, ring, name, &named(&[("N", None); 3]));
        assert_eq!(placed, Ok(Positions::Assumed));
        assert_eq!(elements(&shop, ring), "N N N C C C");
    }

    #[test]
    fn boroxine_has_no_double_bond_and_lambda_needs_a_position() {
        let mut shop = Workshop::default();
        let ring = draw_numbered(&mut shop, "c1ccccc1");
        let name = RingName {
            name: "boroxin",
            ending: "in",
            place: RingPart::Alone,
        };
        let atoms = named(&[("B", None), ("O", None)]);
        let placed = place_heteroatoms(&mut shop, ring, name, &atoms);
        assert_eq!(placed, Ok(Positions::Known));
        let one = atom(&shop, ring, "1");
        assert_eq!(shop.atom(one).conjugation, Conjugation::None);
        let mut sulfur = named(&[("S", Some("1"))]);
        sulfur[0].valence = Some(4);
        let ring = draw_numbered(&mut shop, "c1cccc1");
        let name = RingName {
            name: "thiol",
            ending: "ol",
            place: RingPart::Alone,
        };
        let placed = place_heteroatoms(&mut shop, ring, name, &sulfur);
        assert_eq!(placed, Ok(Positions::Known));
        let one = atom(&shop, ring, "1");
        assert_eq!(shop.atom(one).valence, Valence::Exactly(4));
        sulfur[0].position = None;
        let ring = draw_numbered(&mut shop, "c1cccc1");
        place_heteroatoms(&mut shop, ring, name, &sulfur).unwrap_err();
    }
}
