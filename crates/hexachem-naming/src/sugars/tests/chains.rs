//! The rings, and what is left of the name for the later steps.

use super::names::{locant, settled, settled_in, try_settled, unsettled};
use crate::budget::Budget;
use crate::draft::Sites;
use crate::fragment::atoms::{AtomMark, Place};
use crate::molecule::{BondOrder, Element};
use crate::options::Limits;
use crate::reading::{Limit, Refusal};
use crate::sugars::parts::end_oxygen;
use crate::sugars::stems;
use crate::tree::groups::GroupSubkind;
use crate::tree::word_rules::WordRule;

#[test]
fn a_ring_joins_the_anomeric_carbon_and_the_named_oxygen() {
    let sugar = settled("alpha D gluc pyran");
    assert_eq!(sugar.ring_size(), Some(6));
    let shop = &sugar.draft.workshop;
    let [first, fifth] = [sugar.atom("1"), sugar.atom("5")];
    let shared: Vec<_> = shop
        .neighbours(first)
        .filter(|atom| shop.bond_between(*atom, fifth).is_some())
        .collect();
    assert_eq!(shared.len(), 1);
    assert_eq!(shop.atom(shared[0]).element, Element::OXYGEN);
    assert!(end_oxygen(shop, first, BondOrder::Double).is_none());
    assert!(end_oxygen(shop, first, BondOrder::Single).is_some());
    assert!(shop.atom(first).has(AtomMark::Anomeric));
    assert!(!shop.atom(fifth).has(AtomMark::Anomeric));
    assert!(shop.atom(first).in_ring);
    assert_eq!(sugar.parts(), "gluc");
}

#[test]
fn a_ring_without_a_size_is_the_usual_one() {
    for (name, size) in [
        ("gluc =yl", Some(6)),
        ("fruct =yl", Some(5)),
        ("rib =yl", Some(5)),
        ("arabin =yl", Some(6)),
        ("thre =yl", Some(5)),
        ("gluc =uronic_acid =yl", Some(6)),
        ("alpha D gluc", Some(6)),
        ("alpha,beta D gluc", Some(6)),
        ("D gluc", None),
        ("gluc =uronic_acid", None),
        ("gluc =itol", None),
    ] {
        assert_eq!(settled(name).ring_size(), size, "{name}");
    }
}

#[test]
fn suffixes_get_their_positions() {
    for (name, left) in [
        ("gluc pyran =yl", "gluc =yl@1"),
        ("fruct furan =yl", "fruct =yl@2"),
        ("gluc =itol", "gluc =itol@1"),
        ("gluc pyran =uronic_acid", "gluc =uronic acid@6"),
        ("fruct furan =uronate", "fruct =uronate@6"),
        ("rib =uronamide", "rib =uronamide@5"),
        // The ketone of -ulose is where the glycosyl group binds.
        ("D gluco hept 3 =ulose pyran =yl", "gluco hept =yl@3"),
        // Behind the ring the suffix makes the ketone itself.
        ("beta D xylo hex pyran 4 =ulose", "xylo hex 4 =ulose"),
        // The ring starts at 6, so that is where the group binds. OPSIN takes 1.
        ("D gluco hex =dialdose 6,2 pyran =yl", "gluco hex =yl@6"),
    ] {
        assert_eq!(settled(name).parts(), left, "{name}");
    }
}

#[test]
fn a_ketose_has_its_ketone_and_no_aldehyde() {
    let sugar = settled("D gluco hept 3 =ulose");
    let shop = &sugar.draft.workshop;
    let has_ketone = |position| {
        let atom = sugar.atom(position);
        end_oxygen(shop, atom, BondOrder::Double).is_some()
    };
    let found = ["1", "2", "3", "4"].map(has_ketone);
    assert_eq!(found, [false, false, true, false]);
    let group = sugar.draft.tree.part(sugar.group).group().unwrap();
    assert_eq!(group.subkind, GroupSubkind::SystematicKetose);
    let sugar = settled("D arabino hex 2 =osulose");
    let shop = &sugar.draft.workshop;
    for position in ["1", "2"] {
        let atom = sugar.atom(position);
        assert!(end_oxygen(shop, atom, BondOrder::Double).is_some());
    }
}

#[test]
fn an_aldaric_acid_has_two_acid_ends() {
    for (name, charge) in [("gluc =aric_acid", 0), ("gluc =arate", -2)] {
        let sugar = settled(name);
        let shop = &sugar.draft.workshop;
        let fragment = shop.fragment(sugar.fragment);
        assert_eq!(shop.charge_of(sugar.fragment), charge, "{name}");
        // C6H10O8
        assert_eq!(fragment.atoms().len(), 14, "{name}");
        // OPSIN adds the end of the chain first.
        let ends = ["6", "1"].map(|position| sugar.atom(position));
        let sites = fragment.acid_sites.iter();
        let carbons = sites.filter_map(|site| shop.neighbours(*site).next());
        assert_eq!(carbons.collect::<Vec<_>>(), ends, "{name}");
        assert_eq!(sugar.parts(), "gluc");
        shop.check_valences(sugar.fragment).unwrap();
    }
}

#[test]
fn names_against_themselves_are_refused() {
    for name in [
        // Too short for the ring
        "thre pyran",
        "glycer furan",
        // The ring size and its positions
        "gluco hex 1,4 pyran",
        "gluco hex 1 pyran",
        "gluco hex 1,N pyran",
        // No carbonyl group at 2
        "gluco hex 2,6 pyran",
        "fruct =aric_acid",
        "gluc pyran =aric_acid",
        "gluc pyran furan",
        "gluco hex 2,3 =ulose",
        "gluco hex 2 x2 =ulose",
        "gluco hex 9 =ulose",
        // The aldehyde at the end has no hydroxy group for a ring of seven.
        "gluco hex =dialdose septan",
        // The oxygen at 3 has a methyl group.
        "digital oxet",
        "L tyvel x3 =ulose",
    ] {
        let refused = try_settled(name).err();
        assert!(
            matches!(
                refused,
                Some(Refusal::Contradiction(_) | Refusal::NotCovered(_))
            ),
            "{name}: {refused:?}"
        );
    }
}

#[test]
fn a_glycoside_needs_another_word() {
    let sugar = settled_in("gluc pyran =glycoside", WordRule::Ester).unwrap();
    assert_eq!(sugar.parts(), "gluc =glycoside@1");
    let refused = try_settled("gluc pyran =glycoside").err();
    assert!(matches!(refused, Some(Refusal::Contradiction(_))));
}

#[test]
fn the_furanoses_of_apiose_keep_their_configuration() {
    let sugar = settled("d-apio-beta-d-furan =yl");
    let suffix = sugar.draft.tree.next_sibling(sugar.group).unwrap();
    let anomeric = Sites::Fixed(vec![sugar.atom("1")]);
    assert_eq!(sugar.draft.sites(suffix), Some(&anomeric));
}

#[test]
fn a_glycosyl_group_has_the_open_end_for_the_hydroxy_group() {
    // The acid and its glycosyl group differ in the hydroxy group at 2 alone.
    let turns = ["alpha neuraminic_acid", "alpha neuraminyl"].map(|name| {
        let sugar = settled(name);
        let shop = &sugar.draft.workshop;
        let centre = shop.atom(sugar.atom("2")).configuration.unwrap();
        // The next carbon of the ring has no number in the table of the glycosyl group.
        let [ring, hydroxy, oxygen, acid] = centre.neighbours;
        assert_eq!(acid, Place::Atom(sugar.atom("1")), "{name}");
        let is = |place, element: Element| {
            let mut atoms = shop.fragment(sugar.fragment).atoms().iter().copied();
            atoms.any(|atom| place == Place::Atom(atom) && shop.atom(atom).element == element)
        };
        assert!(is(ring, Element::CARBON), "{name}");
        assert!(is(oxygen, Element::OXYGEN), "{name}");
        let is_open = hydroxy == Place::DeoxyHydrogen;
        assert_eq!(is_open, name.ends_with("yl"), "{name}");
        centre.turn
    });
    assert_eq!(turns[0], turns[1]);
}

#[test]
fn the_table_names_the_anomeric_carbon_once() {
    let sugar = settled("alpha D glucosamine");
    let group = sugar.draft.tree.part(sugar.group).group().unwrap();
    assert_eq!(group.suffix_sites, []);
    let shop = &sugar.draft.workshop;
    let first = shop.atom_at(sugar.fragment, &locant("1")).unwrap();
    assert!(shop.atom(first).has(AtomMark::Anomeric));
}

#[test]
fn every_part_is_paid_for() {
    let (mut draft, root) = unsettled("gluc pyran", WordRule::Simple);
    let limits = Limits {
        max_work: 2,
        ..Limits::default()
    };
    let refused = stems::settle(&mut draft, root, &mut Budget::new(&limits));
    assert_eq!(refused, Err(Refusal::LimitReached(Limit::Work)));
}
