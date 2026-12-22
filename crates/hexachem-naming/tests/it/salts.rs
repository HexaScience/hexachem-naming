//! Names whose parts stand between semicolons: what is read, what is refused, and what is noted.
//! Decision 0007 has the rules.

use hexachem_naming::{
    Doubt, Limit, Limits, Molecule, NameReader, Options, Reading, Refusal, StereoGroup,
};

fn read(name: &str) -> Reading {
    let reader = NameReader::new().unwrap();
    reader.read(name, &Options::default())
}

fn certain(name: &str) -> Molecule {
    match read(name) {
        Reading::Certain(molecule) => molecule,
        other @ (Reading::Doubtful { .. } | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// The atoms as `Na+`, `HCl` or `H2O`, without those that have a bond.
fn ions(molecule: &Molecule) -> Vec<String> {
    let ends = molecule.bonds().iter().flat_map(|bond| bond.ends);
    let bound: Vec<_> = ends.map(|end| end.0).collect();
    let atoms = molecule.atoms().iter().enumerate();
    atoms
        .filter(|(at, _)| !bound.contains(at))
        .map(|(_, atom)| {
            let (hydrogens, element) = (atom.hydrogens, atom.element);
            format!("H{hydrogens} {element} {:+}", atom.charge)
        })
        .collect()
}

#[track_caller]
fn assert_doubts(name: &str, expected: &[Doubt]) {
    let Reading::Doubtful { doubts, .. } = read(name) else {
        panic!("{name}: {:?}", read(name));
    };
    assert_eq!(doubts, expected, "{name}");
}

#[test]
fn a_multiplied_word_gives_that_many_ions() {
    for (name, expected) in [
        (
            "calcium;dichloride",
            vec!["H0 Ca +2", "H0 Cl -1", "H0 Cl -1"],
        ),
        (
            "dilithium;oxygen(2-)",
            vec!["H0 Li +1", "H0 Li +1", "H0 O -2"],
        ),
        (
            "ammonium;bromide;hydrate",
            vec!["H4 N +1", "H0 Br -1", "H2 O +0"],
        ),
        (
            "azane;dihydrochloride",
            vec!["H3 N +0", "H1 Cl +0", "H1 Cl +0"],
        ),
    ] {
        assert_eq!(ions(&certain(name)), expected, "{name}");
    }
}

/// The amine stays neutral, and one word is one hydrogen chloride.
#[test]
fn no_proton_moves() {
    let molecule = certain("methanamine;hydrochloride");
    assert_eq!(ions(&molecule), ["H1 Cl +0"]);
    assert!(molecule.atoms().iter().all(|atom| atom.charge == 0));
}

#[test]
fn a_mixture_is_refused() {
    for name in [
        "ethane;toluene",
        "ethanol;hydrate",
        "acetic acid;toluene",
        // Its nitrogen has no free lone pair.
        "acetic acid;acetamide",
        "acetic acid;acetonitrile",
        "acetic acid;9H-carbazole",
        // Both words name the acid.
        "hydrochloride;hydrochloride",
        // An amino acid is acid and base, and needs another part.
        "glycine;ethanol",
    ] {
        assert_eq!(read(name), Reading::Refused(Refusal::Mixture), "{name}");
    }
}

/// Semicolons with a space are those of OPSIN: `TokenizerTest`, `methanol; benzene`.
#[test]
fn a_space_behind_the_semicolon_keeps_the_older_meaning() {
    assert_eq!(certain("methanol; benzene").atoms().len(), 8);
}

#[test]
fn a_refusal_names_the_part() {
    let in_part = |number, text: &str, reason| {
        Reading::Refused(Refusal::InPart {
            number,
            text: text.to_owned(),
            reason: Box::new(reason),
        })
    };
    let rest = "foo".to_owned();
    let unknown = Refusal::Unknown { rest };
    assert_eq!(read("sodium;foo"), in_part(2, "foo", unknown));
    assert_eq!(read("sodium;;chloride"), in_part(2, "", Refusal::Empty));
    assert_eq!(read("sodium;chloride;"), in_part(3, "", Refusal::Empty));
    assert_eq!(
        read("ethyl;chloride"),
        in_part(1, "ethyl", Refusal::Radical)
    );
    let Reading::Refused(refusal) = read("sodium;foo") else {
        panic!("it is read");
    };
    let text = "part 2, \"foo\": cannot read \"foo\"";
    assert_eq!(refusal.to_string(), text);
    // Only an ion or a hydrohalide has a number in front of it.
    for name in ["diurea;hydrochloride", "ethanamine;dibenzofoo"] {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Refused(Refusal::InPart { .. })),
            "{name}: {reading:?}"
        );
    }
}

/// The words `hydrate` and `dichloride` still need another compound in a name without semicolons.
#[test]
fn a_word_alone_is_refused_as_before() {
    for name in ["hydrate", "dichloride", "trisodium", "ferric"] {
        let reading = read(name);
        assert!(
            matches!(reading, Reading::Refused(Refusal::Contradiction(_))),
            "{name}: {reading:?}"
        );
    }
}

#[test]
fn all_parts_share_the_limits() {
    let reader = NameReader::new().unwrap();
    let options = Options {
        limits: Limits {
            max_atoms: 10,
            ..Limits::default()
        },
        ..Options::default()
    };
    let read = |name: &str| reader.read(name, &options);
    assert!(matches!(read("sodium;acetate"), Reading::Certain(_)));
    let limit = Reading::Refused(Refusal::LimitReached(Limit::Atoms));
    assert_eq!(read("sodium;acetate;acetate;acetate"), limit);
}

#[test]
fn charges_that_do_not_cancel_are_noted() {
    assert_doubts("calcium;chloride", &[Doubt::ChargeLeft(1)]);
    assert_doubts("sodium;ethanol", &[Doubt::ChargeLeft(1)]);
    assert_doubts("tetrasodium;sulfate", &[Doubt::ChargeLeft(2)]);
    assert_eq!(
        Doubt::ChargeLeft(1).to_string(),
        "the charges of the parts add up to +1, and no ion was added"
    );
}

#[test]
fn a_metal_beside_ligands_is_noted() {
    let bound = |metals: &str| Doubt::MetalWithoutBonds(metals.to_owned());
    assert_doubts("azane;platinum(2+);dichloride", &[bound("Pt")]);
    assert_doubts("copper;sulfate;pentahydrate", &[bound("Cu")]);
    assert_doubts(
        "bis(iron(3+));zinc;tetrakis(oxygen(2-))",
        &[bound("Fe, Zn")],
    );
    // Iron may have two charges or three, so it gets none.
    let both = [Doubt::ChargeLeft(-2), bound("Fe")];
    assert_doubts("iron;dichloride", &both);
    // The parts of a Grignard compound.
    assert_doubts("magnesium;carbanide;bromide", &[bound("Mg")]);
    // A chromate has its bonds, and salts of these cations have none.
    for name in [
        "dipotassium;dioxido(dioxo)chromium",
        "calcium;diacetate",
        "potassium;cyanide",
        "ammonium;acetate",
    ] {
        certain(name);
    }
}

/// `disulfate` is two sulfates, unless only the ion of disulfuric acid makes the charges cancel.
#[test]
fn charges_choose_between_two_meanings() {
    let sulfurs = |name: &str| {
        let molecule = certain(name);
        let sulfurs = molecule.atoms().iter();
        let count = sulfurs.filter(|atom| atom.element.symbol() == "S").count();
        (count, molecule.atoms().len())
    };
    assert_eq!(sulfurs("dicalcium;disulfate"), (2, 12));
    assert_eq!(sulfurs("dipotassium;disulfate"), (2, 11));
    let ammonium = certain("diazanium;sulfate");
    assert_eq!(ions(&ammonium), ["H4 N +1", "H4 N +1"]);
}

#[test]
fn the_doubts_of_the_parts_stay() {
    let Reading::Doubtful { doubts, .. } = read("sodium;prolinate") else {
        panic!("{:?}", read("sodium;prolinate"));
    };
    assert!(
        matches!(doubts[..], [Doubt::ConfigurationAssumed(_)]),
        "{doubts:?}"
    );
}

/// The racemic groups of two parts are not one group.
#[test]
fn configurations_of_two_parts_stay_apart() {
    let molecule = certain("rac-(2R)-butan-2-amine;rac-(2R)-2-hydroxypropanoic acid");
    let groups: Vec<_> = molecule
        .centres()
        .iter()
        .map(|centre| centre.group)
        .collect();
    let [StereoGroup::Racemic(first), StereoGroup::Racemic(second)] = groups[..] else {
        panic!("{groups:?}");
    };
    assert_ne!(first, second);
}
