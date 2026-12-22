//! `ChalcogenAcidLocantTest` of OPSIN: `S-acid` says which atom has the hydrogen.
//!
//! The InChI of the corpus moves such a hydrogen, so this list compares the atoms themselves.

use hexachem_naming::{BondOrder, Molecule, NameReader, Options, Reading};
use naming_corpus::fixtures::{CHALCOGEN_ACIDS, lines};

/// The right names so far. Raise it in the pull request that gives more.
const RIGHT_ACIDS: usize = 26;

/// The atoms with one bond, such as `=O OH SH`, sorted.
fn ends_of(molecule: &Molecule) -> String {
    let mut ends = Vec::new();
    for (index, atom) in molecule.atoms().iter().enumerate() {
        let symbol = atom.element.symbol();
        let bonds = molecule.bonds().iter();
        let mut bonds = bonds.filter(|bond| bond.ends.iter().any(|end| end.0 == index));
        let (Some(bond), None) = (bonds.next(), bonds.next()) else {
            continue;
        };
        if ["O", "S", "Se", "Te"].contains(&symbol) {
            ends.push(match bond.order {
                BondOrder::Single => format!("{symbol}H"),
                BondOrder::Double => format!("={symbol}"),
                BondOrder::Triple => format!("#{symbol}"),
            });
        }
    }
    ends.sort_unstable();
    ends.join(" ")
}

#[test]
fn the_acid_hydrogen_is_where_the_name_says() {
    let reader = NameReader::new().unwrap();
    let cases: Vec<_> = lines(CHALCOGEN_ACIDS)
        .map(|line| line.split_once('\t').unwrap())
        .collect();
    assert_eq!(cases.len(), 26);
    let mut right = 0;
    for (name, expected) in cases {
        match reader.read(name, &Options::default()) {
            Reading::Certain(molecule) | Reading::Doubtful { molecule, .. } => {
                assert_eq!(ends_of(&molecule), expected, "{name}");
                right += 1;
            }
            Reading::Refused(_) => {}
        }
    }
    assert_eq!(right, RIGHT_ACIDS);
}
