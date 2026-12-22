//! Simple names from end to end, by the number of atoms, bonds and hydrogens.

use hexachem_naming::{NameReader, Options, Reading};

#[test]
fn simple_names_give_a_certain_structure() {
    let reader = NameReader::new().unwrap();
    for (name, expected) in [
        ("methane", [1, 0, 4]),
        ("ethanol", [3, 2, 6]),
        ("2-methylpropane", [4, 3, 10]),
        ("chloroethanoic acid", [5, 4, 3]),
        ("benzene", [6, 6, 6]),
        ("sodium acetate", [5, 3, 3]),
        ("ethyl acetate", [6, 5, 8]),
        ("pyridine 1-oxide", [7, 7, 5]),
        ("2-acetoxybenzoic acid", [13, 13, 8]),
        ("1,3,7-trimethylpurine-2,6-dione", [14, 15, 10]),
    ] {
        let reading = reader.read(name, &Options::default());
        let Reading::Certain(molecule) = reading else {
            panic!("{name} gives {reading:?}");
        };
        let atoms = molecule.atoms();
        let hydrogens = atoms.iter().map(|atom| usize::from(atom.hydrogens));
        let found = [atoms.len(), molecule.bonds().len(), hydrogens.sum()];
        assert_eq!(found, expected, "{name}");
    }
}
