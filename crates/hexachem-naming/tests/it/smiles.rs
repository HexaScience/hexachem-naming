//! The structure as SMILES. `RDKit` reads these texts, and gives the same InChI as the
//! structure for 1,435 of the 1,436 names of the corpus that have a SMILES. It changes the last one,
//! `chloranuide`, while reading.

use hexachem_naming::{NameReader, NotInSmiles, Options, Radicals, Reading};

fn smiles(reader: &NameReader, name: &str) -> Result<String, NotInSmiles> {
    let options = Options {
        radicals: Radicals::Accept,
        ..Options::default()
    };
    let reading = reader.read(name, &options);
    let (Reading::Certain(molecule) | Reading::Doubtful { molecule, .. }) = reading else {
        panic!("{name} gives {reading:?}");
    };
    molecule.to_smiles()
}

#[test]
fn a_structure_is_written_as_smiles() {
    let reader = NameReader::new().unwrap();
    for (name, expected) in [
        ("2-methylpropane", "CC(C)C"),
        ("sodium acetate", "C(C)(=O)[O-].[Na+]"),
        ("tetramethylazanium", "C[N+](C)(C)C"),
        ("(13C)methane", "[13CH4]"),
        ("naphthalene", "C1=CC=CC2=CC=CC=C12"),
        ("benzonitrile", "C(C1=CC=CC=C1)#N"),
        ("(2R)-butan-2-ol", "C[C@H](CC)O"),
        ("(2S)-butan-2-ol", "C[C@@H](CC)O"),
        ("(R)-methyl phenyl sulfoxide", "C1(=CC=CC=C1)[S@@](C)=O"),
        ("(E)-but-2-ene", r"C\C=C\C"),
        ("(Z)-but-2-ene", r"C\C=C/C"),
        ("(2E,4Z)-hexa-2,4-diene", r"C\C=C\C=C/C"),
        ("spiro[4.5]decane", "C1CCCC12CCCCC2"),
    ] {
        assert_eq!(smiles(&reader, name).unwrap(), expected, "{name}");
    }
}

/// SMILES has no sign for these, and the text would say something else.
#[test]
fn what_smiles_cannot_say_is_an_error() {
    let reader = NameReader::new().unwrap();
    assert!(matches!(
        smiles(&reader, "rac-(2R)-butan-2-ol"),
        Err(NotInSmiles::StereoGroup(_))
    ));
    assert!(matches!(
        smiles(&reader, "ethyl"),
        Err(NotInSmiles::FreeValence(_))
    ));
    // The marks of the outer bonds would say something about the bond in the middle.
    assert!(matches!(
        smiles(&reader, "(2E,6E)-octa-2,4,6-triene"),
        Err(NotInSmiles::DoubleBond(_))
    ));
}
