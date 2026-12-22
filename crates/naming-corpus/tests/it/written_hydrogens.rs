//! Hydrogens that the name writes, and the ones that a structure needs beyond them.

use hexachem_naming::Reading;
use naming_corpus::identifier::inchi_of;

use crate::unclear_names::{certain, read};

/// The InChI of the structure shown with a doubt.
fn in_doubt(name: &str) -> String {
    match read(name) {
        Reading::Doubtful { molecule, .. } => inchi_of(&molecule).unwrap(),
        other @ (Reading::Certain(_) | Reading::Refused(_)) => panic!("{name}: {other:?}"),
    }
}

/// With 6H alone one atom has no partner. The lactam of zopiclone has its other hydrogen at 7,
/// which leaves pyrazine aromatic.
#[test]
fn a_written_hydrogen_that_is_not_enough_gives_a_doubt() {
    let clear = [
        (
            "7-methyl-6H-pyrrolo[3,4-b]pyrazin-5-one",
            "7-methyl-6,7-dihydropyrrolo[3,4-b]pyrazin-5-one",
        ),
        (
            "5-oxo-6H-pyrrolo[3,4-b]pyrazin-7-yl acetate",
            "5-oxo-6,7-dihydropyrrolo[3,4-b]pyrazin-7-yl acetate",
        ),
    ];
    for (name, meant) in clear {
        assert_eq!(in_doubt(name), inchi_of(&certain(meant)).unwrap(), "{name}");
    }
    in_doubt("1H-acridin-3-one");
    in_doubt("quinolin-4(4H)-one");
}

/// Nitrogen takes the hydrogen by custom when the name writes none, and one that is enough needs
/// no other.
#[test]
fn a_name_without_a_written_hydrogen_has_the_usual_one() {
    for name in [
        "4-quinolone",
        "pyridin-4-imine",
        "1H-quinolin-4-one",
        "quinolin-4(1H)-one",
        "5-methyl-1H-pyrimidine-2,4-dione",
        "3-methyl-7H-purine-2,6-dione",
        "3,4-dihydro-2H-chromen-4-ol",
        "3,4-dihydrochromene",
        "3,3-dimethyldihydrofuran-2-one",
        "2,2-dimethyltetrahydropyran",
        "tetrahydropyridin-2-one",
        "(trihydrofuran-2-yl)methanol",
        "tetrahydropyran-3-spirocyclohexane",
        "6-methyl-7,8-dihydro-5H-[1,3]dioxolo[4,5-g]isoquinolin-5-ol",
    ] {
        certain(name);
    }
}

#[test]
fn more_hydrogens_than_hydro_counts_give_a_doubt() {
    for name in [
        "isobutyl 4-m-tolyl-3-selanyldihydrotellurofuran-3-sulfonate",
        "3,3-dimethyldihydrofuran",
        "7-(benzyloxy)-5-sulfamoyl-1,3,7,8a-tetrahydroselenochromenyliume-8-boronic acid",
    ] {
        in_doubt(name);
    }
}
