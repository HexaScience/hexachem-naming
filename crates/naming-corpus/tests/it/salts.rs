//! Salts as `PubChem` writes them, against the structure of the same compound there.

use hexachem_naming::{NameReader, Options, Reading};
use naming_corpus::identifier::{compared_layers, inchi_of};

/// The number of the compound in `PubChem`, one of its names and its InChI.
type Case = (u32, &'static str, &'static str);

const CERTAIN: &[Case] = &[
    (
        6125,
        "disodium;oxalate",
        "InChI=1S/C2H2O4.2Na/c3-1(4)2(5)6;;/h(H,3,4)(H,5,6);;/q;2*+1/p-2",
    ),
    (
        16_217_523,
        "dipotassium;hydrogen phosphate;trihydrate",
        "InChI=1S/2K.H3O4P.3H2O/c;;1-5(2,3)4;;;/h;;(H3,1,2,3,4);3*1H2/q2*+1;;;;/p-2",
    ),
    (
        151_402,
        "disodium;carbonate;decahydrate",
        "InChI=1S/CH2O3.2Na.10H2O/c2-1(3)4;;;;;;;;;;;;/h(H2,2,3,4);;;10*1H2/q;2*+1;;;;;;;;;;/p-2",
    ),
    (
        25_513,
        "calcium;trisodium;2-[bis[2-[bis(carboxylatomethyl)amino]ethyl]amino]acetate",
        "InChI=1S/C14H23N3O10.Ca.3Na/c18-10(19)5-15(1-3-16(6-11(20)21)7-12(22)23)2-4-17(8-13(24)25)9-14(26)27;;;;/h1-9H2,(H,18,19)(H,20,21)(H,22,23)(H,24,25)(H,26,27);;;;/q;+2;3*+1/p-5",
    ),
    (
        5818,
        "2-(1H-imidazol-5-yl)ethanamine;dihydrochloride",
        "InChI=1S/C5H9N3.2ClH/c6-2-1-5-3-7-4-8-5;;/h3-4H,1-2,6H2,(H,7,8);2*1H",
    ),
    (
        22_316,
        "2-aminoacetic acid;hydrochloride",
        "InChI=1S/C2H5NO2.ClH/c3-1-2(4)5;/h1,3H2,(H,4,5);1H",
    ),
    (
        9449,
        "bis(7H-purin-6-amine);sulfuric acid",
        "InChI=1S/2C5H5N5.H2O4S/c2*6-4-3-5(9-1-7-3)10-2-8-4;1-5(2,3)4/h2*1-2H,(H3,6,7,8,9,10);(H2,1,2,3,4)",
    ),
    (
        67_789_649,
        "acetic acid;N-methyl-2-thiophenamine",
        "InChI=1S/C5H7NS.C2H4O2/c1-6-5-3-2-4-7-5;1-2(3)4/h2-4,6H,1H3;1H3,(H,3,4)",
    ),
    (
        5_281_069,
        "(E)-2-butenedioic acid;(2R)-2-[2-[(1R)-1-(4-chlorophenyl)-1-phenylethoxy]ethyl]-1-methylpyrrolidine",
        "InChI=1S/C21H26ClNO.C4H4O4/c1-21(17-7-4-3-5-8-17,18-10-12-19(22)13-11-18)24-16-14-20-9-6-15-23(20)2;5-3(6)1-2-4(7)8/h3-5,7-8,10-13,20H,6,9,14-16H2,1-2H3;1-2H,(H,5,6)(H,7,8)/b;2-1+/t20-,21-;/m1./s1",
    ),
    (
        61_682,
        "diazanium;tetrachloropalladium(2-)",
        "InChI=1S/4ClH.2H3N.Pd/h4*1H;2*1H3;/q;;;;;;+2/p-2",
    ),
];

/// The structure is the one of `PubChem` too, and the name leaves something open.
const DOUBTFUL: &[Case] = &[
    (
        24_856,
        "aluminum;potassium;disulfate",
        "InChI=1S/Al.K.2H2O4S/c;;2*1-5(2,3)4/h;;2*(H2,1,2,3,4)/q+3;+1;;/p-4",
    ),
    (
        24_826,
        "diferric;trisulfate",
        "InChI=1S/2Fe.3H2O4S/c;;3*1-5(2,3)4/h;;3*(H2,1,2,3,4)/q2*+3;;;/p-6",
    ),
    (
        24_826,
        "bis(iron(3+));trisulfate",
        "InChI=1S/2Fe.3H2O4S/c;;3*1-5(2,3)4/h;;3*(H2,1,2,3,4)/q2*+3;;;/p-6",
    ),
    (
        2_724_192,
        "zinc;diacetate;dihydrate",
        "InChI=1S/2C2H4O2.2H2O.Zn/c2*1-2(3)4;;;/h2*1H3,(H,3,4);2*1H2;/q;;;;+2/p-2",
    ),
    (
        5_463_896,
        "iron;octanoate",
        "InChI=1S/C8H16O2.Fe/c1-2-3-4-5-6-7-8(9)10;/h2-7H2,1H3,(H,9,10);/p-1",
    ),
    (
        22_020_542,
        "hexachloride;hexahydrate",
        "InChI=1S/6ClH.6H2O/h6*1H;6*1H2/p-6",
    ),
];

#[test]
fn salts_of_pubchem_have_its_structure() {
    let reader = NameReader::new().unwrap();
    let lists = [(CERTAIN, true), (DOUBTFUL, false)];
    for (cases, expected) in lists {
        for (number, name, inchi) in cases {
            let (molecule, is_certain) = match reader.read(name, &Options::default()) {
                Reading::Certain(molecule) => (molecule, true),
                Reading::Doubtful { molecule, .. } => (molecule, false),
                Reading::Refused(refusal) => panic!("{number} {name}: {refusal}"),
            };
            let found = inchi_of(&molecule).unwrap();
            let [found, wanted] = [&found, *inchi].map(compared_layers);
            assert_eq!(found, wanted, "{number} {name}");
            assert_eq!(is_certain, expected, "{number} {name}");
        }
    }
}
