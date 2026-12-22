//! Writes a structure as an InChI text, and keeps the part that a comparison needs.

use hexachem_naming::{
    AtomIndex, BondOrder, Centre, DoubleBond, Molecule, Neighbour, Side, StereoGroup, Turn,
};
use inchi::{Atom, ImplicitH, InchiError, Options, Parity, Stereo};

/// The InChI text of a structure, with the layer of fixed hydrogens as OPSIN asks for it.
///
/// # Errors
///
/// When the InChI library refuses the structure.
pub fn inchi_of(molecule: &Molecule) -> Result<String, InchiError> {
    let mut input = inchi::Molecule::new();
    for atom in molecule.atoms() {
        let plain = Atom::new(atom.element.symbol())
            .charge(atom.charge)
            .implicit_hydrogens(ImplicitH::Exactly(atom.hydrogens));
        input.add_atom(match atom.isotope {
            Some(mass) => plain.isotope(mass),
            None => plain,
        });
    }
    for bond in molecule.bonds() {
        let [from, to] = bond.ends;
        let order = match bond.order {
            BondOrder::Single => inchi::BondOrder::Single,
            BondOrder::Double => inchi::BondOrder::Double,
            BondOrder::Triple => inchi::BondOrder::Triple,
        };
        input.add_bond(from.0, to.0, order)?;
    }
    for centre in molecule.centres() {
        if !says_nothing(centre, molecule.centres()) {
            input.add_stereo(tetrahedral(centre));
        }
    }
    for bond in molecule.double_bonds() {
        input.add_stereo(double_bond(bond));
    }
    let options = Options::new().aux_info(false).fixed_h(true);
    Ok(input.to_inchi(options)?.into_inchi())
}

/// A lone centre that is racemic or relative may have either configuration, and InChI has no way
/// to write that.
fn says_nothing(centre: &Centre, all: &[Centre]) -> bool {
    match centre.group {
        StereoGroup::Absolute => false,
        StereoGroup::Racemic(_) | StereoGroup::Relative(_) => {
            all.iter()
                .filter(|other| other.group == centre.group)
                .count()
                == 1
        }
    }
}

/// InChI calls a centre even when its last three neighbours turn clockwise seen from the first.
/// The centre itself stands for a hydrogen that is not an atom, or for a lone pair.
fn tetrahedral(centre: &Centre) -> Stereo {
    Stereo::Tetrahedral {
        center: centre.atom.0,
        neighbors: centre.neighbours.map(|place| match place {
            Neighbour::Atom(atom) => atom.0,
            Neighbour::Implicit => centre.atom.0,
        }),
        parity: match centre.turn {
            Turn::Clockwise => Parity::Even,
            Turn::Anticlockwise => Parity::Odd,
        },
    }
}

/// InChI calls a double bond even when the two neighbours are on opposite sides.
fn double_bond(bond: &DoubleBond) -> Stereo {
    Stereo::DoubleBond {
        ends: bond.path.map(|AtomIndex(atom)| atom),
        parity: match bond.side {
            Side::Same => Parity::Odd,
            Side::Opposite => Parity::Even,
        },
    }
}

/// The layers that OPSIN's tests compare: formula, bonds, hydrogens, charge, configurations and
/// isotopes. The mark of a standard InChI and every later layer are left out.
#[must_use]
pub fn compared_layers(inchi: &str) -> String {
    let mut layers = inchi.split('/');
    let version = layers.next().unwrap_or_default().trim_end_matches('S');
    let formula = layers.next().unwrap_or_default();
    let kept =
        layers.take_while(|layer| layer.starts_with(['c', 'h', 'q', 'p', 'b', 't', 'm', 's', 'i']));
    [version, formula]
        .into_iter()
        .chain(kept)
        .collect::<Vec<_>>()
        .join("/")
}
