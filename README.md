# hexachem-naming

[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/HexaScience/hexachem-naming/badge)](https://scorecard.dev/viewer/?uri=github.com/HexaScience/hexachem-naming)

Reads an English chemical name, such as `2-methylpropane`, and gives its structure. It is a Rust library made for [HexaChem](https://github.com/HexaScience), and it works offline.

**State: version 0.1.0.** All 1,466 names of the corpus give the right structure. The interface can still change before 1.0. [CHANGELOG.md](CHANGELOG.md) has the results on names from PubChem. [docs/PLAN.md](docs/PLAN.md) says how the engine works and what it leaves out.

## Where it comes from

The rules, the tables and the test names come from [OPSIN](https://github.com/dan2097/opsin), written in Java by Daniel Lowe and the OPSIN contributors under the MIT licence. This project writes the engine again in Rust from that source. See [NOTICE](NOTICE).

If you use this library in published work, please cite OPSIN: D. M. Lowe, P. T. Corbett, P. Murray-Rust, R. C. Glen, "Chemical Name to Structure: OPSIN, an Open Source Solution", *J. Chem. Inf. Model.* 2011, 51, 739-753, [doi:10.1021/ci100384d](https://doi.org/10.1021/ci100384d).

## How to add it

It is not on crates.io. Take it from this repository at a version:

```toml
[dependencies]
hexachem-naming = { git = "https://github.com/HexaScience/hexachem-naming", tag = "v0.1.0" }
```

## How it answers

```rust
use hexachem_naming::{NameReader, Options, Reading};

let reader = NameReader::new()?;
match reader.read("2-methylpropane", &Options::default()) {
    Reading::Certain(molecule) => println!("{}", molecule.to_smiles()?), // CC(C)C
    Reading::Doubtful { doubts, .. } => println!("not sure: {doubts:?}"),
    Reading::Refused(reason) => println!("refused: {reason}"),
}
```

A wrong structure is worse than a refusal, so an unclear name never gives a plain answer. The library does not panic, and the length, the work and the size of the structure have limits.

It also reads salts as PubChem writes them, with semicolons: `disodium;sulfate`. The parts are taken as written. A mixture such as `ethane;toluene` is refused, and charges that do not cancel or a metal without its bonds give a doubt ([decision 0007](docs/decisions/0007-salts-with-semicolons.md)).

Make one `NameReader` and keep it: loading the tables takes about 0.1 s, and half of the names are read in about 0.1 ms. Several threads can share it.

A `Molecule` has atoms, bonds with alternating double bonds, charges, isotopes and configurations, but no coordinates. `to_smiles` writes all of it, or says what SMILES cannot hold, such as a racemic centre.

## Work on it

```sh
git config --local core.hooksPath .githooks
make check     # every check
make corpus    # equal, refused and different structures over 1,466 names
make measure   # time and work of loading, of the corpus and of hostile names
```

[CONTRIBUTING.md](CONTRIBUTING.md) lists the tools to install and the steps.

## Licence

The code is under the [Mozilla Public License 2.0](LICENSE). What comes from OPSIN keeps its MIT licence, in [LICENSE-OPSIN](LICENSE-OPSIN).
