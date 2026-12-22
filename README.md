# hexachem-naming

Reads an English chemical name, such as `2-methylpropane`, and gives its structure. It is a Rust library made for [HexaChem](https://github.com/HexaScience), and it works offline.

**State: in development.** 1,293 of the 1,466 names of the corpus give the right structure and none a wrong one. The others are refused: they are all names of cyclophanes. [docs/PLAN.md](docs/PLAN.md) says how the engine will be written.

## Where it comes from

The rules, the tables and the test names come from [OPSIN](https://github.com/dan2097/opsin), written in Java by Daniel Lowe and the OPSIN contributors under the MIT licence. This project writes the engine again in Rust from that source. See [NOTICE](NOTICE).

If you use this library in published work, please cite OPSIN: D. M. Lowe, P. T. Corbett, P. Murray-Rust, R. C. Glen, "Chemical Name to Structure: OPSIN, an Open Source Solution", *J. Chem. Inf. Model.* 2011, 51, 739-753, [doi:10.1021/ci100384d](https://doi.org/10.1021/ci100384d).

## How it answers

```rust
use hexachem_naming::{NameReader, Options, Reading};

let reader = NameReader::new()?;
match reader.read("2-methylpropane", &Options::default()) {
    Reading::Certain(molecule) => println!("{} atoms", molecule.atoms().len()),
    Reading::Doubtful { doubts, .. } => println!("not sure: {doubts:?}"),
    Reading::Refused(reason) => println!("refused: {reason}"),
}
```

A wrong structure is worse than a refusal, so an unclear name never gives a plain answer. The library does not panic, and the length, the work and the size of the structure have limits.

## Work on it

```sh
git config --local core.hooksPath .githooks
make check     # every check
make corpus    # equal, refused and different structures over 1,466 names
```

[CONTRIBUTING.md](CONTRIBUTING.md) lists the tools to install and the steps.

## Licence

The code is under the [Mozilla Public License 2.0](LICENSE). What comes from OPSIN keeps its MIT licence, in [LICENSE-OPSIN](LICENSE-OPSIN).
