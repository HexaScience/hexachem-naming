//! Texts that try to keep the library busy, on a small stack.

use std::thread;

use hexachem_naming::{Limits, NameReader, Options, Radicals, Reading};
use naming_corpus::hostile;

/// The stack of the main thread of a Windows program.
const STACK: usize = 1 << 20;

/// How many texts are read at the same time.
const THREADS: usize = 4;

/// Every text ends with an answer. The limit on the work stands for one on the time, which would
/// depend on the computer.
#[test]
fn hostile_names_end_on_a_small_stack() {
    let reader = NameReader::new().unwrap();
    let options = Options {
        radicals: Radicals::Accept,
        limits: Limits::default(),
    };
    let texts = hostile::names();
    let read = |start: usize| {
        for text in texts.iter().skip(start).step_by(THREADS) {
            assert!(
                text.name.len() <= options.limits.max_bytes,
                "{}",
                text.about
            );
            let reading = reader.read(&text.name, &options);
            if let Reading::Certain(molecule) | Reading::Doubtful { molecule, .. } = reading {
                assert!(molecule.atoms().len() <= options.limits.max_atoms);
                if let Ok(smiles) = molecule.to_smiles() {
                    assert!(smiles.len() >= molecule.atoms().len(), "{}", text.about);
                }
            }
        }
    };
    let read = &read;
    thread::scope(|scope| {
        for start in 0..THREADS {
            let small = thread::Builder::new().stack_size(STACK);
            small.spawn_scoped(scope, move || read(start)).unwrap();
        }
    });
}
