//! `make measure`: the time and the work of reading, for the numbers in `docs/PLAN.md`.

use std::fmt;
use std::time::{Duration, Instant};

use hexachem_naming::{Limit, Limits, LoadError, NameReader, Options, Radicals, Reading, Refusal};

use crate::fixtures::{FAMILIES, Family};
use crate::hostile;

/// How often the tables are loaded.
const LOADS: usize = 20;

/// How a list of values is spread.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Spread<T> {
    /// Half of the values are below it.
    pub middle: T,
    /// One value in a hundred is above it.
    pub high: T,
    /// The largest value.
    pub most: T,
}

impl<T: Copy + Ord> Spread<T> {
    /// `None` for an empty list.
    pub fn of(values: impl IntoIterator<Item = T>) -> Option<Self> {
        let mut values: Vec<_> = values.into_iter().collect();
        values.sort_unstable();
        Some(Self {
            middle: *values.get(values.len() / 2)?,
            high: *values.get(values.len() * 99 / 100)?,
            most: *values.last()?,
        })
    }
}

/// The measures of one run.
#[derive(Debug)]
pub struct Measures {
    load: Option<Spread<Duration>>,
    /// The names of the corpus with a new reader, which has to work out its grammar.
    first: Option<Spread<Duration>>,
    /// The same names again.
    second: Option<Spread<Duration>>,
    work: Option<Spread<u64>>,
    atoms: Option<Spread<usize>>,
    hardest: Option<(u64, &'static str)>,
    hostile: Vec<Answer>,
}

/// What a hostile text gives.
#[derive(Debug)]
struct Answer {
    about: &'static str,
    duration: Duration,
    work: u64,
    summary: String,
}

/// Loads the tables, reads the corpus and then the hostile names.
///
/// # Errors
///
/// When the tables of the library cannot be loaded.
pub fn run() -> Result<Measures, LoadError> {
    let mut loads = Vec::new();
    for _ in 0..LOADS {
        let start = Instant::now();
        NameReader::new()?;
        loads.push(start.elapsed());
    }
    let reader = NameReader::new()?;
    let cases = FAMILIES.iter().flat_map(Family::cases);
    let names: Vec<_> = cases.map(|case| case.name).collect();
    let time = |name: &str| {
        let start = Instant::now();
        let reading = reader.read(name, &options(Limits::default()));
        (start.elapsed(), reading)
    };
    let all = || names.iter().map(|name| time(name).0);
    let first = Spread::of(all());
    let second = Spread::of(all());
    let work = names.iter().map(|name| (least_work(&reader, name), *name));
    let work: Vec<_> = work.collect();
    let hostile = hostile::names().into_iter().map(|text| {
        let (duration, reading) = time(&text.name);
        Answer {
            about: text.about,
            duration,
            work: least_work(&reader, &text.name),
            summary: summary(&reading),
        }
    });
    Ok(Measures {
        load: Spread::of(loads),
        first,
        second,
        work: Spread::of(work.iter().map(|(work, _)| *work)),
        atoms: Spread::of(names.iter().map(|name| least_atoms(&reader, name))),
        hardest: work.iter().max().copied(),
        hostile: hostile.collect(),
    })
}

fn summary(reading: &Reading) -> String {
    match reading {
        Reading::Certain(molecule) => format!("{} atoms", molecule.atoms().len()),
        Reading::Doubtful { molecule, .. } => format!("{} atoms, doubtful", molecule.atoms().len()),
        Reading::Refused(refusal) => refusal.to_string().chars().take(100).collect(),
    }
}

const fn options(limits: Limits) -> Options {
    Options {
        radicals: Radicals::Accept,
        limits,
    }
}

/// The smallest `max_work` that does not stop the name. The library does not tell what a name
/// costs, and this search needs nothing but its public functions.
fn least_work(reader: &NameReader, name: &str) -> u64 {
    let (mut low, mut high) = (0, Limits::default().max_work);
    while low < high {
        let limits = Limits {
            max_work: low.midpoint(high),
            ..Limits::default()
        };
        if reaches(reader, name, limits, Limit::Work) {
            low = limits.max_work + 1;
        } else {
            high = limits.max_work;
        }
    }
    low
}

/// The smallest `max_atoms` that does not stop the name.
fn least_atoms(reader: &NameReader, name: &str) -> usize {
    let (mut low, mut high) = (0, Limits::default().max_atoms);
    while low < high {
        let limits = Limits {
            max_atoms: low.midpoint(high),
            ..Limits::default()
        };
        if reaches(reader, name, limits, Limit::Atoms) {
            low = limits.max_atoms + 1;
        } else {
            high = limits.max_atoms;
        }
    }
    low
}

fn reaches(reader: &NameReader, name: &str, limits: Limits, limit: Limit) -> bool {
    reader.read(name, &options(limits)) == Reading::Refused(Refusal::LimitReached(limit))
}

impl fmt::Display for Measures {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self {
            load,
            first,
            second,
            work,
            atoms,
            hardest,
            hostile,
        } = self;
        writeln!(f, "Loading the tables: {load:?}")?;
        writeln!(f, "A name of the corpus, new reader: {first:?}")?;
        writeln!(f, "The same, again: {second:?}")?;
        writeln!(f, "Work of a name: {work:?}")?;
        writeln!(f, "Atoms that a name spends: {atoms:?}")?;
        writeln!(f, "The most work: {hardest:?}")?;
        for answer in hostile {
            let Answer {
                about,
                duration,
                work,
                summary,
            } = answer;
            let milliseconds = duration.as_secs_f64() * 1_000.0;
            writeln!(
                f,
                "{milliseconds:>8.2} ms {work:>10} units  {about}: {summary}"
            )?;
        }
        Ok(())
    }
}
