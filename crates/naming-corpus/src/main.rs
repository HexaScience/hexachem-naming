//! `make corpus`: how many names of OPSIN's tests give the right structure.
//!
//! ```text
//! naming-corpus [--family NAME] [--list equal|refused|different]
//! naming-corpus --measure
//! ```
//!
//! It fails when one structure is different, because a wrong structure is worse than a refusal.

use std::env;
use std::io::{self, Write};
use std::process::ExitCode;

use hexachem_naming::{LoadError, NameReader};
use naming_corpus::fixtures::{FAMILIES, Family};
use naming_corpus::measure;
use naming_corpus::report::{Kind, Outcome, Tally, read_family};
use thiserror::Error;

#[derive(Debug, Error)]
enum Failure {
    #[error(
        "unknown argument {0}: use --family NAME, --list equal|refused|different, or --measure alone"
    )]
    Argument(String),
    #[error("no family is called {0}")]
    Family(String),
    #[error(transparent)]
    Load(#[from] LoadError),
    #[error(transparent)]
    Output(#[from] io::Error),
}

/// What to read and what to show.
#[derive(Debug, Default)]
struct Request {
    family: Option<String>,
    list: Option<Kind>,
}

fn request(mut arguments: impl Iterator<Item = String>) -> Result<Request, Failure> {
    let mut request = Request::default();
    while let Some(argument) = arguments.next() {
        let value = arguments.next();
        match (argument.as_str(), value.as_deref()) {
            ("--family", Some(name)) => request.family = Some(name.to_owned()),
            ("--list", Some("equal")) => request.list = Some(Kind::Equal),
            ("--list", Some("refused")) => request.list = Some(Kind::Refused),
            ("--list", Some("different")) => request.list = Some(Kind::Different),
            _ => return Err(Failure::Argument(argument)),
        }
    }
    Ok(request)
}

fn run(request: &Request, out: &mut impl Write) -> Result<Tally, Failure> {
    let wanted = |family: &&Family| {
        request
            .family
            .as_ref()
            .is_none_or(|name| name == family.name)
    };
    let reader = NameReader::new()?;
    let mut total = Tally::default();
    for family in FAMILIES.iter().filter(wanted) {
        let mut tally = Tally::default();
        for (case, outcome) in read_family(&reader, family) {
            tally.add(outcome.kind());
            if request.list == Some(outcome.kind()) {
                match outcome {
                    Outcome::Equal => writeln!(out, "{}", case.name)?,
                    Outcome::Refused(reason) => writeln!(out, "{}\t{reason}", case.name)?,
                    Outcome::Different(found) => {
                        writeln!(
                            out,
                            "{}\n  expected {}\n  found    {found}",
                            case.name, case.inchi
                        )?;
                    }
                }
            }
        }
        writeln!(out, "{}: {tally}", family.name)?;
        total.merge(tally);
    }
    if let (Some(name), 0) = (&request.family, total.total()) {
        return Err(Failure::Family(name.clone()));
    }
    writeln!(out, "Corpus: {total}.")?;
    Ok(total)
}

fn compare(
    arguments: impl Iterator<Item = String>,
    out: &mut impl Write,
) -> Result<ExitCode, Failure> {
    let tally = run(&request(arguments)?, out)?;
    Ok(if tally.different == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn measure(out: &mut impl Write) -> Result<ExitCode, Failure> {
    write!(out, "{}", measure::run()?)?;
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    let out = &mut io::stdout().lock();
    let result = if env::args().skip(1).eq(["--measure"]) {
        measure(out)
    } else {
        compare(env::args().skip(1), out)
    };
    match result {
        Ok(code) => code,
        Err(failure) => {
            // Nothing is left to do when even this cannot be written.
            drop(writeln!(io::stderr(), "naming-corpus: {failure}"));
            ExitCode::from(2)
        }
    }
}
