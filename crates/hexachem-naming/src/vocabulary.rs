//! The words that chemical names are made of, read once from the tables in `resources/`.

use crate::reading::LoadError;

/// Every table of the crate, ready to use. It never changes after loading.
#[derive(Debug)]
pub(crate) struct Vocabulary;

impl Vocabulary {
    #[expect(
        clippy::unnecessary_wraps,
        reason = "package 1 of docs/PLAN.md reads the tables here"
    )]
    pub(crate) const fn load() -> Result<Self, LoadError> {
        Ok(Self)
    }
}
