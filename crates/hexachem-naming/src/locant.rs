//! The label of a position, such as `2`, `4a`, `N'` or `alpha`.

/// A label in its normal form: Greek letters spelled out, primes as `'`, superscripts after `^`.
///
/// Only the package that reads locants builds one, so that two labels for the same position are
/// always equal.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct Locant(Box<str>);

impl Locant {
    /// Wraps a label that is already in its normal form.
    pub(crate) fn from_normal(text: &str) -> Self {
        Self(text.into())
    }

    pub(crate) fn as_str(&self) -> &str {
        &self.0
    }

    /// The number of primes at the end: 2 for `3''`.
    pub(crate) fn primes(&self) -> usize {
        self.0.len() - self.0.trim_end_matches('\'').len()
    }
}
