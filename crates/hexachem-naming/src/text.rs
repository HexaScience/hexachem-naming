//! Prepares the text of a name.

use crate::options::Limits;
use crate::reading::{Limit, Refusal};

/// Checks the length and removes the spaces around the name.
pub(crate) fn prepare<'a>(name: &'a str, limits: &Limits) -> Result<&'a str, Refusal> {
    if name.len() > limits.max_bytes {
        return Err(Refusal::LimitReached(Limit::Length));
    }
    if !name.contains(char::is_alphanumeric) {
        return Err(Refusal::Empty);
    }
    Ok(name.trim())
}
