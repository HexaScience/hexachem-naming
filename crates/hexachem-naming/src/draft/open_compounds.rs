//! What the words of a name leave open about its compounds.

use std::collections::BTreeSet;

use crate::fragment::atoms::AtomId;
use crate::tree::arena::NodeId;

/// `assembly` notes these facts, and `salts` turns them into doubts when the molecule is finished.
/// Only then the charges cancel, and each nitrogen has its bonds.
#[derive(Debug, Default)]
pub(crate) struct OpenCompounds {
    /// The alcohols of esters such as `codeine phosphate`. The name does not say that the acid is
    /// bound.
    pub(crate) alcohols: Vec<NodeId>,
    /// The second acid site of each carbonate that an alcohol is bound to.
    pub(crate) carbonates: Vec<AtomId>,
    /// The groups of words whose compounds stand side by side, when the name does not say why.
    pub(crate) unexplained: Vec<NodeId>,
    /// The acid sites of these groups. The tables have that of picric acid, which its structure
    /// does not show.
    pub(crate) acid_sites: BTreeSet<AtomId>,
}
