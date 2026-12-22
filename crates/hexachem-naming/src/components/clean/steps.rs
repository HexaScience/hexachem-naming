//! The order of the steps on a fresh tree.

use super::alkanes::{add_chains, shape_chains};
use super::ambiguities::refuse_wrong_cuts;
use super::brackets::{move_replacements, nest};
use super::chains::{find_bridges, join_ends, size_phane};
use super::hydrides::build_hydrides;
use super::hydrocarbons::build_hydrocarbons;
use super::infixes::{give_infixes, give_prefixes};
use super::irregular::correct_group;
use super::lambda::read_lambda;
use super::locants::{read_hydrogens, read_locants, read_ortho_meta_para};
use super::look::{is_group, is_locants, pay, previous_except};
use super::spiro::build_spiro;
use super::stereo_terms::read_stereo;
use super::suffixes::correct_suffixes;
use super::von_baeyer::build_bicycle;
use crate::budget::Budget;
use crate::reading::Refusal;
use crate::tree::arena::{NodeId, Tree};
use crate::tree::part::Part;
use crate::vocabulary::Vocabulary;

/// Gives every written term of the tree its meaning, except those of fused rings, spiro
/// components, phanes, sugars and isotopes, which need the atoms.
///
/// The order is the one of `ComponentGenerator.processParse`. Later steps rely on it: a position
/// has to be read before a configuration takes it, and a chain has to exist before a descriptor
/// closes it.
pub(crate) fn clean(
    tree: &mut Tree,
    _vocabulary: &Vocabulary,
    budget: &mut Budget,
) -> Result<(), Refusal> {
    let is_holder = |id: &NodeId| matches!(tree.part(*id), Part::Substituent | Part::Root);
    let holders: Vec<_> = tree.descendants(Tree::root()).filter(is_holder).collect();
    for holder in &holders {
        read_terms(tree, *holder, budget)?;
    }
    // `1-oxide`: the rules for words use these positions.
    let is_function = |id: &NodeId| *tree.part(*id) == Part::FunctionalTerm;
    let functions: Vec<_> = tree.descendants(Tree::root()).filter(is_function).collect();
    for function in functions {
        pay(budget, tree.children(function).len())?;
        read_locants(tree, function)?;
    }
    // Before the hydrocarbons, which make groups that need no correction.
    let groups: Vec<_> = tree.groups(Tree::root()).collect();
    let brackets = nest(tree, &holders, budget)?;
    for holder in &holders {
        pay(budget, tree.children(*holder).len())?;
        build_hydrocarbons(tree, *holder, budget)?;
        correct_suffixes(tree, *holder)?;
    }
    // Some groups look through all that stands in front of them.
    pay(budget, groups.len().saturating_mul(holders.len()))?;
    for group in groups {
        find_bridges(tree, group);
        size_phane(tree, group, budget)?;
        close_rings(tree, group, budget)?;
        correct_group(tree, group, budget)?;
    }
    for bracket in brackets {
        pay(budget, tree.children(bracket).len())?;
        move_replacements(tree, bracket)?;
    }
    Ok(())
}

/// The steps that look at one substituent or root only.
fn read_terms(tree: &mut Tree, holder: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    // Many steps look for a neighbour of each part, which takes a walk through its siblings.
    let parts = tree.children(holder).len();
    pay(budget, parts.saturating_mul(parts))?;
    refuse_wrong_cuts(tree, holder)?;
    read_locants(tree, holder)?;
    read_ortho_meta_para(tree, holder)?;
    add_chains(tree, holder, budget)?;
    shape_chains(tree, holder)?;
    build_hydrides(tree, holder, budget)?;
    read_hydrogens(tree, holder)?;
    read_stereo(tree, holder)?;
    give_infixes(tree, holder, budget)?;
    give_prefixes(tree, holder)?;
    read_lambda(tree, holder, budget)
}

/// Turns the chain behind `cyclo`, `bicyclo[2.2.1]` or `spiro[4.5]` into its ring system.
/// `ComponentGenerator.processRings`
fn close_rings(tree: &mut Tree, group: NodeId, budget: &mut Budget) -> Result<(), Refusal> {
    if !is_group(tree.part(group)) {
        return Ok(());
    }
    let Some(term) = previous_except(tree, group, is_locants) else {
        return Ok(());
    };
    if matches!(tree.part(term), Part::WrittenSpiro) {
        build_spiro(tree, group, term, budget)
    } else if matches!(tree.part(term), Part::WrittenBicycle) {
        build_bicycle(tree, group, term, budget)
    } else if matches!(tree.part(term), Part::Cyclo) {
        join_ends(tree, group, term, budget)
    } else {
        Ok(())
    }
}
