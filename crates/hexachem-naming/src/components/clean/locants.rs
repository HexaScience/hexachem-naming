//! Reads the positions of a part.

use super::locant_text::{hydrogen_places, position, split_positions, without_dash};
use super::look::{
    children_where, contradiction, count, group, is_suffix, next_except, positions, text,
};
use crate::locant::Locant;
use crate::reading::Refusal;
use crate::tree::arena::{Node, NodeId, Tree};
use crate::tree::part::Part;
use crate::tree::terms::{LocantStyle, StereoTerm, WrittenStereo};

/// What brackets behind a position hold.
enum Beside {
    /// `(2H,7H)`
    Hydrogens(Vec<Locant>),
    /// `(R)`, `(R/S)`: the letters.
    Chirality(String),
}

/// Reads `1,N,4(2H)-`. The hydrogens and configurations in it become parts of their own.
/// `ComponentGenerator.processLocants`
pub(super) fn read_locants(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    let is_written =
        |part: &Part| matches!(part, Part::WrittenLocants(_) | Part::WrittenLocantSets);
    for node in children_where(tree, holder, is_written) {
        if matches!(tree.part(node), Part::WrittenLocantSets) {
            let sets = read_sets(text(tree, node))?;
            tree.node_mut(node).text = sets.into();
        } else {
            read_list(tree, node)?;
            if tree.next_sibling(node).is_none() {
                let written = text(tree, node);
                return Err(contradiction(format!(
                    "nothing follows the position \"{written}\""
                )));
            }
            give_element_to_numbers(tree, node)?;
        }
    }
    Ok(())
}

fn read_list(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Part::WrittenLocants(style) = tree.part(node) else {
        return Ok(());
    };
    let mut style = *style;
    let written = text(tree, node).to_owned();
    let mut at = Vec::new();
    for one in split_positions(without_dash(&written)) {
        let (place, beside) = split_brackets(one);
        let place = position(place)?;
        match beside {
            Some(Beside::Hydrogens(hydrogens)) => {
                for hydrogen in hydrogens {
                    let mut added = Node::added(Part::AddedHydrogen);
                    added.locants = vec![hydrogen];
                    let added = tree.add(added);
                    tree.put_before(node, added)?;
                }
                if style == LocantStyle::Plain {
                    style = LocantStyle::AddedHydrogen;
                }
            }
            Some(Beside::Chirality(letters)) => {
                let term = Part::Stereo(StereoTerm::Written(WrittenStereo::Bracket));
                let term = tree.add(Node::new(term, &format!("({place}{letters})")));
                tree.put_before(node, term)?;
            }
            None => {}
        }
        at.push(place);
    }
    tree.node_mut(node).part = Part::Locants { style, at };
    Ok(())
}

/// Takes `(2H)` or `(R)` from the end of a position. Other brackets belong to the position: `1(10)`
/// is a bond, and `N(alpha)` has a superscript.
fn split_brackets(one: &str) -> (&str, Option<Beside>) {
    let beside = || {
        let (place, inside) = one
            .strip_suffix([')', ']', '}'])?
            .rsplit_once(['(', '[', '{'])?;
        let beside = if let Some(hydrogens) = hydrogen_places(inside) {
            Beside::Hydrogens(hydrogens)
        } else {
            let is_chirality = ["r", "s", "rs", "r,s", "r/s"]
                .iter()
                .any(|known| known.eq_ignore_ascii_case(inside));
            is_chirality.then(|| Beside::Chirality(inside.replace([',', '/'], "")))?
        };
        Some((without_dash(place), Some(beside)))
    };
    beside().unwrap_or((one, None))
}

/// `1,2:3,4-`. The text stays, with each position in its normal form, because only the part that
/// follows says what a pair means.
fn read_sets(written: &str) -> Result<String, Refusal> {
    let mut sets = String::new();
    for set in without_dash(written).split_inclusive([',', ':', ';']) {
        let one = set.trim_end_matches([',', ':', ';']);
        sets.push_str(position(one)?.as_str());
        sets.push_str(set.strip_prefix(one).unwrap_or(""));
    }
    Ok(sets)
}

/// `2,4,6-tri-O-` is the way of sugars to write `O2,O4,O6-tri`.
/// `ComponentGenerator.ifCarbohydrateLocantConvertToAminoAcidStyleLocant`
fn give_element_to_numbers(tree: &mut Tree, node: NodeId) -> Result<(), Refusal> {
    let Some([element]) = positions(tree, node) else {
        return Ok(());
    };
    let element = element.clone();
    let Some(multiplier) = tree.previous_sibling(node) else {
        return Ok(());
    };
    let Some(count) = count(tree, multiplier) else {
        return Ok(());
    };
    if !element.is_element() || element.primes() != 0 {
        return Ok(());
    }
    let Some(numbers) = tree.previous_sibling(multiplier) else {
        // `tri-O-`: one position for each, with more primes every time.
        let at = (0..usize::from(count)).map(|primes| element.with_primes(primes));
        let style = LocantStyle::Plain;
        let at = Part::Locants {
            style,
            at: at.collect(),
        };
        let at = tree.add(Node::added(at));
        tree.put_before(multiplier, at)?;
        tree.detach(node);
        return Ok(());
    };
    if let Part::Locants { at, .. } = &mut tree.node_mut(numbers).part
        && at.len() == usize::from(count)
    {
        for number in at {
            *number = Locant::from_normal(&format!("{element}{number}"));
        }
        tree.detach(node);
    }
    Ok(())
}

/// Reads `o-` and `para-`. In front of something with two ends, such as `phenylene`, the first end
/// is at 1. `ComponentGenerator.convertOrthoMetaParaToLocants`
pub(super) fn read_ortho_meta_para(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::OrthoMetaPara)) {
        let written = text(tree, node).to_ascii_lowercase();
        let known = ["ortho", "meta", "para"];
        let word = known
            .into_iter()
            .find(|word| written.chars().next() == word.chars().next());
        let word = word.ok_or_else(|| Refusal::Unknown {
            rest: written.clone(),
        })?;
        let mut at = vec![Locant::from_normal(word)];
        if has_two_ends(tree, node) {
            at.insert(0, Locant::from_normal("1"));
        }
        tree.node_mut(node).part = Part::Locants {
            style: LocantStyle::OrthoMetaPara,
            at,
        };
    }
    Ok(())
}

/// `ComponentGenerator.orthoMetaParaLocantIsTwoLocants`
fn has_two_ends(tree: &Tree, node: NodeId) -> bool {
    let Some(next) = tree.next_sibling(node) else {
        return false;
    };
    // `p-dimethyl`
    if count(tree, next) == Some(2) {
        return true;
    }
    let Some(group) = group(tree, next) else {
        return false;
    };
    // `p-phenylene`
    if group.open_ends.len() > 1 {
        return true;
    }
    // `o-benzenediamine`
    let Some(multiplier) = tree.next_sibling(next) else {
        return false;
    };
    let passed = |part: &Part| matches!(part, Part::Infix(_) | Part::SuffixPrefix(_));
    count(tree, multiplier) == Some(2)
        && next_except(tree, multiplier, passed).is_some_and(|suffix| is_suffix(tree.part(suffix)))
}

/// Reads `1H,3H-`: one part for each hydrogen. `ComponentGenerator.processIndicatedHydrogens`
pub(super) fn read_hydrogens(tree: &mut Tree, holder: NodeId) -> Result<(), Refusal> {
    for node in children_where(tree, holder, |part| matches!(part, Part::WrittenHydrogens)) {
        let written = without_dash(text(tree, node));
        let inside = written.trim_start_matches(['(', '[', '{']);
        let places = hydrogen_places(inside.trim_end_matches([')', ']', '}']));
        let places = places.ok_or_else(|| Refusal::Unknown {
            rest: written.to_owned(),
        })?;
        for place in places {
            let mut hydrogen = Node::added(Part::IndicatedHydrogen);
            hydrogen.locants = vec![place];
            let hydrogen = tree.add(hydrogen);
            tree.put_before(node, hydrogen)?;
        }
        tree.detach(node);
    }
    Ok(())
}
