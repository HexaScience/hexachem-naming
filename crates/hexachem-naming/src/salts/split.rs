//! Where one part of a salt ends and the next one starts.

/// The parts of a name such as `disodium;sulfate`, or `None` when the name is not written in this
/// way.
///
/// `; ` with a space separates compounds already, as OPSIN reads it, and a name that has only
/// those keeps that meaning. A semicolon in brackets or behind a list of positions, as in
/// `1,2;4,5-dianhydride`, belongs to the word around it.
pub(crate) fn split(text: &str) -> Option<Vec<&str>> {
    let mut parts = Vec::new();
    let mut start = 0;
    let mut depth = 0_usize;
    let mut is_salt = false;
    for (at, letter) in text.char_indices() {
        match letter {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth = depth.saturating_sub(1),
            ';' if depth == 0 => {
                let part = text.get(start..at).unwrap_or_default();
                if ends_with_positions(part) {
                    continue;
                }
                parts.push(part.trim());
                start = at + 1;
                let after = text.get(start..).unwrap_or_default();
                is_salt |= !after.starts_with(' ');
            }
            _ => {}
        }
    }
    parts.push(text.get(start..).unwrap_or_default().trim());
    is_salt.then_some(parts)
}

/// Whether the last letters are a list such as `1,2`, which a compound never ends with.
fn ends_with_positions(text: &str) -> bool {
    let last = text.rsplit([' ', '-', '(', ')', '[', ']', ';', ':']).next();
    last.is_some_and(|last| last.contains(','))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_semicolon_separates_the_parts_of_a_salt() {
        let cases: [(&str, &[&str]); 6] = [
            ("disodium;sulfate", &["disodium", "sulfate"]),
            ("a;b ; c", &["a", "b", "c"]),
            ("a; b;c", &["a", "b", "c"]),
            ("a;;b;", &["a", "", "b", ""]),
            ("iodine-131;4,5-x", &["iodine-131", "4,5-x"]),
            ("bis(a;b);c", &["bis(a;b)", "c"]),
        ];
        for (text, parts) in cases {
            assert_eq!(split(text).as_deref(), Some(parts), "{text}");
        }
    }

    #[test]
    fn other_semicolons_keep_their_meaning() {
        for text in [
            "ethane",
            "methanol; benzene",
            "dithieno[2',3':3,4;2'',3'':6,7]azepine",
            "benzene-1,2,4,5-tetracarboxylic acid 1,2;4,5-dianhydride",
        ] {
            assert_eq!(split(text), None, "{text}");
        }
    }
}
