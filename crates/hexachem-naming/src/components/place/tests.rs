use crate::components::samples::{placed, sample};
use crate::reading::Refusal;
use crate::tree::arena::Tree;
use crate::tree::part::Part;

fn check(cases: &[(&str, &str)]) {
    for (name, expected) in cases {
        assert_eq!(placed(name), *expected, "{name}");
    }
}

#[test]
fn positions_and_multipliers_belong_to_the_part_behind_them() {
    check(&[
        ("2-chlorobenzene", "@2 {chloro} <benzen>"),
        (
            "1,4-dichloro-2-nitrobenzene",
            "x2@1,4 {di chloro} @2 {nitro} <benzen>",
        ),
        (
            "1,2,4-trichloro-5-phenoxybenzene",
            "x3@1,2,4 {tri chloro} @5 {phenoxy} <benzen>",
        ),
        ("N,N-dimethylaniline", "x2@N,N {di meth yl} <anilin>"),
        ("(trimethyl)amine", "x3 (tri {meth yl}) <amine>"),
        (
            "2,3-dihydro-4-methylpyridine",
            "@4 {meth yl} <hydro@2 hydro@3 pyridin>",
        ),
    ]);
}

#[test]
fn a_position_in_front_can_mean_an_ending() {
    check(&[
        ("2-propanol", "<prop an@1 ol@2>"),
        ("propan-2-ol", "<prop an@1 ol@2>"),
        ("1,3-butadiene", "<but ene@1 ene@3>"),
        ("butanedioic acid", "<but ane@1 ic acid@1 ic acid@4>"),
        ("1,2-benzenediol", "<benzen ol@1 ol@2>"),
        ("2-propenylbenzene", "{prop en@2 yl} <benzen>"),
        ("2-furyl chloride", "{fur yl@2} | "),
    ]);
}

/// Names from the comments of `ComponentProcessor` about implied brackets, and others.
#[test]
fn missing_brackets_are_added() {
    check(&[
        (
            "4-dimethylaminobenzene",
            "@4 [x2 {di meth yl} {amino}] <benzen>",
        ),
        (
            "2-aminomethyl-1-chlorobenzene",
            "@2 [{amino} {meth yl}] @1 {chloro} <benzen>",
        ),
        (
            "1,3,4-trimethylthiobenzene",
            "x3@1,3,4 [tri {meth yl} {thio}] <benzen>",
        ),
        (
            "2,5-bisaminothiobenzene",
            "x2@2,5 [bis {amino} {thio}] <benzen>",
        ),
        ("phenylsulfonylbenzene", "[{phenyl} {sulfon}] <benzen>"),
        (
            "trifluoromethylbenzene",
            "[x3 {tri fluoro} {meth yl}] <benzen>",
        ),
        (
            "diethoxyphosphorylmethylbenzene",
            "[[x2 {di eth oxy} {phosphor yl}] {meth yl}] <benzen>",
        ),
        (
            "ethoxycarbonylmethylbenzene",
            "[[{eth oxy} {carbon yl}] {meth yl}] <benzen>",
        ),
        ("perfluoromethylbenzene", "{perfluoro} {meth yl} <benzen>"),
    ]);
}

/// `NameToStructureTest.implicitBracketsRespectPendingSuffixValence`
#[test]
fn a_missing_bracket_leaves_room_for_the_ending() {
    for (name, written) in [
        ("dimethylphenylsilanol", "dimethyl(phenyl)silanol"),
        ("dimethoxyphenylsilanol", "dimethoxy(phenyl)silanol"),
        ("diethoxymethylsilanediol", "(diethoxymethyl)silanediol"),
        ("triethoxymethylsilanol", "(triethoxymethyl)silanol"),
        (
            "methoxydimethylsilylidenemethane",
            "methoxy(dimethylsilylidene)methane",
        ),
        ("ethoxydimethylsilylpropane", "(ethoxydimethylsilyl)propane"),
        ("dimethoxymethylsilanamine", "dimethoxy(methyl)silanamine"),
        ("diethoxymethylsilanethiol", "diethoxy(methyl)silanethiol"),
        (
            "dimethoxymethylsilanecarbaldehyde",
            "dimethoxy(methyl)silanecarbaldehyde",
        ),
    ] {
        // A single substituent in brackets of its own has the same meaning without them.
        let shape = |name| {
            let drawing = placed(name).replace('[', "(").replace(']', ")");
            let lone = [("({phenyl})", "{phenyl}"), ("({meth yl})", "{meth yl}")];
            lone.iter()
                .fold(drawing, |drawing, (from, to)| drawing.replace(from, to))
        };
        assert_eq!(shape(name), shape(written), "{name}");
    }
}

#[test]
fn a_multiplied_root_and_what_joins_it() {
    check(&[
        ("4,4'-oxydibenzene", "{oxy} x2 <di benzen>"),
        ("4,4'-methylenedibenzene", "{methylene} x2 <di benzen>"),
        ("glycylglycine", "{glyc yl} <glyc ine >"),
        ("benzenemethanol", "<benzen meth an@1>"),
    ]);
}

#[test]
fn words_split_where_a_space_is_missing() {
    check(&[
        ("ethylacetate", "{eth yl} | <acet ate>"),
        (
            "methyl-2-ethylacetate",
            "{meth yl} | @2 {eth yl} <acet ate>",
        ),
        ("ethylmethyl ketone", "{eth yl} | {meth yl} | "),
        (
            "diethyl butanedioate",
            "{eth yl} | {eth yl} | <but ane@1 ate@1 ate@4>",
        ),
        (
            "1-ethyl 4-methyl butanedioate",
            "@1 {eth yl} | @4 {meth yl} | <but ane@1 ate@1 ate@4>",
        ),
    ]);
}

#[test]
fn positions_without_a_use_are_refused() {
    let refusal = sample("2,3-chloropropane").err();
    let expected = Refusal::Contradiction("2,3 has no multiplier".to_owned());
    assert_eq!(refusal, Some(expected));
}

/// Ranks of atoms in the tables count them, so nothing may stand in between.
#[test]
fn atoms_that_a_table_adds_come_directly_behind_those_of_the_group() {
    for (name, count) in [
        ("chloro-p-xylene", 8),
        ("chloro-1,4-benzoquinone", 8),
        ("chloroanthraquinone", 16),
        ("chloro-4-anisidine", 9),
    ] {
        let sample = sample(name).unwrap_or_else(|refusal| panic!("{name}: {refusal}"));
        let draft = &sample.draft;
        let mut nodes = draft.tree.descendants(Tree::root());
        let root = nodes
            .find(|id| *draft.tree.part(*id) == Part::Root)
            .unwrap();
        let group = draft.tree.group_in(root).unwrap();
        let fragment = draft.fragment_of(group).unwrap();
        let atoms = draft.workshop.fragment(fragment).atoms();
        assert_eq!(atoms.len(), count, "{name}");
        assert!(atoms.is_sorted(), "{name}");
        let (first, last) = (atoms[0], atoms[count - 1]);
        let others = draft
            .workshop
            .fragments()
            .filter(|other| *other != fragment);
        for other in others {
            let mut others = draft.workshop.fragment(other).atoms().iter();
            assert!(others.all(|atom| *atom < first || *atom > last), "{name}");
        }
    }
}
