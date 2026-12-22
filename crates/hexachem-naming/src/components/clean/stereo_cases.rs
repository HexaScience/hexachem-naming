//! The cases of `ComponentGeneration_StereochemistryTest` of OPSIN, and some of our own. The name
//! of the Java test is beside each case.

use super::sample::{
    Sample, chain, change, en, group, listed, number, number_of, read, ring, simple, substituent,
    suffix,
};
use super::stereo_terms::read_stereo;
use crate::reading::Refusal;
use crate::tree::arena::Node;
use crate::tree::groups::{FaceAtom, GroupKind, GroupSubkind};
use crate::tree::part::Part;
use crate::tree::suffix_names::SuffixName;
use crate::tree::table_enum::TableValue as _;
use crate::tree::terms::{
    Axial, BridgeSide, Certainty, ChiralSymbol, CisTrans, DoubleBondSymbol, FaceSide,
    MultiplierKind, StereoTerm, WrittenStereo,
};

fn term(kind: WrittenStereo, text: &str) -> Node {
    Node::new(Part::Stereo(StereoTerm::Written(kind)), text)
}

fn stereo(term: StereoTerm, text: &str) -> Node {
    Node::new(Part::Stereo(term), text)
}

fn try_read(parts: Vec<Node>) -> Result<Sample, Refusal> {
    let mut sample = substituent(parts);
    let holder = sample.id(&[0]);
    read_stereo(&mut sample.tree, holder)?;
    Ok(sample)
}

/// Each part in short: a term with its position in front, a list of positions after `at`.
fn shown(parts: Vec<Node>) -> Vec<String> {
    let sample = try_read(parts).unwrap_or_else(|refusal| panic!("{refusal}"));
    let holder = sample.id(&[0]);
    let nodes = sample.tree.children(holder).iter();
    let nodes = nodes.map(|id| sample.tree.node(*id));
    nodes.map(show).collect()
}

fn show(node: &Node) -> String {
    let certain = |certainty: Certainty| match certainty {
        Certainty::Absolute => "",
        Certainty::Racemic => " rac",
        Certainty::Relative => " rel",
    };
    let place = listed(&node.locants);
    if let Part::Locants { at, .. } = &node.part {
        return format!("at {}", listed(at));
    }
    let Part::Stereo(term) = &node.part else {
        return node.text.to_string();
    };
    let term = match term {
        StereoTerm::Chiral { symbol, certainty } => {
            format!("{}{}", symbol.as_table(), certain(*certainty))
        }
        StereoTerm::Axial { symbol, certainty } => {
            format!("{}{}", symbol.as_table(), certain(*certainty))
        }
        StereoTerm::DoubleBond(symbol) => symbol.as_table().to_owned(),
        StereoTerm::OpenDoubleBond => "EZ".to_owned(),
        StereoTerm::CisTrans(side) => side.as_table().to_owned(),
        StereoTerm::Bridge(side) => side.as_table().to_owned(),
        StereoTerm::Face(side) => side.as_table().to_owned(),
        StereoTerm::Racemic => "all rac".to_owned(),
        StereoTerm::Relative => "all rel".to_owned(),
        StereoTerm::Written(_)
        | StereoTerm::SugarPrefix(_)
        | StereoTerm::Handed(_)
        | StereoTerm::OpticalRotation => format!("{term:?}"),
    };
    format!("{place}:{term}")
}

fn bracket(text: &str) -> Vec<String> {
    shown(vec![term(WrittenStereo::Bracket, text)])
}

#[test]
fn a_bracket_gives_a_part_for_each_term() {
    let cases: [(&str, &str, &[&str]); 25] = [
        ("testUnlocantedS", "(S)", &[":S"]),
        ("testMultipleUnLocanted", "(R,R)", &[":R", ":R"]),
        ("testLocantedR", "(1R)", &["1:R"]),
        (
            "testMultipleRorSLocanted",
            "(alphaR,3S,7'S)",
            &["alpha:R", "3:S", "7':S"],
        ),
        ("testUnLocantedE", "(E)", &[":E"]),
        ("testLocantedZ", "(5Z)", &["5:Z"]),
        ("testMultipleRorSorEorZ", "(NZ,2E,R)", &["N:Z", "2:E", ":R"]),
        ("testDashInsteadOfComma", "(NZ,2E-R)", &["N:Z", "2:E", ":R"]),
        (
            "testBracketedLocantedCisTrans",
            "(3cis,5trans)",
            &["3:cis", "5:trans"],
        ),
        (
            "testBracketedUnlocantedCisTrans",
            "(5S-trans)",
            &["5:S", ":trans"],
        ),
        ("testBracketedExo", "(exo)", &[":exo"]),
        ("testBracketedEndo", "(3-endo,5S)", &["3:endo", "5:S"]),
        ("testAxial1", "(M)", &[":M"]),
        ("testAxial2", "(Ra)", &[":Ra"]),
        (
            "testAlphaBetaNotDirectlyPrecedingANaturalProduct2",
            "(3beta,5alpha)",
            &["3:beta", "5:alpha"],
        ),
        (
            "testRelativeStereoChemistry1",
            "rel-(1R,3S,4S,7R)",
            &["1:R rel", "3:S rel", "4:S rel", "7:R rel"],
        ),
        (
            "testRelativeStereoChemistry2",
            "(1R*,3S*,4S*,7R*)",
            &["1:R rel", "3:S rel", "4:S rel", "7:R rel"],
        ),
        ("testRacemate1", "rac-(2R)", &["2:R rac"]),
        ("testRacemate2", "(RS)", &[":R rac"]),
        ("testRacemate2_ci", "(rs)", &[":R rac"]),
        ("testRacemate3", "(SR)", &[":S rac"]),
        ("testRacemate4", "rac-(2R,4S)", &["2:R rac", "4:S rac"]),
        ("testRacemate5", "(2RS,4SR)", &["2:R rac", "4:S rac"]),
        ("testRacemate9", "(R/S)-", &[":R rac"]),
        ("testRacemateEz2", "(2EZ)", &["2:EZ"]),
    ];
    for (test, text, expected) in cases {
        assert_eq!(bracket(text), expected, "{test}");
    }
    // testRacemateEz1
    assert_eq!(bracket("(EZ)"), [":EZ"]);
}

#[test]
fn a_word_for_the_whole_compound_is_one_part() {
    // testRelativeStereoChemistry3, testRacemate6, testRacemate7, testRacemate8, testRacemate10
    let cases = [
        ("rel-", ":all rel"),
        ("rac-", ":all rac"),
        ("racem-", ":all rac"),
        ("racemic-", ":all rac"),
        ("(RAC)", ":all rac"),
        ("(rel)", ":all rel"),
    ];
    for (text, expected) in cases {
        assert_eq!(bracket(text), [expected], "{text}");
    }
}

#[test]
fn two_brackets_may_be_two_forms_of_one_compound() {
    assert_eq!(bracket("(R)-and(S)-"), [":R rac"]);
    // The other cases of `StereochemistryTest.testBracketNormalisation`.
    assert_eq!(bracket("(R,S)-and(S,R)-"), [":R rac", ":S rac"]);
    assert_eq!(bracket("(2R,3S)-and(2S,3S)-"), ["2:R rac", "3:S"]);
    assert_eq!(bracket("(2R,3S)-or(2S,3S)-"), ["2:R rel", "3:S"]);
    assert_eq!(bracket("(S)-and-(R)"), [":S rac"]);
    assert_eq!(bracket("(2R,4S)-or-(2S,4S)"), ["2:R rel", "4:S"]);
    assert_eq!(bracket("(E)-and(Z)"), [":EZ"]);
    let refused = |text| try_read(vec![term(WrittenStereo::Bracket, text)]).is_err();
    assert!(refused("(R)-and(2S)"));
    assert!(refused("(2R)-and(3R)"));
}

#[test]
fn a_position_with_an_unknown_term_is_refused() {
    for text in ["(2Q)", "(2R,)", "()", "(2)"] {
        let read = try_read(vec![term(WrittenStereo::Bracket, text)]);
        assert!(read.is_err(), "{text}");
    }
}

#[test]
fn the_position_goes_into_cis_and_trans() {
    let cis = || stereo(StereoTerm::CisTrans(CisTrans::Cis), "cis");
    let trans = stereo(StereoTerm::CisTrans(CisTrans::Trans), "trans");
    // testLocantedCisTrans
    assert_eq!(
        shown(vec![read("3"), cis(), read("5"), trans]),
        ["3:cis", "5:trans"]
    );
    // testCis
    assert_eq!(shown(vec![cis()]), [":cis"]);
    // Two positions are those of something else.
    assert_eq!(shown(vec![read("1,3"), cis()]), ["at 1,3", ":cis"]);
}

#[test]
fn the_position_of_a_substituent_stays_beside_exo() {
    let exo = || stereo(StereoTerm::Bridge(BridgeSide::Exo), "exo");
    // testLocantedExoOn
    let bicycle = Node::new(Part::WrittenBicycle, "cyclo[2.2.2]");
    let two = number_of(MultiplierKind::VonBaeyer, "bi", 2);
    let parts = vec![read("3"), exo(), two, bicycle, chain("oct", "CCCCCCCC")];
    assert_eq!(shown(parts), ["3:exo", "bi", "cyclo[2.2.2]", "oct"]);
    // testLocantedExo
    let parts = vec![read("3"), exo(), simple("amino", "N")];
    assert_eq!(shown(parts), ["at 3", "3:exo", "amino"]);
    // testAnti
    let anti = stereo(StereoTerm::Bridge(BridgeSide::Anti), "anti");
    assert_eq!(shown(vec![anti]), [":anti"]);
}

#[test]
fn e_and_z_need_no_bracket() {
    let e = || term(WrittenStereo::EOrZ, "E");
    let z = || term(WrittenStereo::EOrZ, "Z");
    // testZUnbracketted
    assert_eq!(shown(vec![z(), z()]), [":Z", ":Z"]);
    // testEandZUnbrackettedLocanted
    assert_eq!(shown(vec![read("2"), e(), read("4"), z()]), ["2:E", "4:Z"]);
    // testEandZUnbrackettedBeforeEne
    let parts = vec![read("2"), e(), read("4"), z(), number("di", 2), en()];
    assert_eq!(shown(parts), ["2:E", "4:Z", "at 2,4", "di", "en"]);
    // testEandZUnbrackettedBeforeYlidene
    let ylidene = suffix("ylidene", SuffixName::Ylidene);
    assert_eq!(
        shown(vec![read("2"), z(), ylidene]),
        ["2:Z", "at 2", "ylidene"]
    );
    // testRacemateEz3_unbracketted
    let open = || term(WrittenStereo::EOrZ, "ez");
    assert_eq!(shown(vec![read("2"), open()]), ["2:EZ"]);
    // testRacemateEz4_unbracketted
    assert_eq!(shown(vec![term(WrittenStereo::EOrZ, "EZ")]), [":EZ"]);
    // The position cannot be the one of a ketone.
    let one = suffix("one", SuffixName::One);
    assert!(try_read(vec![read("2"), e(), one]).is_err());
}

/// A steroid: its atoms have an order, so that its two faces are known.
fn natural_product() -> Node {
    let kinds = (GroupKind::SimpleGroup, GroupSubkind::Biochemical);
    let product = group(kinds.0, kinds.1, ["cholest", "C"]);
    change(product, |product| {
        product.face_order = vec![FaceAtom::UnlabelledOxygen];
    })
}

#[test]
fn faces_leave_their_positions_when_these_have_another_use() {
    let faces = |text| term(WrittenStereo::AlphaOrBeta, text);
    // testBrackettedAlphaBeta
    let written = term(WrittenStereo::Bracket, "(1a,2b,3bEtA,4alpha,5xi)");
    let expected = ["1:alpha", "2:beta", "3:beta", "4:alpha", "5:xi", "cholest"];
    assert_eq!(shown(vec![written, natural_product()]), expected);
    // testAlphaBeta
    let parts = vec![faces("3beta,5alpha"), natural_product()];
    assert_eq!(shown(parts), ["3:beta", "5:alpha", "cholest"]);
    // testAlphaBetaNotDirectlyPrecedingANaturalProduct1
    let expected = ["3:beta", "5:alpha", "at 3,5"];
    assert_eq!(shown(vec![faces("3beta,5alpha")]), expected);
    // testAlphaBetaNotDirectlyPrecedingANaturalProduct3
    let parts = vec![natural_product(), faces("3beta,5alpha")];
    assert_eq!(shown(parts), ["cholest", "3:beta", "5:alpha", "at 3,5"]);
    // testAlphaBetaStereoMixedWithNormalLocants
    let expected = ["3:beta", "12:alpha", "at 3,4,10,12"];
    assert_eq!(shown(vec![faces("3beta,4,10,12alpha")]), expected);
}

/// `testRelativeCisTrans`
#[test]
fn relative_terms_leave_their_positions() {
    let relative = |text| term(WrittenStereo::RelativeCisTrans, text);
    let shown = shown(vec![relative("c-4-"), ring()]);
    assert_eq!(shown[1..], ["at 4", "benzen"]);
    let sample = try_read(vec![relative("r-1,t-2,c-4-"), ring()]).unwrap();
    assert_eq!(sample.texts(&[0]), ["r-1,t-2,c-4-", "1,2,4", "benzen"]);
}

#[test]
fn both_directions_of_rotation_are_a_racemate() {
    let rotation = |text| stereo(StereoTerm::OpticalRotation, text);
    assert_eq!(shown(vec![rotation("(+/-)-")])[0], ":all rac");
    assert_eq!(shown(vec![rotation("(+-)-")])[0], ":all rac");
    assert_eq!(shown(vec![rotation("(+)-")]).len(), 1);
    assert_eq!(shown(vec![rotation("(-)-")]).len(), 1);
}

#[test]
fn the_terms_have_their_own_types() {
    let sample = try_read(vec![term(WrittenStereo::Bracket, "(2S,Rp,E,3b)")]).unwrap();
    let part = |place| &sample.node(&[0, place]).part;
    let chiral = StereoTerm::Chiral {
        symbol: ChiralSymbol::S,
        certainty: Certainty::Absolute,
    };
    let axial = StereoTerm::Axial {
        symbol: Axial::Rp,
        certainty: Certainty::Absolute,
    };
    assert_eq!(part(0), &Part::Stereo(chiral));
    assert_eq!(part(1), &Part::Stereo(axial));
    let double_bond = StereoTerm::DoubleBond(DoubleBondSymbol::E);
    assert_eq!(part(2), &Part::Stereo(double_bond));
    assert_eq!(part(3), &Part::Stereo(StereoTerm::Face(FaceSide::Beta)));
}
