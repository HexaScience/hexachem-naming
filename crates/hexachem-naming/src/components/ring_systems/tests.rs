use crate::components::samples::placed;

#[test]
fn look() {
    for name in [
        "1,3-oxazole",
        "oxazole",
        "thiazole",
        "1,2,4-triazole",
        "1,4-dioxane",
        "thiol",
        "1-benzofuran",
        "2-benzofuran",
        "benzofuran",
        "3,1-benzoxazine",
        "4-benzofuran-2-yl chloride",
        "thieno[2,3-b]pyridine",
        "difuro[2,3-b:3',2'-e]pyridine",
        "benzo[a]anthracene",
        "2,2'-bipyridine",
        "4-chloro-2,2'-bipyridine",
        "1,1'-biphenyl",
        "biphenyl",
        "p-terphenyl",
        "1,1':4',1''-terphenyl",
        "bicyclohexyl",
        "1,1'-bi(cyclohexane)",
        "1,4-epoxynaphthalene",
        "1,4-methanonaphthalene",
        "spiro[cyclopentane-1,1'-indene]",
        "1,1'-spirobi[indene]",
        "cyclohexane-1-spiro-1'-cyclopentane",
        "thieno[3,2-d]pyrimidine",
        "imidazo[1,2-a]pyridine",
        "cyclopenta[b]pyridine",
        "2-phenyl-1,3-benzothiazole",
        "[2,2'-bipyridine]-4-carboxylic acid",
        "4-bromo-1,1'-biphenyl",
        "thienopyridine",
        "dispiro[cyclopentane-1,1'-cyclohexane-4',1''-indene]",
    ] {
        let r = std::panic::catch_unwind(|| placed(name)).unwrap_or_else(|_| "PANIC".into());
        println!("{name:36} => {r}");
    }
    panic!("look");
}
