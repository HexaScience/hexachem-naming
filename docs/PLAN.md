# Plan

How the engine was written from OPSIN, what each package left for the others to know, and what is left out. [ARCHITECTURE.md](../ARCHITECTURE.md) describes the result. The Java file names below are those of OPSIN at commit `408aaece2f84867d3d22fc0bd50ceab2054874ce`, in `opsin-core/src/main/java/uk/ac/cam/ch/wwmm/opsin/`. Numbers of lines never count comments or blank lines. Those of Java are measured, and those of Rust are the estimates from before the work.

## In short

- All fourteen packages, A to N, are written. All 1,466 names of the corpus give the right structure.
- `make corpus` prints "x of 1466 equal, y refused, z different". The last number stays zero.
- Left out: polymers, homology groups, axes such as `(M)` and `(Ra)`, and the CIP rules 3 to 5. Such a name is refused.
- Salts written with semicolons, as PubChem does, are read by [rules of our own](#salts-with-semicolons). OPSIN has none for them.
- Next: the use in HexaChem.

## What OPSIN does

| Step | Java | Ours |
| --- | --- | --- |
| 1. Normalise the text: Greek letters, primes, dashes, index names of CAS | `PreProcessor`, `CASTools` | `text` |
| 2. Cut each word into tokens. Depth first, with a grammar that says which token may follow. Keep every result that reaches the end. | `Parser`, `ParseRules`, `Tokeniser` | `grammar`, `tokens` |
| 3. Group words by word rules, and make one tree for each way to read them | `WordRules` | `words` |
| 4. Sort the trees: those with a real compound first, then those with fewer empty and fewer total parts. The sort keeps the order of equals. | `Parser` (`SortParses`) | `words` |
| 5. Clean each tree: ring descriptors, stereo terms, suffixes, brackets | `ComponentGenerator` | `components`, `rings`, `stereo` |
| 6. Give each group its fragment, then apply prefixes, rings, suffixes, implied brackets, positions | `ComponentProcessor` and its helpers | `components`, `notation`, `rings`, `suffixes`, `replacement`, `sugars` |
| 7. Join the fragments by word rule, place double bonds, check valences | `StructureBuilder`, `StructureBuildingMethods` | `assembly` |
| 8. Place the configurations | `StereochemistryHandler`, `StereoAnalyser`, `CipSequenceRules` | `stereo`, `fragment/symmetry` |
| 9. Take the first tree without a warning, else the first with one, else the first failure | `NameToStructure` | `reader` |

OPSIN's writers of CML and InChI are not needed: the caller receives a `Molecule`. HexaChem reads structures as SMILES, so `Molecule::to_smiles` writes one, after the OpenSMILES specification and not after OPSIN.

## Types instead of XML

OPSIN keeps the name as an XML tree, and its steps read and write texts in attributes. We keep the tree and replace the texts:

- `Tree` is a list of nodes named by number. `Part` is an enum: what a node is, with its data. A misspelled attribute becomes a compile error.
- `Workshop` holds every atom and bond, named by number. Moving an atom to another fragment changes one field, and nothing needs shared ownership.
- `Vocabulary` turns every text of the tables into a type while loading. A wrong table is a `LoadError`, which a test finds.
- A failure is a `Refusal` with its reason. OPSIN throws exceptions and catches some of them to try something else. Where it does, our function returns a value that names the case.
- `Molecule` is checked once and has no way to change.

### Where the types are free, and where the order is not

We are free in how the tables load, how the grammar runs, how the tree and the fragments are stored, how rings are found, and in every function that only answers a question.

The order of the steps is part of the rules in these places. Copy it, and say so in a comment with the name of the Java method:

1. `ComponentGenerator.processParse`: the list of steps on a fresh tree.
2. `ComponentProcessor.processParse`: words from right to left, then the list of steps. Implied brackets come before the positions of suffixes and multipliers, and the correction of missing spaces comes last.
3. `StructureBuilder.buildFragment`: children before parents, the special word rules, oxidation numbers, double bonds, valences, salts, hydrogens, configurations, radicals.
4. The order of tokens in step 2 of the table above, and the stable sort in step 4.
5. The order of atoms, open ends and substitutable positions in a fragment. "The first atom that can bind" is a rule. Use lists, never a hash map that somebody walks through.

### What the shared types leave to the others

Package A is written, and its types are in `tree/`, `fragment/`, `draft` and `locant`. The module of each type is part of its path, for example `crate::tree::part::Part`: a list of all types in `mod.rs` would give a warning for each one that has no user yet.

- A `Part` holds only what the tables say. The letters of a text that a later step reads, such as `(2R,3S)`, are in `Node.text`, and the steps of `components` replace the `Written` parts by what they mean. A `Part` has no place for the position that some tokens bring with them: package B gives it beside the `Part`, and D writes it to `Node.locants`.
- The next group is searched across words, and the one before it only inside its word rule. OPSIN does the same.
- `Workshop` never labels an atom, places a double bond or writes a hydrogen by itself. These rules are about names, and belong to E, G and L.
- The right-handed and left-handed terms of an axis, such as `(M)` and `(Ra)`, have a `Part`. `Molecule` cannot hold them, and OPSIN leaves them out of its InChI. `stereo` refuses them.
- `notation::draw::fragment` makes the atoms in the order of the text, so an `AtomRank` finds them. Some ranks of the tables name an atom that `addGroup` adds, as the 7 of `picolin`: make the added atoms directly after the group, before anything else.
- A ring number has at most two digits: `%100` is the ring 10 and the ring 0, as in OPSIN. Who writes the text of a large ring system has to use the numbers again or refuse.
- Not taken along, because the answer has no place for them: polymers, homology groups, bonds with an unclear end, and OPSIN's own numbers for atoms in its output.

### What package L gives to the others

The joining and all word rules are in `assembly`. The rules that only ask or change one group are not, because package G and package J need them for conjunctive names and bridges, and may not use a later module:

- `draft/` has the search for a position (`scope`), open ends, bridges such as `epoxy`, and what `hydro`, `deoxy`, `en` and isotopes change on their own group.
- `notation/` has the replacement prefixes such as `oxa`, because each of them is a SMILES text, and `apply`, which uses all these parts in the order of OPSIN.

A module of its own between `notation` and `rings` would be the better place. That changes `MODULES`, which needs an accepted decision, so it is left as a question.

`assembly::join` leaves the fragments apart. `stereo::finish` then makes the `Survey`, uses the terms, and gives the numbers of `assembly::output::Numbering` to `stereo::output::configurations`. `assembly::output::molecule` checks everything once more and makes the `Molecule`. It needs `Options::radicals`.

Who draws the fragment of a metal has to set `Fragment::usual_oxidation` to the last of the common states in `Group::oxidation`. Without it a name such as `tetramethyltin` is refused.

Differences from OPSIN: `oxa` or `deoxy` prefixes of several kinds without positions are used in the order of the name, where OPSIN follows a hash map. Polymers are refused.

These names are read in another way, or get a doubt, where OPSIN says nothing:

- `oxido` on a nitrogen of a ring makes no second charge when the name gives one at another nitrogen and the rest of the ring can pair.
- Ions that do not cancel, or a metal beside a whole acid, give a doubt. `trizinc diphosphate` is two phosphates, because that fits the metal.
- A cation written with `ium` beside a halide or a sulfonate is a salt, not an acid halide or an ester.
- An acid beside an alcohol or another compound can form an ester, a salt or neither. [These rules](#an-ester-a-salt-or-compounds-side-by-side) say when the name leaves it open.
- The anhydride of a plain amino acid gives a doubt, because the name is also used for the cyclic dipeptide.
- A hydrogen of a ring that neither the name nor a nitrogen decides gives a doubt when the ring is joined. This includes an atom that lost its partner to a group, as C2 of `3-methylthiazole`, but not one beside an oxo group, as in barbituric acid.
- An atom with more bonds than usual that takes a hydrogen gives a doubt when neither `lambda`, a charge nor the table of the group says its valence, as in `thiophen-1-ol` and `3-thiaoct-2-ene`. The first reading of the words is kept.
- When a group splits a ring system, each part with an odd number of waiting atoms gets its own hydrogen, and the choice has to leave pairs. So `benzothiophen-5-one` and `4aH`-like names without their hydrogen are read with a doubt. OPSIN counts the whole system and refuses them.
- An indicated hydrogen on an uncharged oxygen or sulfur of a ring, as in `1H-thiophene`, gives a doubt. OPSIN drops it. With benzo numbers from the other end, as in `4H-4,1-benzoxazine`, the name is refused, because the number or the hydrogen is wrong.
- `chromic dichloride` gives a doubt: it is chromyl chloride from chromic acid, or a chromium(III) salt with a chloride missing.
- A mass that no known atom of the element has is refused, as in `(12S)-ethanethiol`, where a configuration was meant. OPSIN only refuses a mass below the atomic number, and reads `(200C)methane`. A rare mass such as 28S or 10N gives a doubt.
- A bracket that another kind of bracket closes, as in `(ethyl]benzene`, is refused. OPSIN reads the name.
- `l-` or `d-` directly behind a letter is no configuration, because in `2-hydroxyl-malic acid` it is the end of `hydroxyl`. OPSIN writes an L acid. For the same reason `tetral-lactamidyl` is refused, and `tetra-L-lactamidyl` is read.
- A position before a row of rings with an ending of its own is not about the row, also for `1,1'-bi(cyclohexyl)-4-yl`. OPSIN refuses the wrong reading only without the inner bracket.
- Each ring of a row keeps its own double bonds and its indicated hydrogen: `2,2'-bipyrrole` has two NH. OPSIN forgets the hydrogen of the second ring. It refuses this name, and puts a double bond between the rings of `3,3'-biindole`, `5,5'-bitetrazole` and `9,9'-bifluorene`. It also refuses `5,4'-biindol-7'-ylmethanamine`, and reads both with `1H,1'H-` in front. In `biquinolyl` with a further group it finds `quinol`, the diol of benzene.
- Two groups on one full atom of a ring give a doubt, unless `hydro`, an indicated hydrogen or a number written twice explains them, as in `4-trimethylsilyl-1,2,5-tris(tert-butoxycarbonyl)-3,6-diureidosulfosalicylic acid`.
- A number that `hydro` lists at an atom a group has filled is about the one atom left alone, when only one such atom exists. PubChem writes `2,2,6a,6b,9,12a-hexamethyl-1,3,4,5,6,6a,...-tetradecahydropicene`, with 6a twice, and means 12b. With two possible atoms the doubt stays.
- `quinol` with a suffix, as in `quinol-2-one`, comes from quinoline, not from hydroquinone. The number before `hydro` and an acid counts hydrogens, so `dihydromaleate` is maleic acid.
- `1-benzoxepine` says where its heteroatom is. A larger benzo ring without these positions gives a doubt when more than one place is possible.
- A group before a parent in brackets gives a doubt when it may belong to the parent or to the group in front of it.
- One `thio` for an acid with several kinds of oxygen, as in `tartarthioic acid`, gives a doubt.
- `lambda` gives carbon at most 4 bonds and nitrogen at most 5. OPSIN draws any number.
- `peroxy` with a group on a sugar is the group -O-O-R, as elsewhere. OPSIN fails.
- Xanthone and its relatives need no hydrogen at 10, because the oxygen is there.
- The usual place of a left out hydrogen on nitrogen, as in `4-quinolone`, is only for a name that writes no hydrogen. When a written one is not enough, as in `5-oxo-6H-pyrrolo[3,4-b]pyrazine` and `4H-pyridin-4-one`, the name gets a doubt, and the structure shown keeps the aromatic ring whole: the other hydrogen is at 7.
- More hydrogens than `hydro` counts give a doubt, as in `3,3-dimethyldihydrofuran`, which would have four. Not counted are: a `hydro` at an atom that two groups have filled, the one hydrogen that a ring with an odd number of atoms needs, as in `3,4-dihydrochromene`, one beside an oxo group, and the one at the free valence of `trihydrofuran-2-yl`. OPSIN adds the hydrogens without a word.
- The position in front of a group that binds at several atoms, as the 1 of `1-phthaloyl`, is a place on the next group and is never dropped.
- A doubt about the structure ends the search for other words, unless the open charge or free valence is what is in doubt. OPSIN has no doubts, so it has no such rule.
- With `Radicals::Accept`, open ends are allowed only when the whole name is one piece. OPSIN returns a bare radical beside a second compound.

### What package M gives to the others

The package is written: equivalent atoms, centres and priorities in `fragment/symmetry`, the text of an isotope term in `tree/isotopes`, and the terms on given fragments in `stereo`. Priorities are not in `stereo`, as first planned, because the missing spaces and unclear names of package G and the hydrogens of package L ask the same questions, and may not use a later module. Isotopes are in `tree` because suffixes and `assembly` both read them.

`stereo::survey::Survey` has to be made after all fragments are joined and their double bonds are placed, and before the fragments are merged. A caller then uses the terms, takes away the redundant configurations and asks `stereo::output` for those of the `Molecule`.

`stereo::finish` does this for a whole name. It takes the draft that `assembly::join` leaves and gives the `Molecule`. What it expects from the trees:

- one `StereoTerm` for each configuration, with its position in `Node.locants`. A term is used, taken out of the tree, or refused. `Written` terms such as `r-1,t-2`, `Bridge` terms and `Axial` terms are refused, because no rule here places them.
- `Racemic` and `Relative` only where they are about a whole compound. In front of a bracket such as `(2R,3S)`, package F changes the terms inside instead.
- `D`, `L` and `DL` only where the group has no configuration of its own, as in `L-2-phenylglycine`. Package G uses the others.
- isotopes on their atoms already. Packages H and L put them there.

All `(RS)` and `rac` of a name share one racemic group, and all `(R*)` and `rel` one relative group. Each `DL` and each `cis` or `trans` on a ring has a group of its own.

Where we differ from OPSIN on purpose:

- `cis` or `trans` alone on a ring says how two centres relate. OPSIN writes one of the two mirror images as if the name had chosen it. Here the caller gives the group, which should be a new relative one.
- An order that changes with the double bonds an aromatic ring is drawn with is refused. OPSIN takes the drawing it has.
- Isotopes are compared with the atomic weight of the element, so 11C is lower than C. A mass number too near to that weight is refused.
- With two neighbours outside of a ring at an atom, only these two are compared for `cis` and `trans`. OPSIN compares all four, and fails when both ways around the ring are alike.
- `rac` or `rel` for a compound with several open centres, or with none, is left out with a doubt. OPSIN says nothing.
- `D` or `L` that fits more than one centre is refused. OPSIN takes the first one.
- Two branches that are alike so far are read one after the other for the CIP rules, the higher one to its end. OPSIN reads both together, and then puts phenyl before some alkenyl groups.
- A direction of rotation such as `(+)` gives a doubt, because the structure does not say it. So do `xi` and `EZ`, which call a configuration unknown.
- `cis` or `trans` beside `R` or `S` is checked against these centres. OPSIN gives it to another ring without configurations. When it does not say which neighbours it compares, it is left out with a doubt; OPSIN refuses the name.
- `cis` that could be about a double bond, before a word with a ring whose configurations are given, gives a doubt. OPSIN takes the double bond.
- An amino acid without `D` or `L`, and muconic acid without its double bonds, get the usual configuration and a doubt. OPSIN says nothing.

### What package F leaves to others

`components::clean::clean` does all steps of `ComponentGenerator.processParse` on a `Tree`, in the order of OPSIN. No atom is made: rings of chains get a structure as a text, which `notation` draws later. These parts stay as the name writes them, as in OPSIN:

- the terms of fused rings, spiro components, phanes, sugar linkages and isotopes: `WrittenFusion`, `WrittenSpiroLocants`, `WrittenPhaneLocants`, `WrittenLinkage`, `WrittenIsotopes`, and the sets of positions in `WrittenLocantSets`, whose text then has each position in its normal form;
- a multiplied infix with two meanings, as in `ethanedithioic`. The multiplier and the infix stay in the tree, and the suffix holds the infix once. The number of suffixes that the group can take decides, so package H does;
- `r-1,t-2,c-4-`: the term stays, and its positions follow as `Locants`;
- `alpha` and `beta` in front of a sugar are `Locants`. With a number, as in `3beta`, or in a bracket they are a `StereoTerm::Face`.

The rings of `cyclo`, von Baeyer and spiro names are texts on the tree here, and the steps after it use these.

The test `components/clean/corpus.rs` cleans every tree of the 1,466 names. Each name keeps at least one. It does not say that the one that is left is right.

`rac-` or `rel-` in front of a bracket changes the certainty of the terms in it. Alone, or as `(+/-)`, they are a term for the whole compound. The number of the group of centres is still open. `EZ`, `E*` and `EorZ` are `StereoTerm::OpenDoubleBond`.

Where we differ from OPSIN on purpose:

- A ring number is used again once its ring is closed, and a system with more than 99 open rings is refused. OPSIN writes `%100`, which means ring 10 and ring 0.
- `cyclo`, bicycles and spiro systems need a chain without branches, and a spiro system needs equal atoms. OPSIN counts side chains into the ring, and writes carbon for every atom of a spiro system.
- Brackets wait in a list, so their depth takes no stack. A bracket that opens in one word and closes in another is refused.
- An element that Hantzsch-Widman names do not know is refused in a chain of two elements in turn. OPSIN fails there with an error of its own.
- `3a-N`, primes behind a capital letter and superscripts with other elements than nitrogen have one normal form.

### What package G gives to the others

`components::resolve(draft, vocabulary, budget)` is the whole stage: it cleans the tree and then takes the steps of `components/steps.rs`, in the order of `ComponentProcessor.processParse`. `components/place` has the positions, multipliers and brackets, and `components/ring_systems` finds the parts of a name that are one ring system. `components/samples.rs` reads a name up to this stage in a test, and draws the tree in one line.

`FragmentTools` and `AmbiguityChecker` are in `fragment/` and not in `components/place`, because `suffixes`, `replacement` and `assembly` ask the same questions.

Where we differ from OPSIN on purpose:

- Refused: a row of three or more rings without positions, a polymer unit with four or more open ends, and positions in front of a group that the tables do not allow there. OPSIN chooses atoms, or passes over the positions.
- A fusion or a Hantzsch-Widman name without the positions of its heteroatoms is unclear when more than one place is possible, as in `thienopyridine`. OPSIN says nothing for the fusion.
- `naphtho[...:4,5-b'c']` may have a prime behind each letter.
- `2-furfuryl` is furan-2-ylmethyl: the 2 repeats where the ring binds. OPSIN refuses it.
- In `1-imidazolylmethyl` the 1 is about the ring, because one carbon needs no position. Two parts with a 1, as in `1-azido-1-cyclobutylmethanimine`, are on the carbon. OPSIN calls the first name ambiguous and binds the ring at its first free place.
- `4-quinolone` has its hydrogen on nitrogen when the ring has a double bond to oxygen, sulfur or nitrogen outside and only one nitrogen fits. An azole has it on nitrogen too, unless a group makes its ring odd, as in `2-chlorofurazan`. OPSIN puts it on the first carbon that is free. A ring that is odd for another reason, such as `phthaloperine` or `4a-chlorocinnoline`, gets a doubt.
- `dibenzofuran` is clear, because all places for its two equal rings give the same system.
- `113C` is `1-13C`. OPSIN writes an atom of the mass 113.
- A ring in a phane with a double bond or a hydrogen of its own, such as `cyclohex-2-ena`, is refused, and so is a phane without rings. OPSIN passes over such a part, and the double bond goes into the large ring.
- Only a number between the places of a ring and the ring counts the rings. OPSIN also takes one in front of the places.
- A part before `oximino` is on its oxygen, and a position before `sulfanilyl` is where it binds. OPSIN puts both on another atom.
- `capryloxy` gives a doubt, because the name is used for the acids with 8 and with 10 carbon atoms.
- `dihydroselenochromene` has two more hydrogens. OPSIN reads two `hydroseleno` groups on a chromene.
- `1-N'` stays the second nitrogen when the first one has a group. OPSIN counts again.
- Indicated hydrogens and `ide` of porphyrin say which nitrogens have a hydrogen. `porphyrin-21,24-diide` has the other two on opposite nitrogens.
- `4-chloro-3-benzothiophene` gives a doubt: the sulfur would be 1 from the other end of its ring, so nobody knows which way the 4 counts. `4-benzofuran` always gives one, because 4 is a number of the benzene ring.
- `benzo[b][1]benzazepine` and the like give a doubt: by FR-5.4 the nitrogen is 5, but the programs that write this form count in the other direction and call it 11.

### What the core of package J leaves to others

The core is written in `rings/`, before package E, because it needs only fragments: fused systems and their numbers, benzo rings, Hantzsch-Widman rings, rings that share an atom, bridges, rows of equal rings, phanes, and the texts of hydrocarbon families. Each function takes fragments that are already drawn, and the pieces of the name as text or as positions.

Three answers need a decision of the caller:

- `Numbering::Unsure`: the rings are joined, but no rule here gives certain numbers. The system has no labels, so a position in it is refused by itself. The structure alone is right.
- `Positions::Assumed`: the name left out where the rings or the heteroatoms are, and more than one place is possible. `benzofuran` is such a case and is clear by convention, `thienopyridine` is not.
- the unclear labels of a phane, such as `12` for both an atom of the large ring and an atom in the ring at 1. The name is ambiguous when it uses one of them.

The part that walks through the tree is in `components/ring_systems`, by package G. The skeleton of a phane is a text that package F makes from its multiplier, and `components/ring_systems/phanes.rs` puts the rings into it. Package F writes the rings of `cyclo`, von Baeyer and spiro descriptors as texts.

Where we differ from OPSIN on purpose:

- All rings are turned the same way once. OPSIN turns them again for each ring where a drawing begins, and can then walk around some drawings the wrong way.
- OPSIN draws some bonds of a ring with ten or more atoms on the opposite side. Both ways are tried here, and different numbers are `Unsure`.
- Numberings that are equally good have to be the same by symmetry. OPSIN takes the first one. It also labels several atoms inside a system in the order of the text; here only a single one has a label.
- Rings are searched with one more step (`fragment/rings`), because the order of the atoms could give a ring of 18 atoms in benzo[a]coronene.
- `bifuro[2,3-b]pyridine` is read: OPSIN splits the bracket at its comma. Letters of sides that are not in a row, a bond that two components make twice, and two equally long ways between two positions are refused.
- Two bridges with the same highest bridgehead, and the bridges after them, have no numbers. OPSIN keeps the order of the name.
- A lambda valence without a position in a name such as `thiazole` is refused. OPSIN forgets it.
- A fusion that gives an atom more than six bonds is refused at once. A name can ask for hundreds of rings at the same two atoms, and numbering them took a second.

### What the sugars leave to others

Package K is written. Its four entries are `sugars::series::apply` for `D` and `L`, `sugars::stems::settle` for the chain, the ring and alpha or beta, `sugars::linkages::apply` for `(1->4)`, and `sugars::prefixes::apply` for `gluco` and the like.

- The first three are called by package G at the places of `applyDLPrefixes`, `processCarbohydrates` and `processBiochemicalLinkageDescriptors`. The last one is called by `stereo`, after the terms with a position and before those without one, with the centres that no term was used for.
- Package F gives alpha and beta before a sugar as `Part::Locants` with the labels `alpha` and `beta`, as OPSIN does, and not as `StereoTerm::Face`.
- `deoxy`, `anhydro` and `dehydro` are applied in `StructureBuildingMethods`, so package L writes them. An atom that loses its hydroxy group keeps its configuration with `Place::DeoxyHydrogen`.
- `-onic`, `-osonic` and `-uronic acid`, `-itol` and the lactones are suffix rules of package H. The sugars only give `-uronic`, `-itol`, `-yl` and `-oside` their position. `-ulose` in front of a ring, `-osulose`, `-odialdose` and `-aric acid` are finished here, and their suffix is taken out of the tree.

Where we differ from OPSIN on purpose:

- Refused: a ring at a carbon without a carbonyl group, where OPSIN oxidises the carbon; several ketones without positions, where OPSIN takes 2 and 3; alpha or beta when the prefixes behind it are of both series or there is none; alpha or beta of a ring that is counted from the other end, such as `6,2-pyranose`.
- A glycosyl group binds with the carbon that the ring made anomeric, also when the name gives the ends of the ring. OPSIN takes the usual carbon.
- `alpha-DL-` puts the anomeric carbon in the racemic group of the other centres.
- `alpha-neuraminyl` can be read.

The table of OPSIN gives the ring of `neuraminyl` wrong numbers: carbon 3 has none, carbon 4 is called 3 and its oxygen 4. We keep the table as it is, so a position 3 or 4 of `neuraminyl` must be refused or the table corrected before package L uses it.

## The kernel

"Kernel" means the questions about atoms and bonds that are not about names. OPSIN carries its own, and it is small: about 3,000 lines. We need nothing more.

| Need | Java lines | Ours |
| --- | ---: | --- |
| Atoms, bonds, fragments, and moving between them | 1,320 | `fragment` |
| Valence of each element, substitutable hydrogens | 590 | `fragment` |
| Smallest rings, atoms in a ring | 210 | `fragment` |
| Which atoms are equivalent, where a centre can be | 530 | `fragment/symmetry` |
| Priorities of the CIP rules 1 and 2 | 330 | `fragment/symmetry` |

We do not need aromaticity, a canonical SMILES or coordinates. Aromatic rings are alternating bonds, placed at the end. `FragmentTools` (993 lines) looks like a kernel, but most of it is about names: positions, hydrogens that a name mentions, and where the double bonds go.

**CIP rules 3 to 5.** OPSIN has rules 1 and 2 only. A name whose R or S depends on a later rule, such as an `r` or `s` centre, is refused with that reason. Adding them is a separate piece of work of about 1,500 lines, from the published papers of the IUPAC working party. It is not needed for the corpus.

### Libraries

Looked up on 2026-12-22.

| Library | Use | Verdict |
| --- | --- | --- |
| `thiserror` 2.0.21, MIT or Apache-2.0 | Error types | Used |
| `roxmltree` 0.21.3, MIT or Apache-2.0 | Reading the XML tables | Used. It is read only, pure Rust, and has one small dependency. Writing one costs 300 lines and brings nothing. |
| `regex-automata` 0.4.19, MIT or Apache-2.0 | The 25 regular expressions of tokens such as locants | Used, with automata that work out their states when a text needs them (its feature `hybrid`). All states at once take 235 ms and 5 MB. The tables write `\<` for the sign `<`, and this library reads it as the start of a word, so our code replaces it. The two other expressions only look at the neighbour letter, and are written by hand. |
| `regex-automata` for the grammar | Step 2 | Rejected. The grammar gives 232,614 states before it is made smaller, takes 325 ms and 5.9 MB, and a full table takes 92 MB. |
| `inchi` 0.1.4, MIT, first published 2026-06-25 | Comparing structures | Used by the development tool only. Young, and HexaChem already uses it. It holds the InChI library 1.07 of IUPAC, in C. |
| `petgraph` | Graphs of atoms | Rejected. We need five small questions, and the order of atoms has to be ours. |

A SMILES library is not used for the tables. Their texts use additions of OPSIN and the order of the atoms matters, so package C writes a small reader.

## Tables and grammar

`resources/` holds the 48 XML and DTD files of OPSIN, 536 KB. They are compiled into the library as text. We leave out the serialised automata of OPSIN (27 MB unpacked): nobody can review them.

**The grammar is built from `regexes.xml` by our own code, at start.** Each of its 340 named rules becomes a small network once, and a rule that uses another one calls it, as a function does. No rule calls itself, so the depth is fixed. The states that a name needs are worked out while it is read, and kept for the next name.

A trial of this idea, outside the repository, gave:

| Measure | Result |
| --- | --- |
| Size of the network | 340 rules, 1,989 nodes |
| Time to build it | 1.4 ms, optimised build |
| Comparison with the automaton that OPSIN ships | the same language: 39,149 pairs of states and 377,151 steps, no difference |
| Time to work out every state there is | 11.1 s. A name needs very few of them. |

Package B gave the same comparison again with the code of the library, and these measures. They come from an optimised build on one Windows computer, over the 1,466 names of the corpus. Each name was searched once from its start, as it is written, before package D normalises the text and cuts it into words:

| Measure | Target | Result |
| --- | --- | --- |
| Loading every table | 100 ms | 51 to 65 ms, and 60 to 80 ms the first time |
| Memory after loading | 30 MB | 5.4 MB, with a peak of 11 MB |
| Every way to cut one name, nothing known before | 10 ms for half of the names | 1.8 ms for half of them, 12 ms for the slowest |
| The same when the states are known | | 0.015 ms for half of them, 0.4 ms for the slowest |
| States kept after the whole corpus | | about 1,000 states, 4 MB |
| Work that the budget counts | 10,000,000 | 6,000 for half of the names, 177,000 at most |

Package D measured the whole way from a text to its sorted trees, over the same names, with the spelling brought to one form and the name cut into words. Other builds ran on the computer at the same time and loading took about twice as long as above, so the times are upper bounds. The work does not depend on the computer:

| Measure | Result |
| --- | --- |
| Trees of one name, nothing known before | 4.3 ms for half of them, 106 ms for the slowest |
| The same when the states are known | 0.03 ms for half of them, 9.5 ms for the slowest |
| Work that the budget counts | 8,700 for half of the names, 589,000 at most |
| Names of the corpus with a tree | all 1,466 |

The states that are kept have a limit of about 6 MB, and are thrown away after the name that goes over it. Two such caches wait for the next names, for two threads. The answer and the price in the budget are the same with a new cache, and a test compares them. A step costs the size of the state that it reaches, so the budget also limits the time and the memory of a hostile name.

OPSIN reads a name a second time from right to left to say where it fails (`ReverseParseRules`). We do not: it needs a second grammar, and only for a message. The farthest place that the search reached gives the message.

Things to keep in the search of step 2: annotation symbols are tried in ascending order, words of the tables are compared in lower case, the token expressions see the original letters, and the farthest accepted place is kept for the message of a refusal. OPSIN gives up when a word has 129 results and gets another one, or when the words of a name can be combined in more than 128 ways, and so do we.

Three things of the trees that package D writes:

- The nodes `Substituent`, `Root` and `FunctionalTerm` have no letters of their own. The letters are in the tokens that they hold, and in the word.
- A functional term that becomes a group is a `SimpleGroup`. OPSIN keeps the old type for a term that joins a substituent, as in `acetone 4-phenylsemicarbazone`, and no rule asks for it.
- When the only word is a substituent and the caller refuses radicals, the reason is `Refusal::Radical`.

## The public interface

It is in the code already, and it is small: `NameReader::new`, `NameReader::read`, `Options`, and the answer.

- `Reading::Certain`, `Reading::Doubtful` with its doubts, `Reading::Refused` with its reason. There is no function that gives a structure and hides a doubt.
- Doubts are the two warnings of OPSIN, that the name is ambiguous or that a stereo term was left out, and three of our own. `ConfigurationAssumed`: the name does not say a configuration, and the usual one was taken. `ChargeLeft` and `MetalWithoutBonds` are about salts with semicolons.
- `Refusal::Mixture` and `Refusal::InPart` are about them too. The second one has the number and the text of the part, and its own reason.
- `Limits`: 2,048 bytes, 10,000,000 units of work, 4,096 atoms. One budget serves all trees of a name. [The measures](#time-and-limits) behind them are below.
- The reader is `Send` and `Sync`. Reading uses little stack, because nested brackets are walked with a list. `hostile_names_end_on_a_small_stack` reads the texts of `naming-corpus/src/hostile.rs` on threads of 1 MiB.
- `Molecule::free_valences` lists the open ends that `Radicals::Accept` lets through. OPSIN's tests need them.
- `Molecule::to_smiles` writes charges, isotopes and configurations. What SMILES cannot say is an error: a racemic or relative centre, a free valence, or a double bond of unknown configuration between two that have one.
- Before version 1.0 the interface may change with a new minor version.

### An ester, a salt or compounds side by side

In a name with spaces, the words do not always say what an acid does with the compound beside it. OPSIN reads such a name in one way and says nothing. `assembly` notes what the words leave open, in `Draft::open_compounds`. `salts::doubt_compounds` looks at the finished molecule, and gives an `Ambiguous` doubt when nothing in it answers the question.

- An alcohol with an acid, as in `codeine phosphate`: the ester is drawn, and it may be a salt. The alcohol must have a nitrogen that takes a proton, as [decision 0007](decisions/0007-salts-with-semicolons.md) defines it. An aniline and a pyridine have one, an amide and an indole have none. So `4-aminophenol phosphate` gets the doubt, and `4-acetamidophenol sulfate` does not. A cation such as choline gets it too, unless another ion cancels its charge as in `choline acetate chloride`.
- A position such as in `uridine 5'-phosphate` says that the acid is bound. The usual oxygen 5' of a nucleotide does the same for `adenosine phosphate`.
- `quinolin-8-ol hemisulfate` is a salt, because `hemi` and `sesqui` count compounds. OPSIN forgets the word and draws an ester with a whole acid. Trifluoroacetates, picrates and ascorbates form no ester either. OPSIN draws ethers for the last two.
- A carbonate with a proton left, as in `catechol carbonate`, binds one oxygen or two. Water and other neutral compounds do not answer this. A metal or another cation does, because it takes the proton: `sodium ethanol carbonate` is certain.
- Neutral compounds side by side, as in `iodobenzene diacetate`, may be bound to each other. An acid in one word and a base in another one explain them, and so does a hydrohalide. Carnitine and other inner salts count as bases, and picric acid counts as an acid because the tables say so. These words and signs explain the compounds too: `hydrate`, `salt`, `and`, `compound with`, `; ` and a ratio such as `(1:1)`.
- An ester behind a base, as in `tryptamine hydroquinone phosphate`, gets the same doubt, because the phosphate may be that of the amine.
- `disulfate` is one acid or two. Read as one acid, `catechol disulfate` is two compounds side by side, and read as two it is an ester. A reading that leaves nothing side by side is drawn, with the same doubt. No other reading takes the place of the first: `pyridine pentaerythritol acetate` never becomes five molecules of erythritol.
- `diphosphate` and `triphosphate` form an ester as one acid too. When the alcohol has a hydroxy group for each phosphate, as in `hydroquinone diphosphate`, OPSIN's single acid is drawn with a doubt. The hydroxy groups of the whole word count, so `4-hydroxyphenol diphosphate` gets it too. `adenosine diphosphate` is certain, because its oxygen 5' takes the whole acid.

Urea and diphenylamine are no bases in decision 0007. So `urea nitrate` gets the doubt, although it is a known salt.

### Salts with semicolons

`disodium;sulfate` is how PubChem writes a salt. [Decision 0007](decisions/0007-salts-with-semicolons.md) has the rules, and the module `salts` writes them in Rust.

- `salts::split` finds the parts. `; ` with a space keeps the meaning of OPSIN, two compounds side by side, and so does a semicolon in brackets or in a list of positions such as `1,2;4,5-`.
- `NameReader` reads each part like a name, with one budget. `Tree::surroundings` tells the stages that other parts stand beside it. Only three refusals look at it: a multiplier at the start (`disodium`), a lone `hydrate`, and a lone `ferric`.
- `salts::rule::is_salt` is the only place that tells a salt from a mixture.
- `salts::metals` has the charge of a metal whose name gives none, and finds the metals whose bonds are missing.
- `salts::counted` has the words with two meanings, such as `disulfate`.

Of the names that PubChem gives to the 22,555 compounds of our sample, 8,265 have semicolons (a name that several of its styles share counts once for each). None was read before.

| Answer | Names | |
| --- | ---: | ---: |
| The structure of PubChem, certain | 3,602 | 43.6 % |
| The same with a doubt | 1,308 | 15.8 % |
| Refused as a mixture | 2,457 | 29.7 % |
| Refused for another reason, nearly always one part | 269 | 3.3 % |
| Another structure, with a doubt | 575 | 7.0 % |
| Another structure, certain | 54 | 0.7 % |

The last row is 13 compounds. For ten of them, 50 names, PubChem leaves out how often a neutral part is there: `phosphoric acid` beside the amine of compound 6135 stands for two. The three others, 4 names, are parts that OPSIN reads in the same way as we do: `arsinylidenearsinyl`, `naphthionyl` and `carbonyl-phosphinate`.

Left out: `hydron`, which no table has (105 names), a mass before a charge as in `lutetium-177(3+)`, and neutral complexes such as `azane;dichloroplatinum`, which the rule calls mixtures.

### Time and limits

`make measure` gives these numbers. They come from an optimised build on one Windows computer while other builds ran, in the quietest of several runs. The busiest run took about twice as long. The work does not depend on the computer.

| Measure | Half of the names | 99 of 100 | The most |
| --- | ---: | ---: | ---: |
| Loading the tables | 88 ms | | 143 ms |
| A name of the corpus, nothing known before | 0.12 ms | 1.6 ms | 4.1 ms |
| The same when the states of the grammar are known | 0.11 ms | 0.86 ms | 1.8 ms |
| Work | 9,238 | 113,197 | 599,201 |
| Atoms, with those that are thrown away | 15 | 94 | 211 |

The default limits stay at 17 times the work and 19 times the atoms of the largest name. A lower limit on the work would refuse real names first: a peptide of 1,705 atoms needs 8,768,852 units and is read in 0.3 to 0.5 s. The slowest hostile text ends in 0.5 to 0.9 s. The whole measure, with every hostile text, stayed under 40 MB of memory. A program that wants shorter waits gives lower `Limits`.

More than half of the loading goes into reading the 25 expressions of `regexTokens.xml`. Written out they are 110 KB, because a macro such as the one for a position is copied into each place that uses it. Reading each macro once, or making an automaton only when a name needs it, would save most of that. It is not done: the target of 100 ms is met on a quiet computer, a program loads once, and an automaton made later would report a wrong table only then.

## Licence

Recommended: MPL-2.0 for our files, and the MIT notice of OPSIN with every copy ([decision 0002](decisions/0002-licence.md), proposed). Writing again while reading the code is still a derived work: attribute it. The text is in [NOTICE](../NOTICE).

## Tests

- **Corpus.** The 32 families of OPSIN, 1,466 names, are in `crates/naming-corpus/fixtures/`. They are compared as OPSIN does it: InChI with fixed hydrogens, then the layers up to the isotopes. An InChI without its fixed hydrogens cannot tell some tautomers apart, so an equal answer is not a full proof.
- **The comparison itself is tested.** 1,409 of the expected structures go from InChI to `Molecule` and back without a change. The 57 others hold deuterium or tritium, which the `inchi` crate does not always give back. One molecule drawn by hand covers that case.
- **Lists.** 77 texts must be refused, and that test runs now. 39 unclear names must never give a certain structure, and 65 clear ones must. The 26 chalcogen acids are compared atom by atom.
- **Unit tests of OPSIN.** Its Java tests hold many small cases for one step each. The package that writes a step takes the cases of that step along, and names the Java test.
- **A wrong structure is worse than a refusal.** `make test` fails when one structure of the corpus is different, and `RIGHT_STRUCTURES` in `corpus.rs` goes up with each package.
- **More names later.** With OPSIN running on a developer's computer, thousands of names could be compared. It needs a Java machine, so it comes after the first milestone (decision 0005). Results would be stored as fixtures, and the tool would stay out of the library.
- **Every group.** `every_group` in `reader.rs` puts each of the 3,188 groups of the tables into a name. All of them give a structure. The test does not say that it is the right one.
- **Hostile names.** 72 repeated, nested and large texts, up to the longest text allowed, are read on a small stack. `make fuzz` starts from the names of the corpus and the words of the tables, and looks for a panic, a slow text, and an answer that changes when the name is read again. The first runs, 12 minutes and about 42,000 texts, found no panic. Two million changed names of the corpus, read without the fuzzer, gave none either.

## Packages

A package owns its files, and nobody else changes them while it is in progress. Three files are shared: `lib.rs`, `reader.rs` and `scripts/structure/layers.py`. The person who merges changes those. A module that is one file today becomes a folder when its package starts.

| | Package | Owns (in `crates/hexachem-naming/src/`) | Main Java sources | Java | Rust | Needs |
| --- | --- | --- | --- | ---: | ---: | --- |
| A | Shared types | `molecule/`, `locant`, `tree`, `fragment`, `draft`, `budget` | `Fragment`, `Atom`, `FragmentManager`, `ValencyChecker`, `AtomProperties`, `SSSRFinder`, `CycleDetector`, `OpsinTools` | 2,630 | 2,000 | |
| B | Tables and grammar | `vocabulary`, `grammar` | `ResourceManager`, `ResourceGetter`, `OpsinRadixTrie`, `AutomatonInitialiser` | 900 | 1,400 | types of A |
| C | SMILES of the tables | `notation` | `SMILESFragmentBuilder` | 800 | 750 | A |
| D | Text, tokens, words | `text`, `tokens`, `words` | `PreProcessor`, `CASTools`, `Parser`, `ParseRules`, `Tokeniser`, `WordRules`, `ReverseParseRules` | 1,930 | 1,900 | B |
| E | First slice | `components/mod.rs`, `components/{groups,chains}`, `suffixes/mod.rs`, `assembly/mod.rs`, `assembly/{bonds,finish}`, first `stereo` | the parts of the big classes that simple names use | | 1,500 | C, D |
| F | Clean trees | `components/clean/` | `ComponentGenerator` | 2,860 | 2,300 | E |
| G | Positions and brackets | `components/place/` | `ComponentProcessor` (brackets, locants, multipliers, amino acids, missing spaces), `FragmentTools`, `WordRulesOmittedSpaceCorrector`, `AmbiguityChecker` | 4,400 | 3,300 | E |
| H | Suffixes | `suffixes/`, `fragment/{ambiguity,characteristic,substitution}` with G | `SuffixApplier`, `SuffixRules` | 760 | 800 | E |
| I | Replacement | `replacement/` | `FunctionalReplacement` | 940 | 900 | H |
| J | Rings | `rings` | `FusedRingBuilder`, `FusedRingNumberer`, `PhaneAmplifier`, and the bridged, spiro and Hantzsch-Widman parts of `ComponentProcessor` | 3,500 | 2,900 | E |
| K | Sugars | `sugars` | the carbohydrate part of `ComponentProcessor` | 800 | 800 | G |
| L | Joining and word rules | `assembly/` | `StructureBuilder`, `StructureBuildingMethods` | 4,370 | 3,700 | E |
| M | Configurations | `stereo`, `fragment/symmetry`, `tree/isotopes` | `StereochemistryHandler`, `StereoAnalyser`, `CipSequenceRules`, `IsotopeSpecificationParser` | 2,000 | 1,700 | E |
| N | Finish | `reader`, tests, fuzz target | `NameToStructure`, and what is left of the corpus | | 700 | all |

The sum for Rust is about 24,650. `ComponentProcessor` has 4,903 lines and is shared by F, G, J and K. The list below names the package of each of its methods, so that none is forgotten.

### Who takes each method of `ComponentProcessor`

The methods in the order of the Java file. G calls the methods of the others from the list of steps in `components/steps.rs`. All of them are written.

| Package | Methods |
| --- | --- |
| G, steps | `processParse` |
| G, groups | `resolveGroup`, `processXyleneLikeNomenclature`, `locantAreAcceptableForXyleneLikeNomenclatures`, `setFragmentDefaultInAtomIfSpecified`, `setFragmentFunctionalAtomsIfSpecified`, `applyTraditionalAlkaneNumberingIfAppropriate`, `suffixPlacesAcidGroupOnAttachedAtom`, `processChargeAndOxidationNumberSpecification`, `handleGroupIrregularities`, `assignElementSymbolLocants`, `applyLambdaConvention`, `checkRingComponentsWereCombined` |
| G, prefixes that belong to another group | `removeAndMoveToAppropriateGroupIfHydroSubstituent`, `removeAndMoveToAppropriateGroupIfSubtractivePrefix`, `removeAndMoveToAppropriateGroupIfRingBridge`, `containsCyclicAtoms`, `moveSubstituentDetachableHetAtomRepl` |
| G, meaning of positions | `determineLocantMeaning`, `assignOlideLocantPair`, `checkSpecialLocantUses`, `detectMultiplicativeNomenclature`, `matchLocantsToDirectFeatures`, `assignSingleLocantsToAdjacentFeatures`, `checkLocantPresentOnPotentialRoot`, `matchLocantsToIndirectFeatures`, `isLoneSubstituentOnUnsuffixedSymmetricParent`, `findLocantsThatCouldBeIndirectLocants`, `findElementsMissingIndirectLocants`, `assignImplicitLocantsToDiTerminalSuffixes`, `isATerminalSuffix`, `moveErroneouslyPositionedLocantsAndMultipliers`, `assignLocantsToMultipliedRootIfPresent`, `assignLocantsAndMultipliers`, `locantsToDebugString`, `wordLevelLocantsAllowed`, `hasBiochemicalLinkageDescriptor`, `normalisePhenoneLocants` (two) |
| G, multipliers | `processMultipliers`, `handleMultiRadicals`, `unsuitableForFormingChainMultiradical`, `calculateOutAtomsToBeAddedFromInlineSuffixes`, `processWordLevelMultiplierIfApplicable`, `checkForNonConfusedWithNona`, `isMonoFollowedByElement` |
| G, implied brackets | `addImplicitBracketsToAminoAcids`, `implicitlyBracketToPreviousSubstituentIfAppropriate`, `substituentsAreEndToEndAlkyls`, `fragHasLocants`, `isPotentialAlkyl`, `isSimpleAlkyl`, `isSimpleAlkane`, `multipliedPrefixBelongsToMononuclearParent`, `implicitBracketWouldPreventAdditiveBonding`, `implicitBracketWouldPreventConnectionToAmineSuffix`, `determineSubstituentForMultiSubstituentImplicitBracketting`, `locantedEsterImplicitBracketSpecialCase`, `addImplicitBracketsWhenFirstSubstituentHasTwoMultipliers`, `addImplicitBracketsWhenSubstituentHasTwoLocants`, `getLocantsAtStartOfSubstituent`, `locantsAreSingular` |
| G, conjunctive names | `detectConjunctiveSuffixGroups`, `processConjunctiveNomenclature`, `isSubBracketOrRoot` |
| G, D and L of amino acids | `applyDLPrefixes`, `applyDlStereochemistryToAminoAcid`. They act before the fragments are joined, so not in `stereo`, which comes later |
| H, before the rings | `preliminaryProcessSuffixes`, `applyDefaultLocantsToSuffixesIfApplicable`, `processSuffixAppliesTo`, `resolveGroupAddingSuffixes`, `processRemovalOfHydroxyGroupsRules`, `addFunctionalAtomsToHydroxyGroups`, `chargeHydroxyGroups`, `convertHydroxyGroupsToOutAtoms`, `convertHydroxyGroupsToPositiveCharge`, `processSuffixPrefixes` |
| J, Hantzsch-Widman | `addSpecialHwRing`, `processHW` |
| J, the same ring in a row | `processRingAssemblies`, `convertSuperscriptRingAssemblyLocants`, `addSuperscriptLocantsToRingAssembly`, `determineElementsToResolveIntoRingAssembly` |
| J, spiro | `processPolyCyclicSpiroNomenclature`, `processNonIdenticalPolyCyclicSpiro`, `processOldMethodPolyCyclicSpiro`, `processSpiroBiOrTer`, `processDispiroter`, `determineFeaturesToResolveInSingleComponentSpiro`, `resolveFeaturesOntoGroup` |
| J, bridges | `processFusedRingBridges` (two), `getLocantNumber`, `getHighestNumericLocant` |
| K | `applyDlStereochemistryToCarbohydrate`, `applyDlStereochemistryToCarbohydrateConfigurationalPrefix`, `processBiochemicalLinkageDescriptors`, `checkAndApplyFirstLocantOfBiochemicalLinkage`, `processCarbohydrates`, `applyUnspecifiedRingSizeCyclisationIfPresent`, `processUloseSuffix`, `cycliseCarbohydrateAndApplyAlphaBetaStereo`, `applyAlphaBetaStereoToCyclisedCarbohydrate`, `processAldoseDiSuffix`, `getAnomericReferenceAtom`, `applyAnomerStereochemistryIfPresent`, `getDeterministicAtomRefs4ForReferenceAtom`, `getDeterministicAtomRefs4ForAnomericAtom` |
| nobody | `applyHomologyGroupLabelsIfSpecified`: homology groups are left out |

M has none of them: its terms are used after the fragments are joined.

What each package delivers, and how it is proved:

- **A.** Types that the others only read or call: a `Part` for every kind of token, the arena operations, the valence table, rings. Proof: unit tests with small molecules, and a full walk of a tree with 10,000 nested brackets on a small stack.
- **B.** `Vocabulary::load` and a grammar that says which symbols may follow. Proof: every table loads, the counts of tokens equal those of the XML, and a list of accepted and refused token rows taken from OPSIN's tests. Speed and memory as above.
- **C.** `notation::draw::fragment`, which adds the fragment of a table text to the workshop with its labels. Proof: every SMILES of the tables is read, and its valences are right.
- **D.** Trees from a text. Proof: OPSIN's tests of the parser and of the word rules, and a tree for every name of the corpus. This is the first number of the project that covers all 1,466 names.
- **E.** The first milestone, below.
- **F to M.** The families of the next table turn green.
- **N.** The lists of ambiguous and clear names, the fuzz target, the limits measured again, the interface as HexaChem needs it.

### First milestone: a thin slice

One person writes E through all the stages, for unbranched alkanes, simple substituents, positions, multipliers, and the suffixes `-ol`, `-one`, `-al`, `-amine` and `-oic acid`. Everything else was refused as "not written yet" at that time.

It was done when a new file `fixtures/names/firstSlice.txt` of about 60 names was all equal, with a source for each structure, and no name of the corpus was different. Examples: `methane`, `2-methylpropane`, `2,2-dimethylbutane`, `propan-2-ol`, `pentan-2-one`, `butane-1,4-diamine`, `2-chloroethanoic acid`.

It shows whether the shared types are right, so A's types may still change here. After it they change only by agreement of everybody.

### Order

1. A, then B. C can start when the types of A are merged.
2. D, while C ends.
3. E, alone.
4. F, G, H, J and L or M at the same time: five people, five folders.
5. I after H, K after G, and the one of L and M that is left.
6. N.

### Families of the corpus, in the order they should turn green

| When | Families | Names |
| --- | --- | ---: |
| F, G, H, L | implicitBracketting, detachablePrefixes, lettercasing, superfluousSpaces, omittedSpaces, indirectLocants, multiplicativeNomenclature, conjunctiveNomenclature, additiveNomenclature, epoxyLike, alcoholEsters, functionalClasses, acetals, cyclicSuffixes, greekLactones | 318 |
| L | ions, chargeBalancing, radicals, inorganics, organometallics | 78 |
| I | functionalReplacement | 90 |
| J | hwRings, fusedRings, spiro, phanes, flavonoids | 489 |
| M | stereochemistry, aminoAcids, isotopes, fragranceNames | 172 |
| K | carbohydrates | 216 |
| N | miscellany | 103 |

A family is a target, not a border: many names need several packages, so a few turn green later than their row.

## Risks

1. **The order of steps hides rules.** A step may work only because an earlier one left something behind. Answer: keep OPSIN's order first, and change it only with the corpus green.
2. **The big classes do not cut cleanly.** `ComponentProcessor` mixes seven subjects. Answer: the list of its methods before the packages start, and one owner for each.
3. **Names that OPSIN reads wrong.** We would copy the mistake. Answer: a corrected name goes in our own fixtures with its source, and we tell OPSIN.
4. **The corpus is small.** 1,466 names do not cover what chemists type. Answer: the comparison with OPSIN, and names from public databases with their licence checked.
5. **Speed of the grammar.** Measured in package B, and far below the target.
6. **A long name with many meanings.** Work grows quickly. Answer: the budget, the hostile names, and a fuzz target.
7. **Copied text.** Somebody may paste a table of the IUPAC books. Answer: the rule in [CONTRIBUTING.md](../CONTRIBUTING.md#where-the-chemistry-comes-from), and a reviewer who asks for the source.

## Questions for the owner

Decision [0005](decisions/0005-answers-for-the-first-packages.md) answers the questions on the two libraries, on doubtful names and on running OPSIN. Two are open:

1. **Licence.** MPL-2.0 as proposed, or MIT so that OPSIN can take code back? It is easy to change today and hard after the first outside contribution.
2. **CIP rules 3 to 5.** Refuse these names in version 1, as proposed, or write the rules first? The advice is to refuse.
