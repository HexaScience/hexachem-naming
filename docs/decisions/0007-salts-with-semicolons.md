# 0007 · Salts written with semicolons are read as written, and mixtures are refused

- Date: 2026-12-22
- Status: accepted
- Decided by: @electrosenpai, with the chemists of the project

## Context

PubChem writes a compound of several parts with semicolons: `disodium;sulfate`. OPSIN has no rule for this, and the library refused all 8,265 such names in our sample of PubChem. Such a name can also be a mixture, can leave out an ion, and hides the bonds of a metal complex. Four questions went to the owner, who answered them with the chemists.

| Question | Answer |
| --- | --- |
| Read every name with semicolons, or only salts? | Only salts. A mixture of neutral compounds such as `ethane;toluene` stays refused. |
| What if the charges do not cancel? | Give the structure with a doubt that says so. Never add or multiply a part. |
| Is `amine;hydrochloride` an ammonium chloride? | No. The neutral amine and HCl stand side by side, as written. No proton is moved. |
| What about a metal complex such as `azane;platinum(2+);dichloride`? | The parts without a bond to the metal, with a doubt that says so. |

## Decision

The four answers in the table are accepted. The rest of this section says how they are carried out. It was written with the code by an assistant (Claude Code, `claude-opus-5-6`), the owner has not confirmed it yet, and it may change without a new decision.

**Parts.** A semicolon outside brackets separates two parts. Each part is read like a name of its own, and one budget serves them all. An empty or refused part refuses the name, and the refusal gives its number and its text. The doubts of the parts are kept. Two kinds of semicolon keep their older meaning: one in brackets or in a list of positions such as `1,2;4,5-`, and `; ` with a space when the name has no other kind. The last one is OPSIN's way to write two compounds, so `ethane; toluene` is still read.

**A salt** has at least one of these. Everything else is a mixture and is refused.

1. A part holds an ion: a compound whose charges do not cancel. An ion with both charges, such as a betaine, does not count.
2. A part is `hydrochloride` or another hydrohalide, with or without a multiplier, and another part is not.
3. A part has a neutral acid, and another part has a basic nitrogen. An acid is a hydrogen halide, or OH or SH on an atom with a double bond to oxygen, sulfur or selenium. A basic nitrogen is the one of ammonia, an amine, an imine, a pyridine or a guanidine. That of an amide, a nitrile or a pyrrole is not, and neither is one between two unsaturated carbons.

Water is none of these, so `hydrate` is read only beside parts that form a salt without it. The function `is_salt` in `salts/rule.rs` is the whole rule.

**Numbers.** `tripotassium`, `dichloride`, `dihydrochloride` and `bis(iron(3+))` give that many. Nothing else is multiplied. `disulfate` and `diazanium` are also names of one larger ion. They mean two ions, unless only the larger ion makes the charges cancel. `salts/counted.rs` lists these words.

**Metals without a written charge.** Alkali and alkaline earth metals get their usual charge. Silver, zinc, cadmium, copper, aluminium, gallium, indium and bismuth get theirs only when all charges cancel then. Every other metal stays neutral, because PubChem writes `iron(2+)` when it means the ion. `sodium(0)` stays neutral too.

**Doubts.** Both may be there together.

- `ChargeLeft` gives the sum of the charges when it is not zero.
- `MetalWithoutBonds` gives the metals that stand beside a part with a lone pair, a negative charge or a double bond. It is not given for alkali and alkaline earth metals, except beside a carbanion as in `magnesium;carbanide;bromide`, nor for a metal inside an anion, nor for ammonium.

## Rejected

- Reading every name: `ethane;toluene` is a list of compounds and not one structure.
- Moving the proton in `amine;hydrochloride`: the name does not say it.
- Adding ions until the charges cancel: the number of ions is what the name leaves open.
- Refusing metal complexes: the parts are useful when the doubt is shown.

## Consequences

Of the 8,265 names, 4,910 give the structure of PubChem, 1,308 of them with a doubt. 2,457 are refused as mixtures. Neutral complexes such as `azane;dichloroplatinum` are among these.

54 names give another structure without a doubt. In 50 of them PubChem leaves out how often a neutral part is there: its `phosphoric acid` beside an amine can stand for two. The name cannot show this, so the structure has one. [The plan](../PLAN.md#salts-with-semicolons) has the numbers.

Simple salts of zinc, copper or iron get the doubt about bonds as well, although many are drawn as ions.

## Revisit when

Chemists find that the doubt about bonds appears too often for simple salts, or miss the neutral complexes.
