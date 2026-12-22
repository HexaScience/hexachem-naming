//! Words, and how they go together.

use super::table_enum::table_enum;

/// Words that belong together, such as the two of an ester.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct WordGroup {
    pub(crate) rule: WordRule,
    /// How many times the compound is there, when the name gives a ratio such as `(1:2)`.
    pub(crate) amount: Option<u16>,
}

/// One word.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Word {
    pub(crate) kind: WordKind,
    /// Whether the word `salt` follows, so that the charges of the whole name have to cancel.
    pub(crate) is_salt: bool,
}

table_enum! {
    /// What a word can be.
    WordKind {
        /// It names a compound, such as `benzene`.
        Full = "full",
        /// It names a part of a compound, such as `ethyl`.
        Substituent = "substituent",
        /// It names a class or a function, such as `ether`.
        FunctionalTerm = "functionalTerm",
        /// It names a repeated unit, such as `poly(styrene)`.
        Polymer = "polymer",
    }
}

table_enum! {
    /// The rules that say how words go together.
    WordRule {
        /// `ethanal dimethyl acetal`
        Acetal = "acetal",
        /// `carbon tetrachloride`
        AdditionCompound = "additionCompound",
        /// `acetyl chloride`
        AcidHalide = "acidHalideOrPseudoHalide",
        /// `acetic acid hydrazide`
        AcidReplacingGroup = "acidReplacingFunctionalGroup",
        /// Two acids joined by one diamine.
        AmineDiConjunctiveSuffix = "amineDiConjunctiveSuffix",
        /// `acetic anhydride`
        Anhydride = "anhydride",
        /// `acetone oxime`
        CarbonylDerivative = "carbonylDerivative",
        /// `cyclo(alanylglycyl)`
        CyclicPeptide = "cyclicPeptide",
        /// `diethyl ether`
        DivalentGroup = "divalentFunctionalGroup",
        /// `ethyl ethanoate`
        Ester = "ester",
        /// `acetic acid ethyl ester`
        FunctionalClassEster = "functionalClassEster",
        /// `cyanide` on its own.
        FunctionalGroupAsGroup = "functionGroupAsGroup",
        /// `ethylene glycol`
        Glycol = "glycol",
        /// `ethylene glycol dimethyl ether`
        GlycolEther = "glycolEther",
        /// `ethyl alcohol`
        MonovalentGroup = "monovalentFunctionalGroup",
        /// `ethylene diacetate`
        MultiEster = "multiEster",
        /// `pyridine oxide`
        Oxide = "oxide",
        /// `poly(ethylene)`
        Polymer = "polymer",
        /// `ethanol acetate`
        PotentialAlcoholEster = "potentialAlcoholEster",
        /// One word that needs no other. No table names it.
        Simple = "simple",
        /// A radical on its own. No table names it.
        Substituent = "substituent",
    }
}
