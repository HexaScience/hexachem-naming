//! What the words of functional class names say, such as `oxime` or `acetal`.

use super::groups::{Labels, Notation};
use super::table_enum::table_enum;
use crate::molecule::Element;

/// A word that names a class of compounds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum FunctionalClass {
    /// `acetal`, `thioacetal` and the like: the two atoms that replace the oxygen of the carbonyl.
    Acetal([Element; 2]),
    /// `glycol`, or the halogen of `chlorohydrin`: what the second carbon carries.
    Glycol(Notation),
    /// `ester`
    Ester,
    /// `salt`
    Salt,
}

/// A word that names a group, such as `oxime` or `chloride`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FunctionalGroup {
    pub(crate) kind: FunctionalGroupKind,
    pub(crate) structure: Notation,
    pub(crate) labels: Labels,
}

table_enum! {
    /// What a [`FunctionalGroup`] does to the words before it. The text is the type of the token,
    /// or its subtype when the type is `functionalClass`.
    FunctionalGroupKind {
        /// It takes the place of an acid, as `hydrazide` does.
        AcidReplacing = "acidReplacingFunctionalGroup",
        /// It joins two groups, as `ether` does.
        Divalent = "diValentGroup",
        /// It binds one group, as `chloride` does.
        Monovalent = "monoValentGroup",
        /// It binds one group and can also stand alone, as `cyanide` does.
        MonovalentStandalone = "monoValentStandaloneGroup",
        /// `anhydride`
        Anhydride = "anhydride",
        /// It takes the place of the oxygen of a carbonyl, as `oxime` does.
        CarbonylReplacement = "carbonylReplacement",
        /// `oxide`, `sulfide` and the like.
        Chalcogenide = "chalcogenide",
    }
}

table_enum! {
    /// A word before brackets that says how the units inside are joined.
    Modifier {
        /// `cyclo(alanylglycyl)`
        Cyclo = "cyclo",
        /// `oligo(ethylene glycol)`
        Oligo = "oligo",
        /// `poly(styrene)`
        Poly = "poly",
    }
}
