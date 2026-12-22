//! The files of `resources/`, and the reading of their rows.

use std::fmt::Display;

use roxmltree::{Document, Node, ParsingOptions};

use crate::reading::LoadError;

/// The rules that say which tokens follow each other.
pub(super) const GRAMMAR: &str = "regexes.xml";
/// The tokens that are given by an expression, such as positions.
pub(super) const EXPRESSIONS: &str = "regexTokens.xml";
/// The list of the files with words.
pub(super) const INDEX: &str = "index.xml";
pub(super) const SUFFIX_USES: &str = "suffixApplicability.xml";
pub(super) const SUFFIX_RULES: &str = "suffixRules.xml";
pub(super) const WORD_RULES: &str = "wordRules.xml";

macro_rules! files {
    ($($name:literal,)+) => {
        [$(($name, include_str!(concat!("../../resources/", $name))),)+]
    };
}

/// The XML files of `resources/` with their text. The DTD files are for people only, and OPSIN does
/// not read `germanTokens.xml` either: no list names it.
pub(super) const FILES: [(&str, &str); 40] = files![
    "alkanes.xml",
    "aminoAcids.xml",
    "arylGroups.xml",
    "arylSubstituents.xml",
    "atomHydrides.xml",
    "carbohydrateSuffixes.xml",
    "carbohydrates.xml",
    "carboxylicAcids.xml",
    "chargeAndOxidationNumberSpecifiers.xml",
    "cyclicUnsaturableHydrocarbon.xml",
    "elementaryAtoms.xml",
    "functionalTerms.xml",
    "fusionComponents.xml",
    "groupStemsAllowingAllSuffixes.xml",
    "groupStemsAllowingInlineSuffixes.xml",
    "heteroAtoms.xml",
    "hwHeteroAtoms.xml",
    "hwSuffixes.xml",
    "index.xml",
    "infixes.xml",
    "inlineChargeSuffixes.xml",
    "inlineSuffixes.xml",
    "miscTokens.xml",
    "multiRadicalSubstituents.xml",
    "multipliers.xml",
    "naturalProducts.xml",
    "nonCarboxylicAcids.xml",
    "phanes.xml",
    "regexTokens.xml",
    "regexes.xml",
    "simpleCyclicGroups.xml",
    "simpleGroups.xml",
    "simpleSubstituents.xml",
    "substituents.xml",
    "suffixApplicability.xml",
    "suffixPrefix.xml",
    "suffixRules.xml",
    "suffixes.xml",
    "unsaturators.xml",
    "wordRules.xml",
];

/// Says what is wrong with a table.
pub(super) fn wrong(table: &'static str, reason: impl Display) -> LoadError {
    LoadError::Table {
        table,
        reason: reason.to_string(),
    }
}

/// A file of `resources/` that is read.
#[derive(Debug)]
pub(super) struct Table {
    name: &'static str,
    document: Document<'static>,
}

impl Table {
    pub(super) fn open(name: &str) -> Result<Self, LoadError> {
        let (name, text) = FILES
            .into_iter()
            .find(|(file, _)| *file == name)
            .ok_or_else(|| wrong(INDEX, format!("there is no file {name}")))?;
        Self::read(name, text)
    }

    /// Reads a text as the table `name`.
    pub(super) fn read(name: &'static str, text: &'static str) -> Result<Self, LoadError> {
        // The files name their DTD, which the reader does not open.
        let options = ParsingOptions {
            allow_dtd: true,
            ..ParsingOptions::default()
        };
        let document =
            Document::parse_with_options(text, options).map_err(|error| wrong(name, error))?;
        Ok(Self { name, document })
    }

    pub(super) const fn name(&self) -> &'static str {
        self.name
    }

    /// The element that holds all the others.
    pub(super) fn root(&self) -> Row<'_> {
        Row {
            table: self.name,
            node: self.document.root_element(),
        }
    }
}

/// An element of a table, with its attributes as columns.
#[derive(Debug, Clone, Copy)]
pub(super) struct Row<'table> {
    table: &'static str,
    node: Node<'table, 'static>,
}

impl<'table> Row<'table> {
    /// The name of the element.
    pub(super) fn kind(&self) -> &'table str {
        self.node.tag_name().name()
    }

    /// The elements inside this one, in the order of the file.
    pub(super) fn rows(&self) -> impl Iterator<Item = Self> + use<'table> {
        let table = self.table;
        let nodes = self.node.children().filter(Node::is_element);
        nodes.map(move |node| Self { table, node })
    }

    /// The text between the start and the end of the element.
    pub(super) fn text(&self) -> &'table str {
        self.node.text().unwrap_or_default()
    }

    pub(super) fn column(&self, name: &str) -> Option<&'table str> {
        self.node.attribute(name)
    }

    /// The value of a column that every row of this kind has.
    pub(super) fn needed(&self, name: &str) -> Result<&'table str, LoadError> {
        self.column(name)
            .ok_or_else(|| self.wrong(format_args!("no column {name}")))
    }

    /// The value of a column as a type. `None` when the row does not have the column.
    pub(super) fn typed<T>(
        &self,
        name: &str,
        read: impl FnOnce(&str) -> Option<T>,
    ) -> Result<Option<T>, LoadError> {
        let Some(text) = self.column(name) else {
            return Ok(None);
        };
        let value = read(text)
            .ok_or_else(|| self.wrong(format_args!("\"{text}\" does not fit the column {name}")))?;
        Ok(Some(value))
    }

    /// The value of a column that every row of this kind has, as a type.
    pub(super) fn needed_typed<T>(
        &self,
        name: &str,
        read: impl FnOnce(&str) -> Option<T>,
    ) -> Result<T, LoadError> {
        self.needed(name)?;
        self.typed(name, read)?
            .ok_or_else(|| self.wrong(format_args!("no column {name}")))
    }

    /// Whether a column says `yes`. The files leave the column out for a no.
    pub(super) fn yes(&self, name: &str) -> Result<bool, LoadError> {
        let yes = self.typed(name, |text| (text == "yes").then_some(true))?;
        Ok(yes.unwrap_or(false))
    }

    /// Refuses a column that this library does not know, so that a newer table cannot say
    /// something that nobody reads.
    pub(super) fn only(&self, columns: &[&str]) -> Result<(), LoadError> {
        let mut unknown = self.node.attributes().map(|column| column.name());
        unknown
            .find(|name| !columns.contains(name))
            .map_or(Ok(()), |name| {
                Err(self.wrong(format_args!("unknown column {name}")))
            })
    }

    /// Says what is wrong with this row.
    pub(super) fn wrong(&self, reason: impl Display) -> LoadError {
        let row = ["name", "value", "symbol"]
            .into_iter()
            .find_map(|name| self.column(name))
            .unwrap_or_default();
        let place = format!("{} {row} {}", self.kind(), self.text().trim());
        wrong(self.table, format!("{}: {reason}", place.trim_end()))
    }
}
