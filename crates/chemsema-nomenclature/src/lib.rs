//! Domain boundary for the ChemSema bilingual nomenclature research project.
//!
//! The executable English slice names neutral connected C1-C20 acyclic hydrocarbons, simple
//! monocycles, saturated two-bridgehead von Baeyer bicyclic hydrocarbons, and an explicitly bounded
//! unbranched oxygen-functional slice from ChemicalGraphV1. Other chemistry remains unsupported.

pub mod engine;
pub mod english;
pub mod graph;
pub mod graph_v2;
pub mod rules;
pub mod smiles;

pub use engine::EnglishIupac2013Engine;
pub use graph::ChemicalGraphV1;

/// Current maturity of this crate.
pub const PROJECT_STATUS: &str = "english-hydrocarbon-oxygen-halogen-bidirectional-slices";

/// Language requested from the future naming engine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NamingLanguage {
    English,
    Chinese,
}

/// The intended class of a generated name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NameKind {
    /// A preferred name only when the selected rule set defines and supports it.
    Preferred,
    /// A systematic name without claiming preferred-name status.
    Systematic,
    /// A formally retained name recognized by the selected rule set.
    Retained,
}

/// Stable identity of a versioned nomenclature rule set.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RuleSetId {
    pub authority: &'static str,
    pub edition: &'static str,
    pub language: NamingLanguage,
}

impl RuleSetId {
    pub const IUPAC_BLUE_BOOK_2013_EN: Self = Self {
        authority: "IUPAC Blue Book",
        edition: "2013 + recorded web corrections",
        language: NamingLanguage::English,
    };

    pub const CCS_ORGANIC_2017_ZH: Self = Self {
        authority: "Chinese Chemical Society",
        edition: "Organic Nomenclature Rules 2017",
        language: NamingLanguage::Chinese,
    };
}

/// Request accepted by the first public API.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmilesNamingRequest {
    pub smiles: String,
    pub language: NamingLanguage,
    pub kind: NameKind,
}

/// Why the current engine could not produce a supported final name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NamingFailure {
    InvalidInput { message: String },
    Unsupported { feature: String, rule_area: String },
    Ambiguous { message: String },
}

/// One source-backed decision in the future naming trace.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RuleDecision {
    pub rule_id: String,
    pub source_section: String,
    pub summary: String,
}

/// Structured output; a name without its rule set and trace is intentionally not the API.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NamingResult {
    pub name: String,
    pub language: NamingLanguage,
    pub kind: NameKind,
    pub rule_set: RuleSetId,
    pub decisions: Vec<RuleDecision>,
    pub warnings: Vec<String>,
}

/// Interface to be implemented after the graph and rule schemas are researched.
pub trait NomenclatureEngine {
    fn name_smiles(&self, request: &SmilesNamingRequest) -> Result<NamingResult, NamingFailure>;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normative_rule_sets_are_language_specific() {
        assert_eq!(
            RuleSetId::IUPAC_BLUE_BOOK_2013_EN.language,
            NamingLanguage::English
        );
        assert_eq!(
            RuleSetId::CCS_ORGANIC_2017_ZH.language,
            NamingLanguage::Chinese
        );
    }

    #[test]
    fn project_status_names_the_first_executable_slice() {
        assert_eq!(
            PROJECT_STATUS,
            "english-hydrocarbon-oxygen-halogen-bidirectional-slices"
        );
    }

    #[test]
    fn normative_rule_sets_have_distinct_identities() {
        assert_ne!(
            RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            RuleSetId::CCS_ORGANIC_2017_ZH
        );
    }
}
