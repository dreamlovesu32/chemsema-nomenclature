//! Domain boundary for the ChemSema bilingual nomenclature research project.
//!
//! The executable English slice names neutral connected acyclic hydrocarbons in the current
//! bounded parent-hydride and substituent domains, simple
//! monocycles, saturated two-bridgehead von Baeyer bicyclic hydrocarbons, and an explicitly bounded
//! unbranched oxygen-functional slice from ChemicalGraphV1. Other chemistry remains unsupported.

pub mod classifier;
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
        edition: "2013 V3 + blue-book-2013-v3-corrections-2026-07-20",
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

/// Options for graph-first structure-to-name conversion.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NamingOptions {
    pub language: NamingLanguage,
    pub kind: NameKind,
}

/// Explicit input for name-to-structure conversion.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameInput {
    pub name: String,
    pub language: NamingLanguage,
    /// When present, parsing also verifies that the canonical result has this name category.
    pub kind: Option<NameKind>,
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

/// Successful semantic name parsing. The graph, rather than a generated SMILES string, is the
/// stable inverse result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub language: NamingLanguage,
    pub kind: NameKind,
    pub rule_set: RuleSetId,
    pub decisions: Vec<RuleDecision>,
    pub warnings: Vec<String>,
}

/// Graph-first bidirectional naming interface. Implementations must reject uncovered chemistry
/// explicitly and must not use serialization or atom-storage order as a naming decision.
pub trait NomenclatureEngine {
    fn name_graph(
        &self,
        graph: &ChemicalGraphV1,
        options: &NamingOptions,
    ) -> Result<NamingResult, NamingFailure>;

    fn parse_name(&self, input: &NameInput) -> Result<NameParseResult, NamingFailure>;

    fn name_smiles(&self, request: &SmilesNamingRequest) -> Result<NamingResult, NamingFailure> {
        let graph = smiles::parse_smiles(&request.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        self.name_graph(
            &graph,
            &NamingOptions {
                language: request.language,
                kind: request.kind,
            },
        )
    }
}

/// Stable graph-first convenience API.
pub fn structure_to_name(
    graph: &ChemicalGraphV1,
    options: &NamingOptions,
) -> Result<NamingResult, NamingFailure> {
    EnglishIupac2013Engine.name_graph(graph, options)
}

/// Stable name-to-graph convenience API.
pub fn name_to_structure(input: &NameInput) -> Result<NameParseResult, NamingFailure> {
    EnglishIupac2013Engine.parse_name(input)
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
