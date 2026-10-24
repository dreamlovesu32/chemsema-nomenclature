//! Domain boundary for the ChemSema bilingual nomenclature research project.
//!
//! The executable English slice names neutral connected acyclic hydrocarbons in the current
//! bounded parent-hydride and substituent domains, simple
//! monocycles, saturated two-bridgehead von Baeyer bicyclic hydrocarbons, and an explicitly bounded
//! unbranched oxygen-functional slice from ChemicalGraphV1. Other chemistry remains unsupported.

pub mod chemistry;
pub mod classifier;
pub mod engine;
pub mod engine_v2;
pub mod english;
mod family;
pub mod graph;
pub mod graph_v2;
pub mod name_analysis;
pub mod rules;
pub mod smiles;

pub use engine::EnglishIupac2013Engine;
pub use engine_v2::EnglishIupac2013GraphV2Engine;
pub use graph::ChemicalGraphV1;
pub use graph_v2::ChemicalGraphV2;
pub use name_analysis::{
    NameAnalysisOptions, NameAnalysisResult, NameAnalysisResultV2, NameProperties, analyze_name,
    analyze_name_v2,
};

/// Current maturity of this crate.
pub const PROJECT_STATUS: &str = "english-hydrocarbon-oxygen-halogen-bidirectional-slices";

/// Language requested from the future naming engine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NamingLanguage {
    English,
    Chinese,
}

/// Caller request policy and legacy route category. Use the result's
/// `iupac_designation()` for the independent preferred/retained properties.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NameKind {
    /// A preferred name only when the selected rule set defines and supports it.
    Preferred,
    /// A name permitted in general IUPAC use, including PINs, retained and
    /// preselected names. This compatibility request does not relabel the result.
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
    /// When present, parsing verifies eligibility for this request policy.
    /// Retained identity and preferred/preselected status are result properties.
    pub kind: Option<NameKind>,
}

/// P-70.1/P-29.1.1: molecular radicals and attachment groups can share a
/// spelling while describing different graphs. This policy is independent of PIN status.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NameInterpretationContext {
    Molecular,
    Substituent,
    /// Require a unique supported interpretation across semantic roles.
    #[default]
    Unspecified,
    /// Existing API compatibility; selected attachment interpretations carry a warning.
    Legacy,
}

/// Why the current engine could not produce a supported final name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum NamingFailure {
    InvalidInput {
        message: String,
    },
    Unsupported {
        feature: String,
        rule_area: String,
    },
    Ambiguous {
        message: String,
    },
    /// A recognized construction has unresolved rule, source or candidate competition.
    Unresolved {
        message: String,
        rule_area: String,
        causes: Vec<NamingFailure>,
    },
    /// An explicit implementation budget was reached; this is not chemical invalidity.
    ResourceLimit {
        resource: String,
        limit: usize,
        actual: usize,
        rule_area: String,
    },
    /// An owning implementation violated a promised internal invariant.
    Internal {
        message: String,
    },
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

impl NamingResult {
    /// Positive retained-name evidence. `None` includes names whose retained
    /// identity has not yet been classified; it does not assert non-retention.
    pub fn is_retained_name(&self) -> Option<bool> {
        self.iupac_designation().and_then(|_| {
            english::general::public_name_is_retained(&self.name, self.kind).then_some(true)
        })
    }
    /// IUPAC result properties, independent of the request's legacy category.
    /// CCS results require their own authority-specific classification.
    pub fn iupac_designation(&self) -> Option<english::general::NameDesignation> {
        (self.language == NamingLanguage::English
            && self.rule_set == RuleSetId::IUPAC_BLUE_BOOK_2013_EN)
            .then(|| english::general::qualified_public_name_designation(&self.name, self.kind))
            .flatten()
    }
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

impl NameParseResult {
    /// Positive retained-name evidence for the canonical spelling; unknown
    /// lexical retention remains `None` rather than a guessed `false`.
    pub fn is_retained_name(&self) -> Option<bool> {
        self.iupac_designation().and_then(|_| {
            english::general::public_name_is_retained(&self.canonical_name, self.kind)
                .then_some(true)
        })
    }
    /// Designation of the returned canonical name, rather than an inference
    /// that every successfully parsed input spelling was preferred.
    pub fn iupac_designation(&self) -> Option<english::general::NameDesignation> {
        (self.language == NamingLanguage::English
            && self.rule_set == RuleSetId::IUPAC_BLUE_BOOK_2013_EN)
            .then(|| {
                english::general::qualified_public_name_designation(&self.canonical_name, self.kind)
            })
            .flatten()
    }
}

/// Successful semantic parsing into the graph contract that can preserve
/// multicentre coordination, hapticity, and bridging interactions.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub language: NamingLanguage,
    pub kind: NameKind,
    pub rule_set: RuleSetId,
    pub decisions: Vec<RuleDecision>,
    pub warnings: Vec<String>,
}

impl NameParseResultV2 {
    pub fn is_retained_name(&self) -> Option<bool> {
        self.iupac_designation().and_then(|_| {
            english::general::public_name_is_retained(&self.canonical_name, self.kind)
                .then_some(true)
        })
    }
    pub fn iupac_designation(&self) -> Option<english::general::NameDesignation> {
        (self.language == NamingLanguage::English
            && self.rule_set == RuleSetId::IUPAC_BLUE_BOOK_2013_EN)
            .then(|| {
                english::general::qualified_public_name_designation(&self.canonical_name, self.kind)
            })
            .flatten()
    }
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

/// Graph-first interface for chemistry that cannot be represented by pairwise
/// bonds alone.  P-69 uses this contract for eta, kappa, mu, ocene, and related
/// organometallic structures; interaction-free V2 graphs retain the complete
/// V1 naming surface through a lossless fallback.
pub trait NomenclatureEngineV2 {
    fn name_graph_v2(
        &self,
        graph: &ChemicalGraphV2,
        options: &NamingOptions,
    ) -> Result<NamingResult, NamingFailure>;

    fn parse_name_v2(&self, input: &NameInput) -> Result<NameParseResultV2, NamingFailure>;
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

pub fn name_to_structure_with_context(
    input: &NameInput,
    context: NameInterpretationContext,
) -> Result<NameParseResult, NamingFailure> {
    EnglishIupac2013Engine.parse_name_with_context(input, context)
}

pub fn structure_to_name_with_context(
    graph: &ChemicalGraphV1,
    options: &NamingOptions,
    context: NameInterpretationContext,
) -> Result<NamingResult, NamingFailure> {
    EnglishIupac2013Engine.name_graph_with_context(graph, options, context)
}

/// Stable multicentre-aware structure-to-name convenience API.
pub fn structure_v2_to_name(
    graph: &ChemicalGraphV2,
    options: &NamingOptions,
) -> Result<NamingResult, NamingFailure> {
    EnglishIupac2013GraphV2Engine.name_graph_v2(graph, options)
}

/// Stable multicentre-aware name-to-structure convenience API.
pub fn name_to_structure_v2(input: &NameInput) -> Result<NameParseResultV2, NamingFailure> {
    EnglishIupac2013GraphV2Engine.parse_name_v2(input)
}

pub fn name_to_structure_v2_with_context(
    input: &NameInput,
    context: NameInterpretationContext,
) -> Result<NameParseResultV2, NamingFailure> {
    EnglishIupac2013GraphV2Engine.parse_name_v2_with_context(input, context)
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
