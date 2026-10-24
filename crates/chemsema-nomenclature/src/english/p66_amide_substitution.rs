//! P-66.1.1.3.3-.5 amic acids, anilides, and general amide substitution.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P661135ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    AmicPreferredAminoOxo,
    AmicGeneralPrefix,
    AnilidePreferredNPhenyl,
    AnilideGeneral,
    GeneralSubstitution,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.1.3.3: method (1), amino + oxo, supplies PINs.
    pin(
        "10-amino-10-oxodecanoic acid",
        "NC(=O)CCCCCCCCC(=O)O",
        Method::AmicPreferredAminoOxo,
    ),
    general(
        "9-carbamoylnonanoic acid",
        "NC(=O)CCCCCCCCC(=O)O",
        Method::AmicGeneralPrefix,
    ),
    general(
        "9-(aminocarbonyl)nonanoic acid",
        "NC(=O)CCCCCCCCC(=O)O",
        Method::AmicGeneralPrefix,
    ),
    pin(
        "3-amino-3-oxopropanoic acid",
        "NC(=O)CC(=O)O",
        Method::AmicPreferredAminoOxo,
    ),
    general(
        "2-carbamoylacetic acid",
        "NC(=O)CC(=O)O",
        Method::AmicGeneralPrefix,
    ),
    general(
        "(aminocarbonyl)acetic acid",
        "NC(=O)CC(=O)O",
        Method::AmicGeneralPrefix,
    ),
    general("malonamic acid", "NC(=O)CC(=O)O", Method::AmicGeneralPrefix),
    // P-66.1.1.3.4: PINs express the phenyl group as N substitution.
    pin(
        "N-phenylformamide",
        "O=CNC1=CC=CC=C1",
        Method::AnilidePreferredNPhenyl,
    ),
    general("formanilide", "O=CNC1=CC=CC=C1", Method::AnilideGeneral),
    pin(
        "N-phenylacetamide",
        "CC(=O)NC1=CC=CC=C1",
        Method::AnilidePreferredNPhenyl,
    ),
    general("acetanilide", "CC(=O)NC1=CC=CC=C1", Method::AnilideGeneral),
    pin(
        "N-phenylhexanamide",
        "CCCCCC(=O)NC1=CC=CC=C1",
        Method::AnilidePreferredNPhenyl,
    ),
    general(
        "hexanilide",
        "CCCCCC(=O)NC1=CC=CC=C1",
        Method::AnilideGeneral,
    ),
    pin(
        "N-methyl-N-phenylbenzamide",
        "CN(C(=O)C1=CC=CC=C1)C1=CC=CC=C1",
        Method::AnilidePreferredNPhenyl,
    ),
    general(
        "N-methylbenzanilide",
        "CN(C(=O)C1=CC=CC=C1)C1=CC=CC=C1",
        Method::AnilideGeneral,
    ),
    pin(
        "N,4-dimethyl-N-(3-methylphenyl)benzamide",
        "CN(C(=O)C1=CC=C(C)C=C1)C1=CC(=CC=C1)C",
        Method::AnilidePreferredNPhenyl,
    ),
    general(
        "N,3′,4-trimethylbenzanilide",
        "CN(C(=O)C1=CC=C(C)C=C1)C1=CC(=CC=C1)C",
        Method::AnilideGeneral,
    ),
    pin(
        "3-chloro-N-(2-chlorophenyl)naphthalene-2-sulfonamide",
        "ClC1=C(S(=O)(=O)NC2=C(Cl)C=CC=C2)C2=CC=CC=C2C=C1",
        Method::AnilidePreferredNPhenyl,
    ),
    general(
        "2′,3-dichloronaphthalene-2-sulfonanilide",
        "ClC1=C(S(=O)(=O)NC2=C(Cl)C=CC=C2)C2=CC=CC=C2C=C1",
        Method::AnilideGeneral,
    ),
    // P-66.1.1.3.5: normal parent and N substitution rules apply.
    pin(
        "3-chloropropanamide",
        "ClCCC(=O)N",
        Method::GeneralSubstitution,
    ),
    pin(
        "4-chloro-N,N-dimethylbutanamide",
        "ClCCCC(=O)N(C)C",
        Method::GeneralSubstitution,
    ),
    pin(
        "4-(pyridin-4-yl)benzamide",
        "n1ccc(cc1)c1ccc(C(=O)N)cc1",
        Method::GeneralSubstitution,
    ),
    pin(
        "2-chloropyridine-3-carboxamide",
        "n1c(Cl)c(C(=O)N)ccc1",
        Method::GeneralSubstitution,
    ),
    pin(
        "4-methylbenzene-1,2-dicarboxamide",
        "Cc1ccc(C(=O)N)c(C(=O)N)c1",
        Method::GeneralSubstitution,
    ),
    pin(
        "2-hydroxybenzamide",
        "Oc1ccccc1C(=O)N",
        Method::GeneralSubstitution,
    ),
    pin(
        "3,5-diamino-6-chloropyrazine-2-carboxamide",
        "NC(=O)c1nc(N)nc(N)c1Cl",
        Method::GeneralSubstitution,
    ),
    pin(
        "2,2′-[ethane-1,2-diylbis(azanediyl)]di(cyclohexane-1-carboxamide)",
        "NC(=O)C1CCCCC1NCCNC1CCCCC1C(=O)N",
        Method::GeneralSubstitution,
    ),
];

const REJECTED: &[&str] = &[
    "3-chloropropionamide",
    "4-chloro-N,N-dimethylbutyramide",
    "4-(4-pyridyl)benzamide",
    "2-chloronicotinamide",
    "salicylamide",
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p66_1_1_3_3_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_1_3_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_1_3_3_5_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-66.1.1.3.3-.5 example",
    ))
}

pub(crate) fn parse_p66_1_1_3_3_5(
    name: &str,
    kind: NameKind,
) -> Result<P661135ParseResult, NamingFailure> {
    if p66_1_1_3_3_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.1.3.3-.5"),
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-66.1.1.3.3-.5 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P661135ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::AmicPreferredAminoOxo => (
            "P-66.1.1.3.3/P-66.1.1.4.1.1",
            "amic-amino-oxo",
            "preferred the amino and oxo prefix method for an amic acid while retaining the senior carboxylic acid suffix",
        ),
        Method::AmicGeneralPrefix => (
            "P-66.1.1.3.3",
            "amic-general-prefix",
            "recognized carbamoyl, aminocarbonyl, or retained amic-acid wording as a general alternative",
        ),
        Method::AnilidePreferredNPhenyl => (
            "P-66.1.1.3.4",
            "anilide-n-phenyl",
            "expressed the N-phenyl group by normal amide N-substitution for the preferred name",
        ),
        Method::AnilideGeneral => (
            "P-66.1.1.3.4",
            "anilide-general",
            "recognized anilide terminology and primed N-phenyl-ring locants only as general nomenclature",
        ),
        Method::GeneralSubstitution => (
            "P-66.1.1.3.5/P-65.1.2.4",
            "general-substitution",
            "applied numerical, N, and superscript-N locants under the substitution rules of the corresponding acid parent",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.3.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.1.3.3-.5 amide substitution".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_reviewed_name_has_a_graph_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_1_3_3_5(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }
}
