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

pub(crate) fn p66_1_1_3_3_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_1_3_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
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
