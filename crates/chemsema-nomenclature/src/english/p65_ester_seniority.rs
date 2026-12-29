//! P-65.6.3.3.6 seniority of substitutive ester nomenclature.

use super::ester_owner::{hydroxy_acid, steroid};
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingResult, RuleDecision};

#[derive(Debug)]
pub(crate) struct P656336ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

pub(crate) fn name_p65_6_3_3_6_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_6_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(n) = hydroxy_acid::name(graph, kind)? {
        return Ok(n);
    }
    if let Some(n) = steroid::name(graph, kind)? {
        return Ok(n);
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.6 ester seniority example",
    ))
}

pub(crate) fn parse_p65_6_3_3_6(
    name: &str,
    kind: NameKind,
) -> Result<P656336ParseResult, NamingFailure> {
    if kind == NameKind::Systematic {
        if let Some(source) = hydroxy_acid::read(name)? {
            if source.designation.is_none() {
                return Err(unsupported("unqualified hydroxy-acid component"));
            }
            return Ok(P656336ParseResult {
                graph:source.graph,
                canonical_name:name.into(),
                kind,
                decisions:vec![RuleDecision {
                    rule_id:"en.iupac2013.p65.6.3.3.6.functional-class".into(),
                    source_section:"P-65.6.3.3.6".into(),
                    summary:"attached the written acyl carbon to the hydroxy oxygen while retaining the free carboxyl group".into(),
                }],
            });
        }
    } else if kind == NameKind::Preferred && name.ends_with("ic acid") && name.contains("yloxy") {
        if let Some(a) = super::organic_parser::analyze_organic_name(name)? {
            if a.input_is_preferred == Some(true) {
                if let Some(n) = hydroxy_acid::name(&a.parsed.graph, kind)? {
                    return Ok(P656336ParseResult {
                        graph: a.parsed.graph,
                        canonical_name: n.name,
                        kind,
                        decisions: n.decisions,
                    });
                }
            }
        }
    }
    if let Some(source) = steroid::read(name)? {
        if source.designation.is_some_and(|d| d.satisfies(kind)) {
            let named = name_with_kind(&source.graph, kind)?;
            return Ok(P656336ParseResult {
                graph: source.graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    Err(unsupported(
        "no reviewed hydroxy acid or stereoparent ester",
    ))
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.6 ester nomenclature seniority".into(),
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
    fn source_pairs_share_graphs() {
        let preferred =
            parse_p65_6_3_3_6("5α-cholestane-3β,6α-diyl diacetate", NameKind::Preferred).unwrap();
        let general =
            parse_p65_6_3_3_6("5α-cholestane-3β,6α-diol diacetate", NameKind::Systematic).unwrap();
        assert!(preferred.graph.is_isomorphic_to(&general.graph).unwrap());
    }

    #[test]
    fn free_benzoic_acid_controls_generated_ester_seniority() {
        for (preferred, general) in [
            (
                "2-(propanoyloxy)benzoic acid",
                "2-hydroxybenzoic acid propanoate",
            ),
            (
                "3-(butanoyloxy)benzoic acid",
                "3-hydroxybenzoic acid butanoate",
            ),
            (
                "4-(hexanoyloxy)benzoic acid",
                "4-hydroxybenzoic acid hexanoate",
            ),
        ] {
            let pin = parse_p65_6_3_3_6(preferred, NameKind::Preferred).unwrap();
            let alternative = parse_p65_6_3_3_6(general, NameKind::Systematic).unwrap();
            assert!(pin.graph.is_isomorphic_to(&alternative.graph).unwrap());
            assert_eq!(
                name_p65_6_3_3_6_preferred(&pin.graph).unwrap().name,
                preferred
            );
        }
    }
}
