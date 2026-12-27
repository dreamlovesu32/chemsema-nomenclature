//! P-65.6.3.3.4 polyesters from multiple acid and alcoholic components.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingResult, RuleDecision};

#[derive(Debug)]
pub(crate) struct P656334ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

pub(crate) fn name_p65_6_3_3_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_4_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P65.6.3.3.4.1: both methods belong to the mapped network owner.
    if let Some(plan) = super::ester_owner::plan_network(graph)? {
        return plan.render(kind);
    }
    if let Some(plan) = super::ester_owner::plan_phane_ester(graph)? {
        return plan.render(kind);
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.4 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_4(
    name: &str,
    kind: NameKind,
) -> Result<P656334ParseResult, NamingFailure> {
    // P65.6.3.3.4.1/P12: the migrated domain uses the same direct
    // component AST and source qualification as the public owner.
    if let Some(source) = super::ester_owner::analyze_network_source(name)? {
        let permitted = match source.designation {
            Some(super::general::NameDesignation::Preferred) => kind != NameKind::Retained,
            Some(super::general::NameDesignation::GeneralSystematic) => {
                kind == NameKind::Systematic
            }
            _ => false,
        };
        if !permitted {
            return Err(unsupported(
                "source network spelling does not satisfy its requested designation",
            ));
        }
        // A qualified General source need not have a resolved PIN.
        let named = match source.selected {
            Err(_) if kind == NameKind::Systematic => source
                .construction
                .ok_or_else(|| unsupported("missing qualified network construction"))?
                .render(kind)?,
            selected => selected?,
        };
        return Ok(P656334ParseResult {
            graph: source.graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(source) = super::ester_owner::analyze_phane_ester(name)? {
        if !source.designation.is_some_and(|d| d.satisfies(kind)) {
            return Err(unsupported("phane source not qualified"));
        }
        let named = source.selected?;
        return Ok(P656334ParseResult {
            graph: source.graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported("outside mapped multiple polyester sources"))
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.4 multiple-component polyesters".into(),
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
    fn mapped_network_general_survives_pending_preferred_method() {
        let mixed = crate::smiles::parse_smiles("COC(=O)C1=CC=CC(C(=O)Oc3ccc(OC(=O)c2cccc(C(=O)OC)c2)cc3)=C1").unwrap();
        let plan = super::super::ester_owner::plan_network(&mixed).unwrap().unwrap();
        assert_eq!(plan.graph(), &mixed);
        let name = "dimethyl ethane-1,2-diyl di(benzene-1,3-dicarboxylate)";
        let parsed = parse_p65_6_3_3_4(name, NameKind::Systematic).unwrap();
        let gold = crate::smiles::parse_smiles("COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OC)c2)c1")
            .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert_eq!(parsed.canonical_name, name);
        let pin = parse_p65_6_3_3_4(name, NameKind::Preferred).unwrap();
        assert!(pin.graph.is_isomorphic_to(&gold).unwrap());
        let cyclic = "diphenyl ethane-1,2-diyl di(benzene-1,3-dicarboxylate)";
        let expected =
            crate::smiles::parse_smiles("O=C(Oc1ccccc1)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)Oc3ccccc3)c2)c1")
                .unwrap();
        let parsed = parse_p65_6_3_3_4(cyclic, NameKind::Systematic).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert!(parse_p65_6_3_3_4(cyclic, NameKind::Preferred).is_err());
    }

    #[test]
    fn remaining_source_pairs_are_bidirectional() {
        for (word,sm) in [
            ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2"),
            ("dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1"),
        ]{
            let parsed=parse_p65_6_3_3_4(word,NameKind::Preferred).unwrap();
            let gold=crate::smiles::parse_smiles(sm).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
            let named=name_with_kind(&gold,NameKind::Preferred).unwrap();
            assert_eq!(named.name,word);
            assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-65.6.3.3.4.4")));
        }
    }

    #[test]
    fn symmetric_linear_multiple_component_polyesters_are_generated() {
        for name in [
            "diethyl propane-1,3-diyl di(pentanedioate)",
            "dipropyl butane-1,4-diyl di(hexanedioate)",
        ] {
            let parsed = parse_p65_6_3_3_4(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_4_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
