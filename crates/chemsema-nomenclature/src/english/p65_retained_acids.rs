//! Direct P-65.1.1 retained carboxylic-acid names that are not PINs.
//!
//! The five retained PINs are already graph-backed by P-34.1.  This module
//! supplies the inverse/public retained-name route for the three general-name
//! lists and enforces the source's obsolete-name boundary.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

use super::{P6511RetainedAcidStatus, p65_1_1_retained_carboxylic_acid_status};

#[derive(Debug)]
pub(crate) struct P6511RetainedParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct RetainedAcid {
    name: &'static str,
    smiles: &'static str,
}

const GENERAL_RETAINED_ACIDS: &[RetainedAcid] = &[
    // P-65.1.1.2.1: substitution is allowed in the retained-name route.
    acid("2-furoic acid", "O=C(O)c1ccco1"),
    acid("3-furoic acid", "O=C(O)c1cocc1"),
    acid("isophthalic acid", "O=C(O)c1cccc(C(=O)O)c1"),
    acid("phthalic acid", "O=C(O)c1ccccc1C(=O)O"),
    acid("terephthalic acid", "O=C(O)c1ccc(C(=O)O)cc1"),
    // P-65.1.1.2.2: functionalization is allowed, but substitution of the
    // retained parent is not.
    acid("acrylic acid", "C=CC(=O)O"),
    acid("adipic acid", "O=C(O)CCCCC(=O)O"),
    acid("butyric acid", "CCCC(=O)O"),
    // P-65.1.1.2.2: unqualified cinnamic acid implies the E configuration.
    acid("cinnamic acid", "O=C(O)/C=C/c1ccccc1"),
    acid("fumaric acid", "O=C(O)/C=C/C(=O)O"),
    acid("glutaric acid", "O=C(O)CCCC(=O)O"),
    acid("malonic acid", "O=C(O)CC(=O)O"),
    acid("methacrylic acid", "C=C(C)C(=O)O"),
    acid("isonicotinic acid", "n1ccc(C(=O)O)cc1"),
    acid("maleic acid", "O=C(O)/C=C\\C(=O)O"),
    acid("1-naphthoic acid", "O=C(O)c1cccc2ccccc12"),
    acid("2-naphthoic acid", "O=C(O)c1ccc2ccccc2c1"),
    acid("nicotinic acid", "n1cc(C(=O)O)ccc1"),
    acid("oleic acid", "CCCCCCCC/C=C\\CCCCCCCC(=O)O"),
    acid("palmitic acid", "CCCCCCCCCCCCCCCC(=O)O"),
    acid("propionic acid", "CCC(=O)O"),
    acid("stearic acid", "CCCCCCCCCCCCCCCCCC(=O)O"),
    acid("succinic acid", "O=C(O)CCC(=O)O"),
    acid("peracetic acid", "CC(=O)OO"),
    acid("perbenzoic acid", "O=C(OO)c1ccccc1"),
    acid("performic acid", "O=COO"),
    acid(
        "ethylenediaminetetraacetic acid",
        "O=C(O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O",
    ),
    // P-65.1.1.2.3: natural-product-related names allow salt/ester
    // functionalization but no recommended retained-name substitution.
    acid("citric acid", "O=C(O)CC(O)(CC(=O)O)C(=O)O"),
    acid("glyceric acid", "O=C(O)C(O)CO"),
    acid("lactic acid", "CC(O)C(=O)O"),
    acid("pyruvic acid", "CC(=O)C(=O)O"),
    acid("tartaric acid", "O=C(O)C(O)C(O)C(=O)O"),
];

const OBSOLETE_RETAINED_ACIDS: &[&str] = &[
    // P-65.1.1.2.4: these trivial names are no longer recommended.
    "propiolic acid",
    "isobutyric acid",
    "acetoacetic acid",
    "anthranilic acid",
    "benzilic acid",
    "glycolic acid",
    "glyoxylic acid",
];

const fn acid(name: &'static str, smiles: &'static str) -> RetainedAcid {
    RetainedAcid { name, smiles }
}

pub(crate) fn p65_1_1_rejected_retained_acid(name: &str) -> bool {
    OBSOLETE_RETAINED_ACIDS.contains(&name)
}

pub(crate) fn name_p65_1_1_retained_general(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_RETAINED_ACIDS {
        let candidate = source_graph(source)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return retained_result(source);
        }
    }
    Err(unsupported(
        "graph is not one of the P-65.1.1 general retained acids",
    ))
}

pub(crate) fn parse_p65_1_1_retained_general(
    name: &str,
) -> Result<P6511RetainedParse, NamingFailure> {
    if p65_1_1_rejected_retained_acid(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is no longer recommended by P-65.1.1.2.4"),
        });
    }
    let source = GENERAL_RETAINED_ACIDS
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a P-65.1.1 general retained acid"))?;
    let graph = source_graph(source)?;
    let named = retained_result(source)?;
    Ok(P6511RetainedParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: &RetainedAcid) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn retained_result(source: &RetainedAcid) -> Result<NamingResult, NamingFailure> {
    let status = p65_1_1_retained_carboxylic_acid_status(source.name).map_err(invalid)?;
    let (section, summary) = match status {
        // P-65.1.1.2.1
        P6511RetainedAcidStatus::GeneralSubstitutionAllowed => (
            "P-65.1.1.2.1",
            "recognized a general retained carboxylic-acid name for which substitution is allowed",
        ),
        // P-65.1.1.2.2
        P6511RetainedAcidStatus::GeneralFunctionalizationOnly => (
            "P-65.1.1.2.2",
            "recognized a general retained acid that permits functionalization but not retained-parent substitution",
        ),
        // P-65.1.1.2.3
        P6511RetainedAcidStatus::NaturalProductGeneralOnly => (
            "P-65.1.1.2.3",
            "recognized a natural-product-related general retained acid whose salts and esters remain allowed",
        ),
        _ => {
            return Err(invalid(format!(
                "{} has an inconsistent P-65.1.1 retained status",
                source.name
            )));
        }
    };
    Ok(NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Retained,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.1.1.retained-general".into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    })
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.1 retained carboxylic acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_general_retained_acid_has_a_graph_and_source_status() {
        for source in GENERAL_RETAINED_ACIDS {
            let graph = source_graph(source)
                .unwrap_or_else(|error| panic!("{} source graph failed: {error:?}", source.name));
            let named = name_p65_1_1_retained_general(&graph)
                .unwrap_or_else(|error| panic!("{} naming failed: {error:?}", source.name));
            assert_eq!(named.name, source.name);
            assert_eq!(named.kind, NameKind::Retained);
            let parsed = parse_p65_1_1_retained_general(source.name)
                .unwrap_or_else(|error| panic!("{} parsing failed: {error:?}", source.name));
            assert!(
                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
        }
    }

    #[test]
    fn obsolete_trivial_acid_names_are_rejected() {
        for name in OBSOLETE_RETAINED_ACIDS {
            assert!(p65_1_1_rejected_retained_acid(name));
            assert!(matches!(
                parse_p65_1_1_retained_general(name),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn representative_retained_lists_reach_both_public_directions() {
        let engine = EnglishIupac2013Engine;
        for name in ["phthalic acid", "cinnamic acid", "citric acid"] {
            let parsed = engine
                .parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Retained),
                })
                .unwrap_or_else(|error| panic!("{name} public parse failed: {error:?}"));
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Retained,
                    },
                )
                .unwrap_or_else(|error| panic!("{name} public naming failed: {error:?}"));
            assert_eq!(named.name, name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.1.1.2"))
            );
        }
        assert!(matches!(
            engine.parse_name(&NameInput {
                name: "propiolic acid".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Retained),
            }),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}
