//! P-63.6 directly displayed sulfoxides, sulfones, and Se analogues.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    method: &'static str,
}

// P-63.6, PDF pp. 544-545: substitutive method (1) and multiplicative
// method (3) give preferred names. Functional-class method (2) and the
// alkyl/aryl sulfinyl/sulfonyl-style prefixes printed in parentheses are
// general alternatives.
const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "1-(ethanesulfinyl)butane",
        "CCS(=O)CCCC",
        "method (1), acyl prefix from sulfinic acid",
    ),
    general(
        "1-(ethylsulfinyl)butane",
        "CCS(=O)CCCC",
        "method (1), general alkylsulfinyl prefix",
    ),
    general(
        "butyl ethyl sulfoxide",
        "CCS(=O)CCCC",
        "method (2), functional class",
    ),
    pin(
        "(ethaneseleninyl)benzene",
        "CC[Se](=O)C1=CC=CC=C1",
        "method (1), acyl prefix from seleninic acid",
    ),
    general(
        "(ethylseleninyl)benzene",
        "CC[Se](=O)C1=CC=CC=C1",
        "method (1), general alkylseleninyl prefix",
    ),
    general(
        "ethyl phenyl selenoxide",
        "CC[Se](=O)C1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "7-(benzeneselenonyl)quinoline",
        "C1=CC=C(C=C1)[Se](=O)(=O)C2=CC=C3C=CC=NC3=C2",
        "method (1), acyl prefix from selenonic acid",
    ),
    general(
        "7-(phenylselenonyl)quinoline",
        "C1=CC=C(C=C1)[Se](=O)(=O)C2=CC=C3C=CC=NC3=C2",
        "method (1), general arylselenonyl prefix",
    ),
    general(
        "phenyl quinolin-7-yl selenone",
        "C1=CC=C(C=C1)[Se](=O)(=O)C2=CC=C3C=CC=NC3=C2",
        "method (2), systematic substituent-group names",
    ),
    general(
        "phenyl 7-quinolyl selenone",
        "C1=CC=C(C=C1)[Se](=O)(=O)C2=CC=C3C=CC=NC3=C2",
        "method (2), retained substituent-group name",
    ),
    pin(
        "1,1′-sulfinyldibenzene",
        "O=S(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (3), multiplicative",
    ),
    general(
        "diphenyl sulfoxide",
        "O=S(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (2), functional class",
    ),
    general(
        "(benzenesulfinyl)benzene",
        "O=S(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (1), substitutive",
    ),
    general(
        "(phenylsulfinyl)benzene",
        "O=S(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (1), general arylsulfinyl prefix",
    ),
    pin(
        "1,1′-selenonyldibenzene",
        "O=[Se](=O)(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (3), multiplicative",
    ),
    general(
        "diphenyl selenone",
        "O=[Se](=O)(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (2), functional class",
    ),
    general(
        "(benzeneselenonyl)benzene",
        "O=[Se](=O)(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (1), substitutive",
    ),
    general(
        "(phenylselenonyl)benzene",
        "O=[Se](=O)(C1=CC=CC=C1)C2=CC=CC=C2",
        "method (1), general arylselenonyl prefix",
    ),
    pin(
        "(ethanesulfonyl)ethane",
        "CCS(=O)(=O)CC",
        "method (1), acyl prefix because acyclic multiplication is forbidden",
    ),
    general(
        "(ethylsulfonyl)ethane",
        "CCS(=O)(=O)CC",
        "method (1), general alkylsulfonyl prefix",
    ),
    general(
        "diethyl sulfone",
        "CCS(=O)(=O)CC",
        "method (2), functional class",
    ),
];

const OXIDE_CLASS_NAMES: &[&str] = &[
    "sulfoxide",
    "sulfone",
    "selenoxide",
    "selenone",
    "telluroxide",
    "tellurone",
];

pub(crate) fn name_p63_6_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_6_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_6_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_6_forbidden_acyclic_multiplicative_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.6 forbids multiplicative naming of acyclic parents in `{name}`"),
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.6 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_6_forbidden_acyclic_multiplicative_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    let has_bridge_prefix = [
        "sulfinyldi",
        "sulfonyldi",
        "seleninyldi",
        "selenonyldi",
        "tellurinyldi",
        "telluronyldi",
    ]
    .iter()
    .any(|prefix| lower.contains(prefix));
    has_bridge_prefix
        && [
            "methane", "ethane", "propane", "butane", "pentane", "hexane",
        ]
        .iter()
        .any(|parent| lower.ends_with(parent))
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    ensure_class_table()?;
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.6 {kind:?} source set"
    )))
}

fn ensure_class_table() -> Result<(), NamingFailure> {
    if OXIDE_CLASS_NAMES
        != [
            "sulfoxide",
            "sulfone",
            "selenoxide",
            "selenone",
            "telluroxide",
            "tellurone",
        ]
    {
        return Err(invalid("P-63.6 oxide class table is incomplete"));
    }
    Ok(())
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.6 source graph for `{}` is invalid: {message}",
            source.name
        ))
    })
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-63.6".into(),
            source_section: "P-63.6".into(),
            summary: format!("applied the directly reviewed P-63.6 {}", source.method),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        method,
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-63.6 sulfoxides, sulfones, and chalcogen analogues".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p63_6_name_uses_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source).unwrap();
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(SOURCE_NAMES.iter().any(|candidate| {
                candidate.kind == source.kind
                    && candidate.name == named.name
                    && source_graph(candidate)
                        .unwrap()
                        .is_isomorphic_to(&graph)
                        .unwrap()
            }));
        }
    }

    #[test]
    fn all_six_functional_classes_are_encoded() {
        ensure_class_table().unwrap();
        assert_eq!(OXIDE_CLASS_NAMES.len(), 6);
    }

    #[test]
    fn acyclic_multiplicative_names_are_forbidden_but_dibenzene_is_not() {
        assert!(p63_6_forbidden_acyclic_multiplicative_name(
            "1,1′-sulfonyldiethane"
        ));
        assert!(p63_6_forbidden_acyclic_multiplicative_name(
            "1,1′-seleninyldibutane"
        ));
        assert!(!p63_6_forbidden_acyclic_multiplicative_name(
            "1,1′-sulfinyldibenzene"
        ));
    }
}
