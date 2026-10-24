//! P-63.1.1 retained hydroxy names and their preferred systematic names.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
}

const SOURCE_NAMES: &[SourceName] = &[
    preferred("phenol", "Oc1ccccc1"),
    preferred("ethane-1,2-diol", "OCCO"),
    preferred("propane-1,2,3-triol", "OCC(O)CO"),
    preferred("2,2-bis(hydroxymethyl)propane-1,3-diol", "OCC(CO)(CO)CO"),
    preferred("2,3-dimethylbutane-2,3-diol", "CC(O)(C)C(O)(C)C"),
    preferred("2-methylphenol", "Cc1ccccc1O"),
    preferred("3-methylphenol", "Cc1cccc(O)c1"),
    preferred("4-methylphenol", "Cc1ccc(O)cc1"),
    preferred("2-methyl-5-(propan-2-yl)phenol", "CC1=C(C=C(C=C1)C(C)C)O"),
    preferred("5-methyl-2-(propan-2-yl)phenol", "CC=1C=CC(=C(C1)O)C(C)C"),
    preferred("benzene-1,2-diol", "Oc1ccccc1O"),
    preferred("benzene-1,3-diol", "Oc1cccc(O)c1"),
    preferred("benzene-1,4-diol", "Oc1ccc(O)cc1"),
    preferred(
        "2,4,6-trinitrophenol",
        "[O-][N+](=O)c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1",
    ),
    preferred("naphthalen-1-ol", "Oc1cccc2ccccc12"),
    preferred("anthracen-9-ol", "Oc1c2ccccc2cc2ccccc12"),
    retained("phenol", "Oc1ccccc1"),
    retained("ethylene glycol", "OCCO"),
    retained("glycerol", "OCC(O)CO"),
    retained("pentaerythritol", "OCC(CO)(CO)CO"),
    retained("pinacol", "CC(O)(C)C(O)(C)C"),
    retained("o-cresol", "Cc1ccccc1O"),
    retained("m-cresol", "Cc1cccc(O)c1"),
    retained("p-cresol", "Cc1ccc(O)cc1"),
    retained("carvacrol", "CC1=C(C=C(C=C1)C(C)C)O"),
    retained("thymol", "CC=1C=CC(=C(C1)O)C(C)C"),
    retained("pyrocatechol", "Oc1ccccc1O"),
    retained("resorcinol", "Oc1cccc(O)c1"),
    retained("hydroquinone", "Oc1ccc(O)cc1"),
    retained(
        "picric acid",
        "[O-][N+](=O)c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1",
    ),
    retained("1-naphthol", "Oc1cccc2ccccc12"),
    retained("9-anthrol", "Oc1c2ccccc2cc2ccccc12"),
];

// P-63.1.1.1: source test data only; substituted phenol production
// construction/interpretation now uses the actual shared ring/attachment plan.
#[cfg(test)]
const MAPPED_SOURCE_NAMES: &[SourceName] = &[preferred("2-bromophenol", "Oc1ccccc1Br")];

const REJECTED_NAMES: &[&str] = &["o-bromophenol"];

pub(crate) fn retained_name_designation(name: &str) -> Option<super::general::NameDesignation> {
    // P-63.1.1.1-.2: consult the same vocabulary as both naming directions;
    // retention alone is not evidence that a complete name is preferred.
    SOURCE_NAMES
        .iter()
        .any(|source| source.name == name && source.kind == NameKind::Retained)
        .then(|| {
            if SOURCE_NAMES
                .iter()
                .any(|source| source.name == name && source.kind == NameKind::Preferred)
            {
                super::general::NameDesignation::RetainedPreferred
            } else {
                super::general::NameDesignation::RetainedGeneral
            }
        })
}

pub(crate) fn name_p63_1_1_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_1_1_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Retained)
}

pub(crate) fn parse_p63_1_1_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if REJECTED_NAMES.contains(&name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.1.1 requires numeric locants; `{name}` is excluded"),
        });
    }
    // P-63.1.1.1/P-12.2: this legacy source helper validates the requested
    // preferred/retained spelling after the independent organic interpreter.
    // The public parse/analysis path retains structure without this gate.
    if name.ends_with("phenol") {
        if let Some(parsed) = super::organic_parser::parse_organic_name(name)? {
            if parsed.ast.family == super::plan::ParentFamily::PhenolParent {
                let kind = match requested_kind {
                    Some(NameKind::Retained) => NameKind::Retained,
                    _ => NameKind::Preferred,
                };
                let named = name_by_kind(&parsed.graph, kind)?;
                if named.name != name {
                    return Err(unsupported(
                        "supplied phenol spelling is not the selected preferred/retained form",
                    ));
                }
                return Ok((parsed.graph, named));
            }
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(source.kind == NameKind::Preferred)
        })
        .or_else(|| {
            requested_kind
                .is_none()
                .then(|| SOURCE_NAMES.iter().find(|source| source.name == name))
                .flatten()
        })
        .ok_or_else(|| unsupported("name is not a P-63.1.1 source name of the requested kind"))?;
    let graph = source_graph(source)?;
    Ok((graph, result(source)))
}

pub(crate) fn p63_1_1_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-63.1.1.1: use the real shared phenol mother with all typed child
    // attachments, rather than comparing a whole substituted molecule.
    if let Some(plan) = super::plan::plan_organic_graph(graph)? {
        if let Some(mapped) = plan
            .structure
            .filter(|p| p.parent_family() == super::plan::ParentFamily::PhenolParent)
        {
            let mut named = mapped.render()?;
            if kind == NameKind::Preferred || (kind == NameKind::Retained && named.name == "phenol")
            {
                named.kind = kind;
                return Ok(named);
            }
            return Err(unsupported(
                "substituted phenol is not a separately registered retained whole name",
            ));
        }
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is not a directly reviewed P-63.1.1 {kind:?} source graph"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.1.1 source graph for `{}` is invalid: {message}",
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
            rule_id: "en.iupac2013.p-63.1.1".into(),
            source_section: "P-63.1.1".into(),
            summary: if source.kind == NameKind::Preferred {
                "selected the retained phenol PIN or the systematic PIN paired with a general retained hydroxy name"
                    .into()
            } else {
                "used an unsubstituted retained hydroxy name admitted only in general nomenclature"
                    .into()
            },
        }],
        warnings: Vec::new(),
    }
}

const fn preferred(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
    }
}

const fn retained(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Retained,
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
        rule_area: "P-63.1.1 retained hydroxy names".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_source_name_has_a_real_graph_and_registered_trace() {
        for source in SOURCE_NAMES.iter().chain(MAPPED_SOURCE_NAMES) {
            let (graph, parsed) = parse_p63_1_1_source(source.name, Some(source.kind)).unwrap();
            assert_eq!(parsed.name, source.name);
            validate_decision_trace(&parsed.decisions).unwrap();
            let named = name_by_kind(&graph, source.kind).unwrap();
            assert!(
                SOURCE_NAMES
                    .iter()
                    .chain(MAPPED_SOURCE_NAMES)
                    .any(|candidate| {
                        candidate.kind == source.kind
                            && candidate.smiles == source.smiles
                            && candidate.name == named.name
                    })
            );
        }
    }

    #[test]
    fn every_general_retained_graph_has_a_preferred_name() {
        for source in SOURCE_NAMES
            .iter()
            .filter(|source| source.kind == NameKind::Retained)
        {
            assert!(name_p63_1_1_preferred(&source_graph(source).unwrap()).is_ok());
        }
    }

    #[test]
    fn every_source_name_uses_the_public_name_kind_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES.iter().chain(MAPPED_SOURCE_NAMES) {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            // P-12.1/.3: a retained request may return a retained PIN;
            // legacy category equality is not the result-property contract.
            assert!(crate::engine::public_name_kind_matches(
                &parsed.canonical_name,
                parsed.kind,
                source.kind
            ));
            if source.kind == NameKind::Retained {
                assert_eq!(parsed.is_retained_name(), Some(true));
            }
            assert!(
                source_graph(source)
                    .unwrap()
                    .is_isomorphic_to(&parsed.graph)
                    .unwrap()
            );
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(
                SOURCE_NAMES
                    .iter()
                    .chain(MAPPED_SOURCE_NAMES)
                    .any(|candidate| {
                        candidate.kind == source.kind
                            && candidate.smiles == source.smiles
                            && candidate.name == named.name
                    })
            );
        }
    }
}
