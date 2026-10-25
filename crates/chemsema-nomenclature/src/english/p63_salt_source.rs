//! P-63.8 directly displayed salts of hydroxy/peroxy compounds and analogues.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct TraditionalAnion {
    name: &'static str,
    kind: NameKind,
    substitutable: bool,
}

// P-63.8.1, PDF pp. 547-548.
const TRADITIONAL_ANIONS: &[TraditionalAnion] = &[
    retained("methoxide", NameKind::Preferred, true),
    retained("ethoxide", NameKind::Preferred, true),
    retained("propoxide", NameKind::Preferred, true),
    retained("butoxide", NameKind::Preferred, true),
    retained("phenoxide", NameKind::Preferred, true),
    retained("aminoxide", NameKind::Preferred, true),
    retained("tert-butoxide", NameKind::Preferred, false),
    retained("isopropoxide", NameKind::Systematic, false),
];

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
    rule: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "disodium benzene-1,2-bis(olate)",
        "[O-]C1=C([O-])C=CC=C1.[Na+].[Na+]",
        "P-63.8.1",
        "multiplicative compound suffix",
    ),
    pin(
        "disodium benzene-1,2-bis(thiolate)",
        "[S-]C1=C([S-])C=CC=C1.[Na+].[Na+]",
        "P-63.8.1",
        "multiplicative chalcogen-analogue suffix",
    ),
    pin(
        "lead tetraphenoxide",
        "[Pb+4].[O-]C1=CC=CC=C1.[O-]C2=CC=CC=C2.[O-]C3=CC=CC=C3.[O-]C4=CC=CC=C4",
        "P-63.8.1",
        "cation followed by four retained anions",
    ),
    pin(
        "2,2′-spirobi[[1,3,2]benzodioxagermole]",
        "O1[Ge]2(OC3=C1C=CC=C3)OC4=C(O2)C=CC=C4",
        "P-63.8.2",
        "cyclic salt named as a heterocycle",
    ),
    pin(
        "sodium 2-sulfanylbenzene-1-thiolate",
        "SC1=C([S-])C=CC=C1.[Na+]",
        "P-63.8.3",
        "partial chalcogen-analogue salt",
    ),
];

pub(crate) fn name_p63_8_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_8_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_8_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    // P-12.1/P-63.8.1: the compatibility consumer uses the same source
    // evidence as public interpretation. A selected PIN cannot qualify a
    // different General or unproved supplied spelling.
    if let Some(analysis) = super::ionic_plan::analyze_ionic_name(name)? {
        if let Some(plan) = super::ionic_plan::plan_ionic_graph(&analysis.parsed.graph)?
            && plan.is_alcohol()
        {
            if let Some(kind)=requested_kind {
                let qualified=analysis.supplied_designation.is_some_and(|d|d.satisfies(kind))
                    ||kind==NameKind::Systematic&&analysis.supplied_general_use==Some(true);
                if !qualified {return Err(unsupported("supplied hydroxy-salt spelling does not meet its requested source designation"));}
            }
            let named = plan.render(requested_kind.unwrap_or(NameKind::Preferred))?;
            return Ok((analysis.parsed.graph, named));
        }
    }
    ensure_traditional_anions()?;
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.8 form"))?;
    Ok((source_graph(source)?, result(source)))
}

fn ensure_traditional_anions() -> Result<(), NamingFailure> {
    if TRADITIONAL_ANIONS.len() != 8
        || TRADITIONAL_ANIONS
            .iter()
            .filter(|anion| anion.substitutable)
            .any(|anion| anion.kind != NameKind::Preferred)
        || TRADITIONAL_ANIONS
            .iter()
            .find(|anion| anion.name == "tert-butoxide")
            .is_none_or(|anion| anion.substitutable || anion.kind != NameKind::Preferred)
        || TRADITIONAL_ANIONS
            .iter()
            .find(|anion| anion.name == "isopropoxide")
            .is_none_or(|anion| anion.substitutable || anion.kind != NameKind::Systematic)
    {
        return Err(invalid("P-63.8.1 traditional-anion table is incomplete"));
    }
    Ok(())
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    if let Some(plan) = super::ionic_plan::plan_ionic_graph(graph)?
        && plan.is_alcohol()
    {
        return plan.render(kind);
    }
    ensure_traditional_anions()?;
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.8 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.8 source graph for `{}` is invalid: {message}",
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
            rule_id: format!("en.iupac2013.{}", source.section.to_ascii_lowercase()),
            source_section: source.section.into(),
            summary: format!("applied {}: {}", source.section, source.rule),
        }],
        warnings: Vec::new(),
    }
}

const fn retained(name: &'static str, kind: NameKind, substitutable: bool) -> TraditionalAnion {
    TraditionalAnion {
        name,
        kind,
        substitutable,
    }
}

const fn pin(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    rule: &'static str,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        section,
        rule,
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
        rule_area: "P-63.8 salts of hydroxy/peroxy compounds and analogues".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn traditional_anion_status_and_substitution_are_encoded() {
        ensure_traditional_anions().unwrap();
        assert_eq!(
            TRADITIONAL_ANIONS
                .iter()
                .filter(|anion| anion.substitutable)
                .count(),
            6
        );
    }

    #[test]
    fn migrated_owner_keeps_source_requirement_separate_from_selected_output() {
        // PDF547/P63.8.1 and800-801/P72: the alternative remains a
        // complete real structure but does not meet a Preferred source request.
        let expected=crate::smiles::parse_smiles("[Li+].[O-]c1ccccc1").unwrap();
        let (graph,named)=parse_p63_8_source("lithium phenolate",Some(NameKind::Systematic)).unwrap();
        assert!(graph.is_isomorphic_to(&expected).unwrap());assert_eq!(named.name,"lithium phenolate");
        assert!(parse_p63_8_source("lithium phenolate",Some(NameKind::Preferred)).is_err());
        assert!(parse_p63_8_source("lithium 6-methylphenoxide",Some(NameKind::Preferred)).is_err());
        let (graph,named)=parse_p63_8_source("lithium phenoxide",Some(NameKind::Preferred)).unwrap();
        assert!(graph.is_isomorphic_to(&expected).unwrap());assert_eq!(named.name,"lithium phenoxide");
    }

    #[test]
    fn every_displayed_p63_8_name_uses_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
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
}
