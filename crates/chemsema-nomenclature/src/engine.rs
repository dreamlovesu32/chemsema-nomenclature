use crate::english::{
    AcyclicParentFamily, AcyclicParentHydrideResult, ParentHydrideDesignation,
    name_acyclic_parent_hydride, name_haloform_retained, name_organic,
    parse_acyclic_parent_hydride, parse_halogen_name, parse_hydrocarbon_name, parse_oxygen_name,
    retained_acyclic_parent_name,
};
use crate::{
    ChemicalGraphV1, NameInput, NameKind, NameParseResult, NamingFailure, NamingLanguage,
    NamingOptions, NamingResult, NomenclatureEngine, RuleDecision, RuleSetId,
};

#[derive(Debug, Default, Clone, Copy)]
pub struct EnglishIupac2013Engine;

impl NomenclatureEngine for EnglishIupac2013Engine {
    fn name_graph(
        &self,
        graph: &ChemicalGraphV1,
        options: &NamingOptions,
    ) -> Result<NamingResult, NamingFailure> {
        if options.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {
                feature: "Chinese naming through the English IUPAC 2013 engine".into(),
                rule_area: "CCS 2017 independent implementation track".into(),
            });
        }
        graph
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        let result = if options.kind == NameKind::Systematic {
            name_parent_hydride_graph(graph, options.kind)?
        } else if options.kind == NameKind::Retained {
            match name_organic(graph) {
                Ok(result) if result.kind == NameKind::Retained => result,
                _ if graph
                    .atoms
                    .iter()
                    .all(|atom| matches!(atom.atomic_number, 6 | 17 | 35 | 53)) =>
                {
                    name_haloform_retained(graph)
                        .or_else(|_| name_parent_hydride_graph(graph, options.kind))?
                }
                Ok(result) => result,
                Err(_) => name_parent_hydride_graph(graph, options.kind)?,
            }
        } else {
            match name_organic(graph) {
                Ok(result) => result,
                Err(error) => match name_parent_hydride_graph(graph, options.kind) {
                    Ok(result) => result,
                    Err(_) => return Err(error),
                },
            }
        };
        if result.kind != options.kind {
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "requested {:?} name but current rule selected {:?}",
                    options.kind, result.kind
                ),
                rule_area: "preferred, systematic, retained, and common name classification".into(),
            });
        }
        Ok(result)
    }

    fn parse_name(&self, input: &NameInput) -> Result<NameParseResult, NamingFailure> {
        if input.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {
                feature: "Chinese name parsing through the English IUPAC 2013 engine".into(),
                rule_area: "CCS 2017 independent implementation track".into(),
            });
        }
        if input.name.trim().is_empty() {
            return Err(NamingFailure::InvalidInput {
                message: "chemical name is empty".into(),
            });
        }

        let mut parsed = Vec::new();
        let mut failures = Vec::new();
        match parse_hydrocarbon_name(&input.name) {
            Ok(result) => {
                let parsed_kind = if result.canonical_name == "benzene" {
                    NameKind::Retained
                } else {
                    NameKind::Preferred
                };
                parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    parsed_kind,
                ));
            }
            Err(error) => failures.push(error),
        }
        match parse_oxygen_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_halogen_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_acyclic_parent_hydride(&input.name) {
            Ok(result) => {
                let kind = parent_hydride_kind(&result);
                parsed.push((
                    result.graph,
                    result.name,
                    vec![RuleDecision {
                        rule_id: "en.iupac2013.parse.p21-parent-hydride".into(),
                        source_section: "P-21".into(),
                        summary: "parsed a P-21 acyclic parent-hydride name and constructed ChemicalGraphV1".into(),
                    }],
                    kind,
                ));
            }
            Err(error) => failures.push(NamingFailure::Unsupported {
                feature: error,
                rule_area: "P-21 acyclic parent hydrides".into(),
            }),
        }

        let Some((graph, canonical_name, decisions, parsed_kind)) = parsed.pop() else {
            return Err(select_parse_failure(failures));
        };
        for (other, _, _, _) in &parsed {
            if !graph
                .is_isomorphic_to(other)
                .map_err(|message| NamingFailure::InvalidInput { message })?
            {
                return Err(NamingFailure::Ambiguous {
                    message: "supported grammars produced nonisomorphic structures".into(),
                });
            }
        }
        if let Some(kind) = input.kind
            && parsed_kind != kind
        {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "name category is {:?}; caller requested {:?}",
                    parsed_kind, kind
                ),
            });
        }
        Ok(NameParseResult {
            graph,
            canonical_name,
            language: NamingLanguage::English,
            kind: parsed_kind,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        })
    }
}

fn name_parent_hydride_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested == NameKind::Retained {
        let name = retained_acyclic_parent_name(graph)
            .map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: "no retained/common P-21 parent-hydride name for this graph".into(),
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?;
        let parsed =
            parse_acyclic_parent_hydride(name).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?;
        return Ok(NamingResult {
            name: name.into(),
            language: NamingLanguage::English,
            kind: NameKind::Retained,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![RuleDecision {
                rule_id: "en.iupac2013.p21.retained-parent-hydride".into(),
                source_section: parent_hydride_source_section(&parsed).into(),
                summary: "selected a retained or common P-21 parent-hydride name through the public graph API".into(),
            }],
            warnings: Vec::new(),
        });
    }
    let result =
        name_acyclic_parent_hydride(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-21 acyclic parent hydrides".into(),
        })?;
    let kind = parent_hydride_kind(&result);
    if kind != requested {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "requested {:?} parent-hydride name but P-21 selected {:?}",
                requested, kind
            ),
            rule_area: "preferred, systematic, retained, and common name classification".into(),
        });
    }
    let section = parent_hydride_source_section(&result);
    Ok(NamingResult {
        name: result.name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}",
                section.to_ascii_lowercase().replace('-', "")
            ),
            source_section: section.into(),
            summary: "named an acyclic parent hydride through the public graph API".into(),
        }],
        warnings: Vec::new(),
    })
}

fn parent_hydride_kind(result: &AcyclicParentHydrideResult) -> NameKind {
    match result.designation {
        ParentHydrideDesignation::Preferred => NameKind::Preferred,
        ParentHydrideDesignation::Preselected => NameKind::Systematic,
        ParentHydrideDesignation::RetainedGeneral | ParentHydrideDesignation::CommonDeferred => {
            NameKind::Retained
        }
    }
}

fn parent_hydride_source_section(result: &AcyclicParentHydrideResult) -> &'static str {
    let has_lambda = result.name.contains('λ');
    match result.family {
        AcyclicParentFamily::Mononuclear
            if has_lambda
                || matches!(
                    result.name.as_str(),
                    "phosphorane" | "arsorane" | "stiborane"
                ) =>
        {
            "P-21.1.2"
        }
        AcyclicParentFamily::Mononuclear => "P-21.1.1",
        AcyclicParentFamily::Hydrocarbon => "P-21.2.1",
        AcyclicParentFamily::HomogeneousHeteroatom | AcyclicParentFamily::SkeletalReplacement
            if has_lambda =>
        {
            "P-21.2.4"
        }
        AcyclicParentFamily::HomogeneousHeteroatom => "P-21.2.2",
        AcyclicParentFamily::AlternatingHeteroatoms | AcyclicParentFamily::SkeletalReplacement => {
            "P-21.2.3"
        }
    }
}

fn select_parse_failure(failures: Vec<NamingFailure>) -> NamingFailure {
    failures
        .iter()
        .find(|failure| matches!(failure, NamingFailure::Ambiguous { .. }))
        .cloned()
        .or_else(|| {
            failures
                .iter()
                .find(|failure| matches!(failure, NamingFailure::Unsupported { .. }))
                .cloned()
        })
        .or_else(|| failures.into_iter().next())
        .unwrap_or_else(|| NamingFailure::InvalidInput {
            message: "name is not recognized by a supported English grammar".into(),
        })
}
