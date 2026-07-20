use crate::english::{
    name_haloform_retained, name_organic, parse_halogen_name, parse_hydrocarbon_name,
    parse_oxygen_name,
};
use crate::{
    ChemicalGraphV1, NameInput, NameParseResult, NamingFailure, NamingLanguage, NamingOptions,
    NamingResult, NomenclatureEngine, RuleSetId,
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
        let result = if options.kind == crate::NameKind::Retained {
            match name_organic(graph) {
                Ok(result) if result.kind == crate::NameKind::Retained => result,
                _ if graph
                    .atoms
                    .iter()
                    .all(|atom| matches!(atom.atomic_number, 6 | 17 | 35 | 53)) =>
                {
                    name_haloform_retained(graph)?
                }
                Ok(result) => result,
                Err(error) => return Err(error),
            }
        } else {
            name_organic(graph)?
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
                    crate::NameKind::Retained
                } else {
                    crate::NameKind::Preferred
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
                crate::NameKind::Preferred,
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
        name_organic(&graph)?;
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
