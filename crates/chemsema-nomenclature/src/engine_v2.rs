use crate::english::{
    parse_p69_2_4_name_v2, parse_p69_2_5_name_v2, parse_p69_2_6_name_v2, parse_p69_2_7_name_v2,
    parse_p69_3_name_v2, parse_p69_4_name_v2, parse_p69_5_name_v2,
};
use crate::graph_v2::ChemicalGraphV2;
use crate::{
    EnglishIupac2013Engine, NameInput, NameKind, NameParseResultV2, NamingFailure, NamingLanguage,
    NamingOptions, NamingResult, NomenclatureEngine, NomenclatureEngineV2,
};

/// Unified IUPAC 2013 English engine for GraphV2.
#[derive(Debug, Clone, Copy, Default)]
pub struct EnglishIupac2013GraphV2Engine;

impl NomenclatureEngineV2 for EnglishIupac2013GraphV2Engine {
    fn name_graph_v2(
        &self,
        graph: &ChemicalGraphV2,
        options: &NamingOptions,
    ) -> Result<NamingResult, NamingFailure> {
        if options.language != NamingLanguage::English {
            return Err(unsupported(
                "the GraphV2 engine currently implements English only",
            ));
        }
        graph.validate().map_err(invalid)?;
        // P-8/P-9/P-69.3: V2 adds multicenter interactions, not missing
        // isotope, stereochemical-composition or polymer-repeat semantics.
        crate::engine::validate_public_graph_assumptions(&graph.assumptions)?;

        // P-12.4/P-69: recognize every structural family, then qualify the
        // candidates. A general-only match must not regain a false PIN via V1.
        use crate::english::*;
        use crate::family::{FamilyAttempt, select_family_names};
        let attempts = [
            ("P-69.2.4", attempt_p69_2_4_graph_v2(graph)),
            ("P-69.2.5", attempt_p69_2_5_graph_v2(graph)),
            ("P-69.2.6", attempt_p69_2_6_graph_v2(graph)),
            ("P-69.3", attempt_p69_3_graph_v2(graph)),
            ("P-69.4", attempt_p69_4_graph_v2(graph)),
            ("P-69.2.7", attempt_p69_2_7_graph_v2(graph, options.kind)),
            ("P-69.5", attempt_p69_5_graph_v2(graph, options.kind)),
        ];
        if let FamilyAttempt::Owned(result) = select_family_names(attempts, options.kind) {
            return result;
        }

        // An interaction-free V2 graph is a lossless V1 graph.  This preserves
        // the public P-1--P-68 surface instead of creating a second, narrower
        // naming universe merely because the caller selected the newer schema.
        if graph.interactions.is_empty() {
            let v1 = graph.clone().try_into_v1().map_err(invalid)?;
            return EnglishIupac2013Engine.name_graph(&v1, options);
        }

        Err(unsupported(
            "no source-backed P-69 GraphV2 name covers this interaction graph and name category",
        ))
    }

    fn parse_name_v2(&self, input: &NameInput) -> Result<NameParseResultV2, NamingFailure> {
        self.parse_name_v2_with_context(input, crate::NameInterpretationContext::Legacy)
    }
}

impl EnglishIupac2013GraphV2Engine {
    pub fn parse_name_v2_with_context(
        &self,
        input: &NameInput,
        context: crate::NameInterpretationContext,
    ) -> Result<NameParseResultV2, NamingFailure> {
        let (parsed, evidence) = self.parse_or_analyze_v2(input, context, true)?;
        if evidence.migrated {
            evidence.supplied.check(input.kind)?;
        }
        Ok(parsed)
    }

    pub(crate) fn interpret_name_v2_with_context(
        &self,
        input: &NameInput,
        context: crate::NameInterpretationContext,
    ) -> Result<(NameParseResultV2, crate::name_analysis::NameEvidence), NamingFailure> {
        self.parse_or_analyze_v2(input, context, false)
    }

    fn parse_or_analyze_v2(
        &self,
        input: &NameInput,
        context: crate::NameInterpretationContext,
        check_legacy_input: bool,
    ) -> Result<(NameParseResultV2, crate::name_analysis::NameEvidence), NamingFailure> {
        if input.language != NamingLanguage::English {
            return Err(unsupported(
                "the GraphV2 engine currently implements English only",
            ));
        }
        crate::english::orthography::validate_complete_name_orthography(&input.name)
            .map_err(invalid)?;
        macro_rules! accept {
            ($parsed:expr, $section:literal) => {
                if let Ok(parsed) = $parsed {
                    // P-69/P-29.1.1: these owning grammars describe complete
                    // interaction structures; never flatten them through V1.
                    if context == crate::NameInterpretationContext::Substituent {
                        return Err(unsupported(
                            "V2 interaction substituent context is not migrated",
                        ));
                    }
                    parsed.graph.validate().map_err(invalid)?;
                    crate::engine::validate_public_graph_assumptions(&parsed.graph.assumptions)?;
                    let supplied = v2_input_properties(&input.name, parsed.kind, $section);
                    // P-12.4: canonical selection is optional analysis of an
                    // already interpreted graph. Keep the graph on failure.
                    let selected = self.name_graph_v2(&parsed.graph, &NamingOptions {
                        language: input.language, kind: parsed.kind,
                    });
                    let (canonical_name, kind, decisions, mut warnings, canonical) = match selected {
                        Ok(n) => {
                            let properties = v2_input_properties(&n.name, n.kind, $section);
                            (n.name, n.kind, n.decisions, n.warnings, properties)
                        }
                        Err(error) => {
                            let properties = crate::NameProperties {
                                qualification_issue: Some(error.clone()),
                                ..crate::NameProperties::unknown(&parsed.canonical_name, "canonical V2 selection unavailable")
                            };
                            (parsed.canonical_name, parsed.kind, parsed.decisions,
                             vec![format!("structure interpreted; optional canonical selection unavailable: {error:?}")], properties)
                        }
                    };
                    if let Some(issue) = &supplied.qualification_issue {
                        warnings.push(format!("supplied-name qualification unresolved: {issue:?}"));
                    }
                    return Ok((NameParseResultV2 {
                        graph: parsed.graph, canonical_name, language: input.language, kind,
                        rule_set: crate::RuleSetId::IUPAC_BLUE_BOOK_2013_EN, decisions, warnings,
                    }, crate::name_analysis::NameEvidence { migrated: true, supplied, canonical }));
                }
            };
        }
        // P-69.2.4-.7/P-69.3-.5: properties come from the successful
        // structural grammar's supplied form, before any graph naming request.
        accept!(parse_p69_2_4_name_v2(&input.name), "P-69.2.4");
        accept!(parse_p69_2_5_name_v2(&input.name), "P-69.2.5");
        accept!(parse_p69_2_6_name_v2(&input.name), "P-69.2.6");
        accept!(parse_p69_2_7_name_v2(&input.name), "P-69.2.7");
        accept!(parse_p69_3_name_v2(&input.name), "P-69.3");
        accept!(parse_p69_4_name_v2(&input.name), "P-69.4");
        accept!(parse_p69_5_name_v2(&input.name), "P-69.5");
        if check_legacy_input {
            // P-12.4: V1's public boundary already consumes migrated evidence
            // and retains explicit legacy compatibility. Do not parse it again.
            let parsed = EnglishIupac2013Engine.parse_name_with_context(input, context)?;
            let evidence =
                crate::name_analysis::NameEvidence::unknown(&input.name, &parsed.canonical_name);
            return Ok((lift_v1(parsed), evidence));
        }
        let (parsed, evidence) =
            EnglishIupac2013Engine.interpret_name_with_context(input, context)?;
        Ok((lift_v1(parsed), evidence))
    }
}

fn lift_v1(parsed: crate::NameParseResult) -> NameParseResultV2 {
    NameParseResultV2 {
        graph: ChemicalGraphV2::from_v1(&parsed.graph),
        canonical_name: parsed.canonical_name,
        language: parsed.language,
        kind: parsed.kind,
        rule_set: parsed.rule_set,
        decisions: parsed.decisions,
        warnings: parsed.warnings,
    }
}

// P-12/P-69: the source parsers classify their actual accepted form.
// Retained ocene identity alone does not prove PIN vs general-only status.
fn v2_input_properties(name: &str, kind: NameKind, section: &str) -> crate::NameProperties {
    use crate::english::general::NameDesignation as D;
    if let Some(issue) = crate::english::p69_2_7_supplied_qualification_issue(name) {
        let mut p =
            crate::NameProperties::unknown(name, "unresolved frozen-source qualification conflict");
        p.qualification_issue = Some(issue);
        p.general_use = Some(true);
        return p;
    }
    match kind {
        NameKind::Preferred => crate::NameProperties::known(name, D::Preferred, None, section),
        NameKind::Systematic => {
            crate::NameProperties::known(name, D::GeneralSystematic, None, section)
        }
        NameKind::Retained => {
            let mut p = crate::NameProperties::unknown(
                name,
                "retained ocene identity is proved; preferred/general qualification is not established by this parent route",
            );
            p.is_retained = Some(true);
            p.general_use = Some(true);
            p.evidence.push(crate::RuleDecision { rule_id: "en.iupac2013.input-retention".into(), source_section: section.into(), summary: "successful retained-ocene structural grammar proves retained identity independently of PIN status".into() });
            p
        }
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69 unified GraphV2 API".into(),
    }
}
