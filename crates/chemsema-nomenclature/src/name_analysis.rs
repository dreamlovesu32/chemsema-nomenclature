//! P-12.1–.4: structural interpretation, supplied-name qualification and
//! optional output selection are independent operations.
use crate::english::general::NameDesignation;
use crate::*;

/// Properties of this exact spelling. Unknown properties are not filled from
/// the caller's request or from the properties of another spelling.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameProperties {
    pub name: String,
    pub designation: Option<NameDesignation>,
    pub is_retained: Option<bool>,
    /// Proven permission in general nomenclature, even if PIN status is unresolved.
    pub general_use: Option<bool>,
    pub evidence: Vec<RuleDecision>,
    pub qualification_issue: Option<NamingFailure>,
}

impl NameProperties {
    pub(crate) fn known(
        name: &str,
        designation: NameDesignation,
        retained: Option<bool>,
        section: &str,
    ) -> Self {
        Self {
            general_use: Some(true),
            name: name.into(), designation: Some(designation), is_retained: retained,
            evidence: vec![RuleDecision {
                rule_id: "en.iupac2013.input-designation".into(), source_section: section.into(),
                summary: "classified this supplied spelling in its successful structural grammar, independently of the output request".into(),
            }], qualification_issue: None,
        }
    }

    pub(crate) fn unknown(name: &str, reason: &str) -> Self {
        Self {
            name: name.into(),
            designation: None,
            general_use: None,
            is_retained: None,
            evidence: vec![],
            qualification_issue: Some(NamingFailure::Unsupported {
                feature: reason.into(),
                rule_area: "P-12.1/P-12.4 name qualification".into(),
            }),
        }
    }

    // P-12.1/.3: a retained preselected name can satisfy Retained without
    // becoming a PIN. General use includes preferred and preselected names.
    pub fn check(&self, request: Option<NameKind>) -> Result<(), NamingFailure> {
        let Some(request) = request else {
            return Ok(());
        };
        let eligible = if request == NameKind::Retained {
            self.is_retained == Some(true)
        } else if request == NameKind::Systematic {
            self.general_use == Some(true)
        } else {
            self.designation.is_some_and(|d| d.satisfies(request))
        };
        if eligible {
            Ok(())
        } else {
            Err(self.qualification_issue.clone().unwrap_or_else(|| NamingFailure::Unsupported {
                feature: format!("supplied spelling `{}` does not satisfy {request:?}; designation {:?}, retained {:?}", self.name, self.designation, self.is_retained),
                rule_area: "P-12.1/P-12.3 supplied-name requirement".into(),
            }))
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameAnalysisOptions {
    pub context: NameInterpretationContext,
    /// Select a separate name from the interpreted graph; failure is stored,
    /// not used to reject structural interpretation.
    pub output_request: Option<NameKind>,
}
impl Default for NameAnalysisOptions {
    fn default() -> Self {
        Self {
            context: NameInterpretationContext::Unspecified,
            output_request: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameAnalysisResult {
    pub parsed: NameParseResult,
    pub supplied: NameProperties,
    pub canonical: NameProperties,
    pub input_requirement: Result<(), NamingFailure>,
    pub requested_output: Option<Result<NamingResult, NamingFailure>>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NameAnalysisResultV2 {
    pub parsed: NameParseResultV2,
    pub supplied: NameProperties,
    pub canonical: NameProperties,
    pub input_requirement: Result<(), NamingFailure>,
    pub requested_output: Option<Result<NamingResult, NamingFailure>>,
}

/// A failed PIN/retained check or unavailable output never discards the graph.
pub fn analyze_name(
    input: &NameInput,
    options: &NameAnalysisOptions,
) -> Result<NameAnalysisResult, NamingFailure> {
    let (parsed, evidence) =
        EnglishIupac2013Engine.interpret_name_with_context(input, options.context)?;
    let input_requirement = evidence.supplied.check(input.kind);
    let requested_output = options.output_request.map(|kind| {
        structure_to_name_with_context(
            &parsed.graph,
            &NamingOptions {
                language: input.language,
                kind,
            },
            options.context,
        )
    });
    Ok(NameAnalysisResult {
        parsed,
        supplied: evidence.supplied,
        canonical: evidence.canonical,
        input_requirement,
        requested_output,
    })
}

pub fn analyze_name_v2(
    input: &NameInput,
    options: &NameAnalysisOptions,
) -> Result<NameAnalysisResultV2, NamingFailure> {
    let (parsed, evidence) =
        EnglishIupac2013GraphV2Engine.interpret_name_v2_with_context(input, options.context)?;
    let input_requirement = evidence.supplied.check(input.kind);
    let requested_output = options.output_request.map(|kind| {
        EnglishIupac2013GraphV2Engine.name_graph_v2(
            &parsed.graph,
            &NamingOptions {
                language: input.language,
                kind,
            },
        )
    });
    Ok(NameAnalysisResultV2 {
        parsed,
        supplied: evidence.supplied,
        canonical: evidence.canonical,
        input_requirement,
        requested_output,
    })
}

#[derive(Debug, Clone)]
pub(crate) struct NameEvidence {
    pub migrated: bool,
    pub supplied: NameProperties,
    pub canonical: NameProperties,
}
impl NameEvidence {
    pub(crate) fn unknown(input: &str, canonical: &str) -> Self {
        Self {
            migrated: false,
            supplied: NameProperties::unknown(
                input,
                "legacy structural grammar has no migrated supplied-name qualification evidence",
            ),
            canonical: NameProperties::unknown(
                canonical,
                "legacy canonical selection has no construction-carried qualification evidence",
            ),
        }
    }
    pub(crate) fn from_selection(
        input: &str,
        designation: Option<NameDesignation>,
        retained: Option<bool>,
        selected: &Result<NamingResult, NamingFailure>,
        section: &str,
    ) -> Self {
        let supplied = designation.map_or_else(
            || NameProperties::unknown(input, "structure interpreted, but this exact supplied spelling has unresolved name qualification"),
            |d| NameProperties::known(input, d, retained, section));
        let canonical = match selected {
            Ok(n) => match n.iupac_designation() {
                Some(d) => NameProperties {
                    evidence: n.decisions.clone(),
                    ..NameProperties::known(&n.name, d, n.is_retained_name(), section)
                },
                None => {
                    NameProperties::unknown(&n.name, "selected name has unresolved qualification")
                }
            },
            Err(e) => NameProperties {
                qualification_issue: Some(e.clone()),
                ..NameProperties::unknown(input, "canonical selection unavailable")
            },
        };
        Self {
            migrated: true,
            supplied,
            canonical,
        }
    }
}

// P-22.1.3/P-63.1.1/P-64.2.1: reuse existing retained vocabularies only
// after their actual structural grammar agrees with the already parsed graph.
// No canonical output spelling can confer these properties on the input.
pub(crate) fn retained_vocabulary_evidence(
    input: &str,
    parsed: &NameParseResult,
) -> Option<NameEvidence> {
    fn properties(name: &str, graph: &ChemicalGraphV1) -> Option<NameProperties> {
        // P-66.6.4/P-14.4: check the written ring numbering,
        // citation and multiplicity against an independently assembled graph.
        if let Ok(Some((target,qualified)))=crate::english::substituted_benzaldehyde_source(name) {
            if !crate::chemistry::same_benzene_core_representation(&target,graph).ok()? {return None;}
            return Some(if qualified {
                NameProperties::known(name,NameDesignation::Preferred,Some(false),"P-66.6.4/P-14.4")
            }else{NameProperties::unknown(name,"unqualified benzaldehyde prefix syntax or ring numbering")});
        }
        // P-66.5.4.1/P-12: direct base grammar plus the actual charged
        // terminal operation proves the source graph before inheriting status.
        if let Some((target, designation))=crate::english::complete_chalcogenide_source(name) {
            if !crate::chemistry::same_benzene_core_representation(&target,graph).ok()? {return None;}
            return Some(match designation {
                Some(d)=>NameProperties::known(name,d,Some(false),"P-66.5.4.1/P-12"),
                None=>NameProperties::unknown(name,"direct nitrile chalcogenide structure interpreted; base source qualification unresolved"),
            });
        }
        use crate::english::{
            P6421RetainedKetoneStatus, p64_2_1_retained_ketone_name_status,
            retained_hydrocarbons::RetainedHydrocarbonParent,
        };
        if let Ok(parent) = RetainedHydrocarbonParent::parse(name) {
            if parent.graph().ok()?.is_isomorphic_to(graph).ok()? {
                let d = if parent.preferred() && parent.name() == name {
                    NameDesignation::RetainedPreferred
                } else {
                    NameDesignation::RetainedGeneral
                };
                return Some(NameProperties::known(name, d, Some(true), "P-22.1.3"));
            }
        }
        if let Ok((target, named)) =
            crate::english::parse_p63_1_1_source(name, Some(NameKind::Retained))
        {
            if target.is_isomorphic_to(graph).ok()? {
                // The successful source-vocabulary lookup, not a legacy tag,
                // proves this is one of the retained hydroxy names.
                let d = named.iupac_designation()?;
                return Some(NameProperties::known(name, d, Some(true), "P-63.1.1"));
            }
        }
        // P-12.4/P-14.3/P-64.3.1: this actual parent operation owns
        // source digits. A successful reference construction must not borrow
        // its canonical PIN properties for a noncanonical supplied spelling.
        if let Some(designation)=crate::english::fused_carbonyl_source_designation(name) {
            let (target,_)=crate::english::parse_p64_source_form(name,NameKind::Preferred).ok()?;
            if !target.is_isomorphic_to(graph).ok()? {return None;}
            return Some(match designation {
                Some(d)=>NameProperties::known(name,d,Some(false),"P-12.4/P-14.3/P-64.3.1"),
                None=>NameProperties::unknown(name,"actual fused carbonyl structure interpreted; supplied locant spelling is not qualified"),
            });
        }
        for kind in [NameKind::Preferred, NameKind::Systematic] {
            let Ok((target, source)) = crate::english::parse_p64_source_form(name, kind) else {
                continue;
            };
            // Only the retained-ketone and acyclic construction paragraphs read
            // for this migration carry qualification. Other P64 domains stay unknown.
            if !source.decisions.iter().any(|d| {
                d.source_section.starts_with("P-64.2.1") || d.source_section == "P-64.2.2.1"
            }) {
                continue;
            }
            if !target.is_isomorphic_to(graph).ok()? {
                continue;
            }
            let (d, retained) = match p64_2_1_retained_ketone_name_status(name)
                .ok()
                .map(|s| s.status)
            {
                Some(P6421RetainedKetoneStatus::PreferredPin) => {
                    (NameDesignation::RetainedPreferred, true)
                }
                Some(P6421RetainedKetoneStatus::GeneralOnly) => {
                    (NameDesignation::RetainedGeneral, true)
                }
                Some(P6421RetainedKetoneStatus::ObsoleteRejected) => return None,
                None if kind == NameKind::Preferred => (NameDesignation::Preferred, false),
                None => (NameDesignation::GeneralSystematic, false),
            };
            let mut properties =
                NameProperties::known(name, d, Some(retained), "P-64.2.1/P-64.2.2.1");
            properties.evidence.extend(source.decisions);
            return Some(properties);
        }
        None
    }
    let supplied = properties(input, &parsed.graph)?;
    let canonical = if input == parsed.canonical_name {
        supplied.clone()
    } else {
        properties(&parsed.canonical_name, &parsed.graph).unwrap_or_else(|| {
            NameProperties::unknown(
                &parsed.canonical_name,
                "canonical properties not carried by this legacy retained-name route",
            )
        })
    };
    Some(NameEvidence {
        migrated: true,
        supplied,
        canonical,
    })
}

// P-12.4: a lexical ownership probe can trigger the evidence-preserving
// interpretation path, but can never certify the input or replace its graph.
pub(crate) fn has_source_vocabulary_form(name: &str) -> bool {
    crate::english::retained_hydrocarbons::RetainedHydrocarbonParent::parse(name).is_ok()
        || crate::english::parse_p63_1_1_source(name, None).is_ok()
        || [NameKind::Preferred, NameKind::Systematic]
            .into_iter()
            .any(|kind| crate::english::parse_p64_source_form(name, kind).is_ok())
}
