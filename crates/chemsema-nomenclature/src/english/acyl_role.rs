//! P-65.1.7/P-71.3.1: one mapped acyl construction, distinct graph roles.
use super::carbon_radical::{CarbonYlRole, LEGACY_WARNING};
use super::functional_acyl::{
    MappedFunctionalAcyl, parse_functional_acyl_structure, plan_functional_acyl,
};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult, NamingFailure,
    NamingLanguage, NamingResult, RuleSetId,
};

#[derive(Debug, Clone)]
pub struct AcylRolePlan {
    graph: ChemicalGraphV1,
    acyl: MappedFunctionalAcyl,
    role: CarbonYlRole,
}
impl AcylRolePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    /// All actual C/double-bond-heteroatom bindings; storage order carries no priority.
    pub fn sites(&self) -> &[(String, String)] {
        &self.acyl.sites
    }
    /// A scalar site exists only for a monoacyl plan.
    pub fn carbon(&self) -> Option<&str> {
        (self.acyl.sites.len() == 1).then(|| self.acyl.sites[0].0.as_str())
    }
    pub fn oxygen(&self) -> Option<&str> {
        (self.acyl.sites.len() == 1
            && self
                .graph
                .atoms
                .iter()
                .any(|a| a.id == self.acyl.sites[0].1 && a.atomic_number == 8))
        .then(|| self.acyl.sites[0].1.as_str())
    }
    pub fn site_kinds(&self) -> &[super::functional_acyl::FunctionalAcylKind] {
        &self.acyl.kinds
    }
    pub fn role(&self) -> CarbonYlRole {
        self.role
    }
    /// Private OH is an acid-reference operation, never an original atom.
    pub fn acid_reference(&self) -> &super::plan::MappedNamePlan {
        &self.acyl.base.parent
    }
    // P-103.2.5: the same amino-acyl competition applies in every consumer.
    // P-12/P-65.1.7/P-103.2.5: retain the selected parent's actual
    // cause in both strict rendering and independent source qualification.
    pub(crate) fn preferred_issue(&self)->Option<NamingFailure> {self.acyl.preferred_issue()}
    pub fn pin_is_resolved(&self) -> bool {
        self.acyl.pin_is_resolved()
    }
    // P-65.1.7.1/.2.1/.4.1/P-71.3.1: render only after mapped selection.
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        // P-65.1.7.2.1/.3.1: retained bare-root vocabulary is selected
        // from this actual parent, never a whole graph/answer lookup.
        let amino=if kind==NameKind::Retained && self.acyl.all_oxo() && self.sites().len()==1 {
            super::plan::amido_prefix::retained_acyl_word(self.acid_reference())
        }else{None};
        let word = if let Some(root)=&amino {root.clone()}else if kind == NameKind::Retained {
            if !self.acyl.all_oxo() {
                return Err(unsupported(
                    "retained root identity after functional replacement is not established",
                ));
            }
            if !self.acyl.base.parent.substituents().is_empty() {
                return Err(unsupported(
                    "retained status of the complete substituted acyl is not established",
                ));
            }
            match (
                self.acyl.sites.len(),
                self.acyl.base.parent.parent_family(),
                self.acyl.base.parent.numbering().len(),
            ) {
                (1, super::plan::ParentFamily::BenzoicParent, _) => "benzoyl".into(),
                (1, super::plan::ParentFamily::SaturatedCarbonChain, 1) => "formyl".into(),
                (1, super::plan::ParentFamily::SaturatedCarbonChain, 2) => "acetyl".into(),
                (1, super::plan::ParentFamily::SaturatedCarbonChain, 3) => "propionyl".into(),
                (1, super::plan::ParentFamily::SaturatedCarbonChain, 4) => "butyryl".into(),
                // P-65.1.7.2.1/.3.1: bare diacyl retained roots refer to
                // both actual acid-derived sites, never one arbitrary endpoint.
                (2, super::plan::ParentFamily::SaturatedCarbonChain, 2) => "oxalyl".into(),
                (2, super::plan::ParentFamily::SaturatedCarbonChain, 3) => "malonyl".into(),
                (2, super::plan::ParentFamily::SaturatedCarbonChain, 4) => "succinyl".into(),
                (2, super::plan::ParentFamily::SaturatedCarbonChain, 5) => "glutaryl".into(),
                _ => {
                    return Err(unsupported(
                        "retained acyl vocabulary outside the directly reviewed root domain",
                    ));
                }
            }
        } else {
            self.acyl.word()?
        };
        if kind==NameKind::Preferred {if let Some(issue)=self.preferred_issue(){return Err(issue);}}
        let section = if self.role == CarbonYlRole::Molecular {
            "P-71.3.1"
        } else {
            "P-65.1.7.1"
        };
        // P-65.1.7.2.1/.3.1/.4: the acid-derived root operation is
        // independent of the molecular versus attachment role.
        let root_clause = if amino.is_some() {"P-103.2.5"}else if !self.acyl.all_oxo() {
            self.acyl.functional_source_clause()
        } else {
            match (
                self.acyl.sites.len(),
                self.acyl.base.parent.parent_family(),
                self.acyl.base.parent.numbering().len(),
            ) {
                (1, super::plan::ParentFamily::BenzoicParent, _)
                | (1, super::plan::ParentFamily::SaturatedCarbonChain, 1 | 2)
                | (2, super::plan::ParentFamily::SaturatedCarbonChain, 2) => "P-65.1.7.2.1",
                _ if kind == NameKind::Retained => "P-65.1.7.3.1",
                _ if self.acyl.sites.iter().all(|(c, _)| {
                    !self
                        .acyl
                        .base
                        .parent
                        .numbering()
                        .iter()
                        .any(|n| &n.atom == c)
                }) =>
                {
                    "P-65.1.7.4.2"
                }
                _ => "P-65.1.7.4.1",
            }
        };
        let root_rule = acyl_root_rule(root_clause);
        let mut decisions = vec![
            super::plan::decision(
                section,
                "constructed the actual acyl radical or attachment from its mapped reference without mixing roles",
            ),
            super::plan::decision(
                root_rule,
                &format!(
                    "{root_clause}: selected the acyl root and substituents using the shared mapped parent and numbering"
                ),
            ),
        ];
        // P-66.6.3/Table6.4: the actual CH=X attachment is also the
        // preferred external-carbon aldehyde prefix, independently of dispatch.
        if self.acyl.sites.len() == 1
            && self.acyl.base.parent.numbering().len() == 1
            && matches!(
                self.acyl.kinds[0],
                super::functional_acyl::FunctionalAcylKind::Thio
                    | super::functional_acyl::FunctionalAcylKind::Seleno
                    | super::functional_acyl::FunctionalAcylKind::Telluro
            )
        {
            decisions.push(crate::RuleDecision {rule_id:"en.iupac2013.p66.6.3.table-6.4.external-carbon-prefix".into(),source_section:"P-66.6.3/Table 6.4".into(),summary:"recognized the actual CH=X acyl attachment as the preferred external-carbon aldehyde prefix".into()});
        }
        Ok(NamingResult {
            name: word,
            kind: if kind == NameKind::Retained {
                NameKind::Retained
            } else if self.pin_is_resolved() {
                NameKind::Preferred
            } else {
                NameKind::Systematic
            },
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: if self.role == CarbonYlRole::LegacyAttachment {
                vec![LEGACY_WARNING.into()]
            } else {
                vec![]
            },
        })
    }
}

// P-70.1/P-65.1.7/P-71.3.1: actual electronic and attachment state
// determines the role. Only a private copy is converted for acid selection.
pub fn plan_acyl_role(
    graph: &ChemicalGraphV1,
    allow_legacy: bool,
) -> Result<Option<AcylRolePlan>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(graph)?;
    let free = graph.free_valence_topology().map_err(invalid)?;
    let radicals = graph
        .atoms
        .iter()
        .filter(|a| a.radical != RadicalState::None)
        .collect::<Vec<_>>();
    // P-65.1.7.1/P-71.3.1: every represented site must have the
    // same explicit role. Local Doublet centers do not imply total spin coupling.
    let all_doublet = radicals.iter().all(|a| a.radical == RadicalState::Doublet);
    let all_single = free
        .sites
        .iter()
        .all(|s| s.order == FreeValenceOrderV1::Single);
    let radical_ids = radicals.iter().map(|a| a.id.clone()).collect::<Vec<_>>();
    let (sites, role) = if !radicals.is_empty() && free.sites.is_empty() && all_doublet {
        (radical_ids, CarbonYlRole::Molecular)
    } else if radicals.is_empty() && !free.sites.is_empty() && all_single {
        (
            free.sites.iter().map(|s| s.atom.clone()).collect(),
            CarbonYlRole::Substituent,
        )
    } else if allow_legacy
        && !radicals.is_empty()
        && all_doublet
        && all_single
        && radical_ids
            .iter()
            .collect::<std::collections::BTreeSet<_>>()
            == free
                .sites
                .iter()
                .map(|s| &s.atom)
                .collect::<std::collections::BTreeSet<_>>()
    {
        (radical_ids, CarbonYlRole::LegacyAttachment)
    } else {
        return Ok(None);
    };
    let mut attachment = graph.clone();
    for a in &mut attachment.atoms {
        if sites.contains(&a.id) {
            a.radical = RadicalState::None;
        }
    }
    attachment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .into_iter()
                .map(|atom| FreeValenceSiteV1 {
                    atom,
                    order: FreeValenceOrderV1::Single,
                })
                .collect(),
        })
        .map_err(invalid)?;
    let Some(acyl) = plan_functional_acyl(&attachment)? else {
        return Ok(None);
    };
    Ok(Some(AcylRolePlan {
        graph: graph.clone(),
        acyl,
        role,
    }))
}

// P-65.1.7/P-71.3.1: direct acid/acyl grammar constructs the graph.
// Naming is optional analysis after interpretation, never its admission gate.
pub(crate) fn parse_public(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    if input.name.chars().any(char::is_whitespace) {
        return Ok(None);
    }
    let Some(parsed) = parse_functional_acyl_structure(&input.name)? else {
        return Ok(None);
    };
    let source_issue = parsed.source_issue;
    let parsed = parsed.reference;
    if context == Context::Unspecified {
        return Err(NamingFailure::Ambiguous {message:"acyl spelling denotes a molecular radical or an attachment group; specify interpretation context".into()});
    }
    let mut graph = parsed.fragment;
    if context == Context::Molecular {
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
            .map_err(invalid)?;
    }
    // P-65.1.7.1/P-71.3.1: apply the selected role at every actual
    // acid-derived carbonyl site; do not leave an unrepresented second site.
    for a in &mut graph.atoms {
        if parsed.sites.iter().any(|(c, _)| c == &a.id) {
            a.radical = if context == Context::Substituent {
                RadicalState::None
            } else {
                RadicalState::Doublet
            };
        }
    }
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let mut preferred_issue=None;
    let (selected, resolved) = match plan_acyl_role(&graph, true) {
        Ok(Some(plan)) => {
            preferred_issue=plan.preferred_issue();
            let resolved = plan.pin_is_resolved();
            (
                plan.render(if resolved {
                    NameKind::Preferred
                } else {
                    NameKind::Systematic
                }),
                resolved,
            )
        }
        Ok(None) => (
            Err(unsupported(
                "preferred parent selection is unavailable for the independently interpreted acyl graph",
            )),
            false,
        ),
        Err(e) => (Err(e), false),
    };
    let mixed=parsed.acid_ast.prefixes.iter().any(|p|matches!(p,super::organic_parser::OrganicPrefixAst::Carboxy {..}));
    let designation = if !parsed.qualified {
        None
    } else if let Some(d) = retained_root_designation(&input.name) {
        Some(d)
    } else if parsed.general || !resolved&&!mixed {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else if resolved && selected.is_ok() {
        Some(super::general::NameDesignation::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(designation.is_some_and(|d| d.satisfies(NameKind::Retained))),
        &selected,
        "P-65.1.7/P-71.3.1",
    );
    // P-65.1.7.5/P-103.2.5: keep proven general use separate from
    // incomplete preferred comparison; mixed-acyl profiles remain unreviewed.
    let mixed = parsed
        .acid_ast
        .prefixes
        .iter()
        .any(|p| matches!(p, super::organic_parser::OrganicPrefixAst::Carboxy { .. }));
    if parsed.qualified && (!mixed || parsed.general) {
        proof.supplied.general_use = Some(true);
        if !resolved {
            proof.supplied.qualification_issue = preferred_issue.clone().or_else(||selected.as_ref().err().cloned());
        }
    }
    // P-12.1/.4: a verified selected General construction retains its
    // permission even when the preferred designation is still unresolved.
    if selected.is_ok() && !resolved {
        proof.canonical.general_use = Some(true);
        proof.canonical.qualification_issue = preferred_issue.clone();
    }
    // P-65.1.8.1/.3: construction success cannot grant General permission
    // to an explicitly excluded source spelling. Preserve its exact reason.
    if let Some(issue) = source_issue {
        proof.supplied.general_use = Some(false);
        proof.supplied.qualification_issue = Some(issue);
    }
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, mut warnings) = match selected {
        Ok(n) => (n.name, n.kind, n.decisions, n.warnings),
        Err(e) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![super::plan::decision(
                "P-65.1.7.1",
                "interpreted the actual acyl graph before unavailable preferred analysis",
            )],
            vec![format!(
                "Canonical analysis unavailable: {e:?}; structure retained"
            )],
        ),
    };
    if context == Context::Legacy && !warnings.iter().any(|s| s == LEGACY_WARNING) {
        warnings.push(LEGACY_WARNING.into());
    }
    Ok(Some(NameParseResult {
        graph,
        canonical_name,
        kind,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.1.7/P-71.3.1 mapped acyl roles".into(),
    }
}

// P-12.1/P-65.1.7/P-103.2.5: classify the actual acyl grammar of an
// already produced spelling; unknown preferred competition stays unknown.
pub(crate) fn supplied_designation(name: &str) -> Option<Option<super::general::NameDesignation>> {
    let parsed = parse_functional_acyl_structure(name).ok()??.reference;
    if !parsed.qualified {
        return Some(None);
    }
    if let Some(d) = retained_root_designation(name) {
        return Some(Some(d));
    }
    if parsed.general {
        return Some(Some(super::general::NameDesignation::GeneralSystematic));
    }
    Some(
        plan_acyl_role(&parsed.fragment, false)
            .ok()
            .flatten()
            .and_then(|p|if p.pin_is_resolved(){Some(super::general::NameDesignation::Preferred)}
                else if !parsed.acid_ast.prefixes.iter().any(|p|matches!(p,super::organic_parser::OrganicPrefixAst::Carboxy {..})){Some(super::general::NameDesignation::GeneralSystematic)}else{None}),
    )
}

// P-65.1.7.2.1/.3.1: retained lexical roots, independently of role.
// This vocabulary grants no retained identity to a whole substituted name.
fn retained_root_designation(name: &str) -> Option<super::general::NameDesignation> {
    use super::general::NameDesignation as D;
    if super::plan::amido_prefix::retained_acyl_parent(name).is_some(){return Some(D::RetainedGeneral);}
    match name {
        "formyl" | "acetyl" | "benzoyl" | "oxalyl" => Some(D::RetainedPreferred),
        "propionyl" | "butyryl" | "malonyl" | "succinyl" | "glutaryl" => Some(D::RetainedGeneral),
        _ => None,
    }
}

// The frozen rule register groups these subclauses under P-65.1.7.2-.4.
// Keep its actual rule identity and the precise reviewed clause together.
pub(super) fn acyl_root_rule(root_clause: &str) -> &'static str {
    match root_clause {
        "P-103.2.5" => "P-103.2.5",
        "P-65.1.7.2.1" | "P-65.1.7.2.2" | "P-65.1.7.2.3" => "P-65.1.7.2",
        "P-65.1.7.3.1" => "P-65.1.7.3",
        "P-65.1.7.5" => "P-65.1.7.5",
        _ => "P-65.1.7.4",
    }
}
