//! P-29/P-71: one mapped hydride operation, distinct radical/attachment roles.
use super::plan::{MappedNamePlan, ParentFamily, SubstituentStructure, plan_organic_graph};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult, NamingFailure,
    NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

// P-76/P-14.2: recognize a limited locant-free conjugated-word envelope
// solely to report missing graph semantics. It does not validate every P-76
// word or construct a localized representative as a delocalized structure.
// Keep retained allyl and explicitly locanted ordinary radicals outside this
// boundary; other delocalized parent families still need their own grammar.
pub(crate) fn reject_unrepresented_delocalization(name: &str) -> Result<(), NamingFailure> {
    let stem = ["ylium", "ide", "yl"]
        .into_iter()
        .find_map(|suffix| name.strip_suffix(suffix));
    let Some(stem) = stem else {
        return Ok(());
    };
    let stem = stem.strip_prefix("cyclo").unwrap_or(stem);
    for (carbons, root) in super::alkane::ALKANE_ROOTS.iter().enumerate().skip(5) {
        let Some(term) = stem
            .strip_prefix(root)
            .and_then(|s| s.strip_prefix('a'))
            .and_then(|s| s.strip_suffix("en"))
        else {
            continue;
        };
        let Ok(double_bonds) = super::fundamentals::parse_basic_numerical_term(term) else {
            continue;
        };
        if double_bonds >= 2
            && double_bonds.checked_mul(2).and_then(|n| n.checked_add(1)) == Some(carbons)
        {
            return Err(NamingFailure::Unsupported {
                feature: "locant-free conjugated radical/ion needs typed delocalized electronic semantics; a fixed-site GraphV1 is not an equivalent inverse result".into(),
                rule_area: "P-76 delocalized radicals and ions".into(),
            });
        }
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CarbonYlRole {
    Molecular,
    Substituent,
    LegacyAttachment,
}

#[derive(Debug, Clone)]
pub struct CarbonYlPlan {
    graph: ChemicalGraphV1,
    parent: MappedNamePlan,
    site: String,
    role: CarbonYlRole,
}
impl CarbonYlPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn parent(&self) -> &MappedNamePlan {
        &self.parent
    }
    pub fn site(&self) -> &str {
        &self.site
    }
    pub fn role(&self) -> CarbonYlRole {
        self.role
    }

    // P-71.2.1.1/.2/P-29.2: realize suffix after actual site numbering.
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(unsupported(
                "no reviewed retained carbon yl name in this operation",
            ));
        }
        let loc = self
            .parent
            .numbering()
            .iter()
            .position(|a| a.atom == self.site)
            .unwrap()
            + 1;
        let root = super::alkane::ALKANE_ROOTS[self.parent.numbering().len()];
        // P-14.3.4.5: the radical/group has no remaining carbon H, and
        // every substitution is the same actual ordinary halo element.
        let halo = self
            .parent
            .substituents()
            .iter()
            .filter_map(|s| match s.structure {
                SubstituentStructure::Halogen { atomic_number, .. } => Some(atomic_number),
                _ => None,
            })
            .collect::<Vec<_>>();
        let uniform = !halo.is_empty()
            && halo.len()==self.parent.substituents().len()
            && halo.iter().all(|z| *z == halo[0])
            && self
                .graph
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 6)
                .all(|a| a.implicit_hydrogens == 0);
        let mut name = self.parent.suffix_operation_prefixes(uniform)?;
        if loc == 1 {
            name.push_str(&format!("{root}yl"));
        } else {
            name.push_str(&format!("{root}an-{loc}-yl"));
        }
        let mut decisions = if self.role == CarbonYlRole::Molecular {
            vec![
                trace(
                    "P-70.1",
                    "distinguished a molecular radical from an attachment group",
                ),
                trace(
                    "P-71.2.1",
                    "removed one hydrogen at the mapped monovalent radical center",
                ),
                trace(
                    "P-71.6",
                    "minimized the radical site locant before detachable hydroxy and halo prefixes",
                ),
                trace(
                    "P-71.7",
                    "the complete unbranched carbon parent contains the sole radical center",
                ),
            ]
        } else {
            vec![
                trace(
                    "P-29.1.1",
                    "identified the explicitly represented attachment group",
                ),
                trace(
                    "P-29.2",
                    "numbered the mapped single free valence before detachable prefixes",
                ),
            ]
        };
        if uniform {
            decisions.push(trace("P-14.3.4","P-14.3.4.5: omitted halo locants after proving every remaining substitutable H is replaced by the same element"));
        }
        Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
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
pub(crate) const LEGACY_WARNING: &str = "Legacy interpretation: attachment role uses a historical radical carrier; use an explicit interpretation context for molecular radicals or typed substituents";
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.2/P-70.1/P-71 mapped carbon yl roles".into(),
    }
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn trace(section: &str, summary: &str) -> RuleDecision {
    let rule = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|r| r.source_section == section)
        .expect("reviewed yl rule registered");
    RuleDecision {
        rule_id: rule.rule_id.into(),
        source_section: section.into(),
        summary: summary.into(),
    }
}

// P-70.1/P-29.1.1: infer role from actual graph attributes, never its label/name.
// Legacy carrier recognition is explicit and is disabled in strict graph APIs.
pub fn plan_carbon_yl(
    graph: &ChemicalGraphV1,
    allow_legacy: bool,
) -> Result<Option<CarbonYlPlan>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(graph)?;
    let free = graph.free_valence_topology().map_err(invalid)?;
    let radicals = graph
        .atoms
        .iter()
        .filter(|a| a.radical != RadicalState::None)
        .collect::<Vec<_>>();
    let (site, role) = match (radicals.as_slice(), free.sites.as_slice()) {
        ([a], []) if a.radical == RadicalState::Doublet => (a.id.clone(), CarbonYlRole::Molecular),
        ([], [s]) if s.order == FreeValenceOrderV1::Single => {
            (s.atom.clone(), CarbonYlRole::Substituent)
        }
        ([a], [s])
            if allow_legacy
                && a.radical == RadicalState::Doublet
                && s.order == FreeValenceOrderV1::Single
                && a.id == s.atom =>
        {
            (a.id.clone(), CarbonYlRole::LegacyAttachment)
        }
        _ => return Ok(None),
    };
    // Implementation boundary, not a normative size limit. Other parent/spin
    // families require their own source-backed operations and remain open.
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.len() > 100
        || graph.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.formal_charge != 0
                || !matches!(a.atomic_number, 6 | 8 | 9 | 17 | 35 | 53)
                || (a.atomic_number==8 && a.implicit_hydrogens!=1)
        })
        || graph.bonds.iter().any(|b| b.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let mut reference = graph.clone();
    reference
        .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
        .map_err(invalid)?;
    let atom = reference.atoms.iter_mut().find(|a| a.id == site).unwrap();
    if atom.atomic_number != 6
        || usize::from(atom.implicit_hydrogens)
            + graph
                .bonds
                .iter()
                .filter(|b| b.atoms.contains(&site))
                .count()
            != 3
    {
        return Ok(None);
    }
    // P-71.1/P-29.2: restore exactly the one removed H on a private same-ID
    // reference; the original spin/attachment graph remains the plan's graph.
    atom.radical = RadicalState::None;
    atom.implicit_hydrogens += 1;
    let Some(parent) = plan_organic_graph(&reference)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    if parent.parent_family() != ParentFamily::SaturatedCarbonChain
        || parent.groups().iter().any(|g|g.role!=super::plan::GroupRole::PrincipalAlcohol)
        || parent.numbering().len() > 20
        || parent.numbering().len() != graph.atoms.iter().filter(|a| a.atomic_number == 6).count()
        || parent
            .substituents()
            .iter()
            .any(|s| !matches!(s.structure, SubstituentStructure::Halogen { .. }))
    {
        return Ok(None);
    }
    let parent = parent.carbon_yl_parent(&site)?;
    Ok(Some(CarbonYlPlan {
        graph: graph.clone(),
        parent,
        site,
        role,
    }))
}

/// Directly interpreted hydride AST and actual yl site, independent of naming.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedCarbonYlName {
    pub graph: ChemicalGraphV1,
    pub parent_ast: super::organic_parser::OrganicNameAst,
    pub site: String,
    pub site_locant: usize,
    /// P-29.2/P-71.2.1: suffix syntax, independent of the neutral parent AST.
    pub uses_general_suffix: bool,
    pub context: Context,
}

#[derive(Debug, Clone)]
pub struct CarbonYlNameAnalysis {
    pub parsed: ParsedCarbonYlName,
    pub preferred: Result<NamingResult, NamingFailure>,
    pub input_is_preferred: Option<bool>,
}

// P-71.2.1/P-29.2: parse the hydride and suffix site directly, then create
// role-specific graphs. This operation never calls a graph naming plan/renderer.
pub fn parse_carbon_yl_structure(
    name: &str,
    context: Context,
) -> Result<Option<ParsedCarbonYlName>, NamingFailure> {
    if !name.ends_with("yl") {
        return Ok(None);
    }
    for n in (1..=20).rev() {
        let root = super::alkane::ALKANE_ROOTS[n];
        let located = name
            .strip_suffix("-yl")
            .and_then(|s| s.rsplit_once('-'))
            .and_then(|(stem, loc)| {
                stem.strip_suffix(&format!("{root}an"))
                    .map(|prefix| (prefix, loc))
            });
        let uses_general_suffix = located.is_some() || name.ends_with(&format!("{root}anyl"));
        let (prefix, loc) = if let Some((prefix, loc)) = located {
            let loc = loc
                .parse::<usize>()
                .map_err(|_| invalid("carbon yl site locant syntax"))?;
            (prefix, Some(loc))
        } else if let Some(prefix) = name.strip_suffix(&format!("{root}anyl")) {
            (
                prefix,
                if n == 1 || (n == 2 && prefix.is_empty()) {
                    Some(1)
                } else {
                    None
                },
            )
        } else if let Some(prefix) = name.strip_suffix(&format!("{root}yl")) {
            (prefix, Some(1))
        } else {
            continue;
        };
        let parent_name = format!("{prefix}{root}ane");
        let Some(parsed) = super::organic_parser::parse_carbon_operation_parent(
            &parent_name,
            &loc.into_iter().collect::<Vec<_>>(),
            true,
        )?
        else {
            continue;
        };
        // P-14.2: longest lexical parent must agree with the interpreted AST;
        // e.g. the tail of methyl must not be mistaken for an ethyl parent.
        if parsed.ast.carbons != n {
            continue;
        }
        let Some(loc) = loc else {
            return Err(NamingFailure::Ambiguous {
                message: "generic yl name omits a site with nonequivalent possible positions"
                    .into(),
            });
        };
        if loc == 0 || loc > n {
            return Err(invalid("carbon yl site locant outside parent"));
        }
        let mut graph = parsed.graph;
        let site = graph.atoms[loc - 1].id.clone(); // Direct AST interpreter binding.
        let a = &mut graph.atoms[loc - 1];
        if a.implicit_hydrogens == 0 {
            return Err(invalid("yl subtraction site has no hydrogen"));
        }
        a.implicit_hydrogens -= 1;
        // P-70.1: the same text admits distinct molecular and substituent roles.
        if context == Context::Unspecified {
            return Err(NamingFailure::Ambiguous{message:"yl spelling denotes either a molecular radical or an attachment group; specify interpretation context".into()});
        }
        a.radical = if context == Context::Substituent {
            RadicalState::None
        } else {
            RadicalState::Doublet
        };
        if matches!(context, Context::Substituent | Context::Legacy) {
            graph
                .set_free_valence_topology(FreeValenceTopologyV1 {
                    sites: vec![FreeValenceSiteV1 {
                        atom: site.clone(),
                        order: FreeValenceOrderV1::Single,
                    }],
                })
                .map_err(invalid)?;
        }
        graph.validate().map_err(invalid)?;
        crate::engine::validate_public_graph_semantics(&graph)?;
        return Ok(Some(ParsedCarbonYlName {
            graph,
            parent_ast: parsed.ast,
            site,
            site_locant: loc,
            uses_general_suffix,
            context,
        }));
    }
    Ok(None)
}

// P-12.1/.4: selection is optional analysis of an already interpreted graph.
// Its failure cannot discard that graph or turn an unknown spelling into a PIN.
pub fn analyze_carbon_yl_name(
    name: &str,
    context: Context,
) -> Result<Option<CarbonYlNameAnalysis>, NamingFailure> {
    let Some(parsed) = parse_carbon_yl_structure(name, context)? else {
        return Ok(None);
    };
    let preferred = plan_carbon_yl(&parsed.graph, context == Context::Legacy)
        .and_then(|p| {
            p.ok_or_else(|| {
                unsupported("canonical yl analysis is unavailable for interpreted structure")
            })
        })
        .and_then(|p| p.render(NameKind::Preferred));
    let input_is_preferred = preferred.as_ref().ok().map(|p| p.name == name);
    Ok(Some(CarbonYlNameAnalysis {
        parsed,
        preferred,
        input_is_preferred,
    }))
}

pub(crate) fn parse_carbon_yl(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    let Some(analysis) = analyze_carbon_yl_name(&input.name, context)? else {
        return Ok(None);
    };
    // P-12/P-29.2/P-71.2.1: record input status before canonical selection.
    let designation = if analysis.input_is_preferred == Some(true) {
        Some(super::general::NameDesignation::Preferred)
    } else if analysis.parsed.uses_general_suffix || analysis.parsed.parent_ast.general_form {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else {
        None
    };
    *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &analysis.preferred,
        "P-12.1/P-29.2/P-71.2.1",
    ));
    // P-12.1/P-71.2.1.1/.2: eligibility belongs to the input spelling,
    // not to a different preferred spelling returned by canonical analysis.
    if let Some(request) = input.kind {
        let source_kind = if analysis.input_is_preferred == Some(true) {
            NameKind::Preferred
        } else {
            NameKind::Systematic
        };
        if (request == NameKind::Preferred && analysis.input_is_preferred != Some(true))
            || !crate::engine::public_name_kind_matches(&input.name, source_kind, request)
        {
            return Err(unsupported(
                "input yl spelling does not satisfy the requested name designation; structural interpretation is available without a category requirement",
            ));
        }
    }
    let (canonical_name, kind, decisions, mut warnings) = match analysis.preferred {
        Ok(named) => (named.name, named.kind, named.decisions, named.warnings),
        Err(failure) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![trace(
                if context == Context::Molecular {
                    "P-71.2.1"
                } else {
                    "P-29.2"
                },
                "directly interpreted the hydride and actual yl site without canonical selection",
            )],
            vec![format!(
                "Canonical yl analysis unavailable: {failure:?}; input spelling retained without a PIN claim"
            )],
        ),
    };
    if canonical_name != input.name {
        warnings.push(
            "Input structure was parsed directly; canonical yl spelling differs from input".into(),
        );
    }
    if context == Context::Legacy && !warnings.iter().any(|w| w == LEGACY_WARNING) {
        warnings.push(LEGACY_WARNING.into());
    }
    Ok(Some(NameParseResult {
        graph: analysis.parsed.graph,
        canonical_name,
        kind,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}

// P-29.1.1/P-70.1: role constraints also apply to legacy early-return
// grammars. Out-of-domain role choices are unsupported, not silently coerced.
pub(crate) fn validate_role(
    graph: &ChemicalGraphV1,
    context: Context,
    parsing: bool,
) -> Result<(), NamingFailure> {
    if context == Context::Legacy {
        return Ok(());
    }
    let free = graph.free_valence_topology().map_err(invalid)?;
    let radical = graph.atoms.iter().any(|a| a.radical != RadicalState::None);
    if radical && !free.sites.is_empty() {
        return Err(unsupported(
            "simultaneous actual radical and attachment roles require a distinct operation",
        ));
    }
    match context {
        Context::Molecular if !free.sites.is_empty() => Err(unsupported(
            "attachment graph is incompatible with Molecular context",
        )),
        Context::Substituent if free.sites.is_empty() => Err(unsupported(
            "Substituent context requires explicit attachment topology",
        )),
        Context::Unspecified if parsing && (radical || !free.sites.is_empty()) => Err(unsupported(
            "complete cross-role interpretation is not migrated for this parent family",
        )),
        _ => Ok(()),
    }
}
