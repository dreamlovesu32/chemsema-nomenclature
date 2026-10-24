//! P-75.2: compose real ionic sites and monovalent radicals on mapped hydrides.
use super::carbon_ion::{
    CarbonIonPlan, ParsedCarbonIon, parse_carbon_ion_with_subtractions, plan_carbon_ion,
};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult, NamingFailure,
    NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug, Clone)]
pub struct CarbonRadicalIonPlan {
    graph: ChemicalGraphV1,
    ionic_parent: CarbonIonPlan,
    radicals: Vec<String>,
}
impl CarbonRadicalIonPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn ionic_parent(&self) -> &CarbonIonPlan {
        &self.ionic_parent
    }
    pub fn radical_sites(&self) -> &[String] {
        &self.radicals
    }
    // P-73.2.2.1/P-75.2: the inspected rules do not settle the complete
    // specific/general PIN competition for positive-only C2+ radical ions.
    pub fn pin_is_resolved(&self) -> bool {
        self.ionic_parent.parent().numbering().len() == 1
            || self.ionic_parent.sites().iter().any(|s| s.charge < 0)
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(unsupported(
                "retained radical-ion alternatives are not reviewed",
            ));
        }
        let resolved = self.pin_is_resolved();
        if kind == NameKind::Preferred && !resolved {
            return Err(unsupported(
                "C2+ positive-only radical ion has unresolved specific/general ionic-parent PIN competition",
            ));
        }
        // P-12.1/.4: a general-permitted request also accepts an established
        // PIN; preserve its actual designation rather than invent an alternative.
        let halo = self
            .graph
            .atoms
            .iter()
            .filter(|a| a.atomic_number != 6)
            .map(|a| a.atomic_number)
            .collect::<Vec<_>>();
        let uniform = !halo.is_empty()
            && halo.iter().all(|&z| z == halo[0])
            && self
                .graph
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 6)
                .all(|a| a.implicit_hydrogens == 0);
        let mut named = self.ionic_parent.render_radical_parent(uniform)?;
        // P-75.2: ionic suffixes precede radical suffixes; elide only the
        // final e at this final realization step, never reparse a rendered name.
        if named.name.ends_with('e') {
            named.name.pop();
        }
        let mut locants = self
            .radicals
            .iter()
            .map(|id| {
                self.ionic_parent
                    .parent()
                    .numbering()
                    .iter()
                    .position(|a| &a.atom == id)
                    .unwrap()
                    + 1
            })
            .collect::<Vec<_>>();
        locants.sort_unstable();
        if self.ionic_parent.parent().numbering().len() > 1 {
            named.name.push('-');
            named.name.push_str(
                &locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
            );
            named.name.push('-');
        }
        if locants.len() > 1 {
            named.name.push_str(
                &super::fundamentals::basic_numerical_term(locants.len()).map_err(invalid)?,
            );
        }
        named.name.push_str("yl");
        named.kind = if resolved {
            NameKind::Preferred
        } else {
            NameKind::Systematic
        };
        named.decisions.push(trace("P-75.2","used radical, anion, cation site priority and cited ionic suffixes before actual radical suffixes"));
        if self.ionic_parent.sites().iter().all(|s| s.charge < 0) {
            named.decisions.push(trace(
                "P-75.2.1",
                "composed actual radical sites with hydron-removal anionic sites",
            ));
        }
        if self.ionic_parent.sites().iter().any(|s| s.charge > 0) {
            named.decisions.push(trace(
                if self.ionic_parent.sites().iter().any(|s| s.charge < 0) {
                    "P-75.2.3"
                } else {
                    "P-75.2.2"
                },
                "composed actual signed ionic centers with the mapped molecular radical sites",
            ));
        }
        if uniform {
            named.decisions.push(trace("P-14.3.4","P-14.3.4.5: proved complete uniform halo replacement on the actual radical ion before omission"));
        }
        if !resolved {
            named.warnings.push("Valid general systematic radical-ion construction; unique PIN competition is unresolved".into());
        }
        Ok(named)
    }
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-75.2 actual carbon radical-ion operations".into(),
    }
}
fn trace(section: &str, summary: &str) -> RuleDecision {
    let r = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|r| r.source_section == section)
        .expect("reviewed radical-ion source registered");
    RuleDecision {
        rule_id: r.rule_id.into(),
        source_section: section.into(),
        summary: summary.into(),
    }
}

// P-75.2: restore one H at each actual monovalent radical site, then use
// the existing real carbon-ion operation and mapped parent; original survives.
pub fn plan_carbon_radical_ion(
    graph: &ChemicalGraphV1,
) -> Result<Option<CarbonRadicalIonPlan>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if !graph.atoms.iter().any(|a| a.formal_charge != 0)
        || !graph.atoms.iter().any(|a| a.radical != RadicalState::None)
        || graph.atoms.iter().any(|a| {
            a.radical != RadicalState::None
                && (a.radical != RadicalState::Doublet || a.atomic_number != 6)
        })
        || !graph
            .free_valence_topology()
            .map_err(invalid)?
            .sites
            .is_empty()
    {
        return Ok(None);
    }
    let mut ionic = graph.clone();
    let mut radicals = Vec::new();
    for a in &mut ionic.atoms {
        if a.radical == RadicalState::Doublet {
            a.implicit_hydrogens = a
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("radical H restoration overflows graph hydrogen count"))?;
            a.radical = RadicalState::None;
            radicals.push(a.id.clone());
        }
    }
    let Some(parent) = plan_carbon_ion(&ionic)? else {
        return Ok(None);
    };
    let parent = parent.with_radical_priority(&radicals)?;
    Ok(Some(CarbonRadicalIonPlan {
        graph: graph.clone(),
        ionic_parent: parent,
        radicals,
    }))
}

#[derive(Debug, Clone)]
pub struct ParsedCarbonRadicalIon {
    pub graph: ChemicalGraphV1,
    pub ionic_ast: ParsedCarbonIon,
    pub radical_sites: Vec<String>,
}
// P-75.2: direct ionic-parent grammar plus explicit radical locants; this
// interpreter has no naming-plan or rendering dependency.
pub fn parse_carbon_radical_ion_structure(
    name: &str,
    context: Context,
) -> Result<Option<ParsedCarbonRadicalIon>, NamingFailure> {
    // P-75.2/P-77: this grammar owns one parent word; component-separated
    // salt names belong to the ionic AST and must not lose their counterion.
    if name.chars().any(char::is_whitespace) {
        return Ok(None);
    }
    let Some(without_yl) = name.strip_suffix("yl") else {
        return Ok(None);
    };
    let (ionic, locants) = if let Some((body, mult)) = name.rsplit_once('-') {
        let Some(term) = mult.strip_suffix("yl") else {
            return Ok(None);
        };
        let count = if term.is_empty() {
            1
        } else {
            match super::fundamentals::parse_basic_numerical_term(term) {
                Ok(n) => n,
                Err(_) => return Ok(None),
            }
        };
        let Some((ionic, locants)) = body.rsplit_once('-') else {
            return Ok(None);
        };
        if !ionic.ends_with("id") && !ionic.ends_with("ylium") && !ionic.ends_with("(ylium)") {
            return Ok(None);
        }
        let locants = locants
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| invalid("radical-ion radical locant syntax"))?;
        if locants.len() != count {
            return Err(invalid("radical multiplier and locant count disagree"));
        }
        (ionic.to_owned(), locants)
    } else {
        if !without_yl.ends_with("id") && !without_yl.ends_with("ylium") {
            return Ok(None);
        }
        (without_yl.to_owned(), vec![1])
    };
    let ionic_name = if ionic.ends_with("id") {
        format!("{ionic}e")
    } else {
        ionic
    };
    let Some(ast) = parse_carbon_ion_with_subtractions(&ionic_name, &locants)? else {
        return Ok(None);
    };
    let n = ast.precursor.carbons;
    // P-14.3.4/P-75.2: generic omitted charge positions cannot borrow
    // equivalence from an ionic reference before the radical site exists.
    if n > 1
        && ["anide", "anylium"].iter().any(|ending| {
            ionic_name.ends_with(&format!("{}{ending}", super::alkane::ALKANE_ROOTS[n]))
        })
    {
        return Err(unsupported(
            "generic ionic center locants omitted in a radical-bearing multiatom parent",
        ));
    }
    if !name.contains('-') && n != 1 {
        return Err(unsupported(
            "radical-ion radical position is omitted outside a mononuclear parent",
        ));
    }
    if !matches!(context, Context::Molecular | Context::Legacy) {
        return Err(unsupported(
            "charged attachment alternatives and cross-role analysis are not migrated; request Molecular explicitly",
        ));
    }
    let mut graph = ast.graph.clone();
    let mut radicals = Vec::new();
    for loc in locants {
        if loc == 0 || loc > n {
            return Err(invalid("radical-ion radical position outside parent"));
        }
        let a = &mut graph.atoms[loc - 1];
        if a.radical != RadicalState::None {
            return Err(unsupported(
                "multiple H losses on one radical atom need a spin-unspecified multivalent representation",
            ));
        }
        if a.implicit_hydrogens == 0 {
            return Err(invalid(
                "radical subtraction site has no hydrogen after ionic operations",
            ));
        }
        a.implicit_hydrogens -= 1;
        a.radical = RadicalState::Doublet;
        radicals.push(a.id.clone());
    }
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    Ok(Some(ParsedCarbonRadicalIon {
        graph,
        ionic_ast: ast,
        radical_sites: radicals,
    }))
}
#[derive(Debug, Clone)]
pub struct CarbonRadicalIonAnalysis {
    pub parsed: ParsedCarbonRadicalIon,
    pub preferred: Result<NamingResult, NamingFailure>,
    pub general: Result<NamingResult, NamingFailure>,
    pub input_is_preferred: Option<bool>,
}
pub fn analyze_carbon_radical_ion_name(
    name: &str,
    context: Context,
) -> Result<Option<CarbonRadicalIonAnalysis>, NamingFailure> {
    let Some(parsed) = parse_carbon_radical_ion_structure(name, context)? else {
        return Ok(None);
    };
    let plan = plan_carbon_radical_ion(&parsed.graph)
        .and_then(|p| p.ok_or_else(|| unsupported("radical-ion canonical analysis unavailable")));
    let preferred = plan
        .as_ref()
        .map_err(Clone::clone)
        .and_then(|p| p.render(NameKind::Preferred));
    let general = plan
        .as_ref()
        .map_err(Clone::clone)
        .and_then(|p| p.render(NameKind::Systematic));
    let input_is_preferred = preferred.as_ref().ok().map(|p| p.name == name);
    Ok(Some(CarbonRadicalIonAnalysis {
        parsed,
        preferred,
        general,
        input_is_preferred,
    }))
}
pub(crate) fn parse_public(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    let Some(analysis) = analyze_carbon_radical_ion_name(&input.name, context)? else {
        return Ok(None);
    };
    // P-12/P-75.2: input qualification belongs to the interpreted ionic AST.
    let supplied = if analysis.input_is_preferred == Some(true) {
        Some(super::general::NameDesignation::Preferred)
    } else if analysis.parsed.ionic_ast.general_form
        || analysis
            .general
            .as_ref()
            .is_ok_and(|n| n.name == input.name)
    {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else {
        None
    };
    let selected = analysis
        .preferred
        .clone()
        .or_else(|_| analysis.general.clone());
    *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        supplied,
        Some(false),
        &selected,
        "P-12.1/P-75.2",
    ));
    if input.kind == Some(NameKind::Preferred) && analysis.input_is_preferred != Some(true) {
        return Err(unsupported(
            "input radical-ion spelling has no proved preferred-name qualification; structure is available without that requirement",
        ));
    }
    if input.kind == Some(NameKind::Retained) {
        return Err(unsupported(
            "retained radical-ion qualification is not reviewed",
        ));
    }
    let named = if input.kind == Some(NameKind::Systematic) {
        analysis.general
    } else {
        analysis.preferred.or(analysis.general)
    };
    let (canonical_name, kind, decisions, mut warnings) = match named {
        Ok(n) => (n.name, n.kind, n.decisions, n.warnings),
        Err(e) if input.kind.is_some() => return Err(e),
        Err(e) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![trace(
                "P-75.2",
                "directly interpreted ionic and radical subtraction sites without canonical selection",
            )],
            vec![format!(
                "Canonical analysis unavailable: {e:?}; input retained without a PIN claim"
            )],
        ),
    };
    if context == Context::Legacy {
        warnings.push("Legacy radical-ion interpretation selects the historical molecular role; explicit Molecular context is recommended".into());
    }
    if canonical_name != input.name {
        warnings.push("Directly interpreted radical-ion structure; canonical spelling differs without qualifying the input as preferred".into());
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
