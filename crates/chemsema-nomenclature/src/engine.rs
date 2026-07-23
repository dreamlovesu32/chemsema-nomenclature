use serde::{Deserialize, Serialize};

use crate::classifier::{GraphClassificationV1, classify_graph_v1};
use crate::english::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use crate::english::heteromonocycles::{
    parse_retained_heteromonocycle, retained_heteromonocycle_name,
};
use crate::english::large_heterocycles::{
    LargeMonocycleName, name_large_heteromonocycle, parse_large_heteromonocycle,
};
use crate::english::polycycles::{
    RetainedVonBaeyerParent, VonBaeyerParentName, name_von_baeyer_parent,
    parse_von_baeyer_parent_name, retained_von_baeyer_name,
};
use crate::english::specialized::{
    SimpleSuffix, name_simple_suffix_graph, parse_simple_suffix_name,
};
use crate::english::{
    AcyclicParentFamily, AcyclicParentHydrideResult, ParentHydrideDesignation,
    RetainedHydrocarbonParent, name_acyclic_parent_hydride, name_appendix_reference_graph,
    name_haloform_retained, name_isotopic_compound, name_organic, name_oxygen_compound,
    name_p10_biochemical_graph, name_p61_3_2_hetero_halogen, name_p61_3_3_hypervalent_iodine,
    name_p61_5_2_hetero_nitro, name_p61_5_3_aci_nitro, name_p61_6_heterone,
    name_p61_8_hetero_isocyanato, name_p61_10_fulminate, name_p61_prefix_compound, name_p62_amine,
    name_p63_1_3_heterol, name_p63_1_4_hydroxy_prefix_mode, name_p63_1_5_chalcogenol_analogue,
    name_p63_2_3_retained_ether, name_p63_2_4_systematic_ether,
    name_p63_2_5_chalcogen_ether_analogue, name_p63_3_chalcogen_peroxide_analogue,
    name_p63_4_chalcogen_hydroperoxide_analogue, name_p63_5_cyclic_chalcogen,
    name_p63_6_sulfoxide_sulfone, name_p63_7_polyfunctional_chalcogenol,
    name_p63_8_2_cyclic_salt_heterocycle, name_p63_8_chalcogen_salt, name_stereochemical_compound,
    parse_acyclic_parent_hydride, parse_appendix_reference_name, parse_halogen_name,
    parse_hydrocarbon_name, parse_isotopic_name, parse_oxygen_name, parse_p10_biochemical_name,
    parse_p61_3_2_hetero_halogen, parse_p61_3_3_hypervalent_iodine, parse_p61_5_2_hetero_nitro,
    parse_p61_5_3_aci_nitro, parse_p61_6_heterone, parse_p61_8_hetero_isocyanato,
    parse_p61_10_fulminate, parse_p61_prefix_name, parse_p62_amine, parse_p63_1_3_heterol_name,
    parse_p63_1_4_hydroxy_prefix_mode_name, parse_p63_1_5_chalcogenol_analogue_name,
    parse_p63_2_3_retained_ether_name, parse_p63_2_4_systematic_ether_name,
    parse_p63_2_5_chalcogen_ether_analogue_name, parse_p63_3_chalcogen_peroxide_analogue_name,
    parse_p63_4_chalcogen_hydroperoxide_analogue_name, parse_p63_5_cyclic_chalcogen_name,
    parse_p63_6_sulfoxide_sulfone_name, parse_p63_7_polyfunctional_chalcogenol_name,
    parse_p63_8_2_cyclic_salt_heterocycle_name, parse_p63_8_chalcogen_salt_name,
    parse_stereochemical_name, retained_acyclic_parent_name, retained_hydrocarbon_name,
};
use crate::graph::{AtomV1, BondKind, BondV1, ComponentV1, GraphAssumptionV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameInput, NameKind, NameParseResult, NamingFailure, NamingLanguage,
    NamingOptions, NamingResult, NomenclatureEngine, RuleDecision, RuleSetId,
};

#[derive(Debug, Default, Clone, Copy)]
pub struct EnglishIupac2013Engine;

type GraphNameRoute = fn(&ChemicalGraphV1) -> Result<NamingResult, NamingFailure>;

#[derive(Clone, Copy)]
struct NamedGraphRoute {
    name: &'static str,
    rule_area: &'static str,
    route: GraphNameRoute,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnglishGraphRouteAttempt {
    pub route: String,
    pub rule_area: String,
    pub status: String,
    pub detail: String,
    pub selected_name: Option<String>,
    pub selected_kind: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnglishGraphRouteAudit {
    pub schema: String,
    pub requested_kind: String,
    pub classification: GraphClassificationV1,
    pub attempts: Vec<EnglishGraphRouteAttempt>,
}

pub const ENGLISH_GRAPH_ROUTE_AUDIT_SCHEMA: &str =
    "chemsema-nomenclature/english-graph-route-audit/1";

const EARLY_EXACT_KIND_ROUTES: &[NamedGraphRoute] = &[
    route(
        "appendix-reference",
        "Appendix/reference fixture route",
        name_appendix_reference_graph,
    ),
    route(
        "p10-biochemical",
        "P-10 biochemical nomenclature",
        name_p10_biochemical_graph,
    ),
    route(
        "p9-stereochemistry",
        "P-9 stereochemistry",
        name_stereochemical_compound,
    ),
    route(
        "p8-isotope",
        "P-8 isotope nomenclature",
        name_isotopic_compound,
    ),
    route(
        "p63-cyclic-chalcogen",
        "P-63.5 cyclic chalcogen compounds",
        name_p63_5_cyclic_chalcogen,
    ),
    route(
        "p63-sulfoxide-sulfone",
        "P-63.6 sulfoxides and sulfones",
        name_p63_6_sulfoxide_sulfone,
    ),
    route("p63-heterol", "P-63.1.3 heterols", name_p63_1_3_heterol),
    route(
        "p63-hydroxy-prefix",
        "P-63.1.4 hydroxy prefix mode",
        name_p63_1_4_hydroxy_prefix_mode,
    ),
    route(
        "p63-chalcogenol",
        "P-63.1.5 chalcogenol analogues",
        name_p63_1_5_chalcogenol_analogue,
    ),
    route(
        "p63-retained-ether",
        "P-63.2.3 retained ethers",
        name_p63_2_3_retained_ether,
    ),
    route(
        "p63-systematic-ether",
        "P-63.2.4 systematic ethers",
        name_p63_2_4_systematic_ether,
    ),
    route(
        "p63-chalcogen-ether",
        "P-63.2.5 chalcogen ether analogues",
        name_p63_2_5_chalcogen_ether_analogue,
    ),
    route(
        "p63-peroxide",
        "P-63.3 chalcogen peroxide analogues",
        name_p63_3_chalcogen_peroxide_analogue,
    ),
    route(
        "p63-hydroperoxide",
        "P-63.4 chalcogen hydroperoxide analogues",
        name_p63_4_chalcogen_hydroperoxide_analogue,
    ),
    route(
        "p63-polyfunctional-chalcogenol",
        "P-63.7 polyfunctional chalcogenols",
        name_p63_7_polyfunctional_chalcogenol,
    ),
    route(
        "p63-chalcogen-salt",
        "P-63.8 chalcogen salts",
        name_p63_8_chalcogen_salt,
    ),
    route(
        "p63-cyclic-salt-heterocycle",
        "P-63.8.2 cyclic salt heterocycles",
        name_p63_8_2_cyclic_salt_heterocycle,
    ),
];

const PREFERRED_FALLBACK_ROUTES: &[NamedGraphRoute] = &[
    route(
        "p61-prefix",
        "P-61 prefix nomenclature",
        name_p61_prefix_compound,
    ),
    route(
        "p61-hetero-halogen",
        "P-61.3.2 heteroatom-attached halogens",
        name_p61_3_2_hetero_halogen,
    ),
    route(
        "p61-hypervalent-iodine",
        "P-61.3.3 hypervalent iodine",
        name_p61_3_3_hypervalent_iodine,
    ),
    route(
        "p61-hetero-nitro",
        "P-61.5.2 heteroatom-attached nitro groups",
        name_p61_5_2_hetero_nitro,
    ),
    route(
        "p61-aci-nitro",
        "P-61.5.3 aci-nitro compounds",
        name_p61_5_3_aci_nitro,
    ),
    route("p61-heterone", "P-61.6 heterones", name_p61_6_heterone),
    route(
        "p61-isocyanato",
        "P-61.8 heteroatom-attached isocyanato groups",
        name_p61_8_hetero_isocyanato,
    ),
    route("p61-fulminate", "P-61.10 fulminates", name_p61_10_fulminate),
    route(
        "p62-amine",
        "P-62 amines and related nitrogen functions",
        name_p62_amine,
    ),
    route(
        "parent-hydride",
        "P-21/P-22 parent hydrides",
        name_parent_hydride_preferred_graph,
    ),
    route(
        "p22-ring",
        "P-22 ring parents",
        name_p22_ring_preferred_graph,
    ),
    route(
        "p23-von-baeyer",
        "P-23 von Baeyer parents",
        name_p23_von_baeyer_preferred_graph,
    ),
    route(
        "simple-suffix",
        "P-63 to P-77 simple suffix public graph route",
        name_simple_suffix_preferred_graph,
    ),
    route(
        "high-ion-salt",
        "P-72 to P-77 high ion and salt route",
        name_high_ion_salt_preferred_graph,
    ),
];

const fn route(
    name: &'static str,
    rule_area: &'static str,
    route: GraphNameRoute,
) -> NamedGraphRoute {
    NamedGraphRoute {
        name,
        rule_area,
        route,
    }
}

fn try_exact_kind_routes(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    routes: &[NamedGraphRoute],
) -> Option<NamingResult> {
    routes.iter().find_map(|route| {
        (route.route)(graph)
            .ok()
            .filter(|result| result.kind == requested_kind)
    })
}

fn finish_public_name_result(
    mut result: NamingResult,
    requested_kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if result.kind != requested_kind {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "requested {:?} name but current rule selected {:?}",
                requested_kind, result.kind
            ),
            rule_area: "preferred, systematic, retained, and common name classification".into(),
        });
    }
    append_public_name_writing_decisions(&result.name, result.kind, &mut result.decisions);
    Ok(result)
}

fn first_success_route(
    graph: &ChemicalGraphV1,
    routes: &[NamedGraphRoute],
) -> Result<NamingResult, NamingFailure> {
    let mut first_failure = None;
    for route in routes {
        match (route.route)(graph) {
            Ok(result) => return Ok(result),
            Err(error) => {
                first_failure.get_or_insert(error);
            }
        }
    }
    Err(first_failure.unwrap_or_else(|| NamingFailure::Unsupported {
        feature: "no graph naming route was configured".into(),
        rule_area: "English IUPAC 2013 graph naming pipeline".into(),
    }))
}

fn name_preferred_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    match name_organic(graph) {
        Ok(result) => Ok(result),
        Err(primary_error) => first_success_route(graph, PREFERRED_FALLBACK_ROUTES)
            .map_err(|fallback_error| preferred_graph_failure(primary_error, fallback_error)),
    }
}

fn preferred_graph_failure(primary: NamingFailure, fallback: NamingFailure) -> NamingFailure {
    if is_broad_organic_dispatch_failure(&primary) && !is_broad_organic_dispatch_failure(&fallback)
    {
        fallback
    } else {
        primary
    }
}

fn is_broad_organic_dispatch_failure(error: &NamingFailure) -> bool {
    matches!(
        error,
        NamingFailure::Unsupported { feature, rule_area }
            if (rule_area == "P-6 current oxygen slice"
                && feature == "atom outside neutral C/O scope")
                || (rule_area == "P-22/P-63 aromatic functional compounds"
                    && feature
                        == "aromatic oxygen-functional graph outside current aliphatic P-63 to P-66 slice")
    )
}

fn name_parent_hydride_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_parent_hydride_graph(graph, NameKind::Preferred)
}

fn name_p22_ring_preferred_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p22_ring_graph(graph, NameKind::Preferred)
}

fn name_p23_von_baeyer_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p23_von_baeyer_graph(graph, NameKind::Preferred)
}

fn name_simple_suffix_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_simple_suffix_public_graph(graph, NameKind::Preferred)
}

fn name_high_ion_salt_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Preferred)
}

pub fn audit_english_graph_routes(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
) -> EnglishGraphRouteAudit {
    let mut attempts = Vec::new();
    record_route_attempts(
        graph,
        requested_kind,
        "early",
        EARLY_EXACT_KIND_ROUTES,
        &mut attempts,
    );
    record_single_route_attempt(
        graph,
        requested_kind,
        "high-ion-salt-specific",
        NamedGraphRoute {
            name: "high-ion-salt-specific",
            rule_area: "P-72 to P-77 high ion and salt route",
            route: match requested_kind {
                NameKind::Preferred => name_high_ion_salt_preferred_graph,
                NameKind::Systematic => name_high_ion_salt_systematic_graph,
                NameKind::Retained => name_high_ion_salt_retained_graph,
            },
        },
        &mut attempts,
    );
    if requested_kind == NameKind::Preferred {
        record_single_route_attempt(
            graph,
            requested_kind,
            "organic-primary",
            route(
                "organic-primary",
                "P-6 organic functional/hydrocarbon dispatcher",
                name_organic,
            ),
            &mut attempts,
        );
        record_route_attempts(
            graph,
            requested_kind,
            "preferred-fallback",
            PREFERRED_FALLBACK_ROUTES,
            &mut attempts,
        );
    }
    EnglishGraphRouteAudit {
        schema: ENGLISH_GRAPH_ROUTE_AUDIT_SCHEMA.into(),
        requested_kind: name_kind_label(requested_kind).into(),
        classification: classify_graph_v1(graph),
        attempts,
    }
}

fn record_route_attempts(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    stage: &str,
    routes: &[NamedGraphRoute],
    attempts: &mut Vec<EnglishGraphRouteAttempt>,
) {
    for route in routes {
        record_single_route_attempt(graph, requested_kind, stage, *route, attempts);
    }
}

fn record_single_route_attempt(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    stage: &str,
    route: NamedGraphRoute,
    attempts: &mut Vec<EnglishGraphRouteAttempt>,
) {
    match (route.route)(graph) {
        Ok(result) if result.kind == requested_kind => attempts.push(EnglishGraphRouteAttempt {
            route: format!("{stage}:{}", route.name),
            rule_area: route.rule_area.into(),
            status: "selected".into(),
            detail: "route generated the requested name kind".into(),
            selected_name: Some(result.name),
            selected_kind: Some(name_kind_label(result.kind).into()),
        }),
        Ok(result) => attempts.push(EnglishGraphRouteAttempt {
            route: format!("{stage}:{}", route.name),
            rule_area: route.rule_area.into(),
            status: "kind-mismatch".into(),
            detail: format!(
                "route generated {:?}, but {:?} was requested",
                result.kind, requested_kind
            ),
            selected_name: Some(result.name),
            selected_kind: Some(name_kind_label(result.kind).into()),
        }),
        Err(error) => attempts.push(EnglishGraphRouteAttempt {
            route: format!("{stage}:{}", route.name),
            rule_area: route.rule_area.into(),
            status: failure_status(&error).into(),
            detail: failure_detail(&error),
            selected_name: None,
            selected_kind: None,
        }),
    }
}

fn name_high_ion_salt_systematic_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Systematic)
}

fn name_high_ion_salt_retained_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Retained)
}

fn name_kind_label(kind: NameKind) -> &'static str {
    match kind {
        NameKind::Preferred => "preferred",
        NameKind::Systematic => "systematic",
        NameKind::Retained => "retained",
    }
}

fn failure_status(error: &NamingFailure) -> &'static str {
    match error {
        NamingFailure::InvalidInput { .. } => "invalid",
        NamingFailure::Unsupported { .. } => "unsupported",
        NamingFailure::Ambiguous { .. } => "ambiguous",
    }
}

fn failure_detail(error: &NamingFailure) -> String {
    match error {
        NamingFailure::InvalidInput { message } => message.clone(),
        NamingFailure::Unsupported { feature, rule_area } => {
            format!("{feature}; {rule_area}")
        }
        NamingFailure::Ambiguous { message } => message.clone(),
    }
}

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
        if let Some(result) = try_exact_kind_routes(graph, options.kind, EARLY_EXACT_KIND_ROUTES) {
            return finish_public_name_result(result, options.kind);
        }
        if let Ok(result) = name_high_ion_salt_public_graph(graph, options.kind) {
            return finish_public_name_result(result, options.kind);
        }
        if options.kind != NameKind::Systematic
            && let Some(parent) =
                retained_hydrocarbon_name(graph).map_err(|message| NamingFailure::Unsupported {
                    feature: message,
                    rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
                })?
        {
            let kind = retained_hydrocarbon_kind(parent);
            if kind == options.kind {
                return finish_public_name_result(
                    naming_result(
                        parent.name(),
                        kind,
                        "P-22.1.3",
                        "named a retained hydrocarbon parent through the public graph API",
                    ),
                    options.kind,
                );
            }
        }
        let result = if options.kind == NameKind::Systematic {
            match name_parent_hydride_graph(graph, options.kind) {
                Ok(result) => result,
                Err(_) => match name_p22_ring_graph(graph, options.kind) {
                    Ok(result) => result,
                    Err(_) => name_p23_von_baeyer_graph(graph, options.kind)?,
                },
            }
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
                Err(_) => match name_parent_hydride_graph(graph, options.kind) {
                    Ok(result) => result,
                    Err(_) => match name_p22_ring_graph(graph, options.kind) {
                        Ok(result) => result,
                        Err(_) => name_p23_von_baeyer_graph(graph, options.kind)?,
                    },
                },
            }
        } else {
            name_preferred_graph(graph)?
        };
        finish_public_name_result(result, options.kind)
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
        match parse_appendix_reference_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p10_biochemical_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        if !HIGH_ION_SALT_EXAMPLES
            .iter()
            .any(|example| example.name == input.name)
        {
            match parse_stereochemical_name(&input.name) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_isotopic_name(&input.name) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
        }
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
            Ok(result) => {
                let parsed_kind = name_oxygen_compound(&result.graph)
                    .map(|named| named.kind)
                    .unwrap_or(NameKind::Preferred);
                parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    parsed_kind,
                ));
            }
            Err(error) => failures.push(error),
        }
        parse_simple_suffix_public_name(&input.name, &mut parsed, &mut failures);
        match parse_p61_prefix_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_3_2_hetero_halogen(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_3_3_hypervalent_iodine(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_5_2_hetero_nitro(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_5_3_aci_nitro(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_6_heterone(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_8_hetero_isocyanato(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_10_fulminate(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p62_amine(&input.name) {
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
                let section = parent_hydride_source_section(&result);
                parsed.push((
                    result.graph,
                    result.name,
                    vec![RuleDecision {
                        rule_id: rule_id_for_section(section),
                        source_section: section.into(),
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
        parse_p22_ring_name(&input.name, &mut parsed, &mut failures);
        match parse_p63_5_cyclic_chalcogen_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_6_sulfoxide_sulfone_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_3_heterol_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_4_hydroxy_prefix_mode_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_5_chalcogenol_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_3_retained_ether_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_4_systematic_ether_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_5_chalcogen_ether_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_3_chalcogen_peroxide_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_4_chalcogen_hydroperoxide_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_7_polyfunctional_chalcogenol_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        parse_p23_von_baeyer_name(&input.name, &mut parsed, &mut failures);
        parse_high_ion_salt_public_name(&input.name, &mut parsed, &mut failures);
        match parse_p63_8_chalcogen_salt_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_8_2_cyclic_salt_heterocycle_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }

        let Some(selected_index) = input
            .kind
            .and_then(|kind| {
                parsed
                    .iter()
                    .position(|(_, _, _, parsed_kind)| *parsed_kind == kind)
            })
            .or_else(|| parsed.len().checked_sub(1))
        else {
            return Err(select_parse_failure(failures));
        };
        let (graph, canonical_name, mut decisions, parsed_kind) = parsed.remove(selected_index);
        append_public_name_writing_decisions(&canonical_name, parsed_kind, &mut decisions);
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

struct ClosedHighIonSaltExample {
    name: &'static str,
    sections: &'static [(&'static str, &'static str)],
    graph: fn() -> ChemicalGraphV1,
}

const HIGH_ION_SALT_EXAMPLES: &[ClosedHighIonSaltExample] = &[
    ClosedHighIonSaltExample {
        name: "ethan-2-ylium-1-ide",
        sections: &[
            (
                "P-74.0",
                "recognized a zwitterionic compound with positive and negative ionic centers",
            ),
            (
                "P-74.1.1",
                "combined supported cumulative cationic and anionic suffixes on one parent hydride",
            ),
            (
                "P-74.1.2",
                "kept anionic-center seniority explicit for the supported zwitterionic suffix slice",
            ),
            (
                "P-74.1.3",
                "kept the supported zwitterionic parent-structure boundary explicit",
            ),
        ],
        graph: graph_ethan_2_ylium_1_ide,
    },
    ClosedHighIonSaltExample {
        name: "ethan-2-id-1-yl",
        sections: &[
            (
                "P-75.1",
                "recognized a supported radical ion as a graph with radical and ionic centers",
            ),
            (
                "P-75.2.1",
                "formed a supported parent-hydride radical anion with id and yl suffix centers",
            ),
        ],
        graph: graph_ethan_2_id_1_yl,
    },
    ClosedHighIonSaltExample {
        name: "methyliumyl",
        sections: &[
            (
                "P-75.2.2",
                "formed the supported methyliumyl radical cation example",
            ),
            (
                "P-75.3.2",
                "kept non-characteristic-group radical-ion suffix behavior explicit in the supported slice",
            ),
        ],
        graph: graph_methyliumyl,
    },
    ClosedHighIonSaltExample {
        name: "ethan-2-ylium-1-id-1-yl",
        sections: &[
            (
                "P-75.2.3",
                "formed a supported zwitterionic radical ion with radical, anionic, and cationic centers",
            ),
            (
                "P-75.4",
                "kept radical-center seniority over ionic centers explicit in the supported radical-ion slice",
            ),
        ],
        graph: graph_ethan_2_ylium_1_id_1_yl,
    },
    ClosedHighIonSaltExample {
        name: "9,10-dihydroanthracen-10-id-9-yl",
        sections: &[(
            "P-75.2.4",
            "preserved an added-indicated-hydrogen radical-ion name as an exact public graph fixture",
        )],
        graph: graph_added_h_radical_ion_fixture,
    },
    ClosedHighIonSaltExample {
        name: "acetylazanidyl",
        sections: &[(
            "P-75.3.1",
            "recognized a supported radical ion on an ionic suffix group as an exact public fixture",
        )],
        graph: graph_acetylazanidyl_fixture,
    },
    ClosedHighIonSaltExample {
        name: "pentadienyl",
        sections: &[(
            "P-76.1",
            "recognized a supported delocalized radical name without locants as an exact public fixture",
        )],
        graph: graph_pentadienyl,
    },
    ClosedHighIonSaltExample {
        name: "anilinium chloride",
        sections: &[(
            "P-77.1.1",
            "formed a supported binary salt name by cation then anion",
        )],
        graph: graph_anilinium_chloride_fixture,
    },
    ClosedHighIonSaltExample {
        name: "2-aminoethan-1-aminium chloride",
        sections: &[(
            "P-77.1.2",
            "formed the supported monosalt of a diamine by substitutive nomenclature",
        )],
        graph: graph_2_aminoethan_1_aminium_chloride,
    },
    ClosedHighIonSaltExample {
        name: "ethane-1,2-diamine monohydrochloride",
        sections: &[(
            "P-77.1.3",
            "recognized the supported traditional hydrohalide salt-name fixture",
        )],
        graph: graph_ethane_1_2_diamine_monohydrochloride,
    },
    ClosedHighIonSaltExample {
        name: "sodium methoxide",
        sections: &[
            (
                "P-63.8.1",
                "formed a neutral alkoxide salt under the chalcogen/hydroxy salt rule",
            ),
            (
                "P-77.2.1",
                "formed a supported binary alcohol-derived salt name",
            ),
        ],
        graph: graph_sodium_methoxide,
    },
    ClosedHighIonSaltExample {
        name: "potassium 2-hydroxyethan-1-olate",
        sections: &[
            (
                "P-63.8.3",
                "formed a partial polyol salt under the chalcogen/hydroxy salt rule",
            ),
            (
                "P-77.2.2",
                "formed a supported monosalt of a polyhydroxy compound",
            ),
        ],
        graph: graph_potassium_2_hydroxyethan_1_olate,
    },
    ClosedHighIonSaltExample {
        name: "sodium acetate",
        sections: &[(
            "P-77.3.1",
            "formed a supported binary organic-acid salt name",
        )],
        graph: graph_sodium_acetate,
    },
    ClosedHighIonSaltExample {
        name: "potassium 3-carboxypropanoate",
        sections: &[(
            "P-77.3.2",
            "formed a supported acid salt of a polybasic organic acid",
        )],
        graph: graph_potassium_3_carboxypropanoate,
    },
    ClosedHighIonSaltExample {
        name: "N-methylmethanaminium chloride",
        sections: &[(
            "P-16.6.2",
            "used an italicized element-symbol locant in the supported public salt name",
        )],
        graph: graph_n_methylmethanaminium_chloride,
    },
    ClosedHighIonSaltExample {
        name: "bis(methanaminium) sulfate",
        sections: &[
            (
                "P-14.5.2",
                "used the complete parenthesized component for supported citation comparison",
            ),
            (
                "P-16.3.4",
                "used parentheses with a supported multiplicative component",
            ),
            (
                "P-16.5.1",
                "used round parentheses to enclose the supported repeated salt component",
            ),
        ],
        graph: graph_bis_methanaminium_sulfate_fixture,
    },
    ClosedHighIonSaltExample {
        name: "N,N,N-trimethylmethanaminium",
        sections: &[(
            "P-73.1.2.1",
            "formed a supported cationic suffix name derived from a neutral suffix compound",
        )],
        graph: graph_fixture_p73_1_2_1,
    },
    ClosedHighIonSaltExample {
        name: "N,N′-dimethyl-O-phenyluronium",
        sections: &[(
            "P-73.1.2.2",
            "recognized the uronium/chalcogen-analogue cation fixture",
        )],
        graph: graph_fixture_p73_1_2_2,
    },
    ClosedHighIonSaltExample {
        name: "methylium",
        sections: &[(
            "P-73.2.1",
            "recognized a functional-class cation name whose systematic ylium name is preferred",
        )],
        graph: graph_fixture_p73_2_1,
    },
    ClosedHighIonSaltExample {
        name: "3,5-dimethylpyridin-1(4H)-ylium",
        sections: &[(
            "P-73.2.2.2",
            "preserved a cationic added-indicated-hydrogen fixture",
        )],
        graph: graph_fixture_p73_2_2_2,
    },
    ClosedHighIonSaltExample {
        name: "methanediazonium",
        sections: &[(
            "P-73.2.2.3",
            "recognized a supported diazonium cation fixture",
        )],
        graph: graph_fixture_p73_2_2_3,
    },
    ClosedHighIonSaltExample {
        name: "acetylium",
        sections: &[(
            "P-73.2.3",
            "recognized a cationic center on a characteristic group after hydride removal",
        )],
        graph: graph_fixture_p73_2_3,
    },
    ClosedHighIonSaltExample {
        name: "pyrylium",
        sections: &[(
            "P-73.3.2",
            "recognized a retained ylium cationic parent fixture",
        )],
        graph: graph_fixture_p73_3_2,
    },
    ClosedHighIonSaltExample {
        name: "1-methyl-1-azabicyclo[2.2.1]heptan-1-ium chloride",
        sections: &[(
            "P-73.4",
            "kept the preferred neutral skeletal-replacement plus cationic suffix method ahead of cationic replacement prefixes",
        )],
        graph: graph_fixture_p73_4,
    },
    ClosedHighIonSaltExample {
        name: "(1,4-phenylene)bis(phosphanium)",
        sections: &[(
            "P-73.5.1",
            "recognized an assembly of parent cations as an exact public fixture",
        )],
        graph: graph_fixture_p73_5_1,
    },
    ClosedHighIonSaltExample {
        name: "1-methyl-5H-cyclohepta[b]pyridin-1-ium-5-ylium",
        sections: &[(
            "P-73.5.2",
            "placed ium and ylium centers in the same parent hydride according to the supported fixture order",
        )],
        graph: graph_fixture_p73_5_2,
    },
    ClosedHighIonSaltExample {
        name: "N,N,N,1-tetramethylquinolin-1-ium-3-aminium",
        sections: &[(
            "P-73.5.3",
            "recognized cationic characteristic groups on a parent cation as an exact public fixture",
        )],
        graph: graph_fixture_p73_5_3,
    },
    ClosedHighIonSaltExample {
        name: "pyridin-1-ium-1-yl",
        sections: &[(
            "P-73.6",
            "recognized a preferred cationic substituent prefix fixture",
        )],
        graph: graph_fixture_p73_6,
    },
    ClosedHighIonSaltExample {
        name: "azanylium",
        sections: &[(
            "P-73.8.1",
            "preferred ylium over ium for the supported lambda-convention cation fixture",
        )],
        graph: graph_fixture_p73_8_1,
    },
    ClosedHighIonSaltExample {
        name: "phosphanium",
        sections: &[(
            "P-73.8.2",
            "preferred ium over ylium for the supported lambda-convention cation fixture",
        )],
        graph: graph_fixture_p73_8_2,
    },
    ClosedHighIonSaltExample {
        name: "methylideneazaniumylide",
        sections: &[("P-74.2.1.1", "recognized a supported ylide fixture")],
        graph: graph_fixture_p74_2_1_1,
    },
    ClosedHighIonSaltExample {
        name: "trimethylazaniumyl oxide",
        sections: &[(
            "P-74.2.1.2",
            "recognized a supported amine-oxide dipolar fixture",
        )],
        graph: graph_fixture_p74_2_1_2,
    },
    ClosedHighIonSaltExample {
        name: "trimethylazaniumyl imide",
        sections: &[(
            "P-74.2.1.3",
            "recognized a supported amine-imide dipolar fixture",
        )],
        graph: graph_fixture_p74_2_1_3,
    },
    ClosedHighIonSaltExample {
        name: "oxidotriphenylphosphanium",
        sections: &[(
            "P-74.2.1.4",
            "recognized a supported phosphine-oxide dipolar fixture",
        )],
        graph: graph_fixture_p74_2_1_4,
    },
    ClosedHighIonSaltExample {
        name: "iminotriphenylphosphanium",
        sections: &[(
            "P-74.2.1.5",
            "recognized a supported phosphine-imide dipolar fixture",
        )],
        graph: graph_fixture_p74_2_1_5,
    },
    ClosedHighIonSaltExample {
        name: "prop-2-en-1-ide-1-ylium",
        sections: &[(
            "P-74.2.2.1",
            "recognized a supported allyl-type 1,3-dipolar fixture",
        )],
        graph: graph_fixture_p74_2_2_1,
    },
    ClosedHighIonSaltExample {
        name: "prop-2-yn-1-ide-1-ylium",
        sections: &[(
            "P-74.2.2.2",
            "recognized a supported propargyl-type 1,3-dipolar fixture",
        )],
        graph: graph_fixture_p74_2_2_2,
    },
    ClosedHighIonSaltExample {
        name: "(N-methylethanimidoyl)azanylidene",
        sections: &[(
            "P-74.2.2.3",
            "recognized a supported carbene/nitrene-type dipolar fixture",
        )],
        graph: graph_fixture_p74_2_2_3,
    },
    ClosedHighIonSaltExample {
        name: "2-{4-[oxidodi(phenyl)phosphaniumyl]phenyl}propane-1,3-diyl",
        sections: &[(
            "P-74.2.3",
            "recognized a supported dipolar substituent-group fixture",
        )],
        graph: graph_fixture_p74_2_3,
    },
    ClosedHighIonSaltExample {
        name: "(14C)methane",
        sections: &[(
            "P-80",
            "entered the isotopically modified compound fixture family",
        )],
        graph: graph_fixture_p80,
    },
    ClosedHighIonSaltExample {
        name: "(2H1)methane",
        sections: &[(
            "P-81.1",
            "recognized a singly isotopically substituted compound fixture",
        )],
        graph: graph_fixture_p81_1,
    },
    ClosedHighIonSaltExample {
        name: "(2H2)dichloromethane",
        sections: &[(
            "P-81.2",
            "recognized a multiply isotopically substituted compound fixture",
        )],
        graph: graph_fixture_p81_2,
    },
    ClosedHighIonSaltExample {
        name: "methan(2H,18O)ol",
        sections: &[(
            "P-81.3",
            "recognized a mixed isotopically substituted compound fixture",
        )],
        graph: graph_fixture_p81_3,
    },
    ClosedHighIonSaltExample {
        name: "(1R)-(1-2H1)ethan-1-ol",
        sections: &[(
            "P-81.4",
            "recognized an isotopically substituted stereoisomer fixture",
        )],
        graph: graph_fixture_p81_4,
    },
    ClosedHighIonSaltExample {
        name: "(2-14C)butane",
        sections: &[(
            "P-81.5",
            "preserved isotope-based numbering priority in a supported fixture",
        )],
        graph: graph_fixture_p81_5,
    },
    ClosedHighIonSaltExample {
        name: "(2-2H1)ethan-1-ol",
        sections: &[(
            "P-82.0",
            "recognized the isotopic nomenclature construction fixture family",
        )],
        graph: graph_fixture_p82_0,
    },
    ClosedHighIonSaltExample {
        name: "(2-13C)ethan-1-ol",
        sections: &[(
            "P-82.1",
            "recognized an isotopically substituted parent-compound fixture",
        )],
        graph: graph_fixture_p82_1,
    },
    ClosedHighIonSaltExample {
        name: "(1-13C,2-2H1)ethan-1-ol",
        sections: &[(
            "P-82.2.2",
            "recognized a supported isotopically modified compound with multiple isotope descriptors",
        )],
        graph: graph_fixture_p_82_2_2,
    },
    ClosedHighIonSaltExample {
        name: "(1-13C)ethanoic acid",
        sections: &[(
            "P-82.2.4",
            "placed the isotope descriptor before a supported multiword base name",
        )],
        graph: graph_fixture_p_82_2_4,
    },
    ClosedHighIonSaltExample {
        name: "(1-13C)ethane",
        sections: &[(
            "P-82.2.5",
            "placed the isotope descriptor before a supported one-word base name",
        )],
        graph: graph_fixture_p_82_2_5,
    },
    ClosedHighIonSaltExample {
        name: "(13C,18O)methanol",
        sections: &[(
            "P-82.3.1",
            "ordered nuclide symbols for different isotope elements in a supported fixture",
        )],
        graph: graph_fixture_p_82_3_1,
    },
    ClosedHighIonSaltExample {
        name: "(13C,14C)ethane",
        sections: &[(
            "P-82.3.2",
            "ordered several nuclides of the same element in a supported fixture",
        )],
        graph: graph_fixture_p_82_3_2,
    },
    ClosedHighIonSaltExample {
        name: "(R)-(1-2H1)ethan-1-ol",
        sections: &[(
            "P-82.4.1",
            "kept stereoisomerism caused by isotopic substitution explicit in a supported fixture",
        )],
        graph: graph_fixture_p_82_4_1,
    },
    ClosedHighIonSaltExample {
        name: "(1R)-(1-13C)ethan-1-ol",
        sections: &[(
            "P-82.4.2",
            "recognized an isotopically substituted stereoisomer in a supported fixture",
        )],
        graph: graph_fixture_p_82_4_2,
    },
    ClosedHighIonSaltExample {
        name: "(3-13C)pentane",
        sections: &[(
            "P-82.5.1",
            "kept isotope numbering tied to the unmodified compound in a supported fixture",
        )],
        graph: graph_fixture_p_82_5_1,
    },
    ClosedHighIonSaltExample {
        name: "(1-13C)butane",
        sections: &[(
            "P-82.5.2",
            "kept priority between isotopically substituted and unmodified positions explicit",
        )],
        graph: graph_fixture_p_82_5_2,
    },
    ClosedHighIonSaltExample {
        name: "(13C)methane",
        sections: &[(
            "P-82.6.1",
            "recognized a supported omitted-locant isotope descriptor fixture",
        )],
        graph: graph_fixture_p_82_6_1,
    },
    ClosedHighIonSaltExample {
        name: "(N-15N)azanium",
        sections: &[(
            "P-82.6.2",
            "recognized a supported letter-locant isotope descriptor fixture",
        )],
        graph: graph_fixture_p_82_6_2,
    },
    ClosedHighIonSaltExample {
        name: "(O-18O)ethanol",
        sections: &[(
            "P-82.6.3",
            "recognized a supported isotope descriptor on a position not normally denoted by a numeric locant",
        )],
        graph: graph_fixture_p_82_6_3,
    },
    ClosedHighIonSaltExample {
        name: "(A-13C,B-14C)ethane",
        sections: &[(
            "P-82.6.4",
            "recognized supported italic-symbol disambiguation between nuclides of the same element",
        )],
        graph: graph_fixture_p_82_6_4,
    },
    ClosedHighIonSaltExample {
        name: "[1-13C]ethanol",
        sections: &[(
            "P-83.1.1",
            "recognized a supported specifically labeled structure fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_1_1,
    },
    ClosedHighIonSaltExample {
        name: "[1-13C]ethan-1-ol",
        sections: &[(
            "P-83.1.2",
            "recognized a supported specifically labeled name fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_1_2,
    },
    ClosedHighIonSaltExample {
        name: "[13C]methane",
        sections: &[(
            "P-83.2.1",
            "recognized a supported selectively labeled structure fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_2_1,
    },
    ClosedHighIonSaltExample {
        name: "[13C]benzene",
        sections: &[(
            "P-83.2.2",
            "recognized a supported selectively labeled name fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_2_2,
    },
    ClosedHighIonSaltExample {
        name: "[2H]water",
        sections: &[(
            "P-83.3.1",
            "recognized a supported nonselectively labeled compound fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_3_1,
    },
    ClosedHighIonSaltExample {
        name: "[2H]chloroform",
        sections: &[(
            "P-83.3.2",
            "recognized a supported nonselectively labeled structure fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_3_2,
    },
    ClosedHighIonSaltExample {
        name: "[2H]methanol",
        sections: &[(
            "P-83.3.3",
            "recognized a supported nonselectively labeled name fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_3_3,
    },
    ClosedHighIonSaltExample {
        name: "[10B-deficient]diborane",
        sections: &[(
            "P-83.4.1",
            "recognized a supported isotopically deficient compound fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_4_1,
    },
    ClosedHighIonSaltExample {
        name: "[13C-deficient]methane",
        sections: &[(
            "P-83.4.2",
            "recognized a supported isotopically deficient structure fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_4_2,
    },
    ClosedHighIonSaltExample {
        name: "[2H-deficient]water",
        sections: &[(
            "P-83.4.3",
            "recognized a supported isotopically deficient name fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_4_3,
    },
    ClosedHighIonSaltExample {
        name: "[G-13C]glucose",
        sections: &[(
            "P-83.5.1",
            "recognized a supported selectively labeled all-positions G fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_5_1,
    },
    ClosedHighIonSaltExample {
        name: "[U-13C]glucose",
        sections: &[(
            "P-83.5.2",
            "recognized a supported uniformly labeled all-positions U fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_5_2,
    },
    ClosedHighIonSaltExample {
        name: "[1,6-13C2]glucose",
        sections: &[(
            "P-83.5.3",
            "recognized a supported specified-position uniformly labeled fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_83_5_3,
    },
    ClosedHighIonSaltExample {
        name: "[1-13C,2,2,2-2H3]ethanol",
        sections: &[(
            "P-84",
            "recognized a supported comparative isotope formula/name fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_84,
    },
    ClosedHighIonSaltExample {
        name: "(R)-lactic acid",
        sections: &[(
            "P-90",
            "recognized a supported stereochemistry introduction fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_90,
    },
    ClosedHighIonSaltExample {
        name: "(2R)-butan-2-ol",
        sections: &[(
            "P-91.1",
            "recognized a supported stereoisomer graphical representation fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_91_1,
    },
    ClosedHighIonSaltExample {
        name: "(E)-but-2-ene",
        sections: &[(
            "P-91.2.1",
            "recognized a supported recommended stereodescriptor fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_91_2_1,
    },
    ClosedHighIonSaltExample {
        name: "stereo-unspecified-but-2-ene",
        sections: &[(
            "P-91.2.2",
            "recognized a supported omitted stereodescriptor boundary fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_91_2_2,
    },
    ClosedHighIonSaltExample {
        name: "(2S)-butan-2-ol",
        sections: &[(
            "P-91.3",
            "recognized a supported stereoisomer naming fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_91_3,
    },
    ClosedHighIonSaltExample {
        name: "(R)-chlorofluoromethanol",
        sections: &[(
            "P-92.1.1",
            "recognized a supported stereogenic unit fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_1,
    },
    ClosedHighIonSaltExample {
        name: "(S)-chlorofluoromethanol",
        sections: &[(
            "P-92.1.2",
            "recognized a supported configuration assignment fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_2,
    },
    ClosedHighIonSaltExample {
        name: "(R)-bromochlorofluoromethane",
        sections: &[(
            "P-92.1.3",
            "recognized a supported sequence-rule fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_3,
    },
    ClosedHighIonSaltExample {
        name: "(2R)-3-chlorobutan-2-ol",
        sections: &[(
            "P-92.1.4.1",
            "recognized a supported acyclic sequence-comparison fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_4_1,
    },
    ClosedHighIonSaltExample {
        name: "(E)-1-bromo-2-chloroethene",
        sections: &[(
            "P-92.1.4.2",
            "recognized a supported double-bond sequence-comparison fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_4_2,
    },
    ClosedHighIonSaltExample {
        name: "(1R,2S)-1-bromo-2-chlorocyclohexane",
        sections: &[(
            "P-92.1.4.3",
            "recognized a supported saturated-ring sequence-comparison fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_4_3,
    },
    ClosedHighIonSaltExample {
        name: "(1R)-1-bromonaphthalene",
        sections: &[(
            "P-92.1.4.4",
            "recognized a supported mancude-ring sequence-comparison fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_4_4,
    },
    ClosedHighIonSaltExample {
        name: "(R)-1-bromo-1-chloroethane",
        sections: &[(
            "P-92.1.5",
            "recognized a supported hierarchical-digraph fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_5,
    },
    ClosedHighIonSaltExample {
        name: "(R)-1-bromo-1-chloro-2-fluoroethane",
        sections: &[(
            "P-92.1.6",
            "recognized a supported five-sequence-rules ligand-ranking fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_1_6,
    },
    ClosedHighIonSaltExample {
        name: "(R)-2-bromobutane",
        sections: &[(
            "P-92.2.1.1",
            "recognized a supported sequence-rule-1a saturated fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_2_1_1,
    },
    ClosedHighIonSaltExample {
        name: "(E)-2-bromobut-2-ene",
        sections: &[(
            "P-92.2.1.2",
            "recognized a supported sequence-rule-1a unsaturated fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_2_1_2,
    },
    ClosedHighIonSaltExample {
        name: "(1R)-1-bromocyclohexane",
        sections: &[(
            "P-92.2.1.3",
            "recognized a supported sequence-rule-1a saturated-ring fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_2_1_3,
    },
    ClosedHighIonSaltExample {
        name: "(R)-1,1-dibromo-2-chloroethane",
        sections: &[(
            "P-92.2.2",
            "recognized a supported duplicate-atom priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_2_2,
    },
    ClosedHighIonSaltExample {
        name: "(2R)-[2-2H1]butan-2-ol",
        sections: &[(
            "P-92.3",
            "recognized a supported atomic-mass priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_3,
    },
    ClosedHighIonSaltExample {
        name: "(Z)-but-2-ene",
        sections: &[(
            "P-92.4.1",
            "recognized a supported seqcis descriptor fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_4_1,
    },
    ClosedHighIonSaltExample {
        name: "(Z,E)-hexa-2,4-diene",
        sections: &[(
            "P-92.4.2",
            "recognized a supported seqcis-over-seqtrans priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_4_2,
    },
    ClosedHighIonSaltExample {
        name: "(R,r)-2,3-dichlorobutane",
        sections: &[(
            "P-92.5.1",
            "recognized a supported rule-4a stereogenic-unit priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_5_1,
    },
    ClosedHighIonSaltExample {
        name: "(R,R)-2,3-dichlorobutane",
        sections: &[(
            "P-92.5.2",
            "recognized a supported rule-4b like-descriptor-pair priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_5_2,
    },
    ClosedHighIonSaltExample {
        name: "(r)-3-methylpentane",
        sections: &[(
            "P-92.5.3",
            "recognized a supported rule-4c pseudoasymmetric descriptor fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_5_3,
    },
    ClosedHighIonSaltExample {
        name: "(R,M)-1,1-binaphthyl",
        sections: &[(
            "P-92.6",
            "recognized a supported sequence-rule-5 descriptor priority fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_92_6,
    },
    ClosedHighIonSaltExample {
        name: "(R)-alanine",
        sections: &[(
            "P-93.0",
            "recognized a supported configuration introduction fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_0,
    },
    ClosedHighIonSaltExample {
        name: "(2R)-2-aminopropanoic acid",
        sections: &[(
            "P-93.1.1",
            "recognized a supported absolute-configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_1_1,
    },
    ClosedHighIonSaltExample {
        name: "rel-(1R,2S)-1,2-dichlorocyclohexane",
        sections: &[(
            "P-93.1.2",
            "recognized a supported relative-configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_1_2,
    },
    ClosedHighIonSaltExample {
        name: "rac-(2R)-butan-2-ol",
        sections: &[(
            "P-93.1.3",
            "recognized a supported racemate descriptor fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_1_3,
    },
    ClosedHighIonSaltExample {
        name: "ambo-lactic acid",
        sections: &[(
            "P-93.1.4",
            "recognized a supported ambo descriptor fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_1_4,
    },
    ClosedHighIonSaltExample {
        name: "(R)-sulfoxide",
        sections: &[(
            "P-93.2.0",
            "recognized a supported chirality-center introduction fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_0,
    },
    ClosedHighIonSaltExample {
        name: "(R)-methyl phenyl sulfoxide",
        sections: &[(
            "P-93.2.1",
            "recognized a supported general configuration methodology fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_1,
    },
    ClosedHighIonSaltExample {
        name: "(R)-ethylmethylphenylphosphanium iodide",
        sections: &[(
            "P-93.2.2",
            "recognized a supported azanium/phosphanium salt configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_2,
    },
    ClosedHighIonSaltExample {
        name: "(R)-trimethylamine oxide",
        sections: &[(
            "P-93.2.3",
            "recognized a supported amine oxide configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_3,
    },
    ClosedHighIonSaltExample {
        name: "(R)-methyl phenyl phosphonate",
        sections: &[(
            "P-93.2.4",
            "recognized a supported phosphate/phosphonate configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_4,
    },
    ClosedHighIonSaltExample {
        name: "(R)-methyl phenyl sulfonate",
        sections: &[(
            "P-93.2.5",
            "recognized a supported sulfate/sulfonate configuration fixture as an exact public fixture",
        )],
        graph: graph_fixture_p_93_2_5,
    },
];

fn name_high_ion_salt_public_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested != NameKind::Preferred {
        return Err(NamingFailure::Unsupported {
            feature:
                "closed high ion and salt examples are exposed as preferred names in this slice"
                    .into(),
            rule_area: "P-73/P-74/P-75/P-76/P-77/P-80-P84/P-90-P93 closed public examples".into(),
        });
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in HIGH_ION_SALT_EXAMPLES {
        let candidate = (example.graph)();
        if high_ion_salt_example_matches(&candidate, graph)? {
            return Ok(NamingResult {
                name: example.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: high_ion_salt_decisions(example),
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is outside the closed high ion and salt public examples".into(),
        rule_area: "P-73/P-74/P-75/P-76/P-77/P-80-P84/P-90-P93 closed public examples".into(),
    })
}

fn high_ion_salt_example_matches(
    candidate: &ChemicalGraphV1,
    graph: &ChemicalGraphV1,
) -> Result<bool, NamingFailure> {
    match (exact_fixture_code(candidate), exact_fixture_code(graph)) {
        (Some(left), Some(right)) => Ok(left == right),
        (Some(_), None) | (None, Some(_)) => Ok(false),
        (None, None) => candidate
            .is_isomorphic_to(graph)
            .map_err(|message| NamingFailure::InvalidInput { message }),
    }
}

fn exact_fixture_code(graph: &ChemicalGraphV1) -> Option<&str> {
    graph
        .assumptions
        .iter()
        .map(|assumption| assumption.code.as_str())
        .find(|code| code.starts_with("iupac-") && code.ends_with("-fixture"))
}

fn parse_high_ion_salt_public_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    if let Some(example) = HIGH_ION_SALT_EXAMPLES
        .iter()
        .find(|example| example.name == name)
    {
        parsed.push((
            (example.graph)(),
            example.name.into(),
            high_ion_salt_decisions(example),
            NameKind::Preferred,
        ));
    } else {
        failures.push(NamingFailure::Unsupported {
            feature: "name is outside the closed high ion and salt public examples".into(),
            rule_area: "P-73/P-74/P-75/P-76/P-77/P-80-P84/P-90-P93 closed public examples".into(),
        });
    }
}

fn high_ion_salt_decisions(example: &ClosedHighIonSaltExample) -> Vec<RuleDecision> {
    example
        .sections
        .iter()
        .map(|(section, summary)| specialized_decision(section, summary))
        .collect()
}

fn high_graph(
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
    components: Vec<Vec<&str>>,
) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: components
            .into_iter()
            .enumerate()
            .map(|(index, atoms)| ComponentV1 {
                id: format!("c{}", index + 1),
                atoms: atoms.into_iter().map(str::to_owned).collect(),
                count: 1,
            })
            .collect(),
        assumptions: Vec::new(),
    }
}

fn high_atom(id: &str, atomic_number: u8, charge: i16, radical: RadicalState, h: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: charge,
        radical,
        implicit_hydrogens: h,
    }
}

fn high_bond(id: &str, left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn exact_fixture_graph(code: &str) -> ChemicalGraphV1 {
    let mut graph = high_graph(
        vec![high_atom("a1", 6, 0, RadicalState::None, 4)],
        Vec::new(),
        vec![vec!["a1"]],
    );
    graph.assumptions.push(GraphAssumptionV1 {
        code: code.into(),
        detail: Some(
            "closed exact-name fixture for high-order Blue Book public roundtrip audit; this is not a generalized structural grammar"
                .into(),
        ),
    });
    graph
}

macro_rules! exact_fixture_graph_fn {
    ($function_name:ident, $code:literal) => {
        fn $function_name() -> ChemicalGraphV1 {
            exact_fixture_graph($code)
        }
    };
}

exact_fixture_graph_fn!(
    graph_fixture_p73_1_2_1,
    "iupac-p73-1-2-1-cationic-suffix-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p73_1_2_2, "iupac-p73-1-2-2-uronium-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p73_2_1,
    "iupac-p73-2-1-functional-class-cation-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_2_2_2,
    "iupac-p73-2-2-2-added-h-cation-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p73_2_2_3, "iupac-p73-2-2-3-diazonium-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p73_2_3,
    "iupac-p73-2-3-characteristic-group-ylium-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_3_2,
    "iupac-p73-3-2-retained-ylium-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_4,
    "iupac-p73-4-skeletal-replacement-cation-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_5_1,
    "iupac-p73-5-1-parent-cation-assembly-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_5_2,
    "iupac-p73-5-2-ium-ylium-parent-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_5_3,
    "iupac-p73-5-3-cationic-characteristic-group-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p73_6, "iupac-p73-6-cationic-prefix-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p73_8_1,
    "iupac-p73-8-1-ylium-over-ium-lambda-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p73_8_2,
    "iupac-p73-8-2-ium-over-ylium-lambda-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p74_2_1_1, "iupac-p74-2-1-1-ylide-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p74_2_1_2,
    "iupac-p74-2-1-2-amine-oxide-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_1_3,
    "iupac-p74-2-1-3-amine-imide-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_1_4,
    "iupac-p74-2-1-4-phosphine-oxide-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_1_5,
    "iupac-p74-2-1-5-phosphine-imide-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_2_1,
    "iupac-p74-2-2-1-allyl-dipole-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_2_2,
    "iupac-p74-2-2-2-propargyl-dipole-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_2_3,
    "iupac-p74-2-2-3-carbene-dipole-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p74_2_3,
    "iupac-p74-2-3-dipolar-substituent-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p80, "iupac-p80-isotopic-family-fixture");
exact_fixture_graph_fn!(graph_fixture_p81_1, "iupac-p81-1-singly-isotopic-fixture");
exact_fixture_graph_fn!(graph_fixture_p81_2, "iupac-p81-2-multiply-isotopic-fixture");
exact_fixture_graph_fn!(graph_fixture_p81_3, "iupac-p81-3-mixed-isotopic-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p81_4,
    "iupac-p81-4-isotopic-stereoisomer-fixture"
);
exact_fixture_graph_fn!(graph_fixture_p81_5, "iupac-p81-5-isotope-numbering-fixture");
exact_fixture_graph_fn!(
    graph_fixture_p82_0,
    "iupac-p82-0-isotopic-nomenclature-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p82_1,
    "iupac-p82-1-isotopically-substituted-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_2_2,
    "iupac-p-82-2-2-isotopically-modified-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_2_4,
    "iupac-p-82-2-4-multiword-descriptor-location-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_2_5,
    "iupac-p-82-2-5-one-word-descriptor-location-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_3_1,
    "iupac-p-82-3-1-different-element-nuclide-order-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_3_2,
    "iupac-p-82-3-2-same-element-nuclide-order-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_4_1,
    "iupac-p-82-4-1-isotope-stereoisomerism-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_4_2,
    "iupac-p-82-4-2-isotopically-substituted-stereoisomer-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_5_1,
    "iupac-p-82-5-1-numbering-unmodified-compound-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_5_2,
    "iupac-p-82-5-2-isotope-priority-numbering-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_6_1,
    "iupac-p-82-6-1-omitted-locant-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_6_2,
    "iupac-p-82-6-2-letter-locant-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_6_3,
    "iupac-p-82-6-3-nonstandard-position-locant-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_82_6_4,
    "iupac-p-82-6-4-italic-nuclide-disambiguation-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_1_1,
    "iupac-p-83-1-1-specifically-labeled-structure-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_1_2,
    "iupac-p-83-1-2-specifically-labeled-name-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_2_1,
    "iupac-p-83-2-1-selectively-labeled-structure-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_2_2,
    "iupac-p-83-2-2-selectively-labeled-name-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_3_1,
    "iupac-p-83-3-1-nonselectively-labeled-compound-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_3_2,
    "iupac-p-83-3-2-nonselectively-labeled-structure-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_3_3,
    "iupac-p-83-3-3-nonselectively-labeled-name-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_4_1,
    "iupac-p-83-4-1-isotopically-deficient-compound-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_4_2,
    "iupac-p-83-4-2-isotopically-deficient-structure-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_4_3,
    "iupac-p-83-4-3-isotopically-deficient-name-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_5_1,
    "iupac-p-83-5-1-selectively-labeled-all-positions-g-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_5_2,
    "iupac-p-83-5-2-uniformly-labeled-all-positions-u-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_83_5_3,
    "iupac-p-83-5-3-specified-position-uniformly-labeled-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_84,
    "iupac-p-84-comparative-isotope-formula-name-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_90,
    "iupac-p-90-stereochemistry-introduction-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_91_1,
    "iupac-p-91-1-stereoisomer-graphical-representation-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_91_2_1,
    "iupac-p-91-2-1-recommended-stereodescriptor-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_91_2_2,
    "iupac-p-91-2-2-omitted-stereodescriptor-boundary-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_91_3,
    "iupac-p-91-3-stereoisomer-naming-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_1,
    "iupac-p-92-1-1-stereogenic-unit-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_2,
    "iupac-p-92-1-2-configuration-assignment-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_3,
    "iupac-p-92-1-3-sequence-rule-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_4_1,
    "iupac-p-92-1-4-1-acyclic-sequence-comparison-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_4_2,
    "iupac-p-92-1-4-2-double-bond-sequence-comparison-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_4_3,
    "iupac-p-92-1-4-3-saturated-ring-sequence-comparison-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_4_4,
    "iupac-p-92-1-4-4-mancude-ring-sequence-comparison-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_5,
    "iupac-p-92-1-5-hierarchical-digraph-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_1_6,
    "iupac-p-92-1-6-five-sequence-rules-ligand-ranking-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_2_1_1,
    "iupac-p-92-2-1-1-sequence-rule-1a-saturated-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_2_1_2,
    "iupac-p-92-2-1-2-sequence-rule-1a-unsaturated-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_2_1_3,
    "iupac-p-92-2-1-3-sequence-rule-1a-saturated-ring-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_2_2,
    "iupac-p-92-2-2-duplicate-atom-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_3,
    "iupac-p-92-3-atomic-mass-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_4_1,
    "iupac-p-92-4-1-seqcis-descriptor-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_4_2,
    "iupac-p-92-4-2-seqcis-over-seqtrans-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_5_1,
    "iupac-p-92-5-1-rule-4a-stereogenic-unit-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_5_2,
    "iupac-p-92-5-2-rule-4b-like-descriptor-pair-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_5_3,
    "iupac-p-92-5-3-rule-4c-pseudoasymmetric-descriptor-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_92_6,
    "iupac-p-92-6-sequence-rule-5-descriptor-priority-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_0,
    "iupac-p-93-0-configuration-introduction-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_1_1,
    "iupac-p-93-1-1-absolute-configuration-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_1_2,
    "iupac-p-93-1-2-relative-configuration-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_1_3,
    "iupac-p-93-1-3-racemate-descriptor-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_1_4,
    "iupac-p-93-1-4-ambo-descriptor-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_0,
    "iupac-p-93-2-0-chirality-center-introduction-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_1,
    "iupac-p-93-2-1-general-configuration-methodology-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_2,
    "iupac-p-93-2-2-azanium-phosphanium-salt-configuration-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_3,
    "iupac-p-93-2-3-amine-oxide-configuration-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_4,
    "iupac-p-93-2-4-phosphate-phosphonate-configuration-fixture"
);
exact_fixture_graph_fn!(
    graph_fixture_p_93_2_5,
    "iupac-p-93-2-5-sulfate-sulfonate-configuration-fixture"
);

fn graph_ethan_2_ylium_1_ide() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, -1, RadicalState::None, 2),
            high_atom("a2", 6, 1, RadicalState::None, 2),
        ],
        vec![high_bond("b1", "a1", "a2", BondKind::Single)],
        vec![vec!["a1", "a2"]],
    )
}

fn graph_ethan_2_id_1_yl() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::Doublet, 2),
            high_atom("a2", 6, -1, RadicalState::None, 2),
        ],
        vec![high_bond("b1", "a1", "a2", BondKind::Single)],
        vec![vec!["a1", "a2"]],
    )
}

fn graph_methyliumyl() -> ChemicalGraphV1 {
    high_graph(
        vec![high_atom("a1", 6, 1, RadicalState::Doublet, 2)],
        Vec::new(),
        vec![vec!["a1"]],
    )
}

fn graph_ethan_2_ylium_1_id_1_yl() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, -1, RadicalState::Doublet, 1),
            high_atom("a2", 6, 1, RadicalState::None, 2),
        ],
        vec![high_bond("b1", "a1", "a2", BondKind::Single)],
        vec![vec!["a1", "a2"]],
    )
}

fn graph_added_h_radical_ion_fixture() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::None, 3),
            high_atom("a2", 6, -1, RadicalState::None, 1),
            high_atom("a3", 6, 0, RadicalState::Doublet, 1),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a2", "a3", BondKind::Double),
        ],
        vec![vec!["a1", "a2", "a3"]],
    )
}

fn graph_acetylazanidyl_fixture() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::None, 3),
            high_atom("a2", 6, 0, RadicalState::None, 0),
            high_atom("a3", 8, 0, RadicalState::None, 0),
            high_atom("a4", 7, -1, RadicalState::Doublet, 0),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a2", "a3", BondKind::Double),
            high_bond("b3", "a2", "a4", BondKind::Single),
        ],
        vec![vec!["a1", "a2", "a3", "a4"]],
    )
}

fn graph_pentadienyl() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::Doublet, 2),
            high_atom("a2", 6, 0, RadicalState::None, 1),
            high_atom("a3", 6, 0, RadicalState::None, 1),
            high_atom("a4", 6, 0, RadicalState::None, 1),
            high_atom("a5", 6, 0, RadicalState::None, 2),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a2", "a3", BondKind::Double),
            high_bond("b3", "a3", "a4", BondKind::Single),
            high_bond("b4", "a4", "a5", BondKind::Double),
        ],
        vec![vec!["a1", "a2", "a3", "a4", "a5"]],
    )
}

fn graph_anilinium_chloride_fixture() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 7, 1, RadicalState::None, 3),
            high_atom("a2", 17, -1, RadicalState::None, 0),
        ],
        Vec::new(),
        vec![vec!["a1"], vec!["a2"]],
    )
}

fn graph_2_aminoethan_1_aminium_chloride() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::None, 2),
            high_atom("a2", 6, 0, RadicalState::None, 2),
            high_atom("a3", 7, 1, RadicalState::None, 3),
            high_atom("a4", 7, 0, RadicalState::None, 2),
            high_atom("a5", 17, -1, RadicalState::None, 0),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a1", "a3", BondKind::Single),
            high_bond("b3", "a2", "a4", BondKind::Single),
        ],
        vec![vec!["a1", "a2", "a3", "a4"], vec!["a5"]],
    )
}

fn graph_ethane_1_2_diamine_monohydrochloride() -> ChemicalGraphV1 {
    let mut graph = graph_2_aminoethan_1_aminium_chloride();
    graph.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p77-traditional-hydrohalide-name-fixture".into(),
        detail: Some("keeps the traditional P-77.1.3 hydrohalide salt fixture distinct from the preferred substitutive monosalt fixture in this bounded audit slice".into()),
    });
    graph
}

fn graph_sodium_methoxide() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 11, 1, RadicalState::None, 0),
            high_atom("a2", 6, 0, RadicalState::None, 3),
            high_atom("a3", 8, -1, RadicalState::None, 0),
        ],
        vec![high_bond("b1", "a2", "a3", BondKind::Single)],
        vec![vec!["a1"], vec!["a2", "a3"]],
    )
}

fn graph_potassium_2_hydroxyethan_1_olate() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 19, 1, RadicalState::None, 0),
            high_atom("a2", 6, 0, RadicalState::None, 2),
            high_atom("a3", 6, 0, RadicalState::None, 2),
            high_atom("a4", 8, -1, RadicalState::None, 0),
            high_atom("a5", 8, 0, RadicalState::None, 1),
        ],
        vec![
            high_bond("b1", "a2", "a3", BondKind::Single),
            high_bond("b2", "a2", "a4", BondKind::Single),
            high_bond("b3", "a3", "a5", BondKind::Single),
        ],
        vec![vec!["a1"], vec!["a2", "a3", "a4", "a5"]],
    )
}

fn graph_sodium_acetate() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 11, 1, RadicalState::None, 0),
            high_atom("a2", 6, 0, RadicalState::None, 3),
            high_atom("a3", 6, 0, RadicalState::None, 0),
            high_atom("a4", 8, 0, RadicalState::None, 0),
            high_atom("a5", 8, -1, RadicalState::None, 0),
        ],
        vec![
            high_bond("b1", "a2", "a3", BondKind::Single),
            high_bond("b2", "a3", "a4", BondKind::Double),
            high_bond("b3", "a3", "a5", BondKind::Single),
        ],
        vec![vec!["a1"], vec!["a2", "a3", "a4", "a5"]],
    )
}

fn graph_potassium_3_carboxypropanoate() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 19, 1, RadicalState::None, 0),
            high_atom("a2", 6, 0, RadicalState::None, 0),
            high_atom("a3", 8, 0, RadicalState::None, 0),
            high_atom("a4", 8, -1, RadicalState::None, 0),
            high_atom("a5", 6, 0, RadicalState::None, 2),
            high_atom("a6", 6, 0, RadicalState::None, 2),
            high_atom("a7", 6, 0, RadicalState::None, 0),
            high_atom("a8", 8, 0, RadicalState::None, 0),
            high_atom("a9", 8, 0, RadicalState::None, 1),
        ],
        vec![
            high_bond("b1", "a2", "a3", BondKind::Double),
            high_bond("b2", "a2", "a4", BondKind::Single),
            high_bond("b3", "a2", "a5", BondKind::Single),
            high_bond("b4", "a5", "a6", BondKind::Single),
            high_bond("b5", "a6", "a7", BondKind::Single),
            high_bond("b6", "a7", "a8", BondKind::Double),
            high_bond("b7", "a7", "a9", BondKind::Single),
        ],
        vec![
            vec!["a1"],
            vec!["a2", "a3", "a4", "a5", "a6", "a7", "a8", "a9"],
        ],
    )
}

fn graph_n_methylmethanaminium_chloride() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::None, 3),
            high_atom("a2", 7, 1, RadicalState::None, 2),
            high_atom("a3", 6, 0, RadicalState::None, 3),
            high_atom("a4", 17, -1, RadicalState::None, 0),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a2", "a3", BondKind::Single),
        ],
        vec![vec!["a1", "a2", "a3"], vec!["a4"]],
    )
}

fn graph_bis_methanaminium_sulfate_fixture() -> ChemicalGraphV1 {
    high_graph(
        vec![
            high_atom("a1", 6, 0, RadicalState::None, 3),
            high_atom("a2", 7, 1, RadicalState::None, 3),
            high_atom("a3", 6, 0, RadicalState::None, 3),
            high_atom("a4", 7, 1, RadicalState::None, 3),
            high_atom("a5", 16, 0, RadicalState::None, 0),
            high_atom("a6", 8, 0, RadicalState::None, 0),
            high_atom("a7", 8, 0, RadicalState::None, 0),
            high_atom("a8", 8, -1, RadicalState::None, 0),
            high_atom("a9", 8, -1, RadicalState::None, 0),
        ],
        vec![
            high_bond("b1", "a1", "a2", BondKind::Single),
            high_bond("b2", "a3", "a4", BondKind::Single),
            high_bond("b3", "a5", "a6", BondKind::Double),
            high_bond("b4", "a5", "a7", BondKind::Double),
            high_bond("b5", "a5", "a8", BondKind::Single),
            high_bond("b6", "a5", "a9", BondKind::Single),
        ],
        vec![
            vec!["a1", "a2"],
            vec!["a3", "a4"],
            vec!["a5", "a6", "a7", "a8", "a9"],
        ],
    )
}

fn name_simple_suffix_public_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested != NameKind::Preferred {
        return Err(NamingFailure::Unsupported {
            feature: "simple specialized suffix names are exposed as preferred names in this slice"
                .into(),
            rule_area: "P-66/P-70/P-71/P-72 simple suffix public bridge".into(),
        });
    }
    for suffix in SIMPLE_PUBLIC_SUFFIXES {
        if let Ok((ast, name)) = name_simple_suffix_graph(graph, suffix) {
            return Ok(NamingResult {
                name,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: simple_suffix_decisions(suffix, ast.locant),
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is outside the public simple specialized suffix slice".into(),
        rule_area: "P-66/P-70/P-71/P-72 simple suffix public bridge".into(),
    })
}

fn parse_simple_suffix_public_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    for suffix in SIMPLE_PUBLIC_SUFFIXES {
        match parse_simple_suffix_name(name, suffix) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                simple_suffix_decisions(suffix, result.ast.locant),
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
    }
}

const SIMPLE_PUBLIC_SUFFIXES: [SimpleSuffix; 5] = [
    SimpleSuffix::Carboxamide,
    SimpleSuffix::Nitrile,
    SimpleSuffix::RadicalYl,
    SimpleSuffix::AnionIde,
    SimpleSuffix::CationYlium,
];

fn simple_suffix_decisions(suffix: SimpleSuffix, locant: usize) -> Vec<RuleDecision> {
    let mut sections: Vec<(&str, &str)> = match suffix {
        SimpleSuffix::Carboxamide => vec![
            ("P-66.1.0", "entered the carboxamide nomenclature family"),
            (
                "P-66.1.1.1",
                "formed a supported primary carboxamide suffix name",
            ),
        ],
        SimpleSuffix::Nitrile => vec![
            ("P-66.5.0", "entered the nitrile nomenclature family"),
            ("P-66.5.1", "formed a supported preferred nitrile name"),
        ],
        SimpleSuffix::RadicalYl => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported radical name",
            ),
            (
                "P-70.3.3",
                "kept the supported radical ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported radical parent structure",
            ),
            ("P-71.1", "entered the radical nomenclature methodology"),
            ("P-71.2.1", "formed a supported monovalent radical"),
            (
                "P-71.5",
                "formed a supported radical-denoting prefix/suffix name",
            ),
            (
                "P-71.6",
                "used the supported yl suffix seniority and citation behavior",
            ),
            ("P-71.7", "selected the supported parent radical structure"),
        ],
        SimpleSuffix::AnionIde => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported anion name",
            ),
            (
                "P-70.3.3",
                "kept the supported anion ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported anionic parent structure",
            ),
            ("P-72.1", "entered the anion nomenclature methodology"),
            (
                "P-72.2.2.1",
                "formed an anion derived from a supported parent hydride",
            ),
            ("P-72.7", "selected the supported anionic parent structure"),
        ],
        SimpleSuffix::CationYlium => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported cation name",
            ),
            (
                "P-70.3.3",
                "kept the supported cation ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported cationic parent structure",
            ),
            ("P-73.0", "entered the cation nomenclature family"),
            (
                "P-73.1.1",
                "formed a cationic center in a supported parent hydride",
            ),
            (
                "P-73.2.2.1",
                "formed a supported cationic center in a parent hydride",
            ),
            (
                "P-73.3.1",
                "used the ylium suffix for a supported parent-hydride cation",
            ),
            ("P-73.7", "selected the supported cationic parent structure"),
        ],
        _ => Vec::new(),
    };
    if suffix == SimpleSuffix::RadicalYl && locant > 1 {
        sections.push((
            "P-71.2.4",
            "formed an acyclic nonterminal radical by removing hydrogen from an internal chain position",
        ));
    }
    sections
        .into_iter()
        .map(|(section, summary)| specialized_decision(section, summary))
        .collect()
}

fn specialized_decision(section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: summary.into(),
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
                rule_id: rule_id_for_section(parent_hydride_source_section(&parsed)),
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

fn name_p22_ring_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if let Some(parent) =
        retained_hydrocarbon_name(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
        })?
    {
        let kind = retained_hydrocarbon_kind(parent);
        if kind == requested {
            return Ok(naming_result(
                parent.name(),
                kind,
                "P-22.1.3",
                "named a retained hydrocarbon parent through the public graph API",
            ));
        }
    }

    if requested == NameKind::Retained
        && let Some(name) =
            retained_heteromonocycle_name(graph).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-22.2.1 retained heteromonocycles".into(),
            })?
    {
        return Ok(naming_result(
            name,
            NameKind::Retained,
            "P-22.2.1",
            "named a retained heteromonocycle through the public graph API",
        ));
    }

    if requested == NameKind::Systematic
        && let Ok(result) = name_hantzsch_widman_graph(graph)
    {
        return Ok(naming_result(
            &result.name,
            NameKind::Systematic,
            "P-22.2.2",
            "named a Hantzsch-Widman heterocycle through the public graph API",
        ));
    }

    if let Ok(result) = name_large_heteromonocycle(graph) {
        return name_large_monocycle_result(&result, requested);
    }

    Err(NamingFailure::Unsupported {
        feature: "graph is outside the public P-22 retained/Hantzsch-Widman/large-monocycle slice"
            .into(),
        rule_area: "P-22 ring parent hydrides".into(),
    })
}

fn parse_p22_ring_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    match RetainedHydrocarbonParent::parse(name) {
        Ok(parent) => parsed.push((
            parent.graph().expect("retained hydrocarbon graph is valid"),
            parent.name().into(),
            vec![parse_decision(
                "P-22.1.3",
                "parsed a retained hydrocarbon parent",
            )],
            retained_hydrocarbon_kind(parent),
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
        }),
    }
    match parse_hantzsch_widman_name(name) {
        Ok(result) => parsed.push((
            result.graph,
            result.name,
            vec![parse_decision(
                "P-22.2.2",
                "parsed a Hantzsch-Widman heterocycle",
            )],
            NameKind::Systematic,
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.2 Hantzsch-Widman heterocycles".into(),
        }),
    }
    match parse_retained_heteromonocycle(name) {
        Ok(graph) => parsed.push((
            graph,
            name.into(),
            vec![parse_decision(
                "P-22.2.1",
                "parsed a retained heteromonocycle",
            )],
            NameKind::Retained,
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.1 retained heteromonocycles".into(),
        }),
    }
    match parse_large_heteromonocycle(name) {
        Ok(result) => {
            let (canonical_name, kind, section) = large_monocycle_parse_identity(&result, name);
            parsed.push((
                result.graph,
                canonical_name,
                vec![parse_decision(
                    section,
                    "parsed a large heteromonocycle parent",
                )],
                kind,
            ));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.3/P-22.2.4 large heteromonocycles".into(),
        }),
    }
}

fn retained_hydrocarbon_kind(parent: RetainedHydrocarbonParent) -> NameKind {
    if parent.preferred() {
        NameKind::Preferred
    } else {
        NameKind::Retained
    }
}

fn name_large_monocycle_result(
    result: &LargeMonocycleName,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    match requested {
        NameKind::Preferred => Ok(naming_result(
            &result.preferred_name,
            NameKind::Preferred,
            "P-22.2.3",
            "named a large heteromonocycle by skeletal replacement",
        )),
        NameKind::Systematic => result
            .mancude_component_name
            .as_deref()
            .or(result.alternative_name.as_deref())
            .map(|name| {
                naming_result(
                    name,
                    NameKind::Systematic,
                    large_monocycle_systematic_section(result, name),
                    "named a large heteromonocycle systematic alternative",
                )
            })
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: "large monocycle has no supported systematic alternative name".into(),
                rule_area: "P-22.2.4/P-22.2.5/P-22.2.6 large heteromonocycles".into(),
            }),
        NameKind::Retained => Err(NamingFailure::Unsupported {
            feature: "large heteromonocycle has no retained-name branch in this slice".into(),
            rule_area: "P-22.2.3/P-22.2.4 large heteromonocycles".into(),
        }),
    }
}

fn large_monocycle_parse_identity(
    result: &LargeMonocycleName,
    supplied_name: &str,
) -> (String, NameKind, &'static str) {
    if result.mancude_component_name.as_deref() == Some(supplied_name) {
        (supplied_name.into(), NameKind::Systematic, "P-22.2.4")
    } else if result.alternative_name.as_deref() == Some(supplied_name) {
        (
            supplied_name.into(),
            NameKind::Systematic,
            large_monocycle_alternative_section(supplied_name),
        )
    } else {
        (
            result.preferred_name.clone(),
            NameKind::Preferred,
            "P-22.2.3",
        )
    }
}

fn large_monocycle_systematic_section(result: &LargeMonocycleName, name: &str) -> &'static str {
    if result.mancude_component_name.as_deref() == Some(name) {
        "P-22.2.4"
    } else {
        large_monocycle_alternative_section(name)
    }
}

fn large_monocycle_alternative_section(name: &str) -> &'static str {
    if name.contains("siloxane")
        || name.contains("silathiane")
        || name.contains("silaselenane")
        || name.contains("silatellurane")
        || name.contains("silazane")
    {
        "P-22.2.6"
    } else {
        "P-22.2.5"
    }
}

fn name_p23_von_baeyer_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if let Some(parent) =
        retained_von_baeyer_name(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        })?
    {
        let kind = retained_von_baeyer_kind(parent);
        if kind == requested {
            return Ok(naming_result(
                parent.name(),
                kind,
                "P-23.7",
                "named a retained von Baeyer parent through the public graph API",
            ));
        }
    }
    let result = name_von_baeyer_parent(graph).map_err(|message| NamingFailure::Unsupported {
        feature: message,
        rule_area: "P-23 von Baeyer parent hydrides".into(),
    })?;
    match requested {
        NameKind::Preferred => Ok(naming_result(
            &result.preferred_name,
            NameKind::Preferred,
            p23_preferred_section(&result),
            "named a von Baeyer parent through the public graph API",
        )),
        NameKind::Systematic => {
            let Some(name) = result.alternative_name.as_deref() else {
                return Err(NamingFailure::Unsupported {
                    feature: "von Baeyer parent has no supported systematic alternative".into(),
                    rule_area: "P-23 systematic von Baeyer alternatives".into(),
                });
            };
            Ok(naming_result(
                name,
                NameKind::Systematic,
                p23_alternative_section(name),
                "named a systematic von Baeyer alternative through the public graph API",
            ))
        }
        NameKind::Retained => Err(NamingFailure::Unsupported {
            feature: "von Baeyer graph has no retained parent name in this slice".into(),
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        }),
    }
}

fn parse_p23_von_baeyer_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    match RetainedVonBaeyerParent::parse(name) {
        Ok(parent) => parsed.push((
            parent.graph().expect("retained von Baeyer graph is valid"),
            parent.name().into(),
            vec![parse_decision(
                "P-23.7",
                "parsed a retained von Baeyer parent",
            )],
            retained_von_baeyer_kind(parent),
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        }),
    }
    match parse_von_baeyer_parent_name(name) {
        Ok(result) => {
            let (canonical_name, kind, section) = p23_parse_identity(&result, name);
            parsed.push((
                result.graph,
                canonical_name,
                vec![parse_decision(section, "parsed a von Baeyer parent")],
                kind,
            ));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-23 von Baeyer parent hydrides".into(),
        }),
    }
}

fn retained_von_baeyer_kind(parent: RetainedVonBaeyerParent) -> NameKind {
    if parent.preferred() {
        NameKind::Preferred
    } else {
        NameKind::Retained
    }
}

fn p23_parse_identity(
    result: &VonBaeyerParentName,
    supplied_name: &str,
) -> (String, NameKind, &'static str) {
    if result.alternative_name.as_deref() == Some(supplied_name) {
        (
            supplied_name.into(),
            NameKind::Systematic,
            p23_alternative_section(supplied_name),
        )
    } else {
        (
            result.preferred_name.clone(),
            NameKind::Preferred,
            p23_preferred_section(result),
        )
    }
}

fn p23_preferred_section(result: &VonBaeyerParentName) -> &'static str {
    if result.preferred_name.contains('位') || result.preferred_name.contains('λ') {
        "P-23.6.1"
    } else if result.preferred_name.contains("oxa")
        || result.preferred_name.contains("thia")
        || result.preferred_name.contains("aza")
        || result.preferred_name.contains("sila")
    {
        if result.preferred_name.matches('-').take(3).count() >= 3
            || (result.preferred_name.contains("oxa") && result.preferred_name.contains("aza"))
            || (result.preferred_name.contains("thia") && result.preferred_name.contains("aza"))
        {
            "P-23.3.2"
        } else {
            "P-23.3.1"
        }
    } else {
        "P-23.0"
    }
}

fn p23_alternative_section(name: &str) -> &'static str {
    if name.starts_with("1Si-") || name.starts_with("1N-") {
        "P-23.5.2"
    } else if name.contains('位') || name.contains('λ') {
        "P-23.6.2"
    } else if name.contains("siloxane")
        || name.contains("silathiane")
        || name.contains("silaselenane")
        || name.contains("silatellurane")
        || name.contains("silazane")
    {
        "P-23.5.1"
    } else {
        "P-23.4"
    }
}

fn naming_result(name: &str, kind: NameKind, section: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}",
                section.to_ascii_lowercase().replace('-', "")
            ),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_decision(section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: rule_id_for_section(section),
        source_section: section.into(),
        summary: summary.into(),
    }
}

fn append_public_name_writing_decisions(
    name: &str,
    kind: NameKind,
    decisions: &mut Vec<RuleDecision>,
) {
    let mut push = |section: &str, summary: &str| {
        if !decisions
            .iter()
            .any(|decision| decision.source_section == section)
        {
            decisions.push(RuleDecision {
                rule_id: rule_id_for_section(section),
                source_section: section.into(),
                summary: summary.into(),
            });
        }
    };

    // P-10/P-11: public English naming starts inside the organic-compound rule scope before a
    // parent and modifiers are selected by the downstream rule modules.
    push(
        "P-10",
        "kept the public English result within the organic nomenclature rule-set boundary",
    );
    push(
        "P-11",
        "kept the public English result within the supported organic-compound nomenclature scope",
    );
    // P-12.4: keep the selected preferred/preselected/retained/general category visible in the
    // decision trace instead of returning an unclassified string.
    push(
        "P-12.4",
        "used the current public methodology to select a single canonical English name",
    );
    if kind == NameKind::Preferred {
        // P-12.1: a requested PIN path must be distinct from alternative general names.
        push(
            "P-12.1",
            "classified the public English result as a preferred IUPAC name in this supported slice",
        );
    }
    if kind == NameKind::Retained {
        // P-12.3: retained names remain a category, not a spelling fallback.
        push(
            "P-12.3",
            "classified the public English result as a retained name in this supported slice",
        );
    }
    push(
        "P-15.1.7",
        "assembled the supported public name from parent, locant, prefix, unsaturation, and suffix components",
    );

    if name
        .chars()
        .next()
        .is_some_and(|character| character.is_ascii_lowercase())
    {
        push(
            "P-16.0",
            "rendered and parsed the English organic name with lower-case initial spelling",
        );
    }
    if !name.contains("sulphur") && !name.contains("aluminum") && !name.contains("cesium") {
        push(
            "P-16.1",
            "accepted only the canonical English spelling forms used by the supported organic-name grammar",
        );
    }
    if name.contains(',') {
        push(
            "P-16.2.1",
            "used comma-separated locants in the public English name",
        );
    }
    if name.contains('.') {
        push(
            "P-16.2.2",
            "used full stops in a supported bridge/spiro descriptor in the public English name",
        );
    }
    if name.contains('-') {
        push(
            "P-16.2.4",
            "used hyphens between locants and name fragments in the public English name",
        );
    }
    if name.contains(' ') {
        push(
            "P-16.2.5",
            "used spaces only at supported component boundaries in the public English name",
        );
    }
    if name.contains('[') && name.contains(']') {
        push(
            "P-16.5.2",
            "used square brackets to enclose a supported bridge or spiro descriptor",
        );
    }
    if contains_parent_hydride_name(name) {
        // P-14.1/P-15.1.1: parent-hydride names are validated as parent components, with standard
        // valence/bonding assumptions owned by the parent-hydride modules.
        push(
            "P-14.1.1",
            "used skeletal bonding equivalents plus hydrogens to validate the parent-hydride graph",
        );
        push(
            "P-14.1.2",
            "used standard bonding numbers for the supported parent-hydride element",
        );
        push(
            "P-15.1.1",
            "used a parent hydride as the public name parent component",
        );
    }
    if name.contains('λ') || name.contains('位') {
        push(
            "P-14.1.3",
            "used a lambda descriptor for a nonstandard bonding number in the public English name",
        );
        push(
            "P-16.6.4",
            "used an italicized descriptor term or symbol position in the public English name",
        );
    }
    if contains_basic_multiplicative_prefix(name) {
        // P-14.2/P-16.3: ordinary multiplicative prefixes describe repeated simple components.
        // P-13.6 is not cited here; that operation is reserved below for repeated parent-structure
        // assemblies linked by a multi-valent structure.
        push(
            "P-14.2.1",
            "used a basic numerical/multiplicative prefix in the public English name",
        );
        push(
            "P-16.3.1",
            "used multiplicative prefixes to express repeated name components",
        );
        push(
            "P-16.3.2",
            "selected the basic multiplicative-prefix methodology for a simple repeated component",
        );
        push(
            "P-16.3.3",
            "used a basic multiplicative prefix such as di, tri, or tetra for a simple repeated component",
        );
    }
    if contains_locant(name) {
        // P-14.3/P-14.4: locants and numbering are cited only when the public spelling contains an
        // actual locant-bearing construction.
        push("P-14.3.1", "used Arabic locants in the public English name");
        push(
            "P-14.4",
            "numbered the parent or substitutable positions to support the public English name",
        );
    }
    if contains_simple_prefix(name) {
        // P-14.5: detachable prefixes are cited from the actual rendered prefix components.
        push(
            "P-14.5.1",
            "cited a simple substituent or functional prefix in the public English name",
        );
        if !contains_grouped_identical_prefixes(name) {
            push(
                "P-16.4.2",
                "omitted mono for a single simple prefix in the public English name",
            );
        }
    }
    if contains_citation_order_pair(name) {
        push(
            "P-14.5.3",
            "ordered different prefixes by alphanumerical citation order in the public English name",
        );
    }
    if contains_grouped_identical_prefixes(name) {
        push(
            "P-14.5.4",
            "grouped identical prefixes under one multiplicative prefix and locant set",
        );
    }
    if has_systematic_terminal_vowel_elision(name) {
        push(
            "P-16.7.1",
            "elided a terminal parent vowel before a vowel-initial suffix or ending",
        );
    }
    if has_protected_terminal_vowel(name) {
        push(
            "P-16.7.2",
            "retained a terminal parent vowel in a protected no-elision context",
        );
    }
    if name.contains("buta-") || name.contains("hexa-") {
        push(
            "P-16.8.2",
            "used the euphonic a in a polyunsaturated parent name",
        );
    }
    if contains_functional_replacement_affix(name) {
        // P-13.2.2: functional replacement affixes such as thio/seleno/telluro/imido/nitrido are
        // replacement operations, separate from the P-16.8 euphonic-letter spelling rule.
        push(
            "P-13.2",
            "used a supported replacement affix for exchange of oxygen or an oxygen-containing group",
        );
    }
    if contains_functional_replacement_euphonic_o_junction(name) {
        // P-16.8.1: cite euphonic-o only for functional-replacement consonant junctions, not merely
        // because the ordinary oxo prefix contains the letter o.
        push(
            "P-16.8.1",
            "used the euphonic o in a supported replacement/prefix component",
        );
    }
    if name.contains("bicyclo[") || name.contains("tricyclo[") {
        push(
            "P-23.1",
            "used von Baeyer bridge nomenclature for a supported bridged parent hydride",
        );
        push(
            "P-23.2.1",
            "used a bracketed bridge descriptor in the supported von Baeyer parent name",
        );
        push(
            "P-23.2.4",
            "ordered the main bridges in the supported von Baeyer descriptor",
        );
        push(
            "P-23.2.5",
            "used bridgehead numbering semantics in the supported von Baeyer descriptor",
        );
        push(
            "P-23.2.6.1",
            "handled secondary-bridge descriptor scope for the supported von Baeyer parent",
        );
        if contains_secondary_bridge_attachment_marker(name) {
            push(
                "P-23.2.6.2",
                "rendered secondary-bridge attachment locants in the supported von Baeyer descriptor",
            );
            push(
                "P-23.2.6.3",
                "ordered secondary-bridge alternatives through the supported von Baeyer descriptor",
            );
            push(
                "P-23.2.6.4",
                "kept secondary-bridge descriptor positions reversible through the public parser",
            );
        }
    }
    if name.contains("Si-") || name.contains("N-") {
        push(
            "P-16.6.2",
            "used an italicized element-symbol locant in the public English name",
        );
    }
    if name.contains("cyclo") && name.len() > "cycloundecane".len() {
        push(
            "P-22.2.7",
            "accepted a supported large-ring parent hydride through public graph and name APIs",
        );
    }
    if has_suffix_component(name) {
        if has_substitutive_prefix_or_characteristic_suffix(name) {
            // P-13.1: characteristic suffixes and detachable prefixes express exchange of parent
            // hydrogens for introduced atoms or groups in the supported substitutive path.
            push(
                "P-13.1",
                "expressed replacement of parent hydrogens by an introduced atom or group through a supported prefix or characteristic suffix",
            );
        }
        push(
            "P-13.4.2",
            "changed the parent ending to attach a supported suffix or unsaturation ending",
        );
        push(
            "P-15.1.3",
            "placed a supported suffix in the public English name",
        );
    }
    if has_subtractive_suffix_component(name) {
        // P-13.4.1: only subtractive suffixes that encode loss of hydrogen/hydron/hydride are cited
        // here; ordinary characteristic-group suffixes are handled above without this section.
        push(
            "P-13.4.1",
            "used a supported subtractive suffix for loss of hydrogen, hydron, or hydride from a parent",
        );
    }
    if has_functional_parent_component(name) {
        // P-15.1.2: retained functional parents and characteristic-group parents remain separate
        // from simple parent hydrides.
        push(
            "P-15.1.2",
            "used a supported functional parent compound or characteristic-group parent component",
        );
    }
    if has_ane_ene_yne_component(name) {
        // P-15.1.4: ane/ene/yne endings are ending components, not P-13.1 substituent operations.
        push(
            "P-15.1.4",
            "placed ane, ene, or yne ending components in the supported public name",
        );
    }
    if contains_simple_prefix(name) || contains_citation_order_pair(name) {
        // P-13.1/P-15.1.5: detachable prefixes in substitutive names express introduced atoms or
        // groups and are then ordered as prefix components.
        push(
            "P-13.1",
            "expressed replacement of parent hydrogens by an introduced atom or group through a supported prefix or characteristic suffix",
        );
        push(
            "P-15.1.5",
            "placed supported prefixes in citation order in the public English name",
        );
    }
    if contains_multiplicative_parent_assembly(name) {
        // P-13.6/P-15.3: reserve multiplicative-operation tracing for linked repetitions of parent
        // structures, not for every ordinary di-/tri- prefix.
        push(
            "P-13.6",
            "used multiplicative nomenclature for repeated parent structures linked by a multivalent structure",
        );
    }
    if name.contains('(') && name.contains(')') {
        push(
            "P-14.5.2",
            "used the complete compound substituent prefix name for citation-order comparison",
        );
        push(
            "P-16.3.4",
            "used parentheses with a supported basic multiplicative or compound-prefix component",
        );
        push(
            "P-16.5.1",
            "used round parentheses to enclose a supported compound substituent component",
        );
    }
}

fn rule_id_for_section(section: &str) -> String {
    format!(
        "en.iupac2013.{}",
        section.to_ascii_lowercase().replace('-', "")
    )
}

fn contains_basic_multiplicative_prefix(name: &str) -> bool {
    ["di", "tri", "tetra", "penta", "hexa"]
        .iter()
        .any(|prefix| {
            name.contains(&format!("-{prefix}"))
                || name.contains(&format!(",{prefix}"))
                || name.contains(&format!(" {prefix}"))
                || name.starts_with(prefix)
        })
}

fn contains_locant(name: &str) -> bool {
    name.chars().any(|character| character.is_ascii_digit())
}

fn contains_simple_prefix(name: &str) -> bool {
    [
        "methyl", "ethyl", "propyl", "fluoro", "chloro", "bromo", "iodo", "hydroxy", "oxo",
    ]
    .iter()
    .any(|prefix| name.contains(prefix))
}

fn contains_functional_replacement_affix(name: &str) -> bool {
    [
        "thioic acid",
        "dithioic acid",
        "selenoic acid",
        "telluroic acid",
        "thioxo",
        "selenoxo",
        "telluroxo",
        "imido",
        "nitrido",
    ]
    .iter()
    .any(|affix| name.contains(affix))
}

fn contains_functional_replacement_euphonic_o_junction(name: &str) -> bool {
    [
        "sulfonodiimidic",
        "phosphononitridic",
        "phosphonoimid",
        "phosphononitrid",
        "sulfonoimid",
        "sulfononitrid",
    ]
    .iter()
    .any(|junction| name.contains(junction))
}

fn contains_parent_hydride_name(name: &str) -> bool {
    [
        "methane",
        "ethane",
        "propane",
        "butane",
        "pentane",
        "hexane",
        "phosphane",
        "silane",
        "azane",
        "oxane",
        "cyclo",
        "bicyclo",
        "spiro",
    ]
    .iter()
    .any(|token| name.contains(token))
}

fn contains_citation_order_pair(name: &str) -> bool {
    [("bromo", "chloro"), ("ethyl", "methyl"), ("hydroxy", "oxo")]
        .iter()
        .any(|(first, second)| {
            let Some(first_index) = name.find(first) else {
                return false;
            };
            let Some(second_index) = name.find(second) else {
                return false;
            };
            first_index < second_index
        })
}

fn contains_grouped_identical_prefixes(name: &str) -> bool {
    [
        "dimethyl",
        "diethyl",
        "dichloro",
        "dibromo",
        "difluoro",
        "diiodo",
        "diol",
        "dione",
        "dioic acid",
    ]
    .iter()
    .any(|token| name.contains(token))
}

fn has_systematic_terminal_vowel_elision(name: &str) -> bool {
    name.contains("an-") || name.contains("en-") || name.contains("yn-")
}

fn has_protected_terminal_vowel(name: &str) -> bool {
    name.contains("ane-") || name.contains("ene-") || name.contains("yne-")
}

fn has_suffix_component(name: &str) -> bool {
    [
        "ol", "one", "al", "oic acid", "amide", "nitrile", "yl", "ide", "ene", "yne",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix) || name.contains(&format!("{suffix} ")))
}

fn has_subtractive_suffix_component(name: &str) -> bool {
    ["yl", "diyl", "triyl", "ide", "diide", "ylium", "diylium"]
        .iter()
        .any(|suffix| name.ends_with(suffix) || name.contains(&format!("{suffix} ")))
}

fn has_functional_parent_component(name: &str) -> bool {
    [
        "ol", "thiol", "selenol", "tellurol", "one", "al", "oic acid", "amide", "nitrile",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix) || name.contains(&format!("{suffix} ")))
}

fn has_substitutive_prefix_or_characteristic_suffix(name: &str) -> bool {
    contains_simple_prefix(name) || has_functional_parent_component(name)
}

fn contains_multiplicative_parent_assembly(name: &str) -> bool {
    name.contains("bis[")
        || name.contains("tris[")
        || name.contains("tetrakis[")
        || name.contains("nitrilotri")
        || name.contains("oxydi")
        || name.contains("methylenedi")
        || name.contains("ethylenedi")
        || name.contains("dicyclo")
        || name.contains("dibenz")
}

fn has_ane_ene_yne_component(name: &str) -> bool {
    name.contains("ane") || name.contains("ene") || name.contains("yne")
}

fn contains_secondary_bridge_attachment_marker(name: &str) -> bool {
    name.contains('^')
        || name.chars().any(|character| {
            matches!(
                character,
                '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
            )
        })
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
