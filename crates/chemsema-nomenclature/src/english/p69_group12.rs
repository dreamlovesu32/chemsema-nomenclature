use super::alkane::ALKANE_ROOTS;
use super::p69_multicenter::V2Builder;
use crate::graph::BondKind;
use crate::graph_v2::ChemicalGraphV2;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub const P69_POLYMER_REPEAT_V1_CODE: &str = "chemsema.polymer-repeat.v1";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P693ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Source {
    Beryllium,
    SodiumEthenyl,
    LithiumMethyl,
    LithiumTetramer,
    MagnesiumMethylIodide,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    source: Source,
}

const SPECS: &[Spec] = &[
    spec("ethylhydridoberyllium", Source::Beryllium),
    spec("ethanidohydridoberyllium", Source::Beryllium),
    spec("ethenidosodium", Source::SodiumEthenyl),
    spec("ethenylsodium", Source::SodiumEthenyl),
    spec("vinylsodium", Source::SodiumEthenyl),
    spec("sodium ethenide", Source::SodiumEthenyl),
    spec("methanidolithium", Source::LithiumMethyl),
    spec("methyllithium", Source::LithiumMethyl),
    spec("lithium methanide", Source::LithiumMethyl),
    spec("tetra-μ₃-methanido-tetralithium", Source::LithiumTetramer),
    spec("tetra-μ₃-methyl-tetralithium", Source::LithiumTetramer),
    spec("iodido(methanido)magnesium", Source::MagnesiumMethylIodide),
    spec("methylmagnesium iodide", Source::MagnesiumMethylIodide),
    spec("magnesium iodide methanide", Source::MagnesiumMethylIodide),
];

// P-69.3: retain the source catalogue, including currently unsupported polymers;
// catalogue membership is not a claim that a real inverse graph is available.
const POLYMER_SOURCE_NAMES: &[&str] = &[
    "poly(methyllithium)",
    "poly(methanidolithium)",
    "poly[iodido(methanido)magnesium]",
    "poly[iodido(methyl)magnesium]",
];
pub fn p69_3_source_names() -> Vec<&'static str> {
    SPECS
        .iter()
        .map(|spec| spec.name)
        .chain(POLYMER_SOURCE_NAMES.iter().copied())
        .collect()
}

// P-69.3, PDF pp. 780-781: names are based on stoichiometric
// composition even when the material is associated or solvated; structural
// solvent is ignored. Additive names alphabetize the organic-group and
// hydrido ligands before the metal.
// P-69.3 / P-12.4: structural nonmatch is not a failed chemical construction.
pub fn name_p69_3_graph_v2(graph: &ChemicalGraphV2) -> Result<NamingResult, NamingFailure> {
    attempt_p69_3_graph_v2(graph)
        .into_result(|| unsupported("not a graph-backed P-69.3 source composition"))
}

pub(crate) fn attempt_p69_3_graph_v2(
    graph: &ChemicalGraphV2,
) -> crate::family::FamilyAttempt<NamingResult> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_3_graph_v2(graph))
}

fn recognize_p69_3_graph_v2(
    graph: &ChemicalGraphV2,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-69.3: an assumption marker has no typed repeat/connectivity semantics.
    if p69_3_is_polymeric(graph) {
        return Err(unsupported(
            "indefinite association requires a typed repeat model; the legacy marker is insufficient",
        ));
    }
    for spec in SPECS {
        let source = source_graph(spec.source);
        if graph == &source || graph.is_isomorphic_to(&source).map_err(invalid)? {
            return Ok(Some(result(spec)));
        }
    }
    for candidate in p69_3_simple_stoichiometric_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(Some(generated_result(&candidate)));
        }
    }
    Ok(None)
}

pub fn parse_p69_3_name_v2(name: &str) -> Result<P693ParseResultV2, NamingFailure> {
    // P-69.3: do not substitute one finite formula unit for indefinite association.
    if POLYMER_SOURCE_NAMES.contains(&name) {
        return Err(unsupported(
            "indefinite association requires a typed repeat model",
        ));
    }
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec);
        return Ok(P693ParseResultV2 {
            graph: source_graph(spec.source),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    let candidate = p69_3_simple_stoichiometric_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name)
        .ok_or_else(|| unsupported("not a P-69.3 source or generated name"))?;
    let named = generated_result(&candidate);
    Ok(P693ParseResultV2 {
        graph: candidate.graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

/// Detects the legacy unsupported marker, not a validated chemical repeat model.
pub fn p69_3_is_polymeric(graph: &ChemicalGraphV2) -> bool {
    graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P69_POLYMER_REPEAT_V1_CODE)
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.3.stoichiometric".into(),
                source_section: "P-69.3".into(),
                summary: "named the represented stoichiometric organometallic composition".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.3.finite".into(),
                source_section: "P-69.3".into(),
                summary: "represented a finite stoichiometric or explicit multicenter structure"
                    .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

struct P693GeneratedCandidate {
    name: String,
    graph: ChemicalGraphV2,
    detail: &'static str,
}

fn p69_3_simple_stoichiometric_candidates() -> Vec<P693GeneratedCandidate> {
    // P-69.3, PDF p. 780: Group 1 and 2 organometallic names describe the
    // stoichiometric composition, regardless of association or structural
    // solvent. Organic ligand names and hydrido are alphabetized before the
    // metal name. Generate the normal C1-C20 alkyl compositions across the
    // complete Group 1 and Group 2 metal series; the printed methyl/ethyl
    // structures are examples of this stoichiometric operation, not its
    // vocabulary boundary.
    const GROUP1: &[(u8, &str)] = &[
        (3, "lithium"),
        (11, "sodium"),
        (19, "potassium"),
        (37, "rubidium"),
        (55, "caesium"),
        (87, "francium"),
    ];
    const GROUP2: &[(u8, &str)] = &[
        (4, "beryllium"),
        (12, "magnesium"),
        (20, "calcium"),
        (38, "strontium"),
        (56, "barium"),
        (88, "radium"),
    ];
    let mut candidates = Vec::new();
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        let organyl = format!("{root}yl");
        for &(atomic_number, metal) in GROUP1 {
            candidates.push(P693GeneratedCandidate {
                name: format!("{organyl}{metal}"),
                graph: p69_3_simple_alkyl_metal_graph(atomic_number, carbons, false),
                detail: "formed the Group 1 organometallic name from its stoichiometric organic ligand and metal",
            });
        }
        for &(atomic_number, metal) in GROUP2 {
            let mut ligands = [organyl.as_str(), "hydrido"];
            ligands.sort_unstable();
            candidates.push(P693GeneratedCandidate {
                name: format!("{}{}{metal}", ligands[0], ligands[1]),
                graph: p69_3_simple_alkyl_metal_graph(atomic_number, carbons, true),
                detail:
                    "alphabetized the organic ligand and hydrido names before the Group 2 metal",
            });
        }
    }
    candidates
}

fn p69_3_simple_alkyl_metal_graph(
    metal_atomic_number: u8,
    carbons: usize,
    include_hydride: bool,
) -> ChemicalGraphV2 {
    let mut builder = V2Builder::new();
    builder.atom("metal", metal_atomic_number, 0, 0);
    let mut previous = "metal".to_string();
    for index in 0..carbons {
        let id = format!("carbon-{index}");
        builder.atom(&id, 6, if index + 1 == carbons { 3 } else { 2 }, 0);
        builder.bond(&previous, &id, BondKind::Single);
        previous = id;
    }
    if include_hydride {
        builder.atom("hydride", 1, 0, 0);
        builder.bond("metal", "hydride", BondKind::Single);
    }
    builder.finish()
}

fn generated_result(candidate: &P693GeneratedCandidate) -> NamingResult {
    NamingResult {
        name: candidate.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.3.stoichiometric".into(),
                source_section: "P-69.3".into(),
                summary: candidate.detail.into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.3.finite".into(),
                source_section: "P-69.3".into(),
                summary: "represented a finite stoichiometric composition rather than an associated polymer".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn source_graph(source: Source) -> ChemicalGraphV2 {
    match source {
        Source::Beryllium => beryllium(),
        Source::SodiumEthenyl => sodium_ethenyl(),
        Source::LithiumMethyl => lithium_methyl(),
        Source::LithiumTetramer => lithium_tetramer(),
        Source::MagnesiumMethylIodide => magnesium_methyl_iodide(),
    }
}

fn beryllium() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    for (id, z, h) in [("be", 4, 0), ("c1", 6, 2), ("c2", 6, 3), ("h", 1, 0)] {
        b.atom(id, z, h, 0);
    }
    b.bond("be", "c1", BondKind::Single);
    b.bond("c1", "c2", BondKind::Single);
    b.bond("be", "h", BondKind::Single);
    b.finish()
}

fn sodium_ethenyl() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    for (id, z, h) in [("na", 11, 0), ("c1", 6, 1), ("c2", 6, 2)] {
        b.atom(id, z, h, 0);
    }
    b.bond("na", "c1", BondKind::Single);
    b.bond("c1", "c2", BondKind::Double);
    b.finish()
}

fn lithium_methyl() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("li", 3, 0, 0);
    b.atom("me", 6, 3, 0);
    b.bond("li", "me", BondKind::Single);
    b.finish()
}

fn lithium_tetramer() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    for index in 1..=4 {
        b.atom(&format!("li{index}"), 3, 0, 0);
        b.atom(&format!("me{index}"), 6, 3, 0);
    }
    for index in 0..4 {
        let donors = vec![format!("me{}", index + 1)];
        let acceptors = [
            format!("li{}", index + 1),
            format!("li{}", (index + 1) % 4 + 1),
            format!("li{}", (index + 2) % 4 + 1),
        ];
        b.coordinate(
            &format!("mu3-{}", index + 1),
            &donors,
            &[
                acceptors[0].as_str(),
                acceptors[1].as_str(),
                acceptors[2].as_str(),
            ],
        );
    }
    b.finish()
}

fn magnesium_methyl_iodide() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    for (id, z, h) in [("mg", 12, 0), ("i", 53, 0), ("me", 6, 3)] {
        b.atom(id, z, h, 0);
    }
    b.bond("mg", "i", BondKind::Single);
    b.bond("mg", "me", BondKind::Single);
    b.finish()
}

const fn spec(name: &'static str, source: Source) -> Spec {
    Spec { name, source }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.3 Groups 1 and 2 organometallic compounds".into(),
    }
}
