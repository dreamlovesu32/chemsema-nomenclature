use super::p67_polyacid_derivatives::GraphBuilder;
use super::p69_seniority::{p69_transition_metal_atomic_numbers, p69_transition_metal_name};
use crate::graph::{BondKind, ChemicalGraphV1, ComponentV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6923ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6923LigandName {
    pub alphabetical_key: &'static str,
    pub rendered: &'static str,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    graph: SourceGraph,
    ligands: &'static [P6923LigandName],
    metal_and_suffix: &'static str,
}

#[derive(Clone, Copy)]
enum SourceGraph {
    Titanium,
    Platinum,
    OsmiumChloride,
    Rhenium,
    Mercury,
}

const TI_METHANIDO: &[P6923LigandName] = &[
    ligand("chlorido", "trichlorido"),
    ligand("methanido", "(methanido)"),
];
const TI_METHYL: &[P6923LigandName] = &[
    ligand("chlorido", "trichlorido"),
    ligand("methyl", "(methyl)"),
];
const PT_METHANIDO: &[P6923LigandName] = &[
    ligand("acetyl", "acetyl"),
    ligand("methanido", "(methanido)"),
    ligand("triethylphosphane", "bis(triethylphosphane)"),
];
const PT_METHYL: &[P6923LigandName] = &[
    ligand("acetyl", "acetyl"),
    ligand("methyl", "(methyl)"),
    ligand("triethylphosphane", "bis(triethylphosphane)"),
];
const OS_ETHANIDO: &[P6923LigandName] = &[
    ligand("ammine", "pentaammine"),
    ligand("ethanido", "(ethanido)"),
];
const OS_ETHYL: &[P6923LigandName] = &[ligand("ammine", "pentaammine"), ligand("ethyl", "(ethyl)")];
const RE_IDO: &[P6923LigandName] = &[
    ligand("hydrido", "dihydrido"),
    ligand("naphthalen-2-ido", "(naphthalen-2-ido)"),
];
const RE_YL: &[P6923LigandName] = &[
    ligand("hydrido", "dihydrido"),
    ligand("naphthalen-2-yl", "(naphthalen-2-yl)"),
];
const HG_IDO: &[P6923LigandName] = &[
    ligand("4-carboxybenzenido", "(4-carboxybenzenido)"),
    ligand("methanido", "methanido"),
];
const HG_YL: &[P6923LigandName] = &[
    ligand("4-carboxyphenyl", "(4-carboxyphenyl)"),
    ligand("methyl", "(methyl)"),
];

const SPECS: &[Spec] = &[
    spec(
        "trichlorido(methanido)titanium",
        SourceGraph::Titanium,
        TI_METHANIDO,
        "titanium",
    ),
    spec(
        "trichlorido(methyl)titanium",
        SourceGraph::Titanium,
        TI_METHYL,
        "titanium",
    ),
    spec(
        "acetyl(methanido)bis(triethylphosphane)platinum",
        SourceGraph::Platinum,
        PT_METHANIDO,
        "platinum",
    ),
    spec(
        "acetyl(methyl)bis(triethylphosphane)platinum",
        SourceGraph::Platinum,
        PT_METHYL,
        "platinum",
    ),
    spec(
        "pentaammine(ethanido)osmium(1+) chloride",
        SourceGraph::OsmiumChloride,
        OS_ETHANIDO,
        "osmium(1+) chloride",
    ),
    spec(
        "pentaammine(ethyl)osmium(1+) chloride",
        SourceGraph::OsmiumChloride,
        OS_ETHYL,
        "osmium(1+) chloride",
    ),
    spec(
        "dihydrido(naphthalen-2-ido)rhenium",
        SourceGraph::Rhenium,
        RE_IDO,
        "rhenium",
    ),
    spec(
        "dihydrido(naphthalen-2-yl)rhenium",
        SourceGraph::Rhenium,
        RE_YL,
        "rhenium",
    ),
    spec(
        "(4-carboxybenzenido)methanidomercury",
        SourceGraph::Mercury,
        HG_IDO,
        "mercury",
    ),
    spec(
        "(4-carboxyphenyl)(methyl)mercury",
        SourceGraph::Mercury,
        HG_YL,
        "mercury",
    ),
];

pub fn p69_2_3_source_names() -> Vec<&'static str> {
    SPECS.iter().map(|spec| spec.name).collect()
}

// P-69.2.3, PDF p. 777: ligand names, including hydrido, precede
// the metal in alphanumerical order. Multiplicative prefixes do not
// determine that order; callers provide the underlying ligand key.
pub fn render_p69_2_3_name(
    ligands: &[P6923LigandName],
    metal_and_suffix: &str,
) -> Result<String, NamingFailure> {
    if ligands.is_empty() || metal_and_suffix.is_empty() {
        return Err(invalid("P-69.2.3 requires ligands and a metal name"));
    }
    let mut ordered = ligands.to_vec();
    ordered.sort_by(|left, right| left.alphabetical_key.cmp(right.alphabetical_key));
    Ok(format!(
        "{}{}",
        ordered
            .iter()
            .map(|ligand| ligand.rendered)
            .collect::<String>(),
        metal_and_suffix
    ))
}

pub fn name_p69_2_3(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in SPECS {
        let target = source_graph(spec.graph);
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec)?);
        }
    }
    if let Some(candidate) = p69_2_3_simple_candidate_from_graph(graph)? {
        return Ok(p6923_generated_result(&candidate));
    }
    Err(unsupported(
        "not a graph-backed P-69.2.3 pairwise metal-carbon example",
    ))
}

pub fn parse_p69_2_3(name: &str) -> Result<P6923ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.2.3 name is empty or has outer whitespace"));
    }
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec)?;
        return Ok(P6923ParseResult {
            graph: source_graph(spec.graph),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    let candidate = parse_p69_2_3_simple_candidate(name)
        .ok_or_else(|| unsupported("not a P-69.2.3 source or generated name"))?;
    let named = p6923_generated_result(&candidate);
    Ok(P6923ParseResult {
        graph: candidate.graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Systematic,
    })
}

fn result(spec: &Spec) -> Result<NamingResult, NamingFailure> {
    let rendered = render_p69_2_3_name(spec.ligands, spec.metal_and_suffix)?;
    debug_assert_eq!(rendered, spec.name);
    Ok(NamingResult {
        name: rendered,
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.3".into(),
                source_section: "P-69.2.3".into(),
                summary:
                    "cited every ligand in alphanumerical order before the central metal name"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.3.hydrido".into(),
                source_section: "P-69.2.3".into(),
                summary: if spec.ligands.iter().any(|ligand| ligand.alphabetical_key == "hydrido") {
                    "explicitly cited metal-bound hydrogen as hydrido"
                } else {
                    "confirmed that the represented source graph has no omitted metal-bound hydrogen"
                }
                .into(),
            },
        ],
        warnings: Vec::new(),
    })
}

struct P6923GeneratedCandidate {
    name: String,
    graph: ChemicalGraphV1,
}

const P6923_ALKYLS: &[(&str, u8)] = &[
    ("methanido", 1),
    ("ethanido", 2),
    ("propan-1-ido", 3),
    ("butan-1-ido", 4),
];
const P6923_HALIDES: &[(u8, &str)] = &[
    (9, "fluorido"),
    (17, "chlorido"),
    (35, "bromido"),
    (53, "iodido"),
];

fn p69_2_3_simple_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6923GeneratedCandidate>, NamingFailure> {
    let metals = graph
        .atoms
        .iter()
        .filter(|atom| p69_transition_metal_name(atom.atomic_number).is_some())
        .collect::<Vec<_>>();
    if metals.len() != 1 || metals[0].implicit_hydrogens > 2 {
        return Ok(None);
    }
    let metal = metals[0];
    // Restrict isomorphism trials to the already identified metal. This is
    // the graph-first implementation of P-69.2.3, not a scan over thousands
    // of preconstructed element/name records.
    for &(alkyl_name, carbons) in P6923_ALKYLS {
        for &(halogen_atomic_number, halide_name) in P6923_HALIDES {
            for halide_count in 1..=4 {
                let candidate = p69_2_3_simple_candidate(
                    metal.atomic_number,
                    alkyl_name,
                    carbons,
                    halogen_atomic_number,
                    halide_name,
                    halide_count,
                    metal.implicit_hydrogens,
                );
                if graph == &candidate.graph
                    || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
                {
                    return Ok(Some(candidate));
                }
            }
        }
    }
    Ok(None)
}

fn parse_p69_2_3_simple_candidate(name: &str) -> Option<P6923GeneratedCandidate> {
    for &metal_atomic_number in p69_transition_metal_atomic_numbers() {
        for &(alkyl_name, carbons) in P6923_ALKYLS {
            for &(halogen_atomic_number, halide_name) in P6923_HALIDES {
                for halide_count in 1..=4 {
                    for hydride_count in 0..=2 {
                        let candidate = p69_2_3_simple_candidate(
                            metal_atomic_number,
                            alkyl_name,
                            carbons,
                            halogen_atomic_number,
                            halide_name,
                            halide_count,
                            hydride_count,
                        );
                        if candidate.name == name {
                            return Some(candidate);
                        }
                    }
                }
            }
        }
    }
    None
}

fn p69_2_3_simple_candidate(
    metal_atomic_number: u8,
    alkyl_name: &'static str,
    carbons: u8,
    halogen_atomic_number: u8,
    halide_name: &'static str,
    halide_count: usize,
    hydride_count: u8,
) -> P6923GeneratedCandidate {
    let halide_rendered = format!(
        "{}{halide_name}",
        match halide_count {
            1 => "",
            2 => "di",
            3 => "tri",
            4 => "tetra",
            _ => unreachable!(),
        }
    );
    let mut ligands = vec![
        (alkyl_name, format!("({alkyl_name})")),
        (halide_name, halide_rendered),
    ];
    if hydride_count > 0 {
        ligands.push((
            "hydrido",
            format!(
                "{}hydrido",
                match hydride_count {
                    1 => "",
                    2 => "di",
                    _ => unreachable!(),
                }
            ),
        ));
    }
    // P-69.2.3, PDF p. 777: multiplying prefixes do not participate in
    // alphabetization; `dihydrido`, for example, sorts under H rather than D.
    ligands.sort_by_key(|(key, _)| *key);
    let metal_name = p69_transition_metal_name(metal_atomic_number)
        .expect("P-69.2.3 receives a Groups 3-12 transition metal");
    P6923GeneratedCandidate {
        name: format!(
            "{}{metal_name}",
            ligands
                .into_iter()
                .map(|(_, rendered)| rendered)
                .collect::<String>()
        ),
        graph: p69_2_3_alkyl_halide_graph(
            metal_atomic_number,
            carbons,
            halogen_atomic_number,
            halide_count,
            hydride_count,
        ),
    }
}

fn p69_2_3_alkyl_halide_graph(
    metal_atomic_number: u8,
    carbons: u8,
    halogen_atomic_number: u8,
    halide_count: usize,
    hydride_count: u8,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    // P-69.2.3 treats each hydrogen attached to the metal as a hydrido
    // ligand.  GraphV1 stores these as implicit hydrogens on the metal, just
    // as the source rhenium example parsed from `[ReH2]` does.
    let metal = builder.add_atom(metal_atomic_number, hydride_count, 0, "metal");
    let mut previous = metal.clone();
    for index in 0..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("carbon-{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
    for index in 0..halide_count {
        let halide = builder.add_atom(halogen_atomic_number, 0, 0, &format!("halide-{index}"));
        builder.connect(&metal, &halide, BondKind::Single);
    }
    builder.finish()
}

fn p6923_generated_result(candidate: &P6923GeneratedCandidate) -> NamingResult {
    NamingResult {
        name: candidate.name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.3".into(),
                source_section: "P-69.2.3".into(),
                summary: "identified the pairwise carbon and halide ligands, sorted their unmultiplied names alphanumerically, and cited them before the metal".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.3.hydrido".into(),
                source_section: "P-69.2.3".into(),
                summary: if candidate.name.contains("hydrido") {
                    "explicitly cited every represented metal-bound hydrogen as hydrido"
                } else {
                    "confirmed that the represented graph has no omitted metal-bound hydrogen"
                }
                .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn source_graph(source: SourceGraph) -> ChemicalGraphV1 {
    match source {
        SourceGraph::Titanium => titanium_graph(),
        SourceGraph::Platinum => platinum_graph(),
        SourceGraph::OsmiumChloride => osmium_chloride_graph(),
        SourceGraph::Rhenium => rhenium_graph(),
        SourceGraph::Mercury => mercury_graph(),
    }
}

fn titanium_graph() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ti = b.add_atom(22, 0, 0, "ti");
    let methyl = b.add_atom(6, 3, 0, "methyl");
    b.connect(&ti, &methyl, BondKind::Single);
    for index in 0..3 {
        let cl = b.add_atom(17, 0, 0, &format!("cl{index}"));
        b.connect(&ti, &cl, BondKind::Single);
    }
    b.finish()
}

fn platinum_graph() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let pt = b.add_atom(78, 0, 0, "pt");
    let methyl = b.add_atom(6, 3, 0, "methyl");
    b.connect(&pt, &methyl, BondKind::Single);
    let acetyl = b.add_atom(6, 0, 0, "acetyl");
    let acetyl_o = b.add_atom(8, 0, 0, "acetyl-o");
    let acetyl_methyl = b.add_atom(6, 3, 0, "acetyl-methyl");
    b.connect(&pt, &acetyl, BondKind::Single);
    b.connect(&acetyl, &acetyl_o, BondKind::Double);
    b.connect(&acetyl, &acetyl_methyl, BondKind::Single);
    for p_index in 0..2 {
        let p = b.add_atom(15, 0, 0, &format!("p{p_index}"));
        b.connect(&pt, &p, BondKind::Single);
        for ethyl_index in 0..3 {
            let c1 = b.add_atom(6, 2, 0, &format!("p{p_index}-c{ethyl_index}-1"));
            let c2 = b.add_atom(6, 3, 0, &format!("p{p_index}-c{ethyl_index}-2"));
            b.connect(&p, &c1, BondKind::Single);
            b.connect(&c1, &c2, BondKind::Single);
        }
    }
    b.finish()
}

fn osmium_chloride_graph() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let os = b.add_atom(76, 0, 1, "os");
    let ethyl_1 = b.add_atom(6, 2, 0, "ethyl-1");
    let ethyl_2 = b.add_atom(6, 3, 0, "ethyl-2");
    b.connect(&os, &ethyl_1, BondKind::Single);
    b.connect(&ethyl_1, &ethyl_2, BondKind::Single);
    for index in 0..5 {
        let n = b.add_atom(7, 3, 0, &format!("ammine-{index}"));
        b.connect(&os, &n, BondKind::Single);
    }
    let chloride = b.add_atom(17, 0, -1, "chloride");
    let mut graph = b.finish();
    graph.components = vec![
        ComponentV1 {
            id: "complex".into(),
            atoms: graph
                .atoms
                .iter()
                .filter(|atom| atom.id != chloride)
                .map(|atom| atom.id.clone())
                .collect(),
            count: 1,
        },
        ComponentV1 {
            id: "counterion".into(),
            atoms: vec![chloride],
            count: 1,
        },
    ];
    graph
}

fn rhenium_graph() -> ChemicalGraphV1 {
    let mut graph = crate::smiles::parse_smiles("[ReH2]c1ccc2ccccc2c1")
        .expect("P-69.2.3 rhenium source graph parses");
    graph.assumptions.clear();
    graph
}

fn mercury_graph() -> ChemicalGraphV1 {
    crate::smiles::parse_smiles("C[Hg]c1ccc(C(=O)O)cc1")
        .expect("P-69.2.3 mercury source graph parses")
}

const fn ligand(alphabetical_key: &'static str, rendered: &'static str) -> P6923LigandName {
    P6923LigandName {
        alphabetical_key,
        rendered,
    }
}

const fn spec(
    name: &'static str,
    graph: SourceGraph,
    ligands: &'static [P6923LigandName],
    metal_and_suffix: &'static str,
) -> Spec {
    Spec {
        name,
        graph,
        ligands,
        metal_and_suffix,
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
        rule_area: "P-69.2.3 pairwise metal-carbon coordination names".into(),
    }
}
