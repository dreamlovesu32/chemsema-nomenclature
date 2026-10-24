//! P-65.3.0-.1 sulfur, selenium, and tellurium oxoacid suffix parents.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P653ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, Copy)]
struct Family {
    center: u8,
    oxo_count: usize,
    suffix: &'static str,
    prefix: &'static str,
}

// P-65.3.0, Table 6.2, PDF p. 601.
const FAMILIES: &[Family] = &[
    family(16, 2, "sulfonic acid", "sulfo"),
    family(16, 1, "sulfinic acid", "sulfino"),
    family(34, 2, "selenonic acid", "selenono"),
    family(34, 1, "seleninic acid", "selenino"),
    family(52, 2, "telluronic acid", "tellurono"),
    family(52, 1, "tellurinic acid", "tellurino"),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum DoubleReplacement {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
    Imido,
    Hydrazono,
    Hydroxyimido,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AcidReplacement {
    Hydroxy,
    Sulfanyl,
    Selenanyl,
    Telluranyl,
    Hydroxyamino,
    OxySulfanyl,
    Selenosulfanyl,
}

#[derive(Debug, Clone, Copy)]
struct ReplacementPattern {
    suffix: &'static str,
    center: u8,
    doubles: &'static [DoubleReplacement],
    acid: AcidReplacement,
}

// P-65.3.1.3-.5, PDF pp. 602-603. These are suffix-topology rows, not
// molecule fixtures: the parent hydride and its attachment locant are named
// independently, while the row encodes only the characteristic-group centre.
const REPLACEMENT_PATTERNS: &[ReplacementPattern] = &[
    replacement_pattern(
        "sulfono(thioperoxoic) OS-acid",
        16,
        &[DoubleReplacement::Oxygen, DoubleReplacement::Oxygen],
        AcidReplacement::OxySulfanyl,
    ),
    replacement_pattern(
        "tellurino(selenothioperoxoic) SeS-acid",
        52,
        &[DoubleReplacement::Oxygen],
        AcidReplacement::Selenosulfanyl,
    ),
    replacement_pattern(
        "sulfonothioic O-acid",
        16,
        &[DoubleReplacement::Oxygen, DoubleReplacement::Sulfur],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "seleninothioic O-acid",
        34,
        &[DoubleReplacement::Sulfur],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "sulfinoselenoic O-acid",
        16,
        &[DoubleReplacement::Selenium],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "sulfinoselenoic Se-acid",
        16,
        &[DoubleReplacement::Oxygen],
        AcidReplacement::Selenanyl,
    ),
    replacement_pattern(
        "sulfonothioic S-acid",
        16,
        &[DoubleReplacement::Oxygen, DoubleReplacement::Oxygen],
        AcidReplacement::Sulfanyl,
    ),
    replacement_pattern(
        "sulfonodiimidic acid",
        16,
        &[DoubleReplacement::Imido, DoubleReplacement::Imido],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "sulfinimidic acid",
        16,
        &[DoubleReplacement::Imido],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "selenonodiimidic acid",
        34,
        &[DoubleReplacement::Imido, DoubleReplacement::Imido],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "sulfonohydrazonic acid",
        16,
        &[DoubleReplacement::Oxygen, DoubleReplacement::Hydrazono],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "selenonohydrazonimidothioic acid",
        34,
        &[DoubleReplacement::Hydrazono, DoubleReplacement::Imido],
        AcidReplacement::Sulfanyl,
    ),
    replacement_pattern(
        "sulfonimidic acid",
        16,
        &[DoubleReplacement::Oxygen, DoubleReplacement::Hydroxyimido],
        AcidReplacement::Hydroxy,
    ),
    replacement_pattern(
        "sulfinamide",
        16,
        &[DoubleReplacement::Oxygen],
        AcidReplacement::Hydroxyamino,
    ),
];

const fn replacement_pattern(
    suffix: &'static str,
    center: u8,
    doubles: &'static [DoubleReplacement],
    acid: AcidReplacement,
) -> ReplacementPattern {
    ReplacementPattern {
        suffix,
        center,
        doubles,
        acid,
    }
}

const fn family(
    center: u8,
    oxo_count: usize,
    suffix: &'static str,
    prefix: &'static str,
) -> Family {
    Family {
        center,
        oxo_count,
        suffix,
        prefix,
    }
}

pub(crate) fn name_p65_3_1_chalcogen_acid(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let perceived = perceive(graph)?;
    let parent = name_detached_parent(graph, perceived.parent_attachment, perceived.center)?;
    let stem = parent_stem(&parent.name, perceived.parent_locant)?;
    let suffix = if perceived.peroxy {
        peroxy_suffix(perceived.family.suffix)
    } else {
        perceived.family.suffix.into()
    };
    Ok(NamingResult {
        name: format!("{stem}{suffix}"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.1.suffix-mode".into(),
                source_section: if perceived.peroxy {
                    "P-65.3.1/P-65.3.1.2"
                } else {
                    "P-65.3.0/P-65.3.1"
                }
                .into(),
                summary: if perceived.peroxy {
                    "selected the Table 6.2 suffix family and inserted peroxo for replacement of its acid hydroxy oxygen by an O-OH group"
                } else {
                    "selected the Table 6.2 sulfur, selenium, or tellurium acid suffix from the central element and oxo count"
                }
                .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.1.parent-hydride-attachment".into(),
                source_section: "P-65.3.1/P-14".into(),
                summary: "named the directly attached parent hydride and cited the acid-group attachment locant when required".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p61.1.principal-suffix-numbering".into(),
                source_section: "P-61.1/P-14.4/P-44.1.1".into(),
                summary: "selected a parent containing the principal suffix site and assigned that suffix lower locants before substituent prefixes".into(),
            },
        ],
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p65_3_1_chalcogen_acid(name: &str) -> Result<P653ParseResult, NamingFailure> {
    for family in FAMILIES {
        for peroxy in [false, true] {
            let suffix = if peroxy {
                peroxy_suffix(family.suffix)
            } else {
                family.suffix.into()
            };
            let Some(stem) = name.strip_suffix(&suffix) else {
                continue;
            };
            let (parent_name, locant) = parse_parent_stem(stem)?;
            let parent = parse_parent_graph(&parent_name)?;
            let graph = attach_family(&parent, locant, *family, peroxy)?;
            let named = name_p65_3_1_chalcogen_acid(&graph)?;
            if named.name != name {
                return Err(unsupported(
                    "name does not use the canonical parent locant or P-65.3 suffix",
                ));
            }
            return Ok(P653ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
            });
        }
    }
    Err(unsupported("name is not a P-65.3.1 chalcogen oxoacid"))
}

pub(crate) fn name_p65_3_1_functional_replacement(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let (pattern, center, attachment, locant) = perceive_replacement(graph)?;
    let parent = name_detached_parent(graph, attachment, center)?;
    let stem = parent_stem(&parent.name, locant)?;
    let n_hydroxy = pattern.doubles.contains(&DoubleReplacement::Hydroxyimido)
        || pattern.acid == AcidReplacement::Hydroxyamino;
    Ok(NamingResult {
        name: format!(
            "{}{stem}{}",
            if n_hydroxy { "N-hydroxy" } else { "" },
            pattern.suffix
        ),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if n_hydroxy {
                "en.iupac2013.p65.3.1.5.n-hydroxy"
            } else {
                "en.iupac2013.p65.3.1.3-4.functional-replacement"
            }
            .into(),
            source_section: if n_hydroxy {
                "P-65.3.1.5/P-66.1.1.3.2"
            } else {
                "P-65.3.1.1/P-65.3.1.3/P-65.3.1.4"
            }
            .into(),
            summary: if n_hydroxy {
                "recognized hydroxy substitution on an imidic nitrogen and cited the N locant before the functional-replacement acid name"
            } else {
                "selected the chalcogen, imidic, or hydrazonic suffix from the explicit double-ligand and acid-bearing-atom topology"
            }
            .into(),
        }],
        warnings: Vec::new(),
    })
}

pub(crate) fn parse_p65_3_1_functional_replacement(
    name: &str,
) -> Result<P653ParseResult, NamingFailure> {
    // P-65.3.1.3, PDF p. 603: the braces in R-S{O/Se}H explicitly say
    // that the O/Se positions are unknown. Validate both localized exact
    // graphs, but do not choose one for the single-graph inverse API.
    if let Some(stem) = name.strip_suffix("sulfinoselenoic acid") {
        let (parent_name, locant) = parse_parent_stem(stem)?;
        let parent = parse_parent_graph(&parent_name)?;
        let exact_patterns = REPLACEMENT_PATTERNS
            .iter()
            .copied()
            .filter(|pattern| {
                matches!(
                    pattern.suffix,
                    "sulfinoselenoic O-acid" | "sulfinoselenoic Se-acid"
                )
            })
            .collect::<Vec<_>>();
        for pattern in &exact_patterns {
            let graph = attach_replacement_pattern(&parent, locant, *pattern)?;
            name_p65_3_1_functional_replacement(&graph)?;
        }
        return Err(NamingFailure::Ambiguous {
            message: format!(
                "{name:?} is the P-65.3.1.3 unknown-position name for {} exact O/Se graphs",
                exact_patterns.len()
            ),
        });
    }
    for pattern in REPLACEMENT_PATTERNS {
        let n_hydroxy = pattern.doubles.contains(&DoubleReplacement::Hydroxyimido)
            || pattern.acid == AcidReplacement::Hydroxyamino;
        let candidate = if n_hydroxy {
            name.strip_prefix("N-hydroxy")
        } else {
            Some(name)
        };
        let Some(candidate) = candidate else { continue };
        let Some(stem) = candidate.strip_suffix(pattern.suffix) else {
            continue;
        };
        let (parent_name, locant) = parse_parent_stem(stem)?;
        let parent = parse_parent_graph(&parent_name)?;
        let graph = attach_replacement_pattern(&parent, locant, *pattern)?;
        let named = name_p65_3_1_functional_replacement(&graph)?;
        if named.name != name {
            return Err(unsupported(&format!(
                "functional-replacement acid name is not canonical; graph selects `{}`",
                named.name
            )));
        }
        return Ok(P653ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    Err(unsupported(
        "name is not a supported P-65.3.1 functional-replacement acid",
    ))
}

fn perceive_replacement(
    graph: &ChemicalGraphV1,
) -> Result<(ReplacementPattern, usize, usize, Option<usize>), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for (center, atom) in indexed.atoms.iter().enumerate() {
        if !matches!(atom.atomic_number, 16 | 34 | 52) {
            continue;
        }
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|&neighbor| indexed.atoms[neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if carbon_neighbors.len() != 1 {
            continue;
        }
        let mut doubles = Vec::new();
        let mut acid = None;
        let mut valid = true;
        for &ligand in &indexed.adjacency[center] {
            if ligand == carbon_neighbors[0] {
                continue;
            }
            match indexed.bond_kind(center, ligand) {
                Some(BondKind::Double) => {
                    if let Ok(value) = perceive_double_replacement(&indexed, center, ligand) {
                        doubles.push(value);
                    } else {
                        valid = false;
                    }
                }
                Some(BondKind::Single) => {
                    acid = perceive_acid_replacement(&indexed, center, ligand).ok();
                    if acid.is_none() {
                        valid = false;
                    }
                }
                _ => valid = false,
            }
        }
        if !valid {
            continue;
        }
        doubles.sort_unstable();
        let Some(pattern) = REPLACEMENT_PATTERNS.iter().copied().find(|pattern| {
            let mut expected = pattern.doubles.to_vec();
            expected.sort_unstable();
            pattern.center == atom.atomic_number
                && expected == doubles
                && Some(pattern.acid) == acid
        }) else {
            continue;
        };
        let attachment = carbon_neighbors[0];
        let locant = attachment_locant(graph, &indexed, center, attachment)?;
        matches.push((pattern, center, attachment, locant));
    }
    if matches.len() != 1 {
        return Err(unsupported(
            "graph has no unique supported P-65.3.1 replacement centre",
        ));
    }
    Ok(matches.remove(0))
}

fn perceive_double_replacement(
    indexed: &IndexedGraph,
    center: usize,
    ligand: usize,
) -> Result<DoubleReplacement, NamingFailure> {
    match indexed.atoms[ligand].atomic_number {
        8 => Ok(DoubleReplacement::Oxygen),
        16 => Ok(DoubleReplacement::Sulfur),
        34 => Ok(DoubleReplacement::Selenium),
        52 => Ok(DoubleReplacement::Tellurium),
        7 => {
            let tail = indexed.adjacency[ligand]
                .iter()
                .copied()
                .find(|&neighbor| neighbor != center);
            match tail.map(|neighbor| indexed.atoms[neighbor].atomic_number) {
                None => Ok(DoubleReplacement::Imido),
                Some(7) => Ok(DoubleReplacement::Hydrazono),
                Some(8) => Ok(DoubleReplacement::Hydroxyimido),
                _ => Err(unsupported("unsupported substituted imidic nitrogen")),
            }
        }
        _ => Err(unsupported("unsupported double-ligand replacement")),
    }
}

fn perceive_acid_replacement(
    indexed: &IndexedGraph,
    center: usize,
    ligand: usize,
) -> Result<AcidReplacement, NamingFailure> {
    let tail = indexed.adjacency[ligand]
        .iter()
        .copied()
        .filter(|&neighbor| neighbor != center)
        .collect::<Vec<_>>();
    if indexed.atoms[ligand].atomic_number == 7
        && indexed.atoms[ligand].implicit_hydrogens == 1
        && tail.len() == 1
        && indexed.atoms[tail[0]].atomic_number == 8
        && indexed.atoms[tail[0]].implicit_hydrogens == 1
    {
        return Ok(AcidReplacement::Hydroxyamino);
    }
    // P-65.3.1.3, PDF pp. 602-603: mixed-chalcogen peroxo suffixes carry
    // a two-atom acid chain. Distinguish E-O-S-H from E-Se-S-H by the atom
    // directly bonded to the acid centre; neither may be collapsed to E-OH.
    if tail.len() == 1
        && indexed.atoms[tail[0]].atomic_number == 16
        && indexed.atoms[tail[0]].implicit_hydrogens == 1
        && indexed.adjacency[tail[0]].len() == 1
    {
        return match indexed.atoms[ligand].atomic_number {
            8 => Ok(AcidReplacement::OxySulfanyl),
            34 => Ok(AcidReplacement::Selenosulfanyl),
            _ => Err(unsupported(
                "unsupported first chalcogen in a mixed peroxo acid chain",
            )),
        };
    }
    if !tail.is_empty() || indexed.atoms[ligand].implicit_hydrogens != 1 {
        return Err(unsupported(
            "replacement acid ligand does not bear one hydrogen",
        ));
    }
    match indexed.atoms[ligand].atomic_number {
        8 => Ok(AcidReplacement::Hydroxy),
        16 => Ok(AcidReplacement::Sulfanyl),
        34 => Ok(AcidReplacement::Selenanyl),
        52 => Ok(AcidReplacement::Telluranyl),
        _ => Err(unsupported("unsupported acid-bearing replacement element")),
    }
}

fn attach_replacement_pattern(
    parent: &ChemicalGraphV1,
    locant: usize,
    pattern: ReplacementPattern,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let attachment = select_parent_attachment(&indexed, locant)?;
    let mut graph = parent.clone();
    graph.atoms[attachment].implicit_hydrogens =
        graph.atoms[attachment].implicit_hydrogens.saturating_sub(1);
    let center = push_atom(&mut graph, pattern.center, 0);
    push_bond(&mut graph, attachment, center, BondKind::Single);
    for replacement in pattern.doubles {
        let (element, hydrogens) = match replacement {
            DoubleReplacement::Oxygen => (8, 0),
            DoubleReplacement::Sulfur => (16, 0),
            DoubleReplacement::Selenium => (34, 0),
            DoubleReplacement::Tellurium => (52, 0),
            DoubleReplacement::Imido => (7, 1),
            DoubleReplacement::Hydrazono | DoubleReplacement::Hydroxyimido => (7, 0),
        };
        let ligand = push_atom(&mut graph, element, hydrogens);
        push_bond(&mut graph, center, ligand, BondKind::Double);
        match replacement {
            DoubleReplacement::Hydrazono => {
                let terminal = push_atom(&mut graph, 7, 2);
                push_bond(&mut graph, ligand, terminal, BondKind::Single);
            }
            DoubleReplacement::Hydroxyimido => {
                let oxygen = push_atom(&mut graph, 8, 1);
                push_bond(&mut graph, ligand, oxygen, BondKind::Single);
            }
            _ => {}
        }
    }
    let acid_element = match pattern.acid {
        AcidReplacement::Hydroxy => 8,
        AcidReplacement::Sulfanyl => 16,
        AcidReplacement::Selenanyl => 34,
        AcidReplacement::Telluranyl => 52,
        AcidReplacement::Hydroxyamino => 7,
        AcidReplacement::OxySulfanyl => 8,
        AcidReplacement::Selenosulfanyl => 34,
    };
    let acid_is_chain = matches!(
        pattern.acid,
        AcidReplacement::OxySulfanyl | AcidReplacement::Selenosulfanyl
    );
    let acid = push_atom(&mut graph, acid_element, u8::from(!acid_is_chain));
    push_bond(&mut graph, center, acid, BondKind::Single);
    if pattern.acid == AcidReplacement::Hydroxyamino {
        let oxygen = push_atom(&mut graph, 8, 1);
        push_bond(&mut graph, acid, oxygen, BondKind::Single);
    } else if acid_is_chain {
        let sulfur = push_atom(&mut graph, 16, 1);
        push_bond(&mut graph, acid, sulfur, BondKind::Single);
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

pub(crate) fn name_p65_3_0_simple_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for family in FAMILIES {
        if graph
            .is_isomorphic_to(&simple_prefix_graph(*family)?)
            .map_err(invalid)?
        {
            return Ok(NamingResult {
                name: family.prefix.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![RuleDecision {
                    rule_id: "en.iupac2013.p65.3.0.table-6.2-prefix".into(),
                    source_section: "P-65.3.0/P-65.3.2.1".into(),
                    summary: "selected the Table 6.2 preselected prefix from the central chalcogen and oxo count while retaining a typed attachment valence on that centre".into(),
                }],
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported("graph is not a Table 6.2 simple prefix"))
}

pub(crate) fn parse_p65_3_0_simple_prefix(name: &str) -> Result<P653ParseResult, NamingFailure> {
    let family = FAMILIES
        .iter()
        .copied()
        .find(|family| family.prefix == name)
        .ok_or_else(|| unsupported("name is not a Table 6.2 simple prefix"))?;
    let graph = simple_prefix_graph(family)?;
    let named = name_p65_3_0_simple_prefix(&graph)?;
    Ok(P653ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn simple_prefix_graph(family: Family) -> Result<ChemicalGraphV1, NamingFailure> {
    let center = AtomV1 {
        id: "e1".into(),
        atomic_number: family.center,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![center],
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "e1".into(),
            atoms: vec!["e1".into()],
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let center = 0;
    for _ in 0..family.oxo_count {
        let oxygen = push_atom(&mut graph, 8, 0);
        push_bond(&mut graph, center, oxygen, BondKind::Double);
    }
    let hydroxy = push_atom(&mut graph, 8, 1);
    push_bond(&mut graph, center, hydroxy, BondKind::Single);
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: graph.atoms[center].id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

struct Perceived {
    family: Family,
    center: usize,
    parent_attachment: usize,
    parent_locant: Option<usize>,
    peroxy: bool,
}

fn perceive(graph: &ChemicalGraphV1) -> Result<Perceived, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut matches = Vec::new();
    for (center, atom) in indexed.atoms.iter().enumerate() {
        if !matches!(atom.atomic_number, 16 | 34 | 52) {
            continue;
        }
        let carbon_neighbors = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|&neighbor| indexed.atoms[neighbor].atomic_number == 6)
            .collect::<Vec<_>>();
        if carbon_neighbors.len() != 1 {
            continue;
        }
        let oxo_count = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(center, neighbor) == Some(BondKind::Double)
            })
            .count();
        let single_oxygen = indexed.adjacency[center]
            .iter()
            .copied()
            .filter(|&neighbor| {
                indexed.atoms[neighbor].atomic_number == 8
                    && indexed.bond_kind(center, neighbor) == Some(BondKind::Single)
            })
            .collect::<Vec<_>>();
        if single_oxygen.len() != 1 {
            continue;
        }
        let acid_oxygen = single_oxygen[0];
        let oxygen_tail = indexed.adjacency[acid_oxygen]
            .iter()
            .copied()
            .filter(|&neighbor| neighbor != center)
            .collect::<Vec<_>>();
        let peroxy = match oxygen_tail.as_slice() {
            [] if indexed.atoms[acid_oxygen].implicit_hydrogens == 1 => false,
            [terminal]
                if indexed.atoms[*terminal].atomic_number == 8
                    && indexed.bond_kind(acid_oxygen, *terminal) == Some(BondKind::Single)
                    && indexed.atoms[*terminal].implicit_hydrogens == 1 =>
            {
                true
            }
            _ => continue,
        };
        let Some(family) = FAMILIES
            .iter()
            .copied()
            .find(|family| family.center == atom.atomic_number && family.oxo_count == oxo_count)
        else {
            continue;
        };
        if indexed.adjacency[center].len() != family.oxo_count + 2 {
            continue;
        }
        let parent_attachment = carbon_neighbors[0];
        let parent_locant = attachment_locant(graph, &indexed, center, parent_attachment)?;
        matches.push(Perceived {
            family,
            center,
            parent_attachment,
            parent_locant,
            peroxy,
        });
    }
    if matches.len() != 1 {
        return Err(unsupported(
            "graph does not contain exactly one supported P-65.3 acid centre",
        ));
    }
    Ok(matches.remove(0))
}

fn attachment_locant(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    center: usize,
    attachment: usize,
) -> Result<Option<usize>, NamingFailure> {
    let carbon_nodes = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbon_nodes.len() <= 1 || is_carbon_monocycle(indexed, &carbon_nodes, center) {
        return Ok(None);
    }
    if carbon_nodes.len() == 10 {
        return carbon_nodes
            .iter()
            .position(|node| *node == attachment)
            .map(|index| Some(index + 1))
            .ok_or_else(|| unsupported("naphthalene attachment atom is missing"));
    }
    // P-65.3.1 requires the suffix locant supplied by the normal parent
    // hydride numbering.  For acyclic saturated carbon parents that means
    // the complete P-44/P-45 program, including branched-chain selection;
    // a local terminal-path/minimum-locant shortcut is not equivalent.
    let parent = detached_parent_graph(graph, indexed, attachment, center)?;
    let attachment_id = indexed.atoms[attachment].id.as_str();
    if is_saturated_acyclic_carbon_parent(&parent) {
        return super::alkane::alkane_parent_with_principal_suffix(&parent, attachment_id)
            .map(|(_, locant)| Some(locant));
    }

    // P-61.1/P-14.4: the existing non-alkane path is retained only for a
    // single unbranched carbon chain, where the principal suffix determines
    // the lower of the two directional locants without a parent-path choice.
    let parent_indexed = IndexedGraph::from_chemical_graph(&parent).map_err(invalid)?;
    let carbons = parent_indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbons.iter().any(|&carbon| {
        parent_indexed.adjacency[carbon]
            .iter()
            .filter(|&&neighbor| parent_indexed.atoms[neighbor].atomic_number == 6)
            .count()
            > 2
    }) {
        return Err(unsupported(
            "branched unsaturated suffix-parent numbering requires the P-44.4 unsaturation cascade",
        ));
    }
    let attachment_in_parent = parent_indexed
        .atoms
        .iter()
        .position(|atom| atom.id == attachment_id)
        .ok_or_else(|| unsupported("acid attachment is absent from the detached parent"))?;
    let start = carbons
        .iter()
        .copied()
        .find(|&carbon| {
            parent_indexed.adjacency[carbon]
                .iter()
                .filter(|&&neighbor| parent_indexed.atoms[neighbor].atomic_number == 6)
                .count()
                <= 1
        })
        .ok_or_else(|| unsupported("acyclic parent has no terminal carbon"))?;
    let mut path = vec![start];
    let mut previous = None;
    while path.len() < carbons.len() {
        let current = *path.last().expect("path starts with one carbon");
        let next = parent_indexed.adjacency[current]
            .iter()
            .copied()
            .find(|&neighbor| {
                parent_indexed.atoms[neighbor].atomic_number == 6 && Some(neighbor) != previous
            });
        let Some(next) = next else { break };
        previous = Some(current);
        path.push(next);
    }
    let position = path
        .iter()
        .position(|node| *node == attachment_in_parent)
        .ok_or_else(|| unsupported("acid attachment is outside the carbon parent path"))?
        + 1;
    Ok(Some(position.min(path.len() + 1 - position)))
}

fn is_carbon_monocycle(indexed: &IndexedGraph, carbons: &[usize], center: usize) -> bool {
    // P-65.3.1/P-66.1.1.2: one suffix on an otherwise unsubstituted carbon
    // monocycle needs no numerical locant.  This is a topology test, not a
    // six-carbon/benzene name special case.
    carbons.len() >= 3
        && carbons.iter().all(|&carbon| {
            indexed.adjacency[carbon]
                .iter()
                .filter(|&&neighbor| {
                    neighbor != center && indexed.atoms[neighbor].atomic_number == 6
                })
                .count()
                == 2
        })
}

fn name_detached_parent(
    graph: &ChemicalGraphV1,
    attachment: usize,
    center: usize,
) -> Result<NamingResult, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let parent = detached_parent_graph(graph, &indexed, attachment, center)?;
    if let Ok(retained) = super::name_p25_fused_parent(&parent) {
        return Ok(retained);
    }
    if is_saturated_acyclic_carbon_parent(&parent) {
        let attachment_id = indexed.atoms[attachment].id.as_str();
        let (suffix_numbered_name, _) =
            super::alkane::alkane_parent_with_principal_suffix(&parent, attachment_id)?;
        let mut named = super::name_hydrocarbon(&parent)?;
        named.name = suffix_numbered_name;
        named.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p61.1.principal-suffix-numbering".into(),
            source_section: "P-61.1/P-14.4/P-44.1.1".into(),
            summary: "oriented the selected acyclic parent chain by the principal suffix locant before substituent-prefix locants".into(),
        });
        return Ok(named);
    }
    super::name_hydrocarbon(&parent)
}

fn is_saturated_acyclic_carbon_parent(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().all(|atom| atom.atomic_number == 6)
        && graph.bonds.iter().all(|bond| bond.kind == BondKind::Single)
        && graph.bonds.len() + 1 == graph.atoms.len()
}

// P-65.3.1: isolate the directly attached parent hydride without changing
// its atom identities, so both name generation and suffix-locant selection
// operate on the same parent graph.
fn detached_parent_graph(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attachment: usize,
    center: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let remove = connected_without_parent(indexed, center, attachment);
    let attachment_id = indexed.atoms[attachment].id.clone();
    let remove_ids = remove
        .iter()
        .map(|&index| indexed.atoms[index].id.clone())
        .collect::<Vec<_>>();
    let mut parent = graph.clone();
    parent
        .bonds
        .retain(|bond| !bond.atoms.iter().any(|atom| remove_ids.contains(atom)));
    parent
        .atoms
        .retain(|atom| !remove_ids.iter().any(|removed| removed == &atom.id));
    for component in &mut parent.components {
        component
            .atoms
            .retain(|atom| !remove_ids.iter().any(|removed| removed == atom));
    }
    if let Some(atom) = parent
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment_id)
    {
        atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(1);
    }
    parent.validate().map_err(invalid)?;
    Ok(parent)
}

fn connected_without_parent(
    indexed: &IndexedGraph,
    center: usize,
    parent_attachment: usize,
) -> Vec<usize> {
    let mut seen = vec![false; indexed.atoms.len()];
    let mut stack = vec![center];
    seen[parent_attachment] = true;
    let mut output = Vec::new();
    while let Some(node) = stack.pop() {
        if seen[node] {
            continue;
        }
        seen[node] = true;
        output.push(node);
        for &neighbor in &indexed.adjacency[node] {
            if !seen[neighbor] {
                stack.push(neighbor);
            }
        }
    }
    output
}

fn parent_stem(parent: &str, locant: Option<usize>) -> Result<String, NamingFailure> {
    if let Some(locant) = locant
        && parent != "methane"
        && parent != "ethane"
    {
        return Ok(format!("{parent}-{locant}-"));
    }
    Ok(parent.into())
}

fn parse_parent_stem(stem: &str) -> Result<(String, usize), NamingFailure> {
    if let Some(without_dash) = stem.strip_suffix('-')
        && let Some(split) = without_dash.rfind('-')
        && let Ok(locant) = without_dash[split + 1..].parse::<usize>()
    {
        return Ok((without_dash[..split].into(), locant));
    }
    Ok((stem.into(), 1))
}

fn attach_family(
    parent: &ChemicalGraphV1,
    locant: usize,
    family: Family,
    peroxy: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let attachment = select_parent_attachment(&indexed, locant)?;
    let mut graph = parent.clone();
    if let Some(atom) = graph.atoms.get_mut(attachment) {
        atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_sub(1);
    }
    let center = push_atom(&mut graph, family.center, 0);
    push_bond(&mut graph, attachment, center, BondKind::Single);
    for _ in 0..family.oxo_count {
        let oxygen = push_atom(&mut graph, 8, 0);
        push_bond(&mut graph, center, oxygen, BondKind::Double);
    }
    let acid_oxygen = push_atom(&mut graph, 8, u8::from(!peroxy));
    push_bond(&mut graph, center, acid_oxygen, BondKind::Single);
    if peroxy {
        let terminal = push_atom(&mut graph, 8, 1);
        push_bond(&mut graph, acid_oxygen, terminal, BondKind::Single);
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn select_parent_attachment(indexed: &IndexedGraph, locant: usize) -> Result<usize, NamingFailure> {
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if is_carbon_monocycle(indexed, &carbons, usize::MAX) {
        return Ok(carbons[0]);
    }
    if carbons.len() == 10 {
        return carbons
            .get(locant.saturating_sub(1))
            .copied()
            .ok_or_else(|| unsupported("naphthalene attachment locant is outside the parent"));
    }
    // P-61.1/P-14.4: `parse_hydrocarbon_parent_before_suffix` constructs the
    // written principal chain first, so its first carbon atoms retain the
    // parent locants even when that direction is noncanonical in isolation.
    carbons
        .get(locant.saturating_sub(1))
        .copied()
        .ok_or_else(|| unsupported("acid-group locant is outside the written parent chain"))
}

fn parse_parent_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    match super::parser::parse_hydrocarbon_parent_before_suffix(name) {
        Ok(graph) => Ok(graph),
        Err(error) => {
            // P-65.3.1/P-66.1.1.2: a chalcogen suffix may be assigned to any
            // position of a parent hydride, including cyclic parents.  The
            // suffix-oriented acyclic parser deliberately does not own those
            // grammars, so continue through the ordinary hydrocarbon parser
            // before consulting retained fused-parent names.
            if let Ok(parsed) = super::parse_hydrocarbon_name(name) {
                return Ok(parsed.graph);
            }
            if name == "naphthalene" {
                return Ok(super::parse_p25_fused_parent(name)?.graph);
            }
            Err(error)
        }
    }
}

fn push_atom(graph: &mut ChemicalGraphV1, atomic_number: u8, hydrogens: u8) -> usize {
    let index = graph.atoms.len();
    let id = format!("p653-a{}", index + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    graph.components[0].atoms.push(id);
    index
}

fn push_bond(graph: &mut ChemicalGraphV1, left: usize, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("p653-b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[left].id.clone(), graph.atoms[right].id.clone()],
        kind,
        dative_direction: None,
    });
}

fn peroxy_suffix(suffix: &str) -> String {
    format!(
        "{}operoxoic acid",
        suffix.strip_suffix("ic acid").unwrap_or(suffix)
    )
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.3 sulfur, selenium, and tellurium acids".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_6_2_suffix_and_peroxy_examples_are_bidirectional() {
        for name in [
            "benzenesulfonic acid",
            "butane-2-sulfinic acid",
            "methanesulfonoperoxoic acid",
            "benzenetellurinoperoxoic acid",
        ] {
            let parsed = parse_p65_3_1_chalcogen_acid(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p65_3_1_chalcogen_acid(&parsed.graph).unwrap().name,
                name
            );
        }
        for name in [
            "sulfo",
            "sulfino",
            "selenono",
            "selenino",
            "tellurono",
            "tellurino",
        ] {
            let parsed = parse_p65_3_0_simple_prefix(name).unwrap();
            assert_eq!(
                name_p65_3_0_simple_prefix(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p65313_to_p65315_replacement_suffixes_are_bidirectional() {
        for name in [
            "ethanesulfonothioic O-acid",
            "ethaneseleninothioic O-acid",
            "ethanesulfonodiimidic acid",
            "methanesulfinimidic acid",
            "benzeneselenonodiimidic acid",
            "benzenesulfonohydrazonic acid",
            "naphthalene-2-selenonohydrazonimidothioic acid",
            "N-hydroxymethanesulfonimidic acid",
            "N-hydroxypropane-1-sulfinamide",
        ] {
            let parsed = parse_p65_3_1_functional_replacement(name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(
                name_p65_3_1_functional_replacement(&parsed.graph)
                    .unwrap()
                    .name,
                name
            );
        }
    }
}
