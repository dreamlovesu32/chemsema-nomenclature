use std::collections::HashMap;

use crate::english::{
    name_hydrocarbon, name_oxygen_compound, name_p61_prefix_compound, name_p62_amine,
    parse_hydrocarbon_name, parse_oxygen_name, parse_p61_prefix_name, parse_p62_amine,
};
use crate::graph::{
    BondKind, ChemicalGraphV1, DoubleBondRelationV1, StereoElementV1, StereoReferenceV1,
    TetrahedralParityV1,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StereochemicalNameParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum StereoDescriptor {
    Tetrahedral {
        locant: usize,
        descriptor: RsDescriptor,
    },
    DoubleBond {
        locant: Option<usize>,
        descriptor: EzDescriptor,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum RsDescriptor {
    R,
    S,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EzDescriptor {
    E,
    Z,
}

pub fn name_stereochemical_compound(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.stereo.is_empty() {
        return Err(unsupported("graph carries no stereochemical elements"));
    }
    let mut base_graph = graph.clone();
    base_graph.stereo.clear();
    let base = name_base_graph(&base_graph)?;
    let descriptors = descriptors_from_graph(graph)?;
    let prefix = render_descriptor_list(&descriptors);
    let mut decisions = base.decisions;
    decisions.insert(
        0,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.3".into(),
            source_section: "P-91.3".into(),
            summary: "constructed stereochemical descriptors from ChemicalGraphV1 stereo elements"
                .into(),
        },
    );
    Ok(NamingResult {
        name: format!("{prefix}{}", base.name),
        language: NamingLanguage::English,
        kind: base.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

pub fn parse_stereochemical_name(
    name: &str,
) -> Result<StereochemicalNameParseResult, NamingFailure> {
    let (descriptors, base_name) = parse_descriptor_prefix(name)?;
    let mut parsed = parse_base_name(base_name)?;
    for descriptor in &descriptors {
        apply_descriptor(&mut parsed.graph, descriptor)?;
    }
    let canonical_descriptors = descriptors_from_graph(&parsed.graph)?;
    parsed.canonical_name = format!(
        "{}{}",
        render_descriptor_list(&canonical_descriptors),
        parsed.canonical_name
    );
    parsed.decisions.insert(
        0,
        RuleDecision {
            rule_id: "en.iupac2013.p-91.3".into(),
            source_section: "P-91.3".into(),
            summary: "parsed stereochemical descriptors into ChemicalGraphV1 stereo elements"
                .into(),
        },
    );
    Ok(parsed)
}

fn name_base_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_oxygen_compound(graph)
        .or_else(|_| name_hydrocarbon(graph))
        .or_else(|_| name_p61_prefix_compound(graph))
        .or_else(|_| name_p62_amine(graph))
}

fn parse_base_name(base_name: &str) -> Result<StereochemicalNameParseResult, NamingFailure> {
    if let Ok(result) = parse_oxygen_name(base_name) {
        let kind = name_oxygen_compound(&result.graph)
            .map(|named| named.kind)
            .unwrap_or(NameKind::Preferred);
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_hydrocarbon_name(base_name) {
        let kind = if result.canonical_name == "benzene" {
            NameKind::Retained
        } else {
            NameKind::Preferred
        };
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_p61_prefix_name(base_name) {
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_p62_amine(base_name) {
        return Ok(StereochemicalNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    Err(unsupported(
        "base name is outside the current stereochemical host grammar",
    ))
}

fn parse_descriptor_prefix(name: &str) -> Result<(Vec<StereoDescriptor>, &str), NamingFailure> {
    if !name.starts_with('(') {
        return Err(invalid("stereochemical descriptor must start with '('"));
    }
    let close = name
        .find(")-")
        .ok_or_else(|| invalid("stereochemical descriptor must be followed by '-'"))?;
    let body = &name[1..close];
    let base = &name[(close + 2)..];
    if body.is_empty() || base.is_empty() {
        return Err(invalid("stereochemical descriptor or base name is empty"));
    }
    let descriptors = body
        .split(',')
        .map(parse_descriptor_item)
        .collect::<Result<Vec<_>, _>>()?;
    Ok((descriptors, base))
}

fn parse_descriptor_item(item: &str) -> Result<StereoDescriptor, NamingFailure> {
    let Some(last) = item.chars().last() else {
        return Err(invalid("empty stereochemical descriptor"));
    };
    let head = &item[..item.len() - last.len_utf8()];
    match last {
        'R' | 'S' => {
            let locant = head
                .parse::<usize>()
                .map_err(|_| invalid("R/S descriptor requires a numeric center locant"))?;
            if locant == 0 {
                return Err(invalid("stereochemical locants are one-based"));
            }
            Ok(StereoDescriptor::Tetrahedral {
                locant,
                descriptor: if last == 'R' {
                    RsDescriptor::R
                } else {
                    RsDescriptor::S
                },
            })
        }
        'E' | 'Z' => {
            let locant = if head.is_empty() {
                None
            } else {
                Some(
                    head.parse::<usize>()
                        .map_err(|_| invalid("E/Z descriptor locant must be numeric"))?,
                )
            };
            Ok(StereoDescriptor::DoubleBond {
                locant,
                descriptor: if last == 'E' {
                    EzDescriptor::E
                } else {
                    EzDescriptor::Z
                },
            })
        }
        _ => Err(invalid("unsupported stereochemical descriptor")),
    }
}

fn apply_descriptor(
    graph: &mut ChemicalGraphV1,
    descriptor: &StereoDescriptor,
) -> Result<(), NamingFailure> {
    match descriptor {
        StereoDescriptor::Tetrahedral { locant, descriptor } => {
            let center = atom_id_for_carbon_locant(graph, *locant)
                .ok_or_else(|| invalid("R/S center locant is outside the carbon skeleton"))?;
            let references = tetrahedral_references(graph, &center)?;
            graph.stereo.push(StereoElementV1::Tetrahedral {
                id: format!("stereo-{locant}-{}", descriptor.render()),
                center,
                references,
                parity: match descriptor {
                    RsDescriptor::R => TetrahedralParityV1::Clockwise,
                    RsDescriptor::S => TetrahedralParityV1::Anticlockwise,
                },
            });
        }
        StereoDescriptor::DoubleBond { locant, descriptor } => {
            let (bond, left_reference, right_reference) = double_bond_for_locant(graph, *locant)?;
            graph.stereo.push(StereoElementV1::DoubleBond {
                id: format!("stereo-{}-{}", locant.unwrap_or(0), descriptor.render()),
                bond,
                left_reference,
                right_reference,
                relation: match descriptor {
                    EzDescriptor::E => DoubleBondRelationV1::Opposite,
                    EzDescriptor::Z => DoubleBondRelationV1::Together,
                },
            });
        }
    }
    Ok(())
}

fn descriptors_from_graph(graph: &ChemicalGraphV1) -> Result<Vec<StereoDescriptor>, NamingFailure> {
    let carbon_locants = carbon_locant_map(graph);
    let carbon_double_bond_count = graph
        .bonds
        .iter()
        .filter(|bond| {
            bond.kind == BondKind::Double
                && carbon_locants.contains_key(bond.atoms[0].as_str())
                && carbon_locants.contains_key(bond.atoms[1].as_str())
        })
        .count();
    let bond_by_id = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut descriptors = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral { center, parity, .. } => {
                let locant = carbon_locants
                    .get(center.as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("R/S descriptor currently requires a carbon center")
                    })?;
                descriptors.push(StereoDescriptor::Tetrahedral {
                    locant,
                    descriptor: match parity {
                        TetrahedralParityV1::Clockwise => RsDescriptor::R,
                        TetrahedralParityV1::Anticlockwise => RsDescriptor::S,
                    },
                });
            }
            StereoElementV1::DoubleBond { bond, relation, .. } => {
                let bond = bond_by_id
                    .get(bond.as_str())
                    .ok_or_else(|| invalid("double-bond stereo references a missing bond"))?;
                let left = carbon_locants
                    .get(bond.atoms[0].as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("E/Z descriptor currently requires a carbon double bond")
                    })?;
                let right = carbon_locants
                    .get(bond.atoms[1].as_str())
                    .copied()
                    .ok_or_else(|| {
                        unsupported("E/Z descriptor currently requires a carbon double bond")
                    })?;
                descriptors.push(StereoDescriptor::DoubleBond {
                    locant: (carbon_double_bond_count > 1).then_some(left.min(right)),
                    descriptor: match relation {
                        DoubleBondRelationV1::Opposite => EzDescriptor::E,
                        DoubleBondRelationV1::Together => EzDescriptor::Z,
                    },
                });
            }
            StereoElementV1::EnhancedGroup { .. } => {
                return Err(unsupported(
                    "enhanced stereo groups are not yet rendered by the P-9 public engine",
                ));
            }
        }
    }
    descriptors.sort_by_key(|descriptor| match descriptor {
        StereoDescriptor::Tetrahedral { locant, descriptor } => (0, *locant, *descriptor as u8),
        StereoDescriptor::DoubleBond { locant, descriptor } => {
            (1, locant.unwrap_or(usize::MAX), *descriptor as u8)
        }
    });
    Ok(descriptors)
}

fn render_descriptor_list(descriptors: &[StereoDescriptor]) -> String {
    let body = descriptors
        .iter()
        .map(StereoDescriptor::render)
        .collect::<Vec<_>>()
        .join(",");
    format!("({body})-")
}

impl StereoDescriptor {
    fn render(&self) -> String {
        match self {
            StereoDescriptor::Tetrahedral { locant, descriptor } => {
                format!("{locant}{}", descriptor.render())
            }
            StereoDescriptor::DoubleBond {
                locant: Some(locant),
                descriptor,
            } => {
                format!("{locant}{}", descriptor.render())
            }
            StereoDescriptor::DoubleBond {
                locant: None,
                descriptor,
            } => descriptor.render().into(),
        }
    }
}

impl RsDescriptor {
    fn render(self) -> &'static str {
        match self {
            RsDescriptor::R => "R",
            RsDescriptor::S => "S",
        }
    }
}

impl EzDescriptor {
    fn render(self) -> &'static str {
        match self {
            EzDescriptor::E => "E",
            EzDescriptor::Z => "Z",
        }
    }
}

fn tetrahedral_references(
    graph: &ChemicalGraphV1,
    center: &str,
) -> Result<[StereoReferenceV1; 4], NamingFailure> {
    if graph.bonds.iter().any(|bond| {
        bond.atoms.iter().any(|atom| atom == center)
            && !matches!(bond.kind, BondKind::Single | BondKind::Dative)
    }) {
        return Err(unsupported(
            "R/S descriptor currently requires a saturated tetrahedral center",
        ));
    }
    let mut neighbors = neighbor_ids(graph, center)?;
    neighbors.sort();
    let mut references = neighbors
        .into_iter()
        .map(StereoReferenceV1::Atom)
        .collect::<Vec<_>>();
    let center_atom = graph
        .atoms
        .iter()
        .find(|atom| atom.id == center)
        .ok_or_else(|| invalid("missing tetrahedral center atom"))?;
    while references.len() < 4 && center_atom.implicit_hydrogens > 0 {
        references.push(StereoReferenceV1::ImplicitHydrogen);
    }
    if references.len() != 4 {
        return Err(unsupported(
            "R/S descriptor currently requires four explicit or implicit references",
        ));
    }
    Ok([
        references[0].clone(),
        references[1].clone(),
        references[2].clone(),
        references[3].clone(),
    ])
}

fn double_bond_for_locant(
    graph: &ChemicalGraphV1,
    locant: Option<usize>,
) -> Result<(String, String, String), NamingFailure> {
    let carbon_locants = carbon_locant_map(graph);
    let mut candidates = Vec::new();
    for bond in &graph.bonds {
        if bond.kind != BondKind::Double {
            continue;
        }
        let Some(left_locant) = carbon_locants.get(bond.atoms[0].as_str()).copied() else {
            continue;
        };
        let Some(right_locant) = carbon_locants.get(bond.atoms[1].as_str()).copied() else {
            continue;
        };
        let bond_locant = left_locant.min(right_locant);
        if locant.is_some_and(|requested| requested != bond_locant) {
            continue;
        }
        let left_ref = first_non_double_neighbor(graph, &bond.atoms[0], &bond.atoms[1])?;
        let right_ref = first_non_double_neighbor(graph, &bond.atoms[1], &bond.atoms[0])?;
        candidates.push((bond.id.clone(), left_ref, right_ref));
    }
    if candidates.len() != 1 {
        return Err(unsupported(
            "E/Z descriptor must identify exactly one supported carbon double bond",
        ));
    }
    Ok(candidates.remove(0))
}

fn first_non_double_neighbor(
    graph: &ChemicalGraphV1,
    atom: &str,
    excluded: &str,
) -> Result<String, NamingFailure> {
    let mut neighbors = neighbor_ids(graph, atom)?
        .into_iter()
        .filter(|neighbor| neighbor != excluded)
        .collect::<Vec<_>>();
    neighbors.sort();
    neighbors.into_iter().next().ok_or_else(|| {
        unsupported("E/Z descriptor currently requires explicit double-bond substituents")
    })
}

fn neighbor_ids(graph: &ChemicalGraphV1, atom: &str) -> Result<Vec<String>, NamingFailure> {
    let mut output = Vec::new();
    for bond in &graph.bonds {
        if bond.atoms[0] == atom {
            output.push(bond.atoms[1].clone());
        } else if bond.atoms[1] == atom {
            output.push(bond.atoms[0].clone());
        }
    }
    Ok(output)
}

fn atom_id_for_carbon_locant(graph: &ChemicalGraphV1, locant: usize) -> Option<String> {
    carbon_locant_map(graph)
        .into_iter()
        .find_map(|(atom, value)| (value == locant).then_some(atom.to_owned()))
}

fn carbon_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    let carbon_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbon_indices.is_empty() {
        return HashMap::new();
    }
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut carbon_adjacency = HashMap::<usize, Vec<usize>>::new();
    let mut hetero_neighbor_counts = HashMap::<usize, usize>::new();
    for &index in &carbon_indices {
        carbon_adjacency.insert(index, Vec::new());
        hetero_neighbor_counts.insert(index, 0);
    }
    for bond in &graph.bonds {
        let Some(&left) = by_id.get(bond.atoms[0].as_str()) else {
            continue;
        };
        let Some(&right) = by_id.get(bond.atoms[1].as_str()) else {
            continue;
        };
        let left_c = graph.atoms[left].atomic_number == 6;
        let right_c = graph.atoms[right].atomic_number == 6;
        match (left_c, right_c) {
            (true, true) => {
                carbon_adjacency.get_mut(&left).unwrap().push(right);
                carbon_adjacency.get_mut(&right).unwrap().push(left);
            }
            (true, false) => *hetero_neighbor_counts.get_mut(&left).unwrap() += 1,
            (false, true) => *hetero_neighbor_counts.get_mut(&right).unwrap() += 1,
            (false, false) => {}
        }
    }
    if carbon_indices.len() == 1 {
        return HashMap::from([(graph.atoms[carbon_indices[0]].id.as_str(), 1)]);
    }
    if carbon_indices
        .iter()
        .any(|index| carbon_adjacency[index].len() > 2)
    {
        return atom_id_locant_map(graph);
    }
    let endpoints = carbon_indices
        .iter()
        .copied()
        .filter(|index| carbon_adjacency[index].len() <= 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return atom_id_locant_map(graph);
    }
    let left = carbon_path_from(&carbon_adjacency, endpoints[0], carbon_indices.len());
    let right = carbon_path_from(&carbon_adjacency, endpoints[1], carbon_indices.len());
    let order = if path_score(graph, &hetero_neighbor_counts, &left)
        <= path_score(graph, &hetero_neighbor_counts, &right)
    {
        left
    } else {
        right
    };
    order
        .into_iter()
        .enumerate()
        .map(|(index, atom_index)| (graph.atoms[atom_index].id.as_str(), index + 1))
        .collect()
}

fn atom_id_locant_map(graph: &ChemicalGraphV1) -> HashMap<&str, usize> {
    graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            if atom.atomic_number != 6 {
                return None;
            }
            let locant = atom
                .id
                .strip_prefix('a')
                .and_then(|tail| tail.parse::<usize>().ok())
                .unwrap_or(index + 1);
            Some((atom.id.as_str(), locant))
        })
        .collect()
}

fn carbon_path_from(
    adjacency: &HashMap<usize, Vec<usize>>,
    start: usize,
    expected_len: usize,
) -> Vec<usize> {
    let mut path = Vec::with_capacity(expected_len);
    let mut previous = None;
    let mut current = start;
    loop {
        path.push(current);
        let next = adjacency[&current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    path
}

fn path_score(
    graph: &ChemicalGraphV1,
    hetero_neighbor_counts: &HashMap<usize, usize>,
    path: &[usize],
) -> (Vec<usize>, Vec<usize>, Vec<(usize, u8)>) {
    let mut hetero_locants = Vec::new();
    let mut double_locants = Vec::new();
    let mut path_locants = HashMap::new();
    for (index, atom_index) in path.iter().copied().enumerate() {
        let locant = index + 1;
        path_locants.insert(graph.atoms[atom_index].id.as_str(), locant);
        for _ in 0..hetero_neighbor_counts[&atom_index] {
            hetero_locants.push(locant);
        }
        for bond in &graph.bonds {
            if bond.kind != BondKind::Double {
                continue;
            }
            if bond
                .atoms
                .iter()
                .any(|id| id == &graph.atoms[atom_index].id)
            {
                double_locants.push(locant);
            }
        }
    }
    double_locants.sort_unstable();
    double_locants.dedup();
    let bond_by_id = graph
        .bonds
        .iter()
        .map(|bond| (bond.id.as_str(), bond))
        .collect::<HashMap<_, _>>();
    let mut stereo_locants = Vec::new();
    for stereo in &graph.stereo {
        match stereo {
            StereoElementV1::Tetrahedral { center, parity, .. } => {
                if let Some(locant) = path_locants.get(center.as_str()).copied() {
                    let rank = match parity {
                        TetrahedralParityV1::Clockwise => 0,
                        TetrahedralParityV1::Anticlockwise => 1,
                    };
                    stereo_locants.push((locant, rank));
                }
            }
            StereoElementV1::DoubleBond { bond, relation, .. } => {
                let Some(bond) = bond_by_id.get(bond.as_str()) else {
                    continue;
                };
                let Some(left) = path_locants.get(bond.atoms[0].as_str()).copied() else {
                    continue;
                };
                let Some(right) = path_locants.get(bond.atoms[1].as_str()).copied() else {
                    continue;
                };
                let rank = match relation {
                    DoubleBondRelationV1::Together => 0,
                    DoubleBondRelationV1::Opposite => 1,
                };
                stereo_locants.push((left.min(right), rank));
            }
            StereoElementV1::EnhancedGroup { .. } => {}
        }
    }
    stereo_locants.sort_unstable();
    if hetero_locants.is_empty() {
        (double_locants.clone(), double_locants, stereo_locants)
    } else {
        (hetero_locants, double_locants, stereo_locants)
    }
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-9 stereochemistry nomenclature".into(),
    }
}
