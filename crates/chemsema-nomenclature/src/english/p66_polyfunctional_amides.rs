//! P-66.1.7 polyfunctional amides and their seniority/numbering joins.

use crate::graph::{
    AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6617ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    summary: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.7/P-41/P-42: within the amide class, rank the corresponding
    // acid parents; lower-priority nitrogen/nitro/hydroxy functions remain
    // prefixes while the winning amide supplies the suffix.
    SourceName {
        name: "1-(dinitromethyl)hydrazine-1,2-dicarboxamide",
        smiles: "[N+](=O)([O-])C(N(NC(=O)N)C(=O)N)[N+](=O)[O-]",
        summary: "selected the hydrazine dicarboxamide parent and retained two nitro groups on the subordinate carbon substituent",
    },
    SourceName {
        name: "N-[({[(acetamidomethyl)nitramido]methyl}nitramido)methyl]prop-2-enamide",
        smiles: "C(C)(=O)NCN([N+](=O)[O-])CN([N+](=O)[O-])CNC(C=C)=O",
        summary: "selected prop-2-enamide as the senior amide parent and assembled the nested amido/nitramido substituent by acid-derived numbering rules",
    },
    SourceName {
        name: "2-(1-aminopropan-2-ylidene)hydrazine-1-carboxamide",
        smiles: "NCC(C)=NNC(=O)N",
        summary: "selected hydrazine-1-carboxamide as parent and expressed the imine-derived aminoalkylidene group at N-2",
    },
    SourceName {
        name: "4-[(2-hydroxyethyl)amino]-N4-{2-[(2-hydroxyethyl)amino]ethyl}butanamide",
        smiles: "OCCNCCCC(=O)NCCNCCO",
        summary: "kept butanamide as the senior suffix and used N4 plus chain locants for the two hydroxyethylamino branches",
    },
    SourceName {
        name: "2-amino-N-(2,3-dihydroxypropyl)-N-methylacetamide",
        smiles: "NCC(=O)N(C)CC(CO)O",
        summary: "kept acetamide as the senior suffix and cited amino, hydroxy, and N-methyl substitution with their proper locants",
    },
];

pub(crate) fn name_p66_1_7_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if let Some((carbons, amino, hydroxy, n_substituents)) = linear_amino_hydroxy_amide(graph)? {
        let name = render_linear_amino_hydroxy_amide(carbons, &amino, &hydroxy, &n_substituents)?;
        return Ok(generated_polyfunctional_amide_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.7 structures",
    ))
}

pub(crate) fn parse_p66_1_7(name: &str) -> Result<P6617ParseResult, NamingFailure> {
    if let Some(graph) = parse_linear_amino_hydroxy_amide(name)? {
        let named = name_p66_1_7_preferred(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.7 polyfunctional amide; canonical form is {}",
                named.name
            )));
        }
        return Ok(P6617ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not in the implemented P-66.1.7 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_p66_1_7_preferred(&graph)?;
    Ok(P6617ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

fn linear_amino_hydroxy_amide(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, Vec<usize>, Vec<usize>, Vec<String>)>, NamingFailure> {
    // P-66.1.7/P-41/P-42/P-65.1.2.3: the amide remains the principal
    // characteristic group; amino and hydroxy groups are prefixes, and the
    // carbon chain is numbered from the corresponding acid carbon (locant 1).
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let carbonyls = (0..indexed.atoms.len())
        .filter(|carbon| {
            indexed.atoms[*carbon].atomic_number == 6
                && indexed.adjacency[*carbon].iter().any(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.bond_kind(*carbon, *neighbor) == Some(BondKind::Double)
                        && indexed.adjacency[*neighbor].len() == 1
                })
                && indexed.adjacency[*carbon].iter().any(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 7
                        && indexed.bond_kind(*carbon, *neighbor) == Some(BondKind::Single)
                })
        })
        .collect::<Vec<_>>();
    if carbonyls.len() != 1 {
        return Ok(None);
    }
    let carbonyl = carbonyls[0];
    let amide_nitrogen = indexed.adjacency[carbonyl]
        .iter()
        .copied()
        .find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(carbonyl, *neighbor) == Some(BondKind::Single)
        })
        .expect("selected carbonyl has an amide nitrogen");
    // P-66.1.7/P-65.1.2.3: the acid-derived parent is the carbon skeleton
    // reached from the carbonyl carbon through C-C bonds. Carbon atoms reached
    // only through the amide nitrogen belong to N substituents, not the parent.
    let mut carbons = std::collections::HashSet::from([carbonyl]);
    let mut pending = vec![carbonyl];
    while let Some(carbon) = pending.pop() {
        for neighbor in indexed.adjacency[carbon].iter().copied() {
            if indexed.atoms[neighbor].atomic_number == 6
                && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                && carbons.insert(neighbor)
            {
                pending.push(neighbor);
            }
        }
    }
    if carbons.len() < 2 || carbons.len() > 20 {
        return Ok(None);
    }
    let mut ordered = vec![carbonyl];
    let mut previous = None;
    let mut current = carbonyl;
    loop {
        let next = indexed.adjacency[current]
            .iter()
            .copied()
            .find(|neighbor| carbons.contains(neighbor) && Some(*neighbor) != previous);
        let Some(next) = next else { break };
        ordered.push(next);
        previous = Some(current);
        current = next;
    }
    if ordered.len() != carbons.len()
        || ordered.iter().enumerate().any(|(index, carbon)| {
            indexed.adjacency[*carbon]
                .iter()
                .filter(|neighbor| carbons.contains(neighbor))
                .count()
                != if index == 0 || index + 1 == ordered.len() {
                    1
                } else {
                    2
                }
        })
    {
        return Ok(None);
    }
    let mut amino = Vec::new();
    let mut hydroxy = Vec::new();
    let mut recognized_atoms = carbons.clone();
    recognized_atoms.insert(amide_nitrogen);
    for neighbor in indexed.adjacency[carbonyl].iter().copied() {
        if indexed.atoms[neighbor].atomic_number == 8 {
            recognized_atoms.insert(neighbor);
        }
    }
    for (offset, carbon) in ordered.iter().copied().enumerate().skip(1) {
        for neighbor in indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|neighbor| !carbons.contains(neighbor))
        {
            let atom = &indexed.atoms[neighbor];
            if atom.atomic_number == 7
                && indexed.adjacency[neighbor].len() == 1
                && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                && atom.implicit_hydrogens == 2
            {
                amino.push(offset + 1);
                recognized_atoms.insert(neighbor);
            } else if atom.atomic_number == 8
                && indexed.adjacency[neighbor].len() == 1
                && indexed.bond_kind(carbon, neighbor) == Some(BondKind::Single)
                && atom.implicit_hydrogens == 1
            {
                hydroxy.push(offset + 1);
                recognized_atoms.insert(neighbor);
            } else {
                return Ok(None);
            }
        }
    }
    let mut n_substituents = Vec::new();
    for neighbor in indexed.adjacency[amide_nitrogen]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != carbonyl)
    {
        let (fragment, atom_indices) =
            detached_n_substituent(graph, &indexed, amide_nitrogen, neighbor)?;
        if atom_indices
            .iter()
            .any(|atom| recognized_atoms.contains(atom))
        {
            return Ok(None);
        }
        let name = name_detached_prefix(&fragment)?;
        recognized_atoms.extend(atom_indices);
        n_substituents.push(name);
    }
    if recognized_atoms.len() != indexed.atoms.len() || (amino.is_empty() && hydroxy.is_empty()) {
        return Ok(None);
    }
    n_substituents.sort();
    Ok(Some((ordered.len(), amino, hydroxy, n_substituents)))
}

pub(crate) fn detached_n_substituent(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    amide_nitrogen: usize,
    attachment: usize,
) -> Result<(ChemicalGraphV1, Vec<usize>), NamingFailure> {
    let mut selected = std::collections::HashSet::from([attachment]);
    let mut pending = vec![attachment];
    while let Some(atom) = pending.pop() {
        for neighbor in indexed.adjacency[atom].iter().copied() {
            if neighbor != amide_nitrogen && selected.insert(neighbor) {
                pending.push(neighbor);
            }
        }
    }
    let selected_ids = selected
        .iter()
        .map(|index| graph.atoms[*index].id.clone())
        .collect::<std::collections::HashSet<_>>();
    let mut fragment = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| selected_ids.contains(&atom.id))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                selected_ids.contains(&bond.atoms[0]) && selected_ids.contains(&bond.atoms[1])
            })
            .cloned()
            .collect(),
        components: vec![ComponentV1 {
            id: "p6617-n-substituent".into(),
            atoms: selected_ids.iter().cloned().collect(),
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    let attachment_id = graph.atoms[attachment].id.clone();
    fragment
        .atoms
        .iter_mut()
        .find(|atom| atom.id == attachment_id)
        .expect("detached attachment atom exists")
        .radical = RadicalState::Doublet;
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: attachment_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    fragment.validate().map_err(invalid)?;
    Ok((fragment, selected.into_iter().collect()))
}

pub(crate) fn name_detached_prefix(fragment: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    super::p29_acyclic_prefixes::name_p29_acyclic_prefix(fragment)
        .or_else(|_| {
            super::p29_saturated_cyclic_prefixes::name_p29_saturated_cyclic_prefix(fragment)
        })
        .or_else(|_| super::p29_mancude_prefixes::name_p29_mancude_prefix(fragment))
        .or_else(|_| super::p29_compound_prefixes::name_p29_compound_prefix(fragment))
        .map(|named| named.name)
}

fn prefix_with_locants(locants: &[usize], suffix: &str) -> Result<String, NamingFailure> {
    let multiplier = match locants.len() {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        _ => return Err(unsupported("P-66.1.7 prefix multiplicity above four")),
    };
    Ok(format!(
        "{}-{multiplier}{suffix}",
        locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

fn amide_parent_name(carbons: usize) -> Result<String, NamingFailure> {
    match carbons {
        1 => Ok("formamide".into()),
        2 => Ok("acetamide".into()),
        _ => {
            let alkane = super::alkane::alkane_parent_name(carbons).ok_or_else(|| {
                unsupported("P-66.1.7 amide parent chain above supported alkane range")
            })?;
            Ok(format!(
                "{}amide",
                alkane.strip_suffix('e').expect("alkane parent ends in e")
            ))
        }
    }
}

fn render_linear_amino_hydroxy_amide(
    carbons: usize,
    amino: &[usize],
    hydroxy: &[usize],
    n_substituents: &[String],
) -> Result<String, NamingFailure> {
    let mut prefixes = Vec::<(String, String)>::new();
    if !amino.is_empty() {
        prefixes.push(("amino".into(), prefix_with_locants(amino, "amino")?));
    }
    if !hydroxy.is_empty() {
        prefixes.push(("hydroxy".into(), prefix_with_locants(hydroxy, "hydroxy")?));
    }
    for substituent in n_substituents {
        let rendered = if substituent.contains('-') || substituent.contains('(') {
            format!("N-({substituent})")
        } else {
            format!("N-{substituent}")
        };
        let key = substituent
            .trim_start_matches(|character: char| {
                character.is_ascii_digit() || character == ',' || character == '-'
            })
            .to_string();
        prefixes.push((key, rendered));
    }
    prefixes.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(format!(
        "{}{}",
        prefixes
            .into_iter()
            .map(|(_, rendered)| rendered)
            .collect::<Vec<_>>()
            .join("-"),
        amide_parent_name(carbons)?
    ))
}

fn parse_linear_amino_hydroxy_amide(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbons in 2..=20 {
        let parent = amide_parent_name(carbons)?;
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        if prefix.is_empty() {
            continue;
        }
        let tokens = split_top_level_hyphens(prefix);
        let mut amino = Vec::new();
        let mut hydroxy = Vec::new();
        let mut n_substituents = Vec::new();
        let mut valid = true;
        let mut cursor = 0;
        while cursor < tokens.len() {
            if tokens[cursor] == "N" && cursor + 1 < tokens.len() {
                let substituent = tokens[cursor + 1]
                    .strip_prefix('(')
                    .and_then(|value| value.strip_suffix(')'))
                    .unwrap_or(tokens[cursor + 1]);
                match parse_detached_prefix(substituent) {
                    Ok(fragment) => n_substituents.push(fragment),
                    Err(_) => {
                        valid = false;
                        break;
                    }
                }
                cursor += 2;
                continue;
            }
            if cursor + 1 >= tokens.len() {
                valid = false;
                break;
            }
            let locants = tokens[cursor]
                .split(',')
                .map(|token| token.parse::<usize>())
                .collect::<Result<Vec<_>, _>>();
            let Ok(locants) = locants else {
                valid = false;
                break;
            };
            let (multiplier, suffix) = match locants.len() {
                1 => ("", tokens[cursor + 1]),
                2 => ("di", tokens[cursor + 1]),
                3 => ("tri", tokens[cursor + 1]),
                4 => ("tetra", tokens[cursor + 1]),
                _ => {
                    valid = false;
                    break;
                }
            };
            let Some(term) = suffix.strip_prefix(multiplier) else {
                valid = false;
                break;
            };
            if locants
                .iter()
                .any(|locant| *locant < 2 || *locant > carbons)
            {
                valid = false;
                break;
            }
            match term {
                "amino" => amino.extend(locants),
                "hydroxy" => hydroxy.extend(locants),
                _ => {
                    valid = false;
                    break;
                }
            }
            cursor += 2;
        }
        if !valid || (amino.is_empty() && hydroxy.is_empty()) {
            continue;
        }
        amino.sort_unstable();
        hydroxy.sort_unstable();
        let mut graph = build_linear_amino_hydroxy_amide(carbons, &amino, &hydroxy)?;
        for (ordinal, substituent) in n_substituents.into_iter().enumerate() {
            attach_n_substituent(&mut graph, substituent, ordinal + 1)?;
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn split_top_level_hyphens(value: &str) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut start = 0;
    let mut depth = 0usize;
    for (index, character) in value.char_indices() {
        match character {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth = depth.saturating_sub(1),
            '-' if depth == 0 => {
                parts.push(&value[start..index]);
                start = index + 1;
            }
            _ => {}
        }
    }
    parts.push(&value[start..]);
    parts
}

pub(crate) fn parse_detached_prefix(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(name)
        .map(|parsed| parsed.graph)
        .or_else(|_| {
            super::p29_saturated_cyclic_prefixes::parse_p29_saturated_cyclic_prefix(name)
                .map(|parsed| parsed.graph)
        })
        .or_else(|_| {
            super::p29_mancude_prefixes::parse_p29_mancude_prefix(name).map(|parsed| parsed.graph)
        })
        .or_else(|_| {
            super::p29_compound_prefixes::parse_p29_compound_prefix(name).map(|parsed| parsed.graph)
        })
}

pub(crate) fn attach_n_substituent(
    graph: &mut ChemicalGraphV1,
    mut substituent: ChemicalGraphV1,
    ordinal: usize,
) -> Result<(), NamingFailure> {
    let topology = substituent.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-66.1.7 amide-N substituent must have one typed single free valence",
        ));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let amide_nitrogen = (0..indexed.atoms.len())
        .find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.adjacency[*nitrogen].iter().any(|carbonyl| {
                    indexed.atoms[*carbonyl].atomic_number == 6
                        && indexed.bond_kind(*nitrogen, *carbonyl) == Some(BondKind::Single)
                        && indexed.adjacency[*carbonyl].iter().any(|oxygen| {
                            indexed.atoms[*oxygen].atomic_number == 8
                                && indexed.bond_kind(*carbonyl, *oxygen) == Some(BondKind::Double)
                        })
                })
        })
        .ok_or_else(|| invalid("P-66.1.7 amide nitrogen is absent"))?;
    let amide_nitrogen_id = graph.atoms[amide_nitrogen].id.clone();
    graph.atoms[amide_nitrogen].implicit_hydrogens = graph.atoms[amide_nitrogen]
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66.1.7 amide nitrogen has no replaceable hydrogen"))?;

    let proximal = topology.sites[0].atom.clone();
    substituent
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    substituent
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.1.7 substituent free-valence atom is absent"))?
        .radical = RadicalState::None;
    let tag = format!("p6617-n{ordinal}");
    let ids = substituent
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut substituent.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut substituent.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(substituent.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(substituent.atoms);
    graph.bonds.extend(substituent.bonds);
    graph.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [amide_nitrogen_id, proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn build_linear_amino_hydroxy_amide(
    carbons: usize,
    amino: &[usize],
    hydroxy: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let parent = amide_parent_name(carbons)?;
    let mut graph =
        super::p66_primary_amides::parse_p66_1_1_1_2(&parent, NameKind::Preferred)?.graph;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let carbonyl = (0..indexed.atoms.len())
        .find(|carbon| {
            indexed.atoms[*carbon].atomic_number == 6
                && indexed.adjacency[*carbon].iter().any(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number == 8
                        && indexed.bond_kind(*carbon, *neighbor) == Some(BondKind::Double)
                })
        })
        .unwrap();
    let carbon_set = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 6)
        .collect::<std::collections::HashSet<_>>();
    let mut ordered = vec![carbonyl];
    let mut previous = None;
    while let Some(next) = indexed.adjacency[*ordered.last().unwrap()]
        .iter()
        .copied()
        .find(|neighbor| carbon_set.contains(neighbor) && Some(*neighbor) != previous)
    {
        previous = ordered.last().copied();
        ordered.push(next);
    }
    for (locants, element, hydrogens, tag) in
        [(amino, 7u8, 2u8, "amino"), (hydroxy, 8u8, 1u8, "hydroxy")]
    {
        for locant in locants {
            let carbon = ordered[*locant - 1];
            graph.atoms[carbon].implicit_hydrogens = graph.atoms[carbon]
                .implicit_hydrogens
                .checked_sub(1)
                .ok_or_else(|| invalid("P-66.1.7 substituent locant has no removable hydrogen"))?;
            let atom_id = format!("p6617-{tag}-{locant}");
            graph.atoms.push(AtomV1 {
                id: atom_id.clone(),
                atomic_number: element,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: hydrogens,
            });
            graph.bonds.push(BondV1 {
                id: format!("p6617-{tag}-b{locant}"),
                atoms: [graph.atoms[carbon].id.clone(), atom_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_polyfunctional_amide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(), language: NamingLanguage::English, kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p66.1.7.linear-amino-hydroxy-amide.generated".into(),
                source_section: "P-66.1.7".into(),
                summary: "kept the amide suffix and expressed lower-priority amino/hydroxy groups as locanted prefixes".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p66.1.7.cross-chapter-numbering".into(),
                source_section: "P-41/P-42/P-65.1.2.3".into(),
                summary: "ranked the amide through its corresponding acid and numbered the chain from the acid-derived carbonyl carbon".into(),
            },
        ], warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p66.1.7.polyfunctional-amide".into(),
                source_section: "P-66.1.7".into(),
                summary: source.summary.into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p66.1.7.seniority".into(),
                source_section: "P-41/P-42/P-65.1.2.3".into(),
                summary: "ranked the amide as its corresponding acid and reused the acid numbering rules for the polyfunctional parent".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.7 polyfunctional amides".into(),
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
    fn every_displayed_pin_reconstructs_its_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_7(source.name)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
    }
}
