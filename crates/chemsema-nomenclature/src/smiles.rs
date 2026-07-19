use std::collections::{BTreeMap, HashMap, HashSet};

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};

/// Parse the deliberately small, version-one aliphatic C/N/O/S/Se/Te/F/Cl/Br/I SMILES adapter.
/// Naming never inspects this text; callers receive a validated ChemicalGraphV1.
pub fn parse_smiles(input: &str) -> Result<ChemicalGraphV1, String> {
    if input.is_empty() {
        return Err("SMILES is empty".into());
    }
    let chars: Vec<char> = input.chars().collect();
    let mut atoms = Vec::<u8>::new();
    let mut edges = Vec::<(usize, usize, BondKind)>::new();
    let mut current = None;
    let mut branches = Vec::new();
    let mut rings = HashMap::<usize, (usize, BondKind)>::new();
    let mut pending = BondKind::Single;
    let mut pending_explicit = false;
    let mut cursor = 0usize;
    while cursor < chars.len() {
        match chars[cursor] {
            'C' | 'N' | 'O' | 'S' | 'T' | 'F' | 'I' | 'B' => {
                let node = atoms.len();
                let (atomic_number, consumed) = match chars[cursor] {
                    'C' if chars.get(cursor + 1) == Some(&'l') => (17, 2),
                    'B' if chars.get(cursor + 1) == Some(&'r') => (35, 2),
                    'S' if chars.get(cursor + 1) == Some(&'e') => (34, 2),
                    'T' if chars.get(cursor + 1) == Some(&'e') => (52, 2),
                    'C' => (6, 1),
                    'N' => (7, 1),
                    'O' => (8, 1),
                    'S' => (16, 1),
                    'F' => (9, 1),
                    'I' => (53, 1),
                    other => return Err(format!("unsupported SMILES token: {other}")),
                };
                atoms.push(atomic_number);
                if let Some(previous) = current {
                    edges.push((previous, node, pending));
                }
                current = Some(node);
                pending = BondKind::Single;
                pending_explicit = false;
                cursor += consumed;
            }
            '-' | '=' | '#' => {
                if current.is_none() || pending_explicit {
                    return Err("bond symbol is not between two atom or ring tokens".into());
                }
                pending = match chars[cursor] {
                    '-' => BondKind::Single,
                    '=' => BondKind::Double,
                    '#' => BondKind::Triple,
                    _ => unreachable!(),
                };
                pending_explicit = true;
                cursor += 1;
            }
            '(' => {
                branches.push(current.ok_or("branch starts before an atom")?);
                cursor += 1;
            }
            ')' => {
                current = Some(branches.pop().ok_or("unmatched closing parenthesis")?);
                pending = BondKind::Single;
                pending_explicit = false;
                cursor += 1;
            }
            '1'..='9' | '%' => {
                let node = current.ok_or("ring closure occurs before an atom")?;
                let (label, consumed) = parse_ring_label(&chars[cursor..])?;
                if let Some((other, opening_kind)) = rings.remove(&label) {
                    let kind = if pending != BondKind::Single {
                        pending
                    } else {
                        opening_kind
                    };
                    if other == node
                        || edges.iter().any(|(left, right, _)| {
                            (*left == other && *right == node) || (*left == node && *right == other)
                        })
                    {
                        return Err("ring closure creates a self-loop or duplicate bond".into());
                    }
                    edges.push((other, node, kind));
                } else {
                    rings.insert(label, (node, pending));
                }
                pending = BondKind::Single;
                pending_explicit = false;
                cursor += consumed;
            }
            '.' => return Err("multiple SMILES components are outside this adapter slice".into()),
            other => return Err(format!("unsupported SMILES token: {other}")),
        }
    }
    if !branches.is_empty() {
        return Err("unclosed branch parenthesis".into());
    }
    if !rings.is_empty() {
        return Err("unclosed ring label".into());
    }
    if pending_explicit {
        return Err("SMILES ends with a bond symbol".into());
    }
    graph_from_edges(&atoms, &edges)
}

fn parse_ring_label(chars: &[char]) -> Result<(usize, usize), String> {
    if chars[0] == '%' {
        if chars.len() < 3 || !chars[1].is_ascii_digit() || !chars[2].is_ascii_digit() {
            return Err("percent ring label requires two digits".into());
        }
        let value = chars[1].to_digit(10).unwrap() * 10 + chars[2].to_digit(10).unwrap();
        Ok((value as usize, 3))
    } else {
        Ok((chars[0].to_digit(10).unwrap() as usize, 1))
    }
}

fn graph_from_edges(
    atomic_numbers: &[u8],
    edges: &[(usize, usize, BondKind)],
) -> Result<ChemicalGraphV1, String> {
    if atomic_numbers.is_empty() {
        return Err("SMILES has no atoms".into());
    }
    let mut valence = vec![0usize; atomic_numbers.len()];
    for &(left, right, kind) in edges {
        let order = match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => return Err("unsupported bond kind in the neutral SMILES adapter".into()),
        };
        valence[left] += order;
        valence[right] += order;
    }
    if valence
        .iter()
        .zip(atomic_numbers)
        .any(|(value, element)| *value > element_valence(*element))
    {
        return Err("SMILES gives an atom an unsupported valence".into());
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: valence
            .into_iter()
            .enumerate()
            .zip(atomic_numbers)
            .map(|((index, value), atomic_number)| AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (element_valence(*atomic_number) - value) as u8,
            })
            .collect(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, &(left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=atomic_numbers.len())
                .map(|index| format!("a{index}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn element_valence(atomic_number: u8) -> usize {
    match atomic_number {
        6 => 4,
        7 => 3,
        8 | 16 | 34 | 52 => 2,
        9 | 17 | 35 | 53 => 1,
        _ => 0,
    }
}

/// Serialize the supported neutral connected C/N/O/S/Se/Te/F/Cl/Br/I graph to noncanonical SMILES.
/// The output is an adapter representation only; atom ordering has no nomenclature meaning.
pub fn to_smiles(graph: &ChemicalGraphV1) -> Result<String, String> {
    graph.validate()?;
    if graph.components.len() != 1 || graph.components[0].count != 1 {
        return Err("SMILES serializer currently supports one connected component".into());
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(
            atom.atomic_number,
            6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53
        ) || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) || !graph.stereo.is_empty()
    {
        return Err(
            "SMILES serializer currently supports neutral unstereogenic organic main-group atoms only".into(),
        );
    }
    let by_id: HashMap<&str, usize> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        if !matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Triple
        ) {
            return Err("unsupported bond kind in SMILES serializer".into());
        }
        let left = by_id[bond.atoms[0].as_str()];
        let right = by_id[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    for neighbors in &mut adjacency {
        neighbors.sort_by_key(|(node, _)| *node);
    }

    let mut parent = vec![None; graph.atoms.len()];
    let mut seen = vec![false; graph.atoms.len()];
    let mut tree_edges = HashSet::new();
    fn build_tree(
        node: usize,
        adjacency: &[Vec<(usize, BondKind)>],
        parent: &mut [Option<usize>],
        seen: &mut [bool],
        tree_edges: &mut HashSet<(usize, usize)>,
    ) {
        seen[node] = true;
        for &(neighbor, _) in &adjacency[node] {
            if !seen[neighbor] {
                parent[neighbor] = Some(node);
                tree_edges.insert(edge_key(node, neighbor));
                build_tree(neighbor, adjacency, parent, seen, tree_edges);
            }
        }
    }
    build_tree(0, &adjacency, &mut parent, &mut seen, &mut tree_edges);
    if seen.iter().any(|value| !*value) {
        return Err("graph is disconnected".into());
    }

    let mut closures = BTreeMap::<(usize, usize), (usize, BondKind)>::new();
    let mut next_label = 1usize;
    for (left, neighbors) in adjacency.iter().enumerate() {
        for &(right, kind) in neighbors {
            let edge = edge_key(left, right);
            if left < right && !tree_edges.contains(&edge) {
                closures.insert(edge, (next_label, kind));
                next_label += 1;
            }
        }
    }

    fn render(
        node: usize,
        atoms: &[AtomV1],
        adjacency: &[Vec<(usize, BondKind)>],
        parent: &[Option<usize>],
        closures: &BTreeMap<(usize, usize), (usize, BondKind)>,
    ) -> String {
        let mut output = String::from(match atoms[node].atomic_number {
            6 => "C",
            7 => "N",
            8 => "O",
            9 => "F",
            16 => "S",
            17 => "Cl",
            34 => "Se",
            35 => "Br",
            52 => "Te",
            53 => "I",
            _ => unreachable!("validated serializer element"),
        });
        for (&(left, right), &(label, kind)) in closures {
            if node == left {
                output.push_str(bond_symbol(kind));
                output.push_str(&ring_label(label));
            } else if node == right {
                output.push_str(&ring_label(label));
            }
        }
        let children: Vec<(usize, BondKind)> = adjacency[node]
            .iter()
            .copied()
            .filter(|(neighbor, _)| parent[*neighbor] == Some(node))
            .collect();
        for (child, kind) in children {
            output.push('(');
            output.push_str(bond_symbol(kind));
            output.push_str(&render(child, atoms, adjacency, parent, closures));
            output.push(')');
        }
        output
    }
    Ok(render(0, &graph.atoms, &adjacency, &parent, &closures))
}

fn edge_key(left: usize, right: usize) -> (usize, usize) {
    (left.min(right), left.max(right))
}

fn bond_symbol(kind: BondKind) -> &'static str {
    match kind {
        BondKind::Single => "",
        BondKind::Double => "=",
        BondKind::Triple => "#",
        _ => "",
    }
}

fn ring_label(label: usize) -> String {
    if label < 10 {
        label.to_string()
    } else {
        format!("%{label:02}")
    }
}
