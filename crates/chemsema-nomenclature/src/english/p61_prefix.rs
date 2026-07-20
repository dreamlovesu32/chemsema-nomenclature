use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P61PrefixGroup {
    Azido,
    Isocyanato,
    Isocyano,
}

impl P61PrefixGroup {
    fn prefix(self) -> &'static str {
        match self {
            Self::Azido => "azido",
            Self::Isocyanato => "isocyanato",
            Self::Isocyano => "isocyano",
        }
    }

    fn section(self) -> &'static str {
        match self {
            Self::Azido => "P-61.7",
            Self::Isocyanato => "P-61.8",
            Self::Isocyano => "P-61.9",
        }
    }

    fn rule_id(self) -> &'static str {
        match self {
            Self::Azido => "en.iupac2013.p61.7.azido-prefix",
            Self::Isocyanato => "en.iupac2013.p61.8.isocyanato-prefix",
            Self::Isocyano => "en.iupac2013.p61.9.isocyano-prefix",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P61PrefixNameParseResult {
    pub group: P61PrefixGroup,
    pub parent_name: String,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p61_prefix_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7 | 8)
            || atom.isotope.is_some()
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside the neutral C/N/O P-61 prefix slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let Some((group, parent_carbon, group_atoms)) = find_one_p61_prefix_group(graph, &indexed)?
    else {
        return Err(unsupported(
            "no supported P-61.7/P-61.8/P-61.9 prefix group",
        ));
    };
    let parent = parent_graph_after_removing_group(graph, parent_carbon, &group_atoms)?;
    let parent_name = name_hydrocarbon(&parent)?;
    if !matches!(parent_name.name.as_str(), "methane" | "benzene") {
        return Err(unsupported(
            "only methane and benzene parents are covered by the first P-61 prefix public slice",
        ));
    }
    let name = format!("{}{}", group.prefix(), parent_name.name);
    Ok(result(group, &name, parent_name.decisions))
}

pub fn parse_p61_prefix_name(name: &str) -> Result<P61PrefixNameParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-61 prefix name has surrounding whitespace or is empty",
        ));
    }
    let (group, parent_name) = [
        P61PrefixGroup::Isocyanato,
        P61PrefixGroup::Isocyano,
        P61PrefixGroup::Azido,
    ]
    .into_iter()
    .find_map(|group| name.strip_prefix(group.prefix()).map(|rest| (group, rest)))
    .ok_or_else(|| unsupported("name does not start with azido, isocyanato, or isocyano"))?;
    if !matches!(parent_name, "methane" | "benzene") {
        return Err(unsupported(
            "only methane and benzene parents are covered by the first P-61 prefix parser slice",
        ));
    }
    let parsed_parent = parse_hydrocarbon_name(parent_name)?;
    let graph = attach_group_to_first_available_carbon(parsed_parent.graph, group)?;
    let named = name_p61_prefix_compound(&graph)?;
    if named.name != name {
        return Err(invalid(
            "P-61 prefix name is not canonical in the supported slice",
        ));
    }
    Ok(P61PrefixNameParseResult {
        group,
        parent_name: parent_name.into(),
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn find_one_p61_prefix_group(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Option<(P61PrefixGroup, usize, Vec<usize>)>, NamingFailure> {
    let mut found = Vec::new();
    for (carbon, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        for &neighbor in &indexed.adjacency[carbon] {
            if indexed.atoms[neighbor].atomic_number != 7
                || indexed.bond_kind(carbon, neighbor) != Some(BondKind::Single)
            {
                continue;
            }
            if let Some((group, atoms)) =
                match_group_from_attached_nitrogen(graph, indexed, carbon, neighbor)
            {
                found.push((group, carbon, atoms));
            }
        }
    }
    if found.len() > 1 {
        return Err(unsupported(
            "multiple P-61 prefix groups need locants and prefix ordering before completion",
        ));
    }
    Ok(found.pop())
}

fn match_group_from_attached_nitrogen(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    parent_carbon: usize,
    attached_n: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let atom = &indexed.atoms[attached_n];
    if atom.implicit_hydrogens != 0 {
        return None;
    }
    let non_parent: Vec<usize> = indexed.adjacency[attached_n]
        .iter()
        .copied()
        .filter(|node| *node != parent_carbon)
        .collect();
    if non_parent.len() != 1 {
        return None;
    }
    let middle = non_parent[0];
    match indexed.bond_kind(attached_n, middle)? {
        BondKind::Double if indexed.atoms[middle].atomic_number == 7 => {
            match_azido(graph, indexed, attached_n, middle)
        }
        BondKind::Double if indexed.atoms[middle].atomic_number == 6 => {
            match_isocyanato(graph, indexed, attached_n, middle)
        }
        BondKind::Triple if indexed.atoms[middle].atomic_number == 6 => {
            match_isocyano(indexed, attached_n, middle)
        }
        _ => None,
    }
}

fn match_azido(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attached_n: usize,
    middle_n: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let terminal: Vec<usize> = indexed.adjacency[middle_n]
        .iter()
        .copied()
        .filter(|node| *node != attached_n)
        .collect();
    if terminal.len() == 1
        && indexed.atoms[attached_n].formal_charge == 0
        && indexed.atoms[middle_n].atomic_number == 7
        && indexed.atoms[middle_n].formal_charge == 1
        && indexed.atoms[terminal[0]].atomic_number == 7
        && indexed.atoms[terminal[0]].formal_charge == -1
        && indexed.atoms[middle_n].implicit_hydrogens == 0
        && indexed.atoms[terminal[0]].implicit_hydrogens == 0
        && indexed.bond_kind(middle_n, terminal[0]) == Some(BondKind::Double)
    {
        Some((
            P61PrefixGroup::Azido,
            vec![attached_n, middle_n, terminal[0]],
        ))
    } else {
        None
    }
}

fn match_isocyanato(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attached_n: usize,
    carbon: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    let terminal: Vec<usize> = indexed.adjacency[carbon]
        .iter()
        .copied()
        .filter(|node| *node != attached_n)
        .collect();
    if terminal.len() == 1
        && indexed.atoms[attached_n].formal_charge == 0
        && indexed.atoms[carbon].formal_charge == 0
        && indexed.atoms[terminal[0]].atomic_number == 8
        && indexed.atoms[terminal[0]].formal_charge == 0
        && indexed.atoms[carbon].implicit_hydrogens == 0
        && indexed.atoms[terminal[0]].implicit_hydrogens == 0
        && indexed.bond_kind(carbon, terminal[0]) == Some(BondKind::Double)
    {
        Some((
            P61PrefixGroup::Isocyanato,
            vec![attached_n, carbon, terminal[0]],
        ))
    } else {
        None
    }
}

fn match_isocyano(
    indexed: &IndexedGraph,
    attached_n: usize,
    carbon: usize,
) -> Option<(P61PrefixGroup, Vec<usize>)> {
    if indexed.adjacency[carbon].len() == 1
        && indexed.atoms[attached_n].formal_charge == 1
        && indexed.atoms[carbon].formal_charge == -1
        && indexed.atoms[attached_n].implicit_hydrogens == 0
        && indexed.atoms[carbon].implicit_hydrogens == 0
    {
        Some((P61PrefixGroup::Isocyano, vec![attached_n, carbon]))
    } else {
        None
    }
}

fn parent_graph_after_removing_group(
    graph: &ChemicalGraphV1,
    parent_carbon: usize,
    group_atoms: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let group_ids: std::collections::HashSet<&str> = group_atoms
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect();
    let mut atoms = Vec::new();
    for (index, atom) in graph.atoms.iter().enumerate() {
        if group_atoms.contains(&index) {
            continue;
        }
        let mut atom = atom.clone();
        if index == parent_carbon {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds: Vec<BondV1> = graph
        .bonds
        .iter()
        .filter(|bond| {
            !group_ids.contains(bond.atoms[0].as_str())
                && !group_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect();
    let atom_ids: Vec<String> = atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn attach_group_to_first_available_carbon(
    mut graph: ChemicalGraphV1,
    group: P61PrefixGroup,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let attach_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6 && atom.implicit_hydrogens > 0)
        .ok_or_else(|| invalid("parent has no hydrogen available for P-61 prefix substitution"))?;
    graph.atoms[attach_index].implicit_hydrogens -= 1;
    let attach_id = graph.atoms[attach_index].id.clone();
    let next = graph.atoms.len() + 1;
    match group {
        P61PrefixGroup::Azido => {
            push_atom(&mut graph, next, 7, 0, 0);
            push_atom(&mut graph, next + 1, 7, 1, 0);
            push_atom(&mut graph, next + 2, 7, -1, 0);
            push_bond(&mut graph, &attach_id, next, BondKind::Single);
            push_bond(&mut graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(
                &mut graph,
                &format!("a{}", next + 1),
                next + 2,
                BondKind::Double,
            );
        }
        P61PrefixGroup::Isocyanato => {
            push_atom(&mut graph, next, 7, 0, 0);
            push_atom(&mut graph, next + 1, 6, 0, 0);
            push_atom(&mut graph, next + 2, 8, 0, 0);
            push_bond(&mut graph, &attach_id, next, BondKind::Single);
            push_bond(&mut graph, &format!("a{next}"), next + 1, BondKind::Double);
            push_bond(
                &mut graph,
                &format!("a{}", next + 1),
                next + 2,
                BondKind::Double,
            );
        }
        P61PrefixGroup::Isocyano => {
            push_atom(&mut graph, next, 7, 1, 0);
            push_atom(&mut graph, next + 1, 6, -1, 0);
            push_bond(&mut graph, &attach_id, next, BondKind::Single);
            push_bond(&mut graph, &format!("a{next}"), next + 1, BondKind::Triple);
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn push_atom(
    graph: &mut ChemicalGraphV1,
    index: usize,
    atomic_number: u8,
    formal_charge: i16,
    implicit_hydrogens: u8,
) {
    graph.atoms.push(AtomV1 {
        id: format!("a{index}"),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    });
}

fn push_bond(graph: &mut ChemicalGraphV1, left: &str, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [left.into(), format!("a{right}")],
        kind,
        dative_direction: None,
    });
}

fn result(group: P61PrefixGroup, name: &str, mut decisions: Vec<RuleDecision>) -> NamingResult {
    decisions.push(RuleDecision {
        rule_id: group.rule_id().into(),
        source_section: group.section().into(),
        summary: format!(
            "used the {} prefix for the supported one-prefix simple-parent public API slice",
            group.prefix()
        ),
    });
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![
            "This is a narrow public API subdomain for P-61.7/P-61.8/P-61.9 and is not whole-leaf completion.".into(),
        ],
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
        rule_area: "P-61.7/P-61.8/P-61.9 first public prefix slice".into(),
    }
}
