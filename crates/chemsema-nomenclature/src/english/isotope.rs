use crate::english::{
    name_hydrocarbon, name_oxygen_compound, name_p61_prefix_compound, name_p62_amine,
    parse_hydrocarbon_name, parse_oxygen_name, parse_p61_prefix_name, parse_p62_amine,
};
use std::collections::HashMap;

use crate::graph::{AtomV1, BondKind, ChemicalGraphV1, GraphAssumptionV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IsotopicNameParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct IsotopeDescriptor {
    enclosure: Enclosure,
    locants: Vec<usize>,
    label_scope: Option<LabelScope>,
    mass: u16,
    element: &'static str,
    count: usize,
    deficient: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Enclosure {
    Parentheses,
    Square,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LabelScope {
    General,
    Uniform,
}

pub fn name_isotopic_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let descriptors = descriptors_from_graph(graph)?;
    if descriptors.is_empty() {
        return Err(unsupported("graph carries no isotope descriptor data"));
    }
    let mut base_graph = graph.clone();
    for atom in &mut base_graph.atoms {
        atom.isotope = None;
    }
    base_graph
        .assumptions
        .retain(|assumption| !assumption.code.starts_with("iupac-p8-isotope-"));
    let base = name_base_graph(&base_graph)?;
    let prefix = render_descriptor_list(&descriptors);
    let mut decisions = base.decisions;
    decisions.insert(
        0,
        RuleDecision {
            rule_id: rule_id_for_source(source_section_for(&descriptors)),
            source_section: source_section_for(&descriptors).into(),
            summary: "constructed isotope and labeling descriptors from graph isotope annotations"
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

pub fn parse_isotopic_name(name: &str) -> Result<IsotopicNameParseResult, NamingFailure> {
    let (descriptors, base_name) = parse_descriptor_prefix(name)?;
    if descriptors.is_empty() {
        return Err(invalid("name has no leading isotope descriptor"));
    }
    let mut parsed = parse_base_name(base_name)?;
    for descriptor in &descriptors {
        apply_descriptor(&mut parsed.graph, descriptor)?;
    }
    let canonical = format!(
        "{}{}",
        render_descriptor_list(&descriptors),
        parsed.canonical_name
    );
    parsed.decisions.insert(
        0,
        RuleDecision {
            rule_id: rule_id_for_source(source_section_for(&descriptors)),
            source_section: source_section_for(&descriptors).into(),
            summary: "parsed isotope and labeling descriptors into graph isotope annotations"
                .into(),
        },
    );
    parsed.canonical_name = canonical;
    Ok(parsed)
}

fn name_base_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_oxygen_compound(graph)
        .or_else(|_| name_hydrocarbon(graph))
        .or_else(|_| name_p61_prefix_compound(graph))
        .or_else(|_| name_p62_amine(graph))
}

fn parse_base_name(base_name: &str) -> Result<IsotopicNameParseResult, NamingFailure> {
    if let Ok(result) = parse_oxygen_name(base_name) {
        let kind = name_oxygen_compound(&result.graph)
            .map(|named| named.kind)
            .unwrap_or(NameKind::Preferred);
        return Ok(IsotopicNameParseResult {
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
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind,
        });
    }
    if let Ok(result) = parse_p61_prefix_name(base_name) {
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    if let Ok(result) = parse_p62_amine(base_name) {
        return Ok(IsotopicNameParseResult {
            graph: result.graph,
            canonical_name: result.canonical_name,
            decisions: result.decisions,
            kind: NameKind::Preferred,
        });
    }
    Err(unsupported(
        "base name is outside the current isotope host grammar",
    ))
}

fn parse_descriptor_prefix(name: &str) -> Result<(Vec<IsotopeDescriptor>, &str), NamingFailure> {
    let Some(first) = name.chars().next() else {
        return Err(invalid("empty isotope name"));
    };
    let (enclosure, close) = match first {
        '(' => (Enclosure::Parentheses, ')'),
        '[' => (Enclosure::Square, ']'),
        _ => return Err(invalid("isotope descriptor must start with '(' or '['")),
    };
    let close_index = name
        .find(close)
        .ok_or_else(|| invalid("unclosed isotope descriptor"))?;
    let body = &name[1..close_index];
    let base = &name[(close_index + 1)..];
    if base.trim().is_empty() || base != base.trim() {
        return Err(invalid(
            "isotope descriptor must be followed by a base name",
        ));
    }
    let descriptors = body
        .split(',')
        .map(|part| parse_descriptor_item(part.trim(), enclosure))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((descriptors, base))
}

fn parse_descriptor_item(
    item: &str,
    enclosure: Enclosure,
) -> Result<IsotopeDescriptor, NamingFailure> {
    if item.is_empty() {
        return Err(invalid("empty isotope descriptor item"));
    }
    let parts = item.split('-').collect::<Vec<_>>();
    let (locant_part, nuclide_part, deficient) = match parts.as_slice() {
        [nuclide] => ("", *nuclide, false),
        [nuclide, "deficient"] => ("", *nuclide, true),
        [left, right] => (*left, *right, false),
        [left, right, "deficient"] => (*left, *right, true),
        _ => return Err(invalid("invalid isotope descriptor item")),
    };
    let (locants, label_scope) = parse_locants_or_scope(locant_part)?;
    let (mass, element, count) = parse_nuclide(nuclide_part)?;
    Ok(IsotopeDescriptor {
        enclosure,
        locants,
        label_scope,
        mass,
        element,
        count,
        deficient,
    })
}

fn parse_locants_or_scope(
    locant_part: &str,
) -> Result<(Vec<usize>, Option<LabelScope>), NamingFailure> {
    if locant_part.is_empty() {
        return Ok((Vec::new(), None));
    }
    match locant_part {
        "G" => return Ok((Vec::new(), Some(LabelScope::General))),
        "U" => return Ok((Vec::new(), Some(LabelScope::Uniform))),
        _ => {}
    }
    let mut locants = Vec::new();
    for raw in locant_part.split(',') {
        let locant = raw
            .parse::<usize>()
            .map_err(|_| invalid("invalid isotope locant"))?;
        if locant == 0 {
            return Err(invalid("isotope locants are one-based"));
        }
        locants.push(locant);
    }
    Ok((locants, None))
}

fn parse_nuclide(part: &str) -> Result<(u16, &'static str, usize), NamingFailure> {
    let mut chars = part.char_indices().peekable();
    let mut mass_end = 0usize;
    while let Some((index, ch)) = chars.peek().copied() {
        if ch.is_ascii_digit() {
            mass_end = index + ch.len_utf8();
            chars.next();
        } else {
            break;
        }
    }
    if mass_end == 0 {
        return Err(invalid("nuclide mass number is required"));
    }
    let mut symbol_end = mass_end;
    while let Some((index, ch)) = chars.peek().copied() {
        if ch.is_ascii_alphabetic() {
            symbol_end = index + ch.len_utf8();
            chars.next();
        } else {
            break;
        }
    }
    let mass = part[..mass_end]
        .parse::<u16>()
        .map_err(|_| invalid("invalid nuclide mass"))?;
    let element = element_symbol(&part[mass_end..symbol_end])?;
    let count = if symbol_end == part.len() {
        1
    } else {
        part[symbol_end..]
            .parse::<usize>()
            .map_err(|_| invalid("invalid isotope count"))?
    };
    if count == 0 {
        return Err(invalid("isotope count must be nonzero"));
    }
    Ok((mass, element, count))
}

fn element_symbol(symbol: &str) -> Result<&'static str, NamingFailure> {
    match symbol {
        "H" => Ok("H"),
        "B" => Ok("B"),
        "C" => Ok("C"),
        "N" => Ok("N"),
        "O" => Ok("O"),
        "S" => Ok("S"),
        "Cl" => Ok("Cl"),
        "Br" => Ok("Br"),
        "I" => Ok("I"),
        _ => Err(unsupported("unsupported isotope element symbol")),
    }
}

fn apply_descriptor(
    graph: &mut ChemicalGraphV1,
    descriptor: &IsotopeDescriptor,
) -> Result<(), NamingFailure> {
    if descriptor.enclosure == Enclosure::Square {
        graph.assumptions.push(GraphAssumptionV1 {
            code: "iupac-p8-isotope-label".into(),
            detail: Some(render_descriptor_item(descriptor)),
        });
        return Ok(());
    }
    if descriptor.element == "H" {
        graph.assumptions.push(GraphAssumptionV1 {
            code: "iupac-p8-isotope-hydrogen".into(),
            detail: Some(render_descriptor_item(descriptor)),
        });
        return Ok(());
    }
    let atomic_number = atomic_number_for(descriptor.element)?;
    let locants = expanded_locants(descriptor);
    if locants.is_empty() {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.atomic_number == atomic_number && atom.isotope.is_none())
            .ok_or_else(|| invalid("no matching atom for unlocanted isotope descriptor"))?;
        atom.isotope = Some(descriptor.mass);
        return Ok(());
    }
    for locant in locants {
        let atom = atom_for_locant_mut(&mut graph.atoms, locant)
            .ok_or_else(|| invalid("isotope locant is outside current host graph"))?;
        if atom.atomic_number != atomic_number {
            return Err(invalid(
                "isotope descriptor element does not match locant atom",
            ));
        }
        atom.isotope = Some(descriptor.mass);
    }
    Ok(())
}

fn descriptors_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Vec<IsotopeDescriptor>, NamingFailure> {
    let mut descriptors = Vec::new();
    let locants = carbon_locant_map(graph);
    for (index, atom) in graph.atoms.iter().enumerate() {
        if let Some(mass) = atom.isotope {
            let element = element_for_atomic_number(atom.atomic_number)?;
            descriptors.push(IsotopeDescriptor {
                enclosure: Enclosure::Parentheses,
                locants: vec![
                    locants
                        .get(atom.id.as_str())
                        .copied()
                        .unwrap_or_else(|| locant_for_atom(atom, index)),
                ],
                label_scope: None,
                mass,
                element,
                count: 1,
                deficient: false,
            });
        }
    }
    for assumption in &graph.assumptions {
        if assumption.code == "iupac-p8-isotope-hydrogen"
            || assumption.code == "iupac-p8-isotope-label"
        {
            let detail = assumption
                .detail
                .as_deref()
                .ok_or_else(|| invalid("isotope assumption lacks detail"))?;
            let enclosure = if assumption.code == "iupac-p8-isotope-label" {
                Enclosure::Square
            } else {
                Enclosure::Parentheses
            };
            descriptors.push(parse_descriptor_item(detail, enclosure)?);
        }
    }
    descriptors.sort_by_key(|descriptor| {
        (
            descriptor.enclosure_order(),
            descriptor.locants.first().copied().unwrap_or(usize::MAX),
            descriptor.mass,
            descriptor.element,
        )
    });
    Ok(descriptors)
}

impl IsotopeDescriptor {
    fn enclosure_order(&self) -> u8 {
        match self.enclosure {
            Enclosure::Parentheses => 0,
            Enclosure::Square => 1,
        }
    }
}

fn expanded_locants(descriptor: &IsotopeDescriptor) -> Vec<usize> {
    if descriptor.locants.len() == descriptor.count {
        return descriptor.locants.clone();
    }
    if descriptor.locants.len() == 1 && descriptor.count > 1 {
        return vec![descriptor.locants[0]; descriptor.count];
    }
    descriptor.locants.clone()
}

fn atom_for_locant_mut(atoms: &mut [AtomV1], locant: usize) -> Option<&mut AtomV1> {
    let id = format!("a{locant}");
    if let Some(index) = atoms.iter().position(|atom| atom.id == id) {
        return atoms.get_mut(index);
    }
    atoms.get_mut(locant - 1)
}

fn locant_for_atom(atom: &AtomV1, index: usize) -> usize {
    atom.id
        .strip_prefix('a')
        .and_then(|tail| tail.parse::<usize>().ok())
        .unwrap_or(index + 1)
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
        if bond.kind != BondKind::Single
            && bond.kind != BondKind::Double
            && bond.kind != BondKind::Triple
        {
            continue;
        }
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
) -> (Vec<usize>, Vec<usize>) {
    let mut hetero_locants = Vec::new();
    let mut isotope_locants = Vec::new();
    for (index, atom_index) in path.iter().copied().enumerate() {
        let locant = index + 1;
        for _ in 0..hetero_neighbor_counts[&atom_index] {
            hetero_locants.push(locant);
        }
        if graph.atoms[atom_index].isotope.is_some() {
            isotope_locants.push(locant);
        }
    }
    if hetero_locants.is_empty() {
        (isotope_locants.clone(), isotope_locants)
    } else {
        (hetero_locants, isotope_locants)
    }
}

fn atomic_number_for(element: &str) -> Result<u8, NamingFailure> {
    match element {
        "H" => Ok(1),
        "B" => Ok(5),
        "C" => Ok(6),
        "N" => Ok(7),
        "O" => Ok(8),
        "S" => Ok(16),
        "Cl" => Ok(17),
        "Br" => Ok(35),
        "I" => Ok(53),
        _ => Err(unsupported("unsupported isotope element")),
    }
}

fn element_for_atomic_number(atomic_number: u8) -> Result<&'static str, NamingFailure> {
    match atomic_number {
        1 => Ok("H"),
        5 => Ok("B"),
        6 => Ok("C"),
        7 => Ok("N"),
        8 => Ok("O"),
        16 => Ok("S"),
        17 => Ok("Cl"),
        35 => Ok("Br"),
        53 => Ok("I"),
        _ => Err(unsupported("unsupported isotope element")),
    }
}

fn render_descriptor_list(descriptors: &[IsotopeDescriptor]) -> String {
    let enclosure = descriptors
        .first()
        .map(|descriptor| descriptor.enclosure)
        .unwrap_or(Enclosure::Parentheses);
    let (open, close) = match enclosure {
        Enclosure::Parentheses => ('(', ')'),
        Enclosure::Square => ('[', ']'),
    };
    let body = descriptors
        .iter()
        .map(render_descriptor_item)
        .collect::<Vec<_>>()
        .join(",");
    format!("{open}{body}{close}")
}

fn render_descriptor_item(descriptor: &IsotopeDescriptor) -> String {
    let mut output = String::new();
    if let Some(scope) = descriptor.label_scope {
        output.push_str(match scope {
            LabelScope::General => "G",
            LabelScope::Uniform => "U",
        });
        output.push('-');
    } else if !descriptor.locants.is_empty() {
        output.push_str(
            &descriptor
                .locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
        output.push('-');
    }
    output.push_str(&format!("{}{}", descriptor.mass, descriptor.element));
    if descriptor.count > 1 || descriptor.element == "H" {
        output.push_str(&descriptor.count.to_string());
    }
    if descriptor.deficient {
        output.push_str("-deficient");
    }
    output
}

fn source_section_for(descriptors: &[IsotopeDescriptor]) -> &'static str {
    if descriptors
        .iter()
        .any(|descriptor| descriptor.enclosure == Enclosure::Square)
    {
        if descriptors.iter().any(|descriptor| descriptor.deficient) {
            "P-83.4.3"
        } else if descriptors
            .iter()
            .any(|descriptor| descriptor.label_scope == Some(LabelScope::General))
        {
            "P-83.5.1"
        } else if descriptors
            .iter()
            .any(|descriptor| descriptor.label_scope == Some(LabelScope::Uniform))
        {
            "P-83.5.2"
        } else {
            "P-83.1.2"
        }
    } else if descriptors
        .iter()
        .any(|descriptor| descriptor.element == "H")
    {
        "P-82.2.3"
    } else {
        "P-82.2.1"
    }
}

fn rule_id_for_source(source: &str) -> String {
    format!("en.iupac2013.{}", source.to_ascii_lowercase())
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-8 isotope nomenclature".into(),
    }
}
