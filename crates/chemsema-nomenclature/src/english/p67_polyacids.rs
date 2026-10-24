use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, GraphAssumptionV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::fundamentals::{basic_numerical_term, parse_basic_numerical_term};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6721PolyacidParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Linkage {
    Oxygen,
    Direct,
}

#[derive(Clone, Copy)]
struct PolyacidSpec {
    name: &'static str,
    atomic_number: u8,
    centers: usize,
    linkage: Linkage,
    hydroxy_per_terminal_center: u8,
    hydroxy_per_internal_center: u8,
    oxo_per_center: u8,
    hydride_per_center: u8,
}

#[derive(Clone, Copy)]
struct MetaPolyacidSpec {
    name: &'static str,
    atomic_number: u8,
    hydroxy_count: u8,
    oxo_count: u8,
}

// P-67.2.1, PDF pp. 714-716.  Each entry below is a finite molecular
// structure printed in the retained/preselected-name list.  The table stores
// chemistry (central element, bridge, OH, =O and E-H counts), not an opaque
// name token; `polyacid_graph` constructs the public ChemicalGraphV1.
const PRESELECTED_POLYACIDS: &[PolyacidSpec] = &[
    spec("diboric acid", 5, 2, Linkage::Oxygen, 2, 0, 0, 0),
    spec("hypodiboric acid", 5, 2, Linkage::Direct, 2, 0, 0, 0),
    spec("disilicic acid", 14, 2, Linkage::Oxygen, 3, 0, 0, 0),
    spec("diphosphonic acid", 15, 2, Linkage::Oxygen, 1, 0, 1, 1),
    spec("hypodiphosphonic acid", 15, 2, Linkage::Direct, 1, 0, 1, 1),
    spec("diphosphonous acid", 15, 2, Linkage::Oxygen, 1, 0, 0, 1),
    spec("hypodiphosphonous acid", 15, 2, Linkage::Direct, 1, 0, 0, 1),
    spec("diphosphoric acid", 15, 2, Linkage::Oxygen, 2, 0, 1, 0),
    spec("hypodiphosphoric acid", 15, 2, Linkage::Direct, 2, 0, 1, 0),
    spec("diphosphorous acid", 15, 2, Linkage::Oxygen, 2, 0, 0, 0),
    spec("hypodiphosphorous acid", 15, 2, Linkage::Direct, 2, 0, 0, 0),
    spec("diarsonic acid", 33, 2, Linkage::Oxygen, 1, 0, 1, 1),
    spec("hypodiarsonic acid", 33, 2, Linkage::Direct, 1, 0, 1, 1),
    spec("diarsonous acid", 33, 2, Linkage::Oxygen, 1, 0, 0, 1),
    spec("hypodiarsonous acid", 33, 2, Linkage::Direct, 1, 0, 0, 1),
    spec("diarsoric acid", 33, 2, Linkage::Oxygen, 2, 0, 1, 0),
    spec("hypodiarsoric acid", 33, 2, Linkage::Direct, 2, 0, 1, 0),
    spec("diarsorous acid", 33, 2, Linkage::Oxygen, 2, 0, 0, 0),
    spec("hypodiarsorous acid", 33, 2, Linkage::Direct, 2, 0, 0, 0),
    spec("distibonic acid", 51, 2, Linkage::Oxygen, 1, 0, 1, 1),
    spec("hypodistibonic acid", 51, 2, Linkage::Direct, 1, 0, 1, 1),
    spec("distibonous acid", 51, 2, Linkage::Oxygen, 1, 0, 0, 1),
    spec("hypodistibonous acid", 51, 2, Linkage::Direct, 1, 0, 0, 1),
    spec("distiboric acid", 51, 2, Linkage::Oxygen, 2, 0, 1, 0),
    spec("hypodistiboric acid", 51, 2, Linkage::Direct, 2, 0, 1, 0),
    spec("distiborous acid", 51, 2, Linkage::Oxygen, 2, 0, 0, 0),
    spec("hypodistiborous acid", 51, 2, Linkage::Direct, 2, 0, 0, 0),
    spec("disulfuric acid", 16, 2, Linkage::Oxygen, 1, 0, 2, 0),
    spec("dithionic acid", 16, 2, Linkage::Direct, 1, 0, 2, 0),
    spec("dithionous acid", 16, 2, Linkage::Direct, 1, 0, 1, 0),
    // The terminal centers of the three-center chains carry the printed acid
    // OH groups; the internal center has the separately recorded count.
    spec("triphosphonic acid", 15, 3, Linkage::Oxygen, 1, 0, 1, 1),
    spec("triphosphoric acid", 15, 3, Linkage::Oxygen, 2, 1, 1, 0),
    spec("trisulfuric acid", 16, 3, Linkage::Oxygen, 1, 0, 2, 0),
];

#[derive(Clone, Copy)]
struct HigherPolyacidFamily {
    base_name: &'static str,
    atomic_number: u8,
    hydroxy_per_terminal_center: u8,
    hydroxy_per_internal_center: u8,
    oxo_per_center: u8,
    hydride_per_center: u8,
}

// P-67.2/P-67.2.1, PDF pp. 713 and 716: known higher polynuclear acids use
// the appropriate multiplying prefix for the number of central atoms.  These
// are the three oxygen-bridged valence templates actually established by the
// displayed tri-acids; chain length, rather than another retained-name table,
// supplies tetra-, penta-, and higher members.
const HIGHER_POLYACID_FAMILIES: &[HigherPolyacidFamily] = &[
    HigherPolyacidFamily {
        base_name: "phosphonic acid",
        atomic_number: 15,
        hydroxy_per_terminal_center: 1,
        hydroxy_per_internal_center: 0,
        oxo_per_center: 1,
        hydride_per_center: 1,
    },
    HigherPolyacidFamily {
        base_name: "phosphoric acid",
        atomic_number: 15,
        hydroxy_per_terminal_center: 2,
        hydroxy_per_internal_center: 1,
        oxo_per_center: 1,
        hydride_per_center: 0,
    },
    HigherPolyacidFamily {
        base_name: "sulfuric acid",
        atomic_number: 16,
        hydroxy_per_terminal_center: 1,
        hydroxy_per_internal_center: 0,
        oxo_per_center: 2,
        hydride_per_center: 0,
    },
];

const P67_2_1_MAX_GENERATED_CENTERS: usize = 64;

pub(crate) fn p67_2_1_finite_names() -> impl Iterator<Item = &'static str> {
    PRESELECTED_POLYACIDS.iter().map(|spec| spec.name)
}

// P-67.2.1, PDF pp. 715-716: these `meta` acids are repeating chains rather
// than finite molecules.  ChemicalGraphV1 represents one constitutional
// repeat unit with two ordered single free valences: the central atom accepts
// the preceding bridge oxygen, and the explicit O atom connects to the next
// central atom.  This preserves (-E(...)-O-)n without inventing a value of n.
const META_POLYACIDS: &[MetaPolyacidSpec] = &[
    meta_spec("metaarsoric acid", 33, 1, 1),
    meta_spec("metaarsorous acid", 33, 1, 0),
    meta_spec("metaboric acid", 5, 1, 0),
    meta_spec("metaphosphoric acid", 15, 1, 1),
    meta_spec("metaphosphorous acid", 15, 1, 0),
    meta_spec("metasilicic acid", 14, 2, 0),
    meta_spec("metastiboric acid", 51, 1, 1),
    meta_spec("metastiborous acid", 51, 1, 0),
];

const fn meta_spec(
    name: &'static str,
    atomic_number: u8,
    hydroxy_count: u8,
    oxo_count: u8,
) -> MetaPolyacidSpec {
    MetaPolyacidSpec {
        name,
        atomic_number,
        hydroxy_count,
        oxo_count,
    }
}

const fn spec(
    name: &'static str,
    atomic_number: u8,
    centers: usize,
    linkage: Linkage,
    hydroxy_per_terminal_center: u8,
    hydroxy_per_internal_center: u8,
    oxo_per_center: u8,
    hydride_per_center: u8,
) -> PolyacidSpec {
    PolyacidSpec {
        name,
        atomic_number,
        centers,
        linkage,
        hydroxy_per_terminal_center,
        hydroxy_per_internal_center,
        oxo_per_center,
        hydride_per_center,
    }
}

pub fn name_p67_2_1_preselected_polyacid(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    for spec in PRESELECTED_POLYACIDS {
        let target = polyacid_graph(*spec);
        if graphs_match(graph, &target)? {
            return Ok(result(
                spec.name,
                NameKind::Preferred,
                "selected the retained preselected polyacid name from the actual central-atom chain, bridge type, and terminal acid groups",
            ));
        }
    }
    if let Some(name) = name_higher_polyacid(graph)? {
        return Ok(result(
            &name,
            NameKind::Preferred,
            "counted the oxygen-bridged central-atom chain and applied its basic numerical multiplying prefix to the established phosphonic, phosphoric, or sulfuric polyacid template",
        ));
    }
    Err(unsupported(
        "not one of the finite P-67.2.1 preselected polyacid structures",
    ))
}

pub fn parse_p67_2_1_polyacid(name: &str) -> Result<P6721PolyacidParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.1 name has surrounding whitespace or is empty",
        ));
    }
    let (spec, kind) = if let Some(spec) = PRESELECTED_POLYACIDS
        .iter()
        .copied()
        .find(|spec| spec.name == name)
    {
        (spec, NameKind::Preferred)
    } else if let Some((family, centers)) = parse_higher_polyacid_name(name)? {
        let named = result(
            name,
            NameKind::Preferred,
            "parsed the basic numerical multiplying prefix as the oxygen-bridged central-atom chain length and rebuilt the established higher-polyacid valence template",
        );
        return Ok(P6721PolyacidParseResult {
            graph: higher_polyacid_graph(family, centers),
            canonical_name: name.into(),
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    } else if let Some((preferred, _alias)) = [
        ("diarsoric acid", "diarsenic acid"),
        ("hypodiarsoric acid", "hypodiarsenic acid"),
        ("diarsorous acid", "diarsenous acid"),
        ("hypodiarsorous acid", "hypodiarsenous acid"),
    ]
    .into_iter()
    .find(|(_, alias)| *alias == name)
    {
        (
            PRESELECTED_POLYACIDS
                .iter()
                .copied()
                .find(|spec| spec.name == preferred)
                .expect("P-67.2.1 alias target must exist"),
            NameKind::Systematic,
        )
    } else if let Some(spec) = META_POLYACIDS.iter().copied().find(|spec| spec.name == name) {
        let named = result(
            spec.name,
            NameKind::Systematic,
            "represented the printed (-E(...)-O-)n meta-acid formula as a constitutional repeat unit with two explicit polymer continuation valences",
        );
        return Ok(P6721PolyacidParseResult {
            graph: meta_polyacid_graph(spec)?,
            canonical_name: spec.name.into(),
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    } else {
        return Err(unsupported("not a P-67.2.1 polyacid name"));
    };
    let canonical_name = if kind == NameKind::Preferred {
        spec.name.to_string()
    } else {
        name.to_string()
    };
    let named = result(
        &canonical_name,
        kind,
        if kind == NameKind::Preferred {
            "restored the printed preselected polyacid name"
        } else {
            "retained the printed arsenic general-name synonym rather than replacing the preselected arsoric/arsorous form"
        },
    );
    Ok(P6721PolyacidParseResult {
        graph: polyacid_graph(spec),
        canonical_name,
        decisions: named.decisions,
        kind,
    })
}

fn higher_polyacid_graph(family: HigherPolyacidFamily, centers: usize) -> ChemicalGraphV1 {
    polyacid_graph(PolyacidSpec {
        name: "",
        atomic_number: family.atomic_number,
        centers,
        linkage: Linkage::Oxygen,
        hydroxy_per_terminal_center: family.hydroxy_per_terminal_center,
        hydroxy_per_internal_center: family.hydroxy_per_internal_center,
        oxo_per_center: family.oxo_per_center,
        hydride_per_center: family.hydride_per_center,
    })
}

fn higher_polyacid_name(
    family: HigherPolyacidFamily,
    centers: usize,
) -> Result<String, NamingFailure> {
    Ok(format!(
        "{}{}",
        basic_numerical_term(centers).map_err(invalid)?,
        family.base_name
    ))
}

pub(crate) fn p67_2_1_higher_names_for_center_count(
    centers: usize,
) -> Result<Vec<String>, NamingFailure> {
    if !(3..=P67_2_1_MAX_GENERATED_CENTERS).contains(&centers) {
        return Ok(Vec::new());
    }
    HIGHER_POLYACID_FAMILIES
        .iter()
        .map(|family| higher_polyacid_name(*family, centers))
        .collect()
}

fn name_higher_polyacid(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for family in HIGHER_POLYACID_FAMILIES {
        let centers = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == family.atomic_number)
            .count();
        if !(3..=P67_2_1_MAX_GENERATED_CENTERS).contains(&centers) {
            continue;
        }
        if graphs_match(graph, &higher_polyacid_graph(*family, centers))? {
            return higher_polyacid_name(*family, centers).map(Some);
        }
    }
    Ok(None)
}

fn parse_higher_polyacid_name(
    name: &str,
) -> Result<Option<(HigherPolyacidFamily, usize)>, NamingFailure> {
    for family in HIGHER_POLYACID_FAMILIES {
        let Some(multiplier) = name.strip_suffix(family.base_name) else {
            continue;
        };
        let Ok(centers) = parse_basic_numerical_term(multiplier) else {
            continue;
        };
        if !(3..=P67_2_1_MAX_GENERATED_CENTERS).contains(&centers)
            || higher_polyacid_name(*family, centers)? != name
        {
            continue;
        }
        return Ok(Some((*family, centers)));
    }
    Ok(None)
}

pub fn name_p67_2_1_general_polyacid(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    for (preferred, alias) in [
        ("diarsoric acid", "diarsenic acid"),
        ("hypodiarsoric acid", "hypodiarsenic acid"),
        ("diarsorous acid", "diarsenous acid"),
        ("hypodiarsorous acid", "hypodiarsenous acid"),
    ] {
        let spec = PRESELECTED_POLYACIDS
            .iter()
            .copied()
            .find(|spec| spec.name == preferred)
            .expect("P-67.2.1 alias target must exist");
        let target = polyacid_graph(spec);
        if graphs_match(graph, &target)? {
            return Ok(result(
                alias,
                NameKind::Systematic,
                "selected the printed arsenic general-name synonym for the preselected arsoric/arsorous graph",
            ));
        }
    }
    for spec in META_POLYACIDS {
        if graphs_match(graph, &meta_polyacid_graph(*spec)?)? {
            return Ok(result(
                spec.name,
                NameKind::Systematic,
                "recognized the explicit (-E(...)-O-)n constitutional repeat unit and selected its printed meta-acid general name",
            ));
        }
    }
    Err(unsupported(
        "not a finite P-67.2.1 graph having a printed general-name synonym",
    ))
}

fn meta_polyacid_graph(spec: MetaPolyacidSpec) -> Result<ChemicalGraphV1, NamingFailure> {
    let center_id = "repeat_center".to_string();
    let bridge_id = "repeat_bridge_o".to_string();
    let mut atoms = vec![
        atom(&center_id, spec.atomic_number, 0),
        atom(&bridge_id, 8, 0),
    ];
    let mut bonds = vec![bond(
        "repeat_bridge_bond",
        &center_id,
        &bridge_id,
        BondKind::Single,
    )];
    for index in 0..spec.hydroxy_count {
        let id = format!("repeat_hydroxy_{}", index + 1);
        atoms.push(atom(&id, 8, 1));
        bonds.push(bond(
            &format!("repeat_hydroxy_bond_{}", index + 1),
            &center_id,
            &id,
            BondKind::Single,
        ));
    }
    for index in 0..spec.oxo_count {
        let id = format!("repeat_oxo_{}", index + 1);
        atoms.push(atom(&id, 8, 0));
        bonds.push(bond(
            &format!("repeat_oxo_bond_{}", index + 1),
            &center_id,
            &id,
            BondKind::Double,
        ));
    }
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "repeat_unit".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![
                FreeValenceSiteV1 {
                    atom: center_id,
                    order: FreeValenceOrderV1::Single,
                },
                FreeValenceSiteV1 {
                    atom: bridge_id,
                    order: FreeValenceOrderV1::Single,
                },
            ],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn graphs_match(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    // Most inverse routes hand this module a graph produced by the same
    // constructor; preserve that O(n) fast path.  For external graphs, reject
    // impossible candidates by atom and bond inventory before invoking the
    // fully general (and necessarily more expensive) graph-isomorphism search.
    if left == right {
        return Ok(true);
    }
    if left.atoms.len() != right.atoms.len()
        || left.bonds.len() != right.bonds.len()
        || atom_inventory(left) != atom_inventory(right)
        || bond_inventory(left) != bond_inventory(right)
        || local_environment_inventory(left) != local_environment_inventory(right)
    {
        return Ok(false);
    }
    left.is_isomorphic_to(right).map_err(invalid)
}

fn atom_inventory(graph: &ChemicalGraphV1) -> Vec<(u8, Option<u16>, i16, u8, u8)> {
    let mut inventory = graph
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.atomic_number,
                atom.isotope,
                atom.formal_charge,
                atom.implicit_hydrogens,
                match atom.radical {
                    RadicalState::None => 0,
                    RadicalState::Singlet => 1,
                    RadicalState::Doublet => 2,
                    RadicalState::Triplet => 3,
                    RadicalState::Quartet => 4,
                },
            )
        })
        .collect::<Vec<_>>();
    inventory.sort_by_key(|entry| (entry.0, entry.1.unwrap_or(0), entry.2, entry.3, entry.4));
    inventory
}

fn local_environment_inventory(graph: &ChemicalGraphV1) -> Vec<(u8, u8, Vec<(u8, u8, u8)>)> {
    let mut inventory = graph
        .atoms
        .iter()
        .map(|atom| {
            let mut neighbors = graph
                .bonds
                .iter()
                .filter_map(|bond| {
                    let neighbor_id = if bond.atoms[0] == atom.id {
                        Some(&bond.atoms[1])
                    } else if bond.atoms[1] == atom.id {
                        Some(&bond.atoms[0])
                    } else {
                        None
                    }?;
                    let neighbor = graph
                        .atoms
                        .iter()
                        .find(|candidate| candidate.id == neighbor_id.as_str())?;
                    Some((
                        neighbor.atomic_number,
                        neighbor.implicit_hydrogens,
                        bond_kind_code(bond.kind),
                    ))
                })
                .collect::<Vec<_>>();
            neighbors.sort();
            (atom.atomic_number, atom.implicit_hydrogens, neighbors)
        })
        .collect::<Vec<_>>();
    inventory.sort();
    inventory
}

fn bond_inventory(graph: &ChemicalGraphV1) -> Vec<BondKind> {
    let mut inventory = graph.bonds.iter().map(|bond| bond.kind).collect::<Vec<_>>();
    inventory.sort_by_key(|kind| bond_kind_code(*kind));
    inventory
}

fn bond_kind_code(kind: BondKind) -> u8 {
    match kind {
        BondKind::Single => 1,
        BondKind::Double => 2,
        BondKind::Triple => 3,
        BondKind::Quadruple => 4,
        BondKind::Aromatic => 5,
        BondKind::Dative => 6,
    }
}

fn polyacid_graph(spec: PolyacidSpec) -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut bond_index = 1usize;
    for center in 0..spec.centers {
        let center_id = format!("e{}", center + 1);
        atoms.push(atom(
            &center_id,
            spec.atomic_number,
            spec.hydride_per_center,
        ));
        let hydroxy_count = if center == 0 || center + 1 == spec.centers {
            spec.hydroxy_per_terminal_center
        } else {
            spec.hydroxy_per_internal_center
        };
        for ligand in 0..hydroxy_count {
            let oxygen_id = format!("oh{}_{}", center + 1, ligand + 1);
            atoms.push(atom(&oxygen_id, 8, 1));
            bonds.push(bond(
                &format!("b{bond_index}"),
                &center_id,
                &oxygen_id,
                BondKind::Single,
            ));
            bond_index += 1;
        }
        for ligand in 0..spec.oxo_per_center {
            let oxygen_id = format!("oxo{}_{}", center + 1, ligand + 1);
            atoms.push(atom(&oxygen_id, 8, 0));
            bonds.push(bond(
                &format!("b{bond_index}"),
                &center_id,
                &oxygen_id,
                BondKind::Double,
            ));
            bond_index += 1;
        }
    }
    for center in 0..spec.centers.saturating_sub(1) {
        let left = format!("e{}", center + 1);
        let right = format!("e{}", center + 2);
        match spec.linkage {
            Linkage::Direct => {
                bonds.push(bond(
                    &format!("b{bond_index}"),
                    &left,
                    &right,
                    BondKind::Single,
                ));
            }
            Linkage::Oxygen => {
                let bridge = format!("bridge{}", center + 1);
                atoms.push(atom(&bridge, 8, 0));
                bonds.push(bond(
                    &format!("b{bond_index}"),
                    &left,
                    &bridge,
                    BondKind::Single,
                ));
                bond_index += 1;
                bonds.push(bond(
                    &format!("b{bond_index}"),
                    &bridge,
                    &right,
                    BondKind::Single,
                ));
            }
        }
        bond_index += 1;
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: Vec::new(),
        assumptions: Vec::<GraphAssumptionV1>::new(),
    }
}

fn validate_single_graph(graph: &ChemicalGraphV1) -> Result<(), NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    Ok(())
}

fn result(name: &str, kind: NameKind, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-67.2.1".into(),
            source_section: "P-67.2.1".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, a: &str, b: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [a.into(), b.into()],
        kind,
        dative_direction: None,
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
        rule_area: "P-67.2.1 preselected di- and polynuclear noncarbon oxoacids".into(),
    }
}
