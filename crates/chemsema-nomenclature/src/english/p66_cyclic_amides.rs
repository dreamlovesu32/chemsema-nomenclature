//! P-66.1.5 lactams, lactims, sultams, sultims, and cyclic sulfinamides.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, IndexedGraph,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6615ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    LactamPseudoketone,
    LactamAcidClass,
    LactimPseudoketone,
    LactimAcidClass,
    SultamHeterone,
    SultamTerm,
    SultamOxide,
    SultimHeterone,
    SultimTerm,
    SultimOxide,
    CyclicSulfinamideHeterocycle,
    CyclicSulfinamideOxide,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.5.1: heterocyclic pseudoketones are PINs; lactam/lactim
    // acid-class constructions remain general alternatives.
    pin(
        "pyrrolidin-2-one",
        "N1C(CCC1)=O",
        Method::LactamPseudoketone,
    ),
    general("butano-4-lactam", "N1C(CCC1)=O", Method::LactamAcidClass),
    pin(
        "1-azacyclotridecan-2-one",
        "N1C(CCCCCCCCCCC1)=O",
        Method::LactamPseudoketone,
    ),
    general(
        "dodecano-12-lactam",
        "N1C(CCCCCCCCCCC1)=O",
        Method::LactamAcidClass,
    ),
    pin(
        "3,4,5,6-tetrahydropyridin-2-ol",
        "N1=C(CCCC1)O",
        Method::LactimPseudoketone,
    ),
    general("pentano-5-lactim", "N1=C(CCCC1)O", Method::LactimAcidClass),
    pin(
        "3,4,5,6,7,8-hexahydroazocin-2-ol",
        "N1=C(CCCCCC1)O",
        Method::LactimPseudoketone,
    ),
    general(
        "1,2-didehydrooctano-7-lactam",
        "N1=C(CCCCCC1)O",
        Method::LactamAcidClass,
    ),
    general(
        "heptano-7-lactim",
        "N1=C(CCCCCC1)O",
        Method::LactimAcidClass,
    ),
    // P-66.1.5.2.1: three permitted routes for sultams; method (1) is PIN.
    pin(
        "1λ6-naphtho[1,8-cd][1,2]thiazole-1,1(2H)-dione",
        "S1(NC2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultamHeterone,
    ),
    general(
        "naphthalene-1,8-sultam",
        "S1(NC2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultamTerm,
    ),
    general(
        "2H-naphtho[1,8-cd][1,2]thiazole 1,1-dioxide",
        "S1(NC2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultamOxide,
    ),
    pin(
        "1λ6,2-thiazinane-1,1-dione",
        "S1(NCCCC1)(=O)=O",
        Method::SultamHeterone,
    ),
    general("butane-1,4-sultam", "S1(NCCCC1)(=O)=O", Method::SultamTerm),
    general(
        "1,2-thiazinane 1,1-dioxide",
        "S1(NCCCC1)(=O)=O",
        Method::SultamOxide,
    ),
    // P-66.1.5.2.2: sultims are sultam tautomers and use the same three
    // methods, replacing "sultam" by "sultim" in method (2).
    pin(
        "1-hydroxy-4,5-dihydro-3H-1λ6,2-thiazol-1-one",
        "OS1(=NCCC1)=O",
        Method::SultimHeterone,
    ),
    general("propane-1,3-sultim", "OS1(=NCCC1)=O", Method::SultimTerm),
    general(
        "1-hydroxy-4,5-dihydro-3H-1λ4,2-thiazole 1-oxide",
        "OS1(=NCCC1)=O",
        Method::SultimOxide,
    ),
    pin(
        "1-hydroxy-1λ6-thia-2-azacyclododec-1-en-1-one",
        "OS1(=NCCCCCCCCCC1)=O",
        Method::SultimHeterone,
    ),
    general(
        "decane-1,10-sultim",
        "OS1(=NCCCCCCCCCC1)=O",
        Method::SultimTerm,
    ),
    general(
        "1-hydroxy-1λ4-thia-2-azacyclododec-1-ene 1-oxide",
        "OS1(=NCCCCCCCCCC1)=O",
        Method::SultimOxide,
    ),
    // P-66.1.5.2.3: cyclic amides of amino sulfinic acids and their
    // tautomers are named as heterocycles, not with sultam/sultim class terms.
    pin(
        "1λ4,2-thiazinan-1-one",
        "S1(NCCCC1)=O",
        Method::CyclicSulfinamideHeterocycle,
    ),
    general(
        "1,2-thiazinane 1-oxide",
        "S1(NCCCC1)=O",
        Method::CyclicSulfinamideOxide,
    ),
    pin(
        "3,4,5,6-tetrahydro-1λ4,2-thiazin-1-ol",
        "S1(=NCCCC1)O",
        Method::CyclicSulfinamideHeterocycle,
    ),
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn name_p66_1_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_5_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if let Some(ring_size) = saturated_lactam_ring_size(graph)? {
        let name = match kind {
            NameKind::Preferred => preferred_lactam_name(ring_size),
            NameKind::Systematic => general_lactam_name(ring_size),
            _ => None,
        };
        if let Some(name) = name {
            return Ok(generated_lactam_result(&name, kind));
        }
    }
    if kind == NameKind::Systematic
        && let Some(ring_size) = saturated_lactim_ring_size(graph)?
        && let Some(name) = general_lactim_name(ring_size)
    {
        return Ok(generated_lactim_result(&name));
    }
    if let Some(ring_size) = saturated_sultam_ring_size(graph)? {
        let name = match kind {
            NameKind::Preferred => preferred_sultam_name(ring_size),
            NameKind::Systematic => general_sultam_name(ring_size),
            _ => None,
        };
        if let Some(name) = name {
            return Ok(generated_sultam_result(&name, kind));
        }
    }
    if let Some(ring_size) = saturated_sultim_ring_size(graph)? {
        let name = match kind {
            NameKind::Preferred => preferred_sultim_name(ring_size),
            NameKind::Systematic => general_sultim_name(ring_size),
            _ => None,
        };
        if let Some(name) = name {
            return Ok(generated_sultim_result(&name, kind));
        }
    }
    if let Some(ring_size) = saturated_cyclic_sulfinamide_ring_size(graph)? {
        let name = match kind {
            NameKind::Preferred => preferred_cyclic_sulfinamide_name(ring_size),
            NameKind::Systematic => general_cyclic_sulfinamide_name(ring_size),
            _ => None,
        };
        if let Some(name) = name {
            return Ok(generated_cyclic_sulfinamide_result(&name, kind));
        }
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.5 structures",
    ))
}

pub(crate) fn parse_p66_1_5(name: &str, kind: NameKind) -> Result<P6615ParseResult, NamingFailure> {
    if let Some(source) = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        let graph = source_graph(source)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let ring_size = (3..=32).find(|size| match kind {
        NameKind::Preferred => preferred_lactam_name(*size).as_deref() == Some(name),
        NameKind::Systematic => general_lactam_name(*size).as_deref() == Some(name),
        _ => false,
    });
    if let Some(ring_size) = ring_size {
        let graph = saturated_lactam_graph(ring_size)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Systematic
        && let Some(ring_size) =
            (3..=32).find(|size| general_lactim_name(*size).as_deref() == Some(name))
    {
        let graph = saturated_lactim_graph(ring_size)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let sultam_size = (5..=32).find(|size| match kind {
        NameKind::Preferred => preferred_sultam_name(*size).as_deref() == Some(name),
        NameKind::Systematic => general_sultam_name(*size).as_deref() == Some(name),
        _ => false,
    });
    if let Some(ring_size) = sultam_size {
        let graph = saturated_sultam_graph(ring_size)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let sultim_size = (5..=32).find(|size| match kind {
        NameKind::Preferred => preferred_sultim_name(*size).as_deref() == Some(name),
        NameKind::Systematic => general_sultim_name(*size).as_deref() == Some(name),
        _ => false,
    });
    if let Some(ring_size) = sultim_size {
        let graph = saturated_sultim_graph(ring_size)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let sulfinamide_size = (5..=10).find(|size| match kind {
        NameKind::Preferred => preferred_cyclic_sulfinamide_name(*size).as_deref() == Some(name),
        NameKind::Systematic => general_cyclic_sulfinamide_name(*size).as_deref() == Some(name),
        _ => false,
    });
    if let Some(ring_size) = sulfinamide_size {
        let graph = saturated_cyclic_sulfinamide_graph(ring_size)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6615ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported(
        "name is not in the implemented P-66.1.5 grammar",
    ))
}

fn saturated_lactam_ring_size(graph: &ChemicalGraphV1) -> Result<Option<usize>, NamingFailure> {
    if !graph.stereo.is_empty() || graph.components.len() != 1 || graph.atoms.len() < 4 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let oxygens = (0..indexed.atoms.len())
        .filter(|index| {
            indexed.atoms[*index].atomic_number == 8
                && indexed.adjacency[*index].len() == 1
                && indexed.bond_kind(*index, indexed.adjacency[*index][0]) == Some(BondKind::Double)
        })
        .collect::<Vec<_>>();
    if oxygens.len() != 1 {
        return Ok(None);
    }
    let oxygen = oxygens[0];
    let carbonyl = indexed.adjacency[oxygen][0];
    if indexed.atoms[carbonyl].atomic_number != 6 {
        return Ok(None);
    }
    let core = (0..indexed.atoms.len())
        .filter(|index| *index != oxygen)
        .collect::<std::collections::HashSet<_>>();
    if core
        .iter()
        .filter(|index| indexed.atoms[**index].atomic_number == 7)
        .count()
        != 1
        || core
            .iter()
            .any(|index| !matches!(indexed.atoms[*index].atomic_number, 6 | 7))
        || indexed.adjacency[carbonyl]
            .iter()
            .copied()
            .filter(|neighbor| {
                core.contains(neighbor) && indexed.atoms[*neighbor].atomic_number == 7
            })
            .count()
            != 1
        || graph.bonds.iter().any(|bond| {
            let left = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            core.contains(&left) && core.contains(&right) && bond.kind != BondKind::Single
        })
    {
        return Ok(None);
    }
    // P-66.1.5.1: every skeletal atom of the unmodified lactam
    // must lie on the same actual cycle. Edge count alone also admits
    // an N-acyl smaller ring with a pendant carbonyl/alkyl branch.
    if core.iter().any(|id|indexed.adjacency[*id].iter().filter(|n|core.contains(n)).count()!=2) {return Ok(None);}
    let mut reached=std::collections::HashSet::new();let mut pending=vec![carbonyl];
    while let Some(id)=pending.pop(){if !reached.insert(id){continue;}pending.extend(indexed.adjacency[id].iter().copied().filter(|n|core.contains(n)));}
    if reached!=core {return Ok(None);}
    let ring_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            core.contains(&left) && core.contains(&right)
        })
        .count();
    (ring_edges == core.len())
        .then_some(core.len())
        .map_or(Ok(None), |size| Ok(Some(size)))
}

fn preferred_lactam_name(ring_size: usize) -> Option<String> {
    let retained = match ring_size {
        3 => Some("aziridin"),
        4 => Some("azetidin"),
        5 => Some("pyrrolidin"),
        6 => Some("piperidin"),
        7 => Some("azepan"),
        8 => Some("azocan"),
        _ => None,
    };
    if let Some(parent) = retained {
        return Some(format!("{parent}-2-one"));
    }
    let alkane = super::alkane::alkane_parent_name(ring_size)?;
    Some(format!(
        "1-azacyclo{}-2-one",
        alkane.strip_suffix('e').expect("alkane ends in e")
    ))
}

fn general_lactam_name(ring_size: usize) -> Option<String> {
    let carbon_count = ring_size.checked_sub(1)?;
    let alkane = super::alkane::alkane_parent_name(carbon_count)?;
    Some(format!(
        "{}o-{carbon_count}-lactam",
        alkane.strip_suffix('e').expect("alkane ends in e")
    ))
}

// P-66.1.5.1/P-22.2: intrinsic simple ring stems and the acid-class
// morphology construct the actual ring; no forward-name enumeration admits input.
pub(super) fn direct_simple_lactam_source(name: &str) -> Result<Option<(ChemicalGraphV1, super::general::NameDesignation)>, NamingFailure> {
    use super::general::NameDesignation as D;
    let size = name.strip_suffix("-2-one").and_then(|stem| match stem {
        "aziridin" => Some(3), "azetidin" => Some(4), "pyrrolidin" => Some(5),
        "piperidin" => Some(6), "azepan" => Some(7), "azocan" => Some(8), _ => None,
    });
    if let Some(size) = size {return Ok(Some((saturated_lactam_graph(size)?, D::Preferred)));}
    let Some(body) = name.strip_suffix("-lactam") else {return Ok(None);};
    let Some((acid, locant)) = body.rsplit_once('-') else {return Ok(None);};
    let Some(root) = acid.strip_suffix("ano") else {return Ok(None);};
    let Some(count) = super::alkane::parse_alkane_root(root) else {return Ok(None);};
    // P-66.1.5.1: this source operation closes terminal N to the acid
    // carbon. Internal/substituted closures belong to the general ring plan.
    if !(2..=7).contains(&count) || locant != count.to_string() {return Ok(None);}
    Ok(Some((saturated_lactam_graph(count + 1)?, D::GeneralSystematic)))
}

fn saturated_lactam_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if ring_size < 3 {
        return Err(invalid(
            "P-66.1.5 lactam ring requires at least three skeletal atoms",
        ));
    }
    let mut atoms = Vec::with_capacity(ring_size + 1);
    atoms.push(AtomV1 {
        id: "p6615-n1".into(),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    atoms.push(AtomV1 {
        id: "p6615-c2".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    for index in 2..ring_size {
        atoms.push(AtomV1 {
            id: format!("p6615-c{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    atoms.push(AtomV1 {
        id: "p6615-o".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let mut bonds = Vec::with_capacity(ring_size + 1);
    for index in 0..ring_size {
        bonds.push(BondV1 {
            id: format!("p6615-rb{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % ring_size].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    bonds.push(BondV1 {
        id: "p6615-ob".into(),
        atoms: [atoms[1].id.clone(), atoms[ring_size].id.clone()],
        kind: BondKind::Double,
        dative_direction: None,
    });
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6615-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_lactam_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(), language: NamingLanguage::English, kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.5.1.saturated-lactam.generated".into(),
            source_section: if kind == NameKind::Preferred { "P-66.1.5.1/P-64.3" } else { "P-66.1.5.1" }.into(),
            summary: if kind == NameKind::Preferred {
                "recognized a saturated monocyclic lactam and selected the heterocyclic pseudoketone PIN"
            } else {
                "recognized a saturated monocyclic lactam and generated the permitted amino-acid-parent lactam name"
            }.into(),
        }], warnings: Vec::new(),
    }
}

fn saturated_lactim_ring_size(graph: &ChemicalGraphV1) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.5.1: the lactim tautomer has a ring C=N bond and an OH group
    // on that carbon. The acid-parent class name is mechanically available
    // for this saturated monocyclic family even where a preferred
    // heterocyclic parent requires a separate P-22 realization.
    if !graph.stereo.is_empty() || graph.components.len() != 1 || graph.atoms.len() < 4 {
        return Ok(None);
    }
    for ring_size in 3..=32 {
        if graph.atoms.len() == ring_size + 1
            && graph
                .is_isomorphic_to(&saturated_lactim_graph(ring_size)?)
                .map_err(invalid)?
        {
            return Ok(Some(ring_size));
        }
    }
    Ok(None)
}

fn general_lactim_name(ring_size: usize) -> Option<String> {
    let carbon_count = ring_size.checked_sub(1)?;
    let alkane = super::alkane::alkane_parent_name(carbon_count)?;
    Some(format!(
        "{}o-{carbon_count}-lactim",
        alkane.strip_suffix('e').expect("alkane ends in e")
    ))
}

fn saturated_lactim_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if ring_size < 3 {
        return Err(invalid(
            "P-66.1.5 lactim ring requires at least three skeletal atoms",
        ));
    }
    let mut atoms = Vec::with_capacity(ring_size + 1);
    atoms.push(AtomV1 {
        id: "p6615-lactim-n1".into(),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    atoms.push(AtomV1 {
        id: "p6615-lactim-c2".into(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    for index in 2..ring_size {
        atoms.push(AtomV1 {
            id: format!("p6615-lactim-c{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    atoms.push(AtomV1 {
        id: "p6615-lactim-o".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    let mut bonds = Vec::with_capacity(ring_size + 1);
    for index in 0..ring_size {
        bonds.push(BondV1 {
            id: format!("p6615-lactim-rb{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % ring_size].id.clone(),
            ],
            kind: if index == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    bonds.push(BondV1 {
        id: "p6615-lactim-oh".into(),
        atoms: [atoms[1].id.clone(), atoms[ring_size].id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6615-lactim-component".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_lactim_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.5.1.saturated-lactim.general.generated".into(),
            source_section: "P-66.1.5.1".into(),
            summary: "recognized the cyclic hydroxy-imine tautomer and generated the permitted acid-parent lactim class name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn saturated_sultam_ring_size(graph: &ChemicalGraphV1) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.5.2.1: a sultam is the intramolecular sulfonamide obtained from
    // an amino sulfonic acid.  For this open saturated family, require one
    // ring S(VI), one adjacent ring N, two terminal S=O atoms, and otherwise
    // carbon-only single-bonded ring skeleton; this keeps the class predicate
    // separate from the sulfinamide/sultim cases in P-66.1.5.2.2-.3.
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sulfurs = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 16)
        .collect::<Vec<_>>();
    if sulfurs.len() != 1 {
        return Ok(None);
    }
    let sulfur = sulfurs[0];
    let oxygens = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        })
        .collect::<std::collections::HashSet<_>>();
    if oxygens.len() != 2 {
        return Ok(None);
    }
    let core = (0..indexed.atoms.len())
        .filter(|index| !oxygens.contains(index))
        .collect::<std::collections::HashSet<_>>();
    if !(5..=32).contains(&core.len())
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 7)
            .count()
            != 1
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 16)
            .count()
            != 1
        || core
            .iter()
            .any(|index| !matches!(indexed.atoms[*index].atomic_number, 6 | 7 | 16))
        || indexed.adjacency[sulfur]
            .iter()
            .copied()
            .filter(|neighbor| {
                core.contains(neighbor) && indexed.atoms[*neighbor].atomic_number == 7
            })
            .count()
            != 1
    {
        return Ok(None);
    }
    let ring_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            core.contains(&left) && core.contains(&right) && bond.kind == BondKind::Single
        })
        .count();
    Ok((ring_edges == core.len()).then_some(core.len()))
}

fn preferred_sultam_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.1 method (1), which the section selects for PINs: name the
    // saturated S,N heterocycle by the heterone method and state λ6 at sulfur.
    let parent = saturated_sn_ring_parent(ring_size);
    if let Some(parent) = parent {
        return Some(format!("1λ6,2-{parent}-1,1-dione"));
    }
    // P-66.1.5.2.1 method (1) remains the preferred heterone method for
    // rings beyond the Hantzsch-Widman size range. P-22 skeletal replacement
    // supplies the saturated thia/aza cycloalkane parent, parallel to the
    // large-ring sultim construction immediately below.
    if ring_size > 10 {
        let alkane = super::alkane::alkane_parent_name(ring_size)?;
        return Some(format!("1λ6-thia-2-azacyclo{alkane}-1,1-dione"));
    }
    None
}

fn general_sultam_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.1 method (2): use the acyclic carbon parent and cite the
    // sulfonyl attachment locant before the amino attachment locant.
    let carbons = ring_size.checked_sub(2)?;
    let alkane = super::alkane::alkane_parent_name(carbons)?;
    Some(format!("{alkane}-1,{carbons}-sultam"))
}

fn saturated_sultam_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(5..=32).contains(&ring_size) {
        return Err(invalid(
            "P-66.1.5 saturated sultam generator supports ring sizes 5-32",
        ));
    }
    let mut atoms = vec![
        AtomV1 {
            id: "p6615-s1".into(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "p6615-n2".into(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        },
    ];
    for index in 2..ring_size {
        atoms.push(AtomV1 {
            id: format!("p6615-sc{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    for ordinal in 1..=2 {
        atoms.push(AtomV1 {
            id: format!("p6615-so{ordinal}"),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
    }
    let mut bonds = Vec::new();
    for index in 0..ring_size {
        bonds.push(BondV1 {
            id: format!("p6615-srb{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % ring_size].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    for ordinal in 0..2 {
        bonds.push(BondV1 {
            id: format!("p6615-sob{}", ordinal + 1),
            atoms: [atoms[0].id.clone(), atoms[ring_size + ordinal].id.clone()],
            kind: BondKind::Double,
            dative_direction: None,
        });
    }
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6615-sultam-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_sultam_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult { name: name.into(), language: NamingLanguage::English, kind, rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN, decisions: vec![RuleDecision {
        rule_id: "en.iupac2013.p66.1.5.2.1.saturated-sultam.generated".into(),
        source_section: "P-66.1.5.2.1".into(),
        summary: if kind == NameKind::Preferred { "recognized a saturated monocyclic sultam and selected the heterocyclic heterone method" } else { "recognized a saturated monocyclic sultam and generated the locanted sultam class-term name" }.into(),
    }], warnings: Vec::new() }
}

fn saturated_sultim_ring_size(graph: &ChemicalGraphV1) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.5.2.2: a sultim is the tautomer of a sultam in which sulfur
    // bears one hydroxy group and one oxo group and is double-bonded to the
    // ring nitrogen.  Keep this predicate distinct from both S(VI) sultams
    // and the one-oxygen S(IV) amino-sulfinic-acid rings of P-66.1.5.2.3.
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sulfurs = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 16)
        .collect::<Vec<_>>();
    if sulfurs.len() != 1 {
        return Ok(None);
    }
    let sulfur = sulfurs[0];
    let oxo = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        })
        .collect::<Vec<_>>();
    let hydroxy = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Single)
                && indexed.adjacency[*neighbor].len() == 1
                && indexed.atoms[*neighbor].implicit_hydrogens == 1
        })
        .collect::<Vec<_>>();
    let nitrogens = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Double)
        })
        .collect::<Vec<_>>();
    if oxo.len() != 1 || hydroxy.len() != 1 || nitrogens.len() != 1 {
        return Ok(None);
    }
    let terminal_oxygens = [oxo[0], hydroxy[0]]
        .into_iter()
        .collect::<std::collections::HashSet<_>>();
    let core = (0..indexed.atoms.len())
        .filter(|index| !terminal_oxygens.contains(index))
        .collect::<std::collections::HashSet<_>>();
    if !(5..=32).contains(&core.len())
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 7)
            .count()
            != 1
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 16)
            .count()
            != 1
        || core
            .iter()
            .any(|index| !matches!(indexed.atoms[*index].atomic_number, 6 | 7 | 16))
    {
        return Ok(None);
    }
    let ring_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            core.contains(&left) && core.contains(&right)
        })
        .count();
    Ok((ring_edges == core.len()).then_some(core.len()))
}

fn preferred_sultim_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.2 applies the same method (1) priority as for sultams.  The
    // directly printed five-membered name remains in SOURCE_NAMES.  Above the
    // Hantzsch-Widman ring-size range, P-22 skeletal replacement gives an
    // unambiguous thia/aza parent, as illustrated by the 12-membered example.
    if (6..=10).contains(&ring_size) {
        let parent = unsaturated_sn_ring_parent(ring_size)?;
        let hydrogen_locants = (3..=ring_size)
            .map(|locant| locant.to_string())
            .collect::<Vec<_>>()
            .join(",");
        let multiplier = match ring_size - 2 {
            4 => "tetra",
            5 => "penta",
            6 => "hexa",
            7 => "hepta",
            8 => "octa",
            _ => return None,
        };
        return Some(format!(
            "1-hydroxy-{hydrogen_locants}-{multiplier}hydro-1λ6,2-{}-1-one",
            parent
                .strip_suffix('e')
                .expect("mancude Hantzsch-Widman parent ends in e")
        ));
    }
    let alkane = super::alkane::alkane_parent_name(ring_size)?;
    Some(format!(
        "1-hydroxy-1λ6-thia-2-azacyclo{}-1-en-1-one",
        alkane
            .strip_suffix("ane")
            .expect("saturated alkane parent ends in ane")
    ))
}

fn general_sultim_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.2 method (2): replace the sultam class term by sultim while
    // retaining the ordered sulfonyl-first attachment locants.
    let carbons = ring_size.checked_sub(2)?;
    let alkane = super::alkane::alkane_parent_name(carbons)?;
    Some(format!("{alkane}-1,{carbons}-sultim"))
}

fn saturated_sultim_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(5..=32).contains(&ring_size) {
        return Err(invalid(
            "P-66.1.5 saturated sultim generator supports ring sizes 5-32",
        ));
    }
    let mut atoms = vec![
        AtomV1 {
            id: "p6615-si-s1".into(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "p6615-si-n2".into(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
    ];
    for index in 2..ring_size {
        atoms.push(AtomV1 {
            id: format!("p6615-si-c{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    atoms.push(AtomV1 {
        id: "p6615-si-oxo".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    atoms.push(AtomV1 {
        id: "p6615-si-hydroxy".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    let mut bonds = Vec::new();
    for index in 0..ring_size {
        bonds.push(BondV1 {
            id: format!("p6615-si-rb{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % ring_size].id.clone(),
            ],
            kind: if index == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    bonds.push(BondV1 {
        id: "p6615-si-oxo-bond".into(),
        atoms: [atoms[0].id.clone(), atoms[ring_size].id.clone()],
        kind: BondKind::Double,
        dative_direction: None,
    });
    bonds.push(BondV1 {
        id: "p6615-si-hydroxy-bond".into(),
        atoms: [atoms[0].id.clone(), atoms[ring_size + 1].id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6615-sultim-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_sultim_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.5.2.2.saturated-sultim.generated".into(),
            source_section: if kind == NameKind::Preferred {
                "P-66.1.5.2.2/P-22"
            } else {
                "P-66.1.5.2.2"
            }
            .into(),
            summary: if kind == NameKind::Preferred {
                "recognized a large saturated monocyclic sultim and selected the heterocyclic skeletal-replacement heterone name"
            } else {
                "recognized a saturated monocyclic sultim and generated the locanted sultim class-term name"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn saturated_cyclic_sulfinamide_ring_size(
    graph: &ChemicalGraphV1,
) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.5.2.3: cyclic amides of amino sulfinic acids contain S(IV),
    // hence exactly one terminal S=O group and a single S-N ring bond.  They
    // are named as heterocycles, explicitly not with sultam/sultim terms.
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let sulfurs = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 16)
        .collect::<Vec<_>>();
    if sulfurs.len() != 1 {
        return Ok(None);
    }
    let sulfur = sulfurs[0];
    let oxygens = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        })
        .collect::<Vec<_>>();
    let nitrogens = indexed.adjacency[sulfur]
        .iter()
        .copied()
        .filter(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Single)
        })
        .collect::<Vec<_>>();
    if oxygens.len() != 1 || nitrogens.len() != 1 {
        return Ok(None);
    }
    let core = (0..indexed.atoms.len())
        .filter(|index| *index != oxygens[0])
        .collect::<std::collections::HashSet<_>>();
    if !(5..=10).contains(&core.len())
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 7)
            .count()
            != 1
        || core
            .iter()
            .filter(|index| indexed.atoms[**index].atomic_number == 16)
            .count()
            != 1
        || core
            .iter()
            .any(|index| !matches!(indexed.atoms[*index].atomic_number, 6 | 7 | 16))
    {
        return Ok(None);
    }
    let ring_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = indexed
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            core.contains(&left) && core.contains(&right) && bond.kind == BondKind::Single
        })
        .count();
    Ok((ring_edges == core.len()).then_some(core.len()))
}

fn saturated_sn_ring_parent(ring_size: usize) -> Option<&'static str> {
    match ring_size {
        5 => Some("thiazolidine"),
        6 => Some("thiazinane"),
        7 => Some("thiazepane"),
        8 => Some("thiazocane"),
        9 => Some("thiazonane"),
        10 => Some("thiazecane"),
        _ => None,
    }
}

fn unsaturated_sn_ring_parent(ring_size: usize) -> Option<&'static str> {
    match ring_size {
        5 => Some("thiazole"),
        6 => Some("thiazine"),
        7 => Some("thiazepine"),
        8 => Some("thiazocine"),
        9 => Some("thiazonine"),
        10 => Some("thiazecine"),
        _ => None,
    }
}

fn preferred_cyclic_sulfinamide_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.3 heterone method: the S(IV) lambda state is λ4 and the
    // terminal e of the saturated heterocycle is elided before `-1-one`.
    let parent = saturated_sn_ring_parent(ring_size)?;
    Some(format!(
        "1λ4,2-{}-1-one",
        parent
            .strip_suffix('e')
            .expect("saturated heterocycle parent ends in e")
    ))
}

fn general_cyclic_sulfinamide_name(ring_size: usize) -> Option<String> {
    // P-66.1.5.2.3 permits the heterocycle functional-class oxide form, but
    // not a `sultam` or `sultim` class name for this S(IV) family.
    Some(format!(
        "1,2-{} 1-oxide",
        saturated_sn_ring_parent(ring_size)?
    ))
}

fn saturated_cyclic_sulfinamide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(5..=10).contains(&ring_size) {
        return Err(invalid(
            "P-66.1.5 saturated cyclic sulfinamide generator supports ring sizes 5-10",
        ));
    }
    let mut atoms = vec![
        AtomV1 {
            id: "p6615-sf-s1".into(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "p6615-sf-n2".into(),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        },
    ];
    for index in 2..ring_size {
        atoms.push(AtomV1 {
            id: format!("p6615-sf-c{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
    }
    atoms.push(AtomV1 {
        id: "p6615-sf-o".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let mut bonds = Vec::new();
    for index in 0..ring_size {
        bonds.push(BondV1 {
            id: format!("p6615-sf-rb{}", index + 1),
            atoms: [
                atoms[index].id.clone(),
                atoms[(index + 1) % ring_size].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    bonds.push(BondV1 {
        id: "p6615-sf-ob".into(),
        atoms: [atoms[0].id.clone(), atoms[ring_size].id.clone()],
        kind: BondKind::Double,
        dative_direction: None,
    });
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6615-sulfinamide-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_cyclic_sulfinamide_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.5.2.3.saturated-cyclic-sulfinamide.generated".into(),
            source_section: "P-66.1.5.2.3".into(),
            summary: if kind == NameKind::Preferred {
                "recognized a saturated cyclic amino-sulfinic-acid amide and selected its heterocyclic heterone name"
            } else {
                "recognized a saturated cyclic amino-sulfinic-acid amide and generated its heterocycle oxide name without using a sultam class term"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::LactamPseudoketone => (
            "P-66.1.5.1/P-64.3",
            "lactam-pseudoketone",
            "selected the heterocyclic pseudoketone method for the lactam PIN",
        ),
        Method::LactamAcidClass => (
            "P-66.1.5.1",
            "lactam-acid-class-general",
            "recognized the systematic acid-parent lactam construction as a general alternative",
        ),
        Method::LactimPseudoketone => (
            "P-66.1.5.1/P-64.3",
            "lactim-pseudoketone",
            "selected the heterocyclic hydroxy-imine tautomer construction for the lactim PIN",
        ),
        Method::LactimAcidClass => (
            "P-66.1.5.1",
            "lactim-acid-class-general",
            "recognized the acid-parent lactim construction as a general alternative",
        ),
        Method::SultamHeterone => (
            "P-66.1.5.2.1",
            "sultam-heterone",
            "selected heterocyclic heterone method (1) for the sultam PIN",
        ),
        Method::SultamTerm => (
            "P-66.1.5.2.1",
            "sultam-term-general",
            "recognized method (2), using the sultam class term and attachment locants",
        ),
        Method::SultamOxide => (
            "P-66.1.5.2.1",
            "sultam-oxide-general",
            "recognized method (3), a heterocycle followed by the functional-class term oxide",
        ),
        Method::SultimHeterone => (
            "P-66.1.5.2.2",
            "sultim-heterone",
            "selected the heterocyclic heterone tautomer method for the sultim PIN",
        ),
        Method::SultimTerm => (
            "P-66.1.5.2.2",
            "sultim-term-general",
            "recognized the sultim class-term method corresponding to the sultam method (2)",
        ),
        Method::SultimOxide => (
            "P-66.1.5.2.2",
            "sultim-oxide-general",
            "recognized the heterocycle oxide method corresponding to the sultam method (3)",
        ),
        Method::CyclicSulfinamideHeterocycle => (
            "P-66.1.5.2.3",
            "cyclic-sulfinamide-heterocycle",
            "named the cyclic amino-sulfinic-acid amide or tautomer as a heterocycle",
        ),
        Method::CyclicSulfinamideOxide => (
            "P-66.1.5.2.3",
            "cyclic-sulfinamide-oxide-general",
            "recognized the displayed heterocycle oxide alternative",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.5.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.5 cyclic amides and tautomers".into(),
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
    fn every_source_name_parses_to_its_reviewed_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_5(source.name, source.kind)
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
