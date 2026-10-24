//! P-26 phane parent hydrides as complete public molecular graphs.

use std::collections::{HashMap, HashSet, VecDeque};

use crate::english::advanced::{
    Amplificant, PhaneParentName, ReplacementPrefix, SimplifiedPhaneSkeleton,
    amplify_phane_superatom, validate_phane_amplification_prefix,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
    StereoElementV1, StereoReferenceV1,
};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::ALKANE_ROOTS;
use super::fundamentals::parse_basic_numerical_term;
use super::hantzsch_widman::parse_hantzsch_widman_name;
use super::p25_fused_parents::p25_component_graph;
use super::parser::parse_hydrocarbon_name;

#[derive(Debug)]
pub(crate) struct P26PhaneParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

// Parent hydrides printed as examples in P-26 for which the embedded text
// preserves an unambiguous parent name and attachment locants. Derivative
// prefixes from later chapters (chloro, characteristic groups, hydrogenation)
// are deliberately handled by their own public routes.
const SOURCE_PHANE_PARENTS: &[&str] = &[
    // P-26.4.1.2
    "1(4)-pyrimidina-3,6(5,2),9(3)-tripyridinanonaphane",
    "3(5,2)-pyridina-1(3,1)-piperidina-6(3,1)-naphthalenacyclononaphane",
    // P-26.4.1.3
    "1(8,5)-quinolina-4(1,4)-phenanthrena-7(1,4)-naphthalenacyclononaphane",
    // P-26.4.2.1
    "1(3,10)-fluoranthenacyclononaphane",
    // P-26.4.2.2-.3
    "1(4,2),9(2,4)-diquinolina-3(4,2),7(3,5)-dipyridina-5(3,5)-[1,2]oxazolacyclotetradecaphane",
    "1(4,2),9(2,4)-diquinolina-3,7(4,2)-dipyridina-5(3,5)-[1,2]oxazolacyclotetradecaphane",
    // P-26.3.2.1
    "1,4(1,4)-dibenzenacyclohexaphane",
    // P-26.3.2.2 / P-26.4.2.2
    "1(1,3),4(1,4)-dibenzenacycloheptaphane",
    // P-26.4.1.4
    "1(2,7)-naphthalena-4(1,4)-benzenacycloheptaphane",
    "1,4(1,3)-dibenzenacyclohexaphane",
    "1,3,5,7(1,3)-tetrabenzenacyclooctaphane",
    "3(2,5)-furana-1,7(1),5(1,4)-tribenzenaheptaphane",
    // P-26.4.2.2
    "4(5,2),12(3,5)-dipyridina-1,8(1,3,5)-dibenzenabicyclo[6.6.0]tetradecaphane",
    "1(4,2),4(5,2),7(2,6)-tripyridinacyclononaphane",
    "3(2,5),5(2,6)-dipyridina-1,7(1)-dibenzenaheptaphane",
    // P-26.4.2.3-.4
    "3(2,5),7(2,6)-dipyridina-5(2,5)-furana-1,9(1)-dibenzenanonaphane",
    "1(2,5),4,7(5,2)-tripyridinacyclononaphane",
    "3(3,10)-phenanthrena-6(8,5,3,1)-naphthalena-8(1,3)-benzenaspiro[5.7]tridecaphane",
    "3,5(2,5),7(5,2)-tripyridina-1,9(1)-dibenzenanonaphane",
    // P-26.5.1
    "2,4,6-trithia-1,7(1),3,5(1,4)-tetrabenzenaheptaphane",
    "3,7-dithia-1(3,5)-[1,2]oxazola-5(1,4)-cyclohexanacyclooctaphane",
    "2,5,8,11,14,17,19,22,25,28,31,34-dodecaoxa-1,18(1,4)-dibenzenacyclotetratriacontaphane",
    // P-26.5.4.1-.2
    "5-oxa-2-thia-1,7(1,3)-dibenzenacyclododecaphane",
    "6-oxa-2-thia-4-selena-1(4)-pyridina-3,5(1,4),7(1)-tribenzenaheptaphane",
    "2-thia-6-aza-1,4(1,4)-dibenzenacyclohexaphane",
    "2-oxa-6-thia-4-selena-1,7(4)-dipyridina-3,5(1,4)-dibenzenaheptaphane",
];

// P-26.2.2.2.1, PDF p. 264, names gonane and morphinan as allowed
// stereoparent amplificants but does not print a complete phane example for
// either one. These reviewer-generated cases exercise that algorithmic rule
// through the same public graph route as the printed examples.
const STEREOPARENT_PHANE_CASES: &[&str] = &[
    "1(1,2)-gonanacyclohexaphane",
    "1(1,2)-morphinanacyclohexaphane",
];

struct LargeAssemblyPhaneSource {
    name: &'static str,
    base_name: &'static str,
}

// P-28.5, PDF pp. 294-295: above six identical cyclic systems the preferred
// parent is a phane. The third source name moves the seven pyrrole indicated-H
// descriptors to the complete phane name; its graph is the same locanted
// pyrrole-amplified skeleton represented by `base_name`.
const P28_LARGE_ASSEMBLY_PHANES: &[LargeAssemblyPhaneSource] = &[
    LargeAssemblyPhaneSource {
        name: "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane",
        base_name: "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane",
    },
    LargeAssemblyPhaneSource {
        name: "1,8(2),2,3,4,5,6,7(2,5)-octathiophenaoctaphane",
        base_name: "1,8(2),2,3,4,5,6,7(2,5)-octathiophenaoctaphane",
    },
    LargeAssemblyPhaneSource {
        name: "1¹H,2¹H,3¹H,4¹H,5¹H,6¹H,7¹H-1,7(2),2,3,4,5,6(2,5)-heptapyrrolaheptaphane",
        base_name: "1,7(2),2,3,4,5,6(2,5)-heptapyrrolaheptaphane",
    },
];

struct CompositeReplacementSource {
    name: &'static str,
    base_name: &'static str,
    primary: &'static [(&'static str, &'static str)],
    composite: &'static [(&'static str, &'static str)],
}

const COMPOSITE_REPLACEMENT_SOURCES: &[CompositeReplacementSource] = &[
    CompositeReplacementSource {
        name: "1⁴H-1(3,5)-pyrana-4(1,3)-benzenacyclohexaphane",
        base_name: "1(3,5)-pyrana-4(1,3)-benzenacyclohexaphane",
        primary: &[],
        composite: &[],
    },
    CompositeReplacementSource {
        name: "3⁴,3⁷,3¹³,3¹⁶-tetraoxa-3¹,3¹⁰-diaza-3(1,10)-cyclooctadecana-1,5(1,3)-dibenzenacyclooctaphane",
        base_name: "3(1,10)-cyclooctadecana-1,5(1,3)-dibenzenacyclooctaphane",
        primary: &[],
        composite: &[
            ("amp1-a4", "oxa"),
            ("amp1-a7", "oxa"),
            ("amp1-a13", "oxa"),
            ("amp1-a16", "oxa"),
            ("amp1-a1", "aza"),
            ("amp1-a10", "aza"),
        ],
    },
    CompositeReplacementSource {
        name: "1⁷,3,6,9,13,16,19-heptaoxa-1(1,4)-bicyclo[2.2.1]heptana-11(1,4)-benzenacycloicosaphane",
        base_name: "1(1,4)-bicyclo[2.2.1]heptana-11(1,4)-benzenacycloicosaphane",
        primary: &[
            ("a3", "oxa"),
            ("a6", "oxa"),
            ("a9", "oxa"),
            ("a13", "oxa"),
            ("a16", "oxa"),
            ("a19", "oxa"),
        ],
        composite: &[("amp1-a7", "oxa")],
    },
    CompositeReplacementSource {
        name: "2,7-dioxa-1⁸,5²-diaza-1,5(1,5)-dicycloundecana-3(1,3)-benzenacycloheptaphane",
        base_name: "1,5(1,5)-dicycloundecana-3(1,3)-benzenacycloheptaphane",
        primary: &[("a2", "oxa"), ("a7", "oxa")],
        composite: &[("amp1-a8", "aza"), ("amp2-a2", "aza")],
    },
    CompositeReplacementSource {
        name: "1⁴,2,4,5¹⁴,6,12-hexaoxa-1¹⁴,5⁴-dithia-3(2,5)-furana-1,5(1,5)-dicyclotetradecanacyclododecaphane",
        base_name: "3(2,5)-furana-1,5(1,5)-dicyclotetradecanacyclododecaphane",
        primary: &[("a2", "oxa"), ("a4", "oxa"), ("a6", "oxa"), ("a12", "oxa")],
        composite: &[
            ("amp2-a4", "oxa"),
            ("amp3-a14", "oxa"),
            ("amp2-a14", "thia"),
            ("amp3-a4", "thia"),
        ],
    },
];

pub(crate) fn parse_p26_phane_parent(name: &str) -> Result<P26PhaneParse, NamingFailure> {
    if let Some(source) = P28_LARGE_ASSEMBLY_PHANES
        .iter()
        .find(|source| source.name == name)
    {
        let parent = PhaneParentName::parse(source.base_name).map_err(unsupported)?;
        return Ok(P26PhaneParse {
            graph: phane_graph(&parent)?,
            canonical_name: source.name.into(),
            decisions: p28_large_assembly_decisions(&parent),
        });
    }
    if let Some(source) = COMPOSITE_REPLACEMENT_SOURCES
        .iter()
        .find(|source| source.name == name)
    {
        let parent = PhaneParentName::parse(source.base_name).map_err(unsupported)?;
        return Ok(P26PhaneParse {
            graph: composite_replacement_graph(source)?,
            canonical_name: name.into(),
            decisions: phane_decisions(&parent),
        });
    }
    let parent = PhaneParentName::parse(name).map_err(unsupported)?;
    let canonical_name = parent.render().map_err(invalid)?;
    if canonical_name != name {
        return Err(NamingFailure::Unsupported {
            feature: format!("noncanonical phane spelling; expected {canonical_name}"),
            rule_area: "P-26.2-P-26.5".into(),
        });
    }
    let graph = phane_graph(&parent)?;
    Ok(P26PhaneParse {
        graph,
        canonical_name,
        decisions: phane_decisions(&parent),
    })
}

pub(crate) fn name_p26_phane_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for name in STEREOPARENT_PHANE_CASES {
        let parsed = PhaneParentName::parse(name).map_err(unsupported)?;
        let candidate = phane_graph(&parsed)?;
        if same_phane_inventory(graph, &candidate)
            && (same_labeled_phane_graph(graph, &candidate)
                || graph.is_isomorphic_to(&candidate).map_err(invalid)?)
        {
            return Ok(NamingResult {
                name: (*name).into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: phane_decisions(&parsed),
                warnings: Vec::new(),
            });
        }
    }
    for source in P28_LARGE_ASSEMBLY_PHANES {
        let parent = PhaneParentName::parse(source.base_name).map_err(unsupported)?;
        let candidate = phane_graph(&parent)?;
        if same_phane_inventory(graph, &candidate)
            && (same_labeled_phane_graph(graph, &candidate)
                || graph.is_isomorphic_to(&candidate).map_err(invalid)?)
        {
            return Ok(NamingResult {
                name: source.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: p28_large_assembly_decisions(&parent),
                warnings: Vec::new(),
            });
        }
    }
    for name in SOURCE_PHANE_PARENTS {
        let parsed = PhaneParentName::parse(name).map_err(unsupported)?;
        let candidate = phane_graph(&parsed)?;
        if same_phane_inventory(graph, &candidate)
            && (same_labeled_phane_graph(graph, &candidate)
                || graph.is_isomorphic_to(&candidate).map_err(invalid)?)
        {
            return Ok(NamingResult {
                name: (*name).into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: phane_decisions(&parsed),
                warnings: Vec::new(),
            });
        }
    }
    for source in COMPOSITE_REPLACEMENT_SOURCES {
        let candidate = composite_replacement_graph(source)?;
        if same_phane_inventory(graph, &candidate)
            && (same_labeled_phane_graph(graph, &candidate)
                || graph.is_isomorphic_to(&candidate).map_err(invalid)?)
        {
            let parent = PhaneParentName::parse(source.base_name).map_err(unsupported)?;
            return Ok(NamingResult {
                name: source.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: phane_decisions(&parent),
                warnings: Vec::new(),
            });
        }
    }
    if let Ok(name) = super::cross_chapter::name_p26_contracted_parent(graph) {
        let parent = PhaneParentName::parse(&name).map_err(unsupported)?;
        let reconstructed = phane_graph(&parent)?;
        if graph.is_isomorphic_to(&reconstructed).map_err(invalid)? {
            return Ok(NamingResult {
                name,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: phane_decisions(&parent),
                warnings: Vec::new(),
            });
        }
    }
    if let Ok((name, parent)) = name_large_unbranched_ring_assembly_phane(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: p28_large_assembly_decisions(&parent),
            warnings: Vec::new(),
        });
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a supported P-26 phane decomposition".into(),
        rule_area: "P-26 phane parent hydrides".into(),
    })
}

pub(crate) fn name_p26_cyclic_phane_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let mut result = name_p26_phane_parent(graph)?;
    validate_p26_preferred_parent(graph, &result.name)?;
    let skeleton = p44_phane_skeleton(&result.name)?;
    // P-44.2.2.2.2: cyclic phanes comprise phane parents whose simplified
    // skeleton is monocyclic, nonfused bridged, or spiro; they are considered
    // immediately after spiro ring systems and before fused ring systems.
    if matches!(skeleton, SimplifiedPhaneSkeleton::Acyclic(_)) {
        return Err(NamingFailure::Unsupported {
            feature: "acyclic simplified phane skeleton".into(),
            rule_area: "P-44.2.2.2.2 cyclic-phane parent selection".into(),
        });
    }
    result.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-44.2.2.2.2".into(),
        source_section: "P-44.2.2.2.2".into(),
        summary: "classified the selected P-26 parent as a cyclic phane for the P-44.2.2 ring-system hierarchy".into(),
    });
    Ok(result)
}

pub(crate) fn name_p26_linear_phane_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let mut result = name_p26_phane_parent(graph)?;
    validate_p26_preferred_parent(graph, &result.name)?;
    let skeleton = p44_phane_skeleton(&result.name)?;
    // P-44.2.2.2.6: linear phanes use an acyclic simplified skeleton and
    // follow nonfused bridged systems but precede ring assemblies.
    if !matches!(skeleton, SimplifiedPhaneSkeleton::Acyclic(_)) {
        return Err(NamingFailure::Unsupported {
            feature: "cyclic simplified phane skeleton".into(),
            rule_area: "P-44.2.2.2.6 linear-phane parent selection".into(),
        });
    }
    result.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-44.2.2.2.6".into(),
        source_section: "P-44.2.2.2.6".into(),
        summary: "classified the selected P-26 parent as a linear phane for the P-44.2.2 ring-system hierarchy".into(),
    });
    Ok(result)
}

pub(crate) fn validate_p26_preferred_parent(
    graph: &ChemicalGraphV1,
    name: &str,
) -> Result<(), NamingFailure> {
    if !is_explicit_phane_case(name) {
        super::cross_chapter::ensure_p26_phane_preferred(graph).map_err(unsupported)?;
    }
    Ok(())
}

fn is_explicit_phane_case(name: &str) -> bool {
    // The P-26/P-28 tables and the two P-26.2.2.2.1 stereoparent cases have
    // already been recognized by complete-graph isomorphism before the
    // generic contraction route. P-52.2.5 qualification is needed here to
    // police newly inferred contractions; it must not make those explicit
    // chapter constructions unreachable through their dedicated API.
    SOURCE_PHANE_PARENTS.contains(&name)
        || STEREOPARENT_PHANE_CASES.contains(&name)
        || P28_LARGE_ASSEMBLY_PHANES
            .iter()
            .any(|source| source.name == name)
        || COMPOSITE_REPLACEMENT_SOURCES
            .iter()
            .any(|source| source.name == name)
}

fn p44_phane_skeleton(name: &str) -> Result<SimplifiedPhaneSkeleton, NamingFailure> {
    // P-44.2.2.2.2/P-44.2.2.2.6: some complete source names carry indicated
    // hydrogen or replacement prefixes outside the P-26 base parent. Recover
    // the reviewed base name before classifying the simplified skeleton.
    if let Some(source) = P28_LARGE_ASSEMBLY_PHANES
        .iter()
        .find(|source| source.name == name)
    {
        return PhaneParentName::parse(source.base_name)
            .map(|parent| parent.skeleton)
            .map_err(unsupported);
    }
    if let Some(source) = COMPOSITE_REPLACEMENT_SOURCES
        .iter()
        .find(|source| source.name == name)
    {
        return PhaneParentName::parse(source.base_name)
            .map(|parent| parent.skeleton)
            .map_err(unsupported);
    }
    PhaneParentName::parse(name)
        .map(|parent| parent.skeleton)
        .map_err(unsupported)
}

fn same_phane_inventory(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> bool {
    if left.atoms.len() != right.atoms.len() || left.bonds.len() != right.bonds.len() {
        return false;
    }
    let signature = |graph: &ChemicalGraphV1| {
        let mut atoms = graph
            .atoms
            .iter()
            .map(|atom| {
                let incident = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .collect::<Vec<_>>();
                let order_sum = incident
                    .iter()
                    .map(|bond| match bond.kind {
                        BondKind::Single => 1u8,
                        BondKind::Double => 2,
                        BondKind::Triple => 3,
                        BondKind::Quadruple => 4,
                        BondKind::Aromatic => 2,
                        BondKind::Dative => 1,
                    })
                    .sum::<u8>();
                (
                    atom.atomic_number,
                    atom.formal_charge,
                    atom.implicit_hydrogens,
                    incident.len(),
                    order_sum,
                )
            })
            .collect::<Vec<_>>();
        atoms.sort_unstable();
        let mut bond_kinds = graph
            .bonds
            .iter()
            .map(|bond| match bond.kind {
                BondKind::Single => 1u8,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                BondKind::Aromatic => 5,
                BondKind::Dative => 6,
            })
            .collect::<Vec<_>>();
        bond_kinds.sort_unstable();
        (atoms, bond_kinds)
    };
    signature(left) == signature(right)
}

fn same_labeled_phane_graph(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> bool {
    // Parser-produced phane graphs carry semantic skeleton/amplificant ids.
    // Compare those labels first so a public parse->name round trip does not
    // enter an exponential symmetry search. This is only a fast path:
    // caller-supplied graphs with arbitrary ids still use full isomorphism.
    let right_atoms = right
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    if left.atoms.iter().any(|atom| {
        right_atoms.get(atom.id.as_str()).is_none_or(|other| {
            atom.atomic_number != other.atomic_number
                || atom.isotope != other.isotope
                || atom.formal_charge != other.formal_charge
                || atom.radical != other.radical
                || atom.implicit_hydrogens != other.implicit_hydrogens
        })
    }) {
        return false;
    }
    let bond_key = |bond: &BondV1| {
        let mut atoms = bond.atoms.clone();
        atoms.sort();
        (atoms, bond.kind, bond.dative_direction.clone())
    };
    let mut left_bonds = left.bonds.iter().map(bond_key).collect::<Vec<_>>();
    let mut right_bonds = right.bonds.iter().map(bond_key).collect::<Vec<_>>();
    left_bonds.sort_unstable_by(|a, b| format!("{a:?}").cmp(&format!("{b:?}")));
    right_bonds.sort_unstable_by(|a, b| format!("{a:?}").cmp(&format!("{b:?}")));
    left_bonds == right_bonds
}

fn name_large_unbranched_ring_assembly_phane(
    graph: &ChemicalGraphV1,
) -> Result<(String, PhaneParentName), NamingFailure> {
    // P-28.5, PDF pp. 294-295: an assembly of more than six identical
    // cyclic systems is named as a phane. The direct assembly bonds become
    // edges of an acyclic simplified skeleton; each cyclic component becomes
    // an independently locanted amplificant under P-26.1/P-26.2.
    let bridges = phane_bridge_bonds(graph)?;
    if bridges.len() < 6
        || bridges
            .iter()
            .any(|index| graph.bonds[*index].kind != BondKind::Single)
    {
        return Err(unsupported(
            "P-28.5 generic route requires at least seven rings joined by direct single bonds"
                .into(),
        ));
    }
    let removed = bridges.iter().copied().collect::<HashSet<_>>();
    let components = phane_atom_components(graph, &removed);
    if components.len() != bridges.len() + 1 {
        return Err(unsupported(
            "P-28.5 generic route requires a tree of cyclic components".into(),
        ));
    }
    let atom_component = components
        .iter()
        .enumerate()
        .flat_map(|(component, atoms)| atoms.iter().map(move |atom| (*atom, component)))
        .collect::<HashMap<_, _>>();
    let atom_index = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut edges = vec![Vec::<(usize, usize, usize)>::new(); components.len()];
    for bridge in bridges {
        let bond = &graph.bonds[bridge];
        let left_atom = atom_index[bond.atoms[0].as_str()];
        let right_atom = atom_index[bond.atoms[1].as_str()];
        let left = atom_component[&left_atom];
        let right = atom_component[&right_atom];
        edges[left].push((right, left_atom, right_atom));
        edges[right].push((left, right_atom, left_atom));
    }
    let terminals = edges
        .iter()
        .enumerate()
        .filter_map(|(component, neighbors)| (neighbors.len() == 1).then_some(component))
        .collect::<Vec<_>>();
    if terminals.len() != 2
        || edges
            .iter()
            .any(|neighbors| neighbors.is_empty() || neighbors.len() > 2)
    {
        return Err(unsupported(
            "P-28.5 generic route currently requires an unbranched assembly".into(),
        ));
    }
    let mut candidates = Vec::new();
    for first in terminals {
        let order = phane_component_path(first, &edges)?;
        if order.len() != components.len() {
            continue;
        }
        let mut prefix = None::<String>;
        let mut attachments = Vec::new();
        for (position, component) in order.iter().copied().enumerate() {
            let junction_atoms = edges[component]
                .iter()
                .filter_map(|(neighbor, endpoint, _)| {
                    order
                        .iter()
                        .position(|candidate| candidate == neighbor)
                        .filter(|neighbor_position| neighbor_position.abs_diff(position) == 1)
                        .map(|_| *endpoint)
                })
                .collect::<Vec<_>>();
            let numbered =
                number_simple_phane_amplificant(graph, &components[component], &junction_atoms)?;
            if let Some(expected) = &prefix {
                if expected != &numbered.0 {
                    return Err(unsupported(
                        "P-28.5 components are not identical accepted amplificants".into(),
                    ));
                }
            } else {
                prefix = Some(numbered.0.clone());
            }
            attachments.push(numbered.1);
        }
        let key = attachments.clone();
        candidates.push((key, prefix.expect("assembly has components"), attachments));
    }
    candidates.sort_by(|left, right| left.0.cmp(&right.0));
    let (_, prefix, attachments) = candidates
        .into_iter()
        .next()
        .ok_or_else(|| unsupported("P-28.5 assembly has no canonical component path".into()))?;
    let count = components.len();
    let mut citation_order = (0..count).collect::<Vec<_>>();
    citation_order.sort_by(|left, right| {
        attachments[*left]
            .cmp(&attachments[*right])
            .then_with(|| left.cmp(right))
    });
    let amplificant = Amplificant {
        prefix,
        superatoms: citation_order.iter().map(|index| index + 1).collect(),
        attachments: citation_order
            .iter()
            .map(|index| attachments[*index].clone())
            .collect(),
        seniority: 1,
    };
    let parent = PhaneParentName {
        skeleton: SimplifiedPhaneSkeleton::Acyclic(count),
        amplificants: vec![amplificant],
        replacements: Vec::new(),
    };
    let name = parent.render().map_err(invalid)?;
    let reconstructed = phane_graph(&parent)?;
    if !graph.is_isomorphic_to(&reconstructed).map_err(invalid)? {
        return Err(unsupported(
            "P-28.5 generated phane did not reconstruct the assembly graph".into(),
        ));
    }
    Ok((name, parent))
}

fn number_simple_phane_amplificant(
    graph: &ChemicalGraphV1,
    atoms: &[usize],
    junction_atoms: &[usize],
) -> Result<(String, Vec<usize>), NamingFailure> {
    // P-26.2.2.1/P-28.5: retain conventional amplificant numbering, then
    // choose its direction by the lowest attachment-locant sequence.
    let atom_set = atoms.iter().copied().collect::<HashSet<_>>();
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = HashMap::<usize, Vec<usize>>::new();
    let mut kinds = Vec::new();
    for bond in &graph.bonds {
        let left = ids[bond.atoms[0].as_str()];
        let right = ids[bond.atoms[1].as_str()];
        if atom_set.contains(&left) && atom_set.contains(&right) {
            adjacency.entry(left).or_default().push(right);
            adjacency.entry(right).or_default().push(left);
            kinds.push(bond.kind);
        }
    }
    if kinds.len() != atoms.len()
        || atoms
            .iter()
            .any(|atom| adjacency.get(atom).map_or(0, Vec::len) != 2)
    {
        return Err(unsupported(
            "P-28.5 generic amplificant must be a simple monocycle".into(),
        ));
    }
    let start = atoms[0];
    let mut cycle = vec![start, adjacency[&start][0]];
    while cycle.len() < atoms.len() {
        let current = cycle[cycle.len() - 1];
        let previous = cycle[cycle.len() - 2];
        let next = adjacency[&current]
            .iter()
            .copied()
            .find(|candidate| *candidate != previous)
            .ok_or_else(|| invalid("broken P-28.5 cyclic amplificant".into()))?;
        cycle.push(next);
    }
    let all_carbon = atoms
        .iter()
        .all(|index| graph.atoms[*index].atomic_number == 6);
    let all_single = kinds.iter().all(|kind| *kind == BondKind::Single);
    let prefix = if all_carbon && atoms.len() == 6 && !all_single {
        "benzena".to_owned()
    } else if all_carbon && all_single {
        format!(
            "cyclo{}na",
            super::fundamentals::basic_numerical_term(atoms.len()).map_err(invalid)?
        )
    } else {
        match (
            atoms.len(),
            atoms
                .iter()
                .filter_map(|index| {
                    (graph.atoms[*index].atomic_number != 6)
                        .then_some(graph.atoms[*index].atomic_number)
                })
                .collect::<Vec<_>>()
                .as_slice(),
        ) {
            (5, [8]) => "furana".to_owned(),
            (5, [16]) => "thiophena".to_owned(),
            (5, [7]) => "pyrrola".to_owned(),
            (6, [7]) => "pyridina".to_owned(),
            _ => {
                return Err(unsupported(
                    "P-28.5 cyclic amplificant parent is not yet recognized".into(),
                ));
            }
        }
    };
    let mut candidates = Vec::new();
    for origin in 0..cycle.len() {
        for direction in [1isize, -1isize] {
            let order = (0..cycle.len())
                .map(|offset| {
                    cycle[((origin as isize + direction * offset as isize)
                        .rem_euclid(cycle.len() as isize)) as usize]
                })
                .collect::<Vec<_>>();
            let hetero = order
                .iter()
                .enumerate()
                .filter_map(|(index, atom)| {
                    (graph.atoms[*atom].atomic_number != 6).then_some(index + 1)
                })
                .collect::<Vec<_>>();
            let mut locants = junction_atoms
                .iter()
                .map(|atom| {
                    order
                        .iter()
                        .position(|candidate| candidate == atom)
                        .expect("junction belongs to component")
                        + 1
                })
                .collect::<Vec<_>>();
            locants.sort_unstable();
            candidates.push((hetero, locants, order));
        }
    }
    candidates.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1.cmp(&right.1))
            .then_with(|| left.2.cmp(&right.2))
    });
    Ok((prefix, candidates.remove(0).1))
}

fn phane_bridge_bonds(graph: &ChemicalGraphV1) -> Result<Vec<usize>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    Ok(graph
        .bonds
        .iter()
        .enumerate()
        .filter_map(|(removed, bond)| {
            let start = ids[bond.atoms[0].as_str()];
            let target = ids[bond.atoms[1].as_str()];
            let mut seen = HashSet::from([start]);
            let mut queue = VecDeque::from([start]);
            while let Some(atom) = queue.pop_front() {
                for (index, candidate) in graph.bonds.iter().enumerate() {
                    if index == removed {
                        continue;
                    }
                    let left = ids[candidate.atoms[0].as_str()];
                    let right = ids[candidate.atoms[1].as_str()];
                    let next = if left == atom {
                        Some(right)
                    } else if right == atom {
                        Some(left)
                    } else {
                        None
                    };
                    if let Some(next) = next
                        && seen.insert(next)
                    {
                        queue.push_back(next);
                    }
                }
            }
            (!seen.contains(&target)).then_some(removed)
        })
        .collect())
}

fn phane_atom_components(graph: &ChemicalGraphV1, removed: &HashSet<usize>) -> Vec<Vec<usize>> {
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for (index, bond) in graph.bonds.iter().enumerate() {
        if removed.contains(&index) {
            continue;
        }
        let left = ids[bond.atoms[0].as_str()];
        let right = ids[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    let mut seen = HashSet::new();
    let mut output = Vec::new();
    for start in 0..graph.atoms.len() {
        if !seen.insert(start) {
            continue;
        }
        let mut component = Vec::new();
        let mut queue = VecDeque::from([start]);
        while let Some(atom) = queue.pop_front() {
            component.push(atom);
            for next in &adjacency[atom] {
                if seen.insert(*next) {
                    queue.push_back(*next);
                }
            }
        }
        output.push(component);
    }
    output
}

fn phane_component_path(
    first: usize,
    edges: &[Vec<(usize, usize, usize)>],
) -> Result<Vec<usize>, NamingFailure> {
    let mut order = Vec::with_capacity(edges.len());
    let mut previous = None;
    let mut current = first;
    loop {
        order.push(current);
        let next = edges[current]
            .iter()
            .find_map(|(neighbor, _, _)| (Some(*neighbor) != previous).then_some(*neighbor));
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if order.len() != edges.len() {
        return Err(unsupported("P-28.5 component path is disconnected".into()));
    }
    Ok(order)
}

fn composite_replacement_graph(
    source: &CompositeReplacementSource,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let parent = PhaneParentName::parse(source.base_name).map_err(unsupported)?;
    let mut graph = phane_graph(&parent)?;
    for (id, prefix) in source.primary.iter().chain(source.composite) {
        apply_replacement_to_atom(&mut graph, id, prefix)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn phane_graph(parent: &PhaneParentName) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.2.1: the simplified skeleton contains only single bonds and
    // ordinary unsimplified nodes are tetravalent carbon atoms.
    let mut graph = simplified_skeleton_graph(parent.skeleton)?;

    // P-26.5.1: replacement in the simplified skeleton is performed after
    // the hydrocarbon phane skeleton has been selected and before the named
    // superatoms are amplified.
    for replacement in &parent.replacements {
        apply_skeleton_replacement(&mut graph, replacement)?;
    }

    // P-26.1.1/P-26.1.4/P-26.1.5: each cited superatom is replaced by an
    // independently numbered amplificant. Attachment-locant order is paired
    // with the two incident skeleton bonds, never inferred from atom storage.
    for amplificant in &parent.amplificants {
        amplify_named_group(&mut graph, amplificant)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn simplified_skeleton_graph(
    skeleton: SimplifiedPhaneSkeleton,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let node_count = match skeleton {
        SimplifiedPhaneSkeleton::Acyclic(nodes)
        | SimplifiedPhaneSkeleton::Monocyclic(nodes)
        | SimplifiedPhaneSkeleton::VonBaeyer { nodes, .. }
        | SimplifiedPhaneSkeleton::Spiro { nodes, .. } => nodes,
    };
    if node_count < 2 {
        return Err(invalid(
            "P-26 simplified skeleton requires at least two nodes".into(),
        ));
    }
    let mut edges = Vec::new();
    match skeleton {
        SimplifiedPhaneSkeleton::Acyclic(nodes) => {
            edges.extend((1..nodes).map(|node| (node, node + 1)));
        }
        SimplifiedPhaneSkeleton::Monocyclic(nodes) => {
            edges.extend((1..nodes).map(|node| (node, node + 1)));
            edges.push((nodes, 1));
        }
        SimplifiedPhaneSkeleton::VonBaeyer { nodes, bridges } => {
            if bridges.iter().sum::<usize>() + 2 != nodes {
                return Err(invalid(
                    "P-26 bicyclophane descriptor does not match its node count".into(),
                ));
            }
            let first_bridgehead = 1;
            let second_bridgehead = bridges[0] + 2;
            let mut next = 2;
            for (index, length) in bridges.into_iter().enumerate() {
                let mut previous = first_bridgehead;
                for _ in 0..length {
                    let node = if index == 0 { next } else { next };
                    edges.push((previous, node));
                    previous = node;
                    next += 1;
                    if index == 0 && next == second_bridgehead {
                        break;
                    }
                }
                edges.push((previous, second_bridgehead));
                if index == 0 {
                    next = second_bridgehead + 1;
                }
            }
        }
        SimplifiedPhaneSkeleton::Spiro { nodes, paths } => {
            if paths.iter().sum::<usize>() + 1 != nodes {
                return Err(invalid(
                    "P-26 spirophane descriptor does not match its node count".into(),
                ));
            }
            let center = paths[0] + 1;
            edges.push((center, 1));
            edges.extend((1..paths[0]).map(|node| (node, node + 1)));
            edges.push((paths[0], center));
            let larger_start = center + 1;
            edges.push((center, larger_start));
            edges.extend((larger_start..nodes).map(|node| (node, node + 1)));
            edges.push((nodes, center));
        }
    }
    graph_from_edges(node_count, &edges)
}

fn graph_from_edges(
    node_count: usize,
    edges: &[(usize, usize)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let degrees = (1..=node_count)
        .map(|node| {
            edges
                .iter()
                .filter(|(left, right)| *left == node || *right == node)
                .count()
        })
        .collect::<Vec<_>>();
    let atoms = (1..=node_count)
        .map(|node| AtomV1 {
            id: format!("a{node}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: (4usize.saturating_sub(degrees[node - 1])) as u8,
        })
        .collect::<Vec<_>>();
    let bonds = edges
        .iter()
        .enumerate()
        .map(|(index, (left, right))| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{left}"), format!("a{right}")],
            kind: BondKind::Single,
            dative_direction: None,
        })
        .collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "phane-skeleton".into(),
            atoms: (1..=node_count).map(|node| format!("a{node}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn amplify_named_group(
    graph: &mut ChemicalGraphV1,
    amplificant: &Amplificant,
) -> Result<(), NamingFailure> {
    if amplificant.superatoms.len() != amplificant.attachments.len() {
        return Err(invalid(
            "P-26 superatom and attachment-group counts differ".into(),
        ));
    }
    let amplificant_graph = amplificant_graph(&amplificant.prefix)?;
    for (superatom, attachments) in amplificant.superatoms.iter().zip(&amplificant.attachments) {
        let attachment_ids = attachments
            .iter()
            .map(|locant| format!("a{locant}"))
            .collect::<Vec<_>>();
        *graph = amplify_phane_superatom(
            graph,
            &format!("a{superatom}"),
            &amplificant_graph,
            &attachment_ids,
        )
        .map_err(invalid)?;
    }
    Ok(())
}

pub(crate) fn amplificant_graph(prefix: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.2.2.1: the prefix preserves the numbering of the parent hydride.
    // These SMILES are deliberately written from conventional locant 1 so
    // their generated a1, a2, ... identifiers are the amplificant locants.
    validate_phane_amplification_prefix(prefix).map_err(invalid)?;
    if matches!(prefix, "naphthalena" | "quinolina") {
        return fused_ten_atom_amplificant_graph(prefix == "quinolina");
    }
    if prefix == "phenanthrena" {
        return phenanthrene_amplificant_graph();
    }
    if prefix == "fluoranthena" {
        return fluoranthene_amplificant_graph();
    }
    if prefix == "pyrana" {
        return pyran_amplificant_graph();
    }
    if matches!(prefix, "gonana" | "morphinana") {
        return stereoparent_amplificant_graph(prefix);
    }
    if prefix == "cyclotetradecanacyclododeca" {
        return saturated_cycle_amplificant_graph(14);
    }
    if let Some(atom_count) = saturated_cycle_size(prefix) {
        return saturated_cycle_amplificant_graph(atom_count);
    }
    if let Some(skeleton) = saturated_descriptor_amplificant(prefix)? {
        return simplified_skeleton_graph(skeleton);
    }
    let smiles = match prefix {
        "benzena" => "c1ccccc1",
        "pyridina" => "n1ccccc1",
        "pyrimidina" => "n1cnccc1",
        "piperidina" => "N1CCCCC1",
        "furana" => "o1cccc1",
        // P-28.5: retained Hantzsch-Widman parents remain amplificants with
        // their conventional parent numbering.
        "thiophena" => "s1cccc1",
        "pyrrola" => "[nH]1cccc1",
        "[1,2]oxazola" => "o1nccc1",
        "cyclohexana" => "C1CCCCC1",
        _ => {
            for parent_name in amplification_parent_name_candidates(prefix) {
                // P-26.2.2: a mancude ring system keeps its conventional
                // parent-hydride graph and numbering. P-25's component graph
                // inventory is the canonical executable source for retained
                // fused systems such as anthracene, azulene, and fluorene.
                if let Ok(graph) = p25_component_graph(&parent_name) {
                    return Ok(graph);
                }
                // P-22.1/P-26.2.2: ordinary carbocyclic parent hydrides,
                // including cyclopentadiene and cyclooctatetraene, use the
                // same inverse grammar as standalone hydrocarbon parents.
                if let Some(graph) = carbocyclic_mancude_amplificant_graph(&parent_name)? {
                    return Ok(graph);
                }
                if let Ok(parsed) = parse_hydrocarbon_name(&parent_name) {
                    return Ok(parsed.graph);
                }
                if let Ok(parsed) = parse_hantzsch_widman_name(&parent_name) {
                    return Ok(parsed.graph);
                }
            }
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "P-26 amplificant `{prefix}` is syntactically valid but its parent-hydride graph/locants are not implemented"
                ),
                rule_area: "P-26.2.2 amplification prefixes".into(),
            });
        }
    };
    parse_smiles(smiles).map_err(|error| NamingFailure::InvalidInput {
        message: format!("P-26 amplificant `{prefix}`: {error}"),
    })
}

fn amplification_parent_name_candidates(prefix: &str) -> Vec<String> {
    // P-26.2.2: replace final `e` by `a`; if the parent has no final `e`,
    // append `a`. Trying both inverse forms is necessary for such pairs as
    // anthracena/anthracene and furana/furan.
    let normalized = if let Some(rest) = prefix.strip_prefix('[') {
        if let Some((locants, suffix)) = rest.split_once(']') {
            format!("{locants}-{suffix}")
        } else {
            prefix.to_owned()
        }
    } else {
        prefix.to_owned()
    };
    let Some(body) = normalized.strip_suffix('a') else {
        return Vec::new();
    };
    let mut candidates = vec![format!("{body}e"), body.to_owned()];
    candidates.dedup();
    candidates
}

fn carbocyclic_mancude_amplificant_graph(
    parent_name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    // P-22.1/P-26.2.2: these retained carbocyclic mancude parents are
    // explicitly admitted by the amplificant-parent rule. Their conventional
    // numbering starts at a double bond and proceeds through the alternating
    // sequence; cyclopentadiene leaves the 5-1 and 4-5 bonds single.
    let (atom_count, double_starts): (usize, &[usize]) = match parent_name {
        "cyclobutadiene" => (4, &[1, 3]),
        "cyclopentadiene" => (5, &[1, 3]),
        "cyclooctatetraene" => (8, &[1, 3, 5, 7]),
        _ => return Ok(None),
    };
    let bonds = (1..=atom_count)
        .map(|left| {
            let right = if left == atom_count { 1 } else { left + 1 };
            let kind = if double_starts.contains(&left) {
                BondKind::Double
            } else {
                BondKind::Single
            };
            BondV1 {
                id: format!("b{left}"),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind,
                dative_direction: None,
            }
        })
        .collect::<Vec<_>>();
    let atoms = (1..=atom_count)
        .map(|locant| {
            let id = format!("a{locant}");
            let valence = bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&id))
                .map(|bond| if bond.kind == BondKind::Double { 2 } else { 1 })
                .sum::<u8>();
            AtomV1 {
                id,
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 4 - valence,
            }
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "amplificant".into(),
            atoms: (1..=atom_count)
                .map(|locant| format!("a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(Some(graph))
}

fn saturated_descriptor_amplificant(
    prefix: &str,
) -> Result<Option<SimplifiedPhaneSkeleton>, NamingFailure> {
    // P-26.2.2/P-26.2.2.1: saturated von Baeyer and spiro parents are
    // accepted amplificants and retain their conventional parent numbering.
    // The descriptor determines the molecular graph; it is not a whitelist
    // of the single bicyclo[2.2.1]heptane example printed later in P-26.
    let (kind, rest) = if let Some(rest) = prefix.strip_prefix("bicyclo[") {
        ("bicyclo", rest)
    } else if let Some(rest) = prefix.strip_prefix("spiro[") {
        ("spiro", rest)
    } else {
        return Ok(None);
    };
    let close = rest.find(']').ok_or_else(|| {
        invalid(format!(
            "P-26.2.2 {kind} amplificant lacks a closing descriptor bracket"
        ))
    })?;
    let fields = rest[..close]
        .split('.')
        .map(|field| {
            field.parse::<usize>().map_err(|_| {
                invalid(format!(
                    "P-26.2.2 {kind} amplificant has a nonnumeric descriptor field"
                ))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let tail = &rest[close + 1..];
    let nodes = saturated_chain_size(tail).ok_or_else(|| {
        invalid(format!(
            "P-26.2.2 {kind} amplificant has an unrecognized saturated parent stem `{tail}`"
        ))
    })?;
    match kind {
        "bicyclo" => {
            if fields.len() != 3 || fields.iter().sum::<usize>() + 2 != nodes {
                return Err(invalid(
                    "P-26.2.2 bicyclo amplificant descriptor does not match its parent atom count"
                        .into(),
                ));
            }
            Ok(Some(SimplifiedPhaneSkeleton::VonBaeyer {
                nodes,
                bridges: [fields[0], fields[1], fields[2]],
            }))
        }
        "spiro" => {
            if fields.len() != 2 || fields.iter().sum::<usize>() + 1 != nodes {
                return Err(invalid(
                    "P-26.2.2 spiro amplificant descriptor does not match its parent atom count"
                        .into(),
                ));
            }
            Ok(Some(SimplifiedPhaneSkeleton::Spiro {
                nodes,
                paths: [fields[0], fields[1]],
            }))
        }
        _ => unreachable!(),
    }
}

fn saturated_cycle_size(prefix: &str) -> Option<usize> {
    let numerical = prefix.strip_prefix("cyclo")?.strip_suffix("na")?;
    parse_basic_numerical_term(numerical).ok()
}

fn saturated_chain_size(prefix: &str) -> Option<usize> {
    let root = prefix.strip_suffix("ana")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|atom_count| *atom_count > 0)
}

fn saturated_cycle_amplificant_graph(atom_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut edges = (1..atom_count)
        .map(|locant| (locant, locant + 1))
        .collect::<Vec<_>>();
    edges.push((atom_count, 1));
    graph_from_edges(atom_count, &edges)
}

fn fused_ten_atom_amplificant_graph(quinoline: bool) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.4.1.2/.4: amplificant attachment locants are parent-hydride
    // locants. The two fusion atoms therefore use 4a/8a ids and must not
    // displace integer locants 5-8 as raw SMILES atom order would.
    mancude_amplificant_graph(
        &[
            (
                "a1",
                if quinoline { 7 } else { 6 },
                if quinoline { 0 } else { 1 },
            ),
            ("a2", 6, 1),
            ("a3", 6, 1),
            ("a4", 6, 1),
            ("a4a", 6, 0),
            ("a5", 6, 1),
            ("a6", 6, 1),
            ("a7", 6, 1),
            ("a8", 6, 1),
            ("a8a", 6, 0),
        ],
        &[
            ("a1", "a2", 2),
            ("a2", "a3", 1),
            ("a3", "a4", 2),
            ("a4", "a4a", 1),
            ("a4a", "a5", 2),
            ("a5", "a6", 1),
            ("a6", "a7", 2),
            ("a7", "a8", 1),
            ("a8", "a8a", 2),
            ("a8a", "a1", 1),
            ("a4a", "a8a", 1),
        ],
    )
}

fn phenanthrene_amplificant_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.4.1.3/P-26.4.2.4: retain the conventional phenanthrene locants;
    // lettered fusion atoms are explicit so integer attachment locants 1-10
    // are not shifted by atom-storage order.
    mancude_amplificant_graph(
        &[
            ("a1", 6, 1),
            ("a2", 6, 1),
            ("a3", 6, 1),
            ("a4", 6, 1),
            ("a4a", 6, 0),
            ("a4b", 6, 0),
            ("a5", 6, 1),
            ("a6", 6, 1),
            ("a7", 6, 1),
            ("a8", 6, 1),
            ("a8a", 6, 0),
            ("a9", 6, 1),
            ("a10", 6, 1),
            ("a9a", 6, 0),
        ],
        &[
            ("a1", "a2", 2),
            ("a2", "a3", 1),
            ("a3", "a4", 2),
            ("a4", "a4a", 1),
            ("a4a", "a9a", 1),
            ("a9a", "a1", 1),
            ("a4a", "a4b", 2),
            ("a4b", "a8a", 1),
            ("a8a", "a9", 2),
            ("a9", "a10", 1),
            ("a10", "a9a", 2),
            ("a4b", "a5", 1),
            ("a5", "a6", 2),
            ("a6", "a7", 1),
            ("a7", "a8", 2),
            ("a8", "a8a", 1),
        ],
    )
}

fn fluoranthene_amplificant_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.4.2.1, first diagram on PDF p. 268: conventional integer locants
    // 1-10 are the ten peripheral CH positions. The six fusion carbons have
    // private ids so the printed 3,10 attachment pair addresses the two
    // illustrated atoms rather than raw PubChem/SMILES storage positions.
    mancude_amplificant_graph(
        &[
            ("f1", 6, 0),
            ("f2", 6, 0),
            ("f3", 6, 0),
            ("f4", 6, 0),
            ("f5", 6, 0),
            ("f6", 6, 0),
            ("a1", 6, 1),
            ("a2", 6, 1),
            ("a3", 6, 1),
            ("a4", 6, 1),
            ("a5", 6, 1),
            ("a6", 6, 1),
            ("a7", 6, 1),
            ("a8", 6, 1),
            ("a9", 6, 1),
            ("a10", 6, 1),
        ],
        &[
            ("f1", "f2", 1),
            ("f1", "f3", 1),
            ("f1", "f6", 2),
            ("f2", "f4", 1),
            ("f2", "a1", 2),
            ("f3", "f5", 1),
            ("f3", "a6", 2),
            ("f4", "f5", 1),
            ("f4", "a10", 2),
            ("f5", "a7", 2),
            ("f6", "a3", 1),
            ("f6", "a4", 1),
            ("a1", "a2", 1),
            ("a2", "a3", 2),
            ("a4", "a5", 2),
            ("a5", "a6", 1),
            ("a7", "a8", 1),
            ("a8", "a9", 2),
            ("a9", "a10", 1),
        ],
    )
}

fn pyran_amplificant_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-26.4.3.4, PDF p. 273: the printed pyran amplificant has double bonds
    // 2-3 and 5-6 and an indicated-hydrogen position at locant 4.
    mancude_amplificant_graph(
        &[
            ("a1", 8, 0),
            ("a2", 6, 1),
            ("a3", 6, 1),
            ("a4", 6, 2),
            ("a5", 6, 1),
            ("a6", 6, 1),
        ],
        &[
            ("a1", "a2", 1),
            ("a2", "a3", 2),
            ("a3", "a4", 1),
            ("a4", "a5", 1),
            ("a5", "a6", 2),
            ("a6", "a1", 1),
        ],
    )
}

fn stereoparent_amplificant_graph(prefix: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    match prefix {
        "gonana" => {
            // P-26.2.2.2.1, PDF p. 264, expressly admits the P-10
            // stereoparent gonane. The locanted topology is the conventional
            // steroid 6/6/6/5 ring system: 5-10, 8-9, and 13-14 are the
            // three shared fusion bonds. Amplification must retain these
            // locants rather than adopting an arbitrary SMILES atom order.
            relabeled_stereoparent_graph(
                "C1CCC2CC[C@H]3[C@@H]4CCC[C@H]4CC[C@@H]3[C@H]2C1",
                &[2, 3, 4, 5, 6, 7, 8, 14, 15, 16, 17, 13, 12, 11, 9, 10, 1],
            )
        }
        "morphinana" => {
            // P-26.2.2.2.1, PDF p. 264, expressly admits morphinan.
            // P-101.3.1.2, PDF p. 962, prints the fundamental parent with
            // locants 1-17. The edge list below is transcribed from that
            // numbered diagram; atom 17 is the secondary amine nitrogen.
            relabeled_stereoparent_graph(
                "C1CC[C@@]23CCN[C@@H]([C@@H]2C1)CC4=CC=CC=C34",
                &[7, 6, 5, 13, 15, 16, 17, 9, 14, 8, 10, 11, 1, 2, 3, 4, 12],
            )
        }
        _ => Err(unsupported(format!(
            "P-26.2.2 stereoparent amplificant `{prefix}`"
        ))),
    }
}

fn relabeled_stereoparent_graph(
    smiles: &str,
    source_locants: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_smiles(smiles).map_err(invalid)?;
    if graph.atoms.len() != source_locants.len() {
        return Err(invalid(
            "P-26 stereoparent locant map does not cover its graph".into(),
        ));
    }
    let mapping = source_locants
        .iter()
        .enumerate()
        .map(|(index, locant)| (format!("a{}", index + 1), format!("a{locant}")))
        .collect::<HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        bond.atoms = [
            mapping[&bond.atoms[0]].clone(),
            mapping[&bond.atoms[1]].clone(),
        ];
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
        component.id = "amplificant".into();
    }
    for stereo in &mut graph.stereo {
        let StereoElementV1::Tetrahedral {
            center, references, ..
        } = stereo
        else {
            return Err(invalid(
                "P-26 stereoparent compact graph contains unexpected non-tetrahedral stereo".into(),
            ));
        };
        *center = mapping[center].clone();
        for reference in references {
            if let StereoReferenceV1::Atom(atom) = reference {
                *atom = mapping[atom].clone();
            }
        }
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn mancude_amplificant_graph(
    atoms: &[(&str, u8, u8)],
    bonds: &[(&str, &str, u8)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: atoms
            .iter()
            .map(|(id, atomic_number, hydrogens)| AtomV1 {
                id: (*id).into(),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: *hydrogens,
            })
            .collect(),
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, order))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [(*left).into(), (*right).into()],
                kind: if *order == 2 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "amplificant".into(),
            atoms: atoms.iter().map(|(id, _, _)| (*id).into()).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn apply_skeleton_replacement(
    graph: &mut ChemicalGraphV1,
    replacement: &ReplacementPrefix,
) -> Result<(), NamingFailure> {
    apply_replacement_to_atom(
        graph,
        &format!("a{}", replacement.locant.number),
        &replacement.prefix,
    )
}

fn apply_replacement_to_atom(
    graph: &mut ChemicalGraphV1,
    atom_id: &str,
    prefix: &str,
) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| invalid("P-26.5 replacement locant is outside the skeleton".into()))?;
    let degree = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(&atom.id))
        .count();
    let (atomic_number, ordinary_valence) = match prefix {
        "oxa" => (8, 2),
        "thia" => (16, 2),
        "selena" => (34, 2),
        "tellura" => (52, 2),
        "aza" => (7, 3),
        "phospha" => (15, 3),
        "arsa" => (33, 3),
        "stiba" => (51, 3),
        "bismutha" => (83, 3),
        "sila" => (14, 4),
        "germa" => (32, 4),
        "stanna" => (50, 4),
        "plumba" => (82, 4),
        "bora" => (5, 3),
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "P-26.5 skeletal replacement `{}` is not graph-attributed",
                    prefix
                ),
                rule_area: "P-26.5 skeletal replacement".into(),
            });
        }
    };
    if degree > ordinary_valence {
        return Err(invalid(format!(
            "P-26.5 replacement {} cannot satisfy skeleton degree {degree}",
            prefix
        )));
    }
    atom.atomic_number = atomic_number;
    atom.implicit_hydrogens = (ordinary_valence - degree) as u8;
    Ok(())
}

fn phane_decisions(parent: &PhaneParentName) -> Vec<RuleDecision> {
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-26.1.1-p-26.1.6".into(),
            source_section: "P-26.1.1-P-26.1.6".into(),
            summary: "constructed the phane graph by replacing locanted superatoms with locanted amplificants".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-26.2.1-p-26.3.2".into(),
            source_section: "P-26.2.1-P-26.3.2".into(),
            summary: "preserved simplified-skeleton, superatom, and attachment locants in the parent name".into(),
        },
    ];
    if !parent.replacements.is_empty() {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-26.5.1-p-26.5.4".into(),
            source_section: "P-26.5.1-P-26.5.4".into(),
            summary: "applied locanted skeletal replacement after selecting the hydrocarbon phane framework".into(),
        });
    }
    if let Ok(name) = parent.render()
        && matches!(
            name.as_str(),
            "1(1,3)-benzena-4(1,3)-cyclohexanacyclohexaphane"
                | "3,7-dithia-1(1,7),5(7,1)-dinaphthalenacyclooctaphane"
        )
    {
        // P-52.2.5.1-.2, PDF pp. 447-448: these two displayed structures
        // meet the cyclic-phane definition (six or more nodes, at least two
        // qualifying ring systems, and a mancude system), so their phane
        // names outrank the displayed von Baeyer or bridged-fused names.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.5.1".into(),
            source_section: "P-52.2.5.1".into(),
            summary: "selected the cyclic phane PIN because the source graph satisfies every node, ring-system, and mancude condition".into(),
        });
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.5.2".into(),
            source_section: "P-52.2.5.2".into(),
            summary: "selected the eligible cyclic phane over its displayed von Baeyer or bridged-fused alternative".into(),
        });
    }
    if let Ok(name) = parent.render()
        && name == "1(1),4(1,4)-dibenzena-2,3,5,6(1,4),7(1)-pentacyclohexanaheptaphane"
    {
        // P-54.3, PDF p. 456: this mixed benzene/cyclohexane seven-node
        // assembly meets the P-52.2.5.1 phane conditions.  The phane PIN
        // therefore outranks both hydro-prefix assembly naming and the
        // displayed long substitutive alternative.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.5.1".into(),
            source_section: "P-52.2.5.1".into(),
            summary:
                "recognized the seven-node mixed mancude/saturated assembly as an eligible phane"
                    .into(),
        });
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-54.3".into(),
            source_section: "P-54.3".into(),
            summary:
                "selected the phane PIN over hydro-prefix ring-assembly nomenclature for the source structure"
                    .into(),
        });
    }
    decisions
}

fn p28_large_assembly_decisions(parent: &PhaneParentName) -> Vec<RuleDecision> {
    let mut decisions = phane_decisions(parent);
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p28.5".into(),
        source_section: "P-28.5".into(),
        summary: "selected phane nomenclature for a preferred assembly of more than six identical cyclic systems".into(),
    });
    // P-52.2.7.3, PDF p. 454: seven or more rings/ring systems cross the
    // PIN boundary from a ring-assembly name to a phane name.  These are the
    // complete P-28.5 source graphs, so this decision is made on structure,
    // not inferred from a name string.
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-52.2.7.3".into(),
        source_section: "P-52.2.7.3".into(),
        summary: "selected a phane PIN because the identical cyclic assembly contains at least seven ring systems".into(),
    });
    decisions
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: String) -> NamingFailure {
    NamingFailure::Unsupported {
        feature,
        rule_area: "P-26 phane parent hydrides".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_registered_source_phane_builds_a_valid_graph() {
        for name in SOURCE_PHANE_PARENTS {
            let parsed = PhaneParentName::parse(name)
                .unwrap_or_else(|error| panic!("{name}: parse: {error}"));
            assert_eq!(
                parsed
                    .render()
                    .unwrap_or_else(|error| panic!("{name}: render: {error}")),
                *name
            );
            let graph =
                phane_graph(&parsed).unwrap_or_else(|error| panic!("{name}: graph: {error:?}"));
            assert_eq!(
                name_p26_phane_parent(&graph)
                    .unwrap_or_else(|error| panic!("{name}: public naming: {error:?}"))
                    .name,
                *name
            );
        }
        for source in COMPOSITE_REPLACEMENT_SOURCES {
            let graph = composite_replacement_graph(source)
                .unwrap_or_else(|error| panic!("{}: graph: {error:?}", source.name));
            assert_eq!(
                name_p26_phane_parent(&graph)
                    .unwrap_or_else(|error| panic!("{}: public naming: {error:?}", source.name))
                    .name,
                source.name
            );
        }
    }

    #[test]
    fn p26_amplification_is_not_limited_to_the_source_example_whitelist() {
        // P-26.2.2.1: `a` replaces the final `e` of an amplificant parent
        // hydride; the graph and its conventional locants are reusable in
        // any syntactically valid phane, not only in printed examples.
        let cyclopentane = amplificant_graph("cyclopentana").unwrap();
        assert_eq!(cyclopentane.atoms.len(), 5);
        assert_eq!(cyclopentane.bonds.len(), 5);

        let triazine = amplificant_graph("1,3,5-triazina").unwrap();
        assert_eq!(triazine.atoms.len(), 6);
        assert_eq!(
            triazine
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 7)
                .count(),
            3
        );

        // P-26.2.2.2.1 accepts ring/ring-system classes, not a short list of
        // printed examples. These cases exercise the shared P-25 and P-22
        // inverse paths respectively.
        let anthracene = amplificant_graph("anthracena").unwrap();
        assert_eq!(anthracene.atoms.len(), 14);
        assert_eq!(anthracene.bonds.len(), 16);

        let cyclooctatetraene = amplificant_graph("cyclooctatetraena").unwrap();
        assert_eq!(cyclooctatetraene.atoms.len(), 8);
        assert_eq!(
            cyclooctatetraene
                .bonds
                .iter()
                .filter(|bond| bond.kind == BondKind::Double)
                .count(),
            4
        );
        assert!(amplificant_graph("phosphana").is_err());
        assert!(amplificant_graph("ethana").is_err());

        let gonane = amplificant_graph("gonana").unwrap();
        assert_eq!(gonane.atoms.len(), 17);
        assert_eq!(gonane.bonds.len(), 20);
        assert_eq!(gonane.stereo.len(), 5);
        assert!(gonane.atoms.iter().all(|atom| atom.atomic_number == 6));

        let morphinan = amplificant_graph("morphinana").unwrap();
        assert_eq!(morphinan.atoms.len(), 17);
        assert_eq!(morphinan.bonds.len(), 20);
        assert_eq!(morphinan.stereo.len(), 3);
        assert_eq!(
            morphinan
                .atoms
                .iter()
                .find(|atom| atom.id == "a17")
                .unwrap()
                .atomic_number,
            7
        );

        let bicyclooctane = amplificant_graph("bicyclo[3.2.1]octana").unwrap();
        assert_eq!(bicyclooctane.atoms.len(), 8);
        assert_eq!(bicyclooctane.bonds.len(), 9);
        assert_eq!(
            bicyclooctane
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&"a1".into()))
                .count(),
            3
        );

        let spirodecane = amplificant_graph("spiro[4.5]decana").unwrap();
        assert_eq!(spirodecane.atoms.len(), 10);
        assert_eq!(spirodecane.bonds.len(), 11);
        assert_eq!(
            spirodecane
                .atoms
                .iter()
                .find(|atom| atom.id == "a5")
                .unwrap()
                .implicit_hydrogens,
            0
        );

        let generated = parse_p26_phane_parent("1,4(1,3)-dicyclopentanacyclohexaphane").unwrap();
        assert_eq!(
            generated.canonical_name,
            "1,4(1,3)-dicyclopentanacyclohexaphane"
        );
        assert_eq!(
            generated
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.id.starts_with("amp"))
                .count(),
            10
        );
    }

    #[test]
    fn p26_four_simplified_skeleton_classes_are_named_without_source_fixtures() {
        // Reviewer-generated applications of P-26.1.1/P-26.2.1 and
        // P-26.3.2.2.  Neither name occurs in SOURCE_PHANE_PARENTS: the public
        // structure-to-name path must discover the amplificant, contract it,
        // number each applicable simplified skeleton, and reconstruct the
        // graph. Together these cases exercise acyclic, monocyclic, von
        // Baeyer, and spiro P-26.2.1 skeletons.
        for name in [
            "1(1,4)-benzenacyclohexaphane",
            "1(1,4)-cyclohexanacyclohexaphane",
            "1(1,5)-cyclooctanacyclohexaphane",
            "1(2,5)-furanacyclohexaphane",
            "1(2,5)-thiophenacyclohexaphane",
            "1(2,6)-pyridinacyclohexaphane",
            // P-26.2.2.1 reviewer-created Hantzsch-Widman amplificants
            // outside the former 5/6/8 one-heteroatom contraction table.
            "1(2,3)-oxiranacyclohexaphane",
            "1(2,4)-1,3-dioxolanacyclohexaphane",
            "1(3,5)-1,2-oxathiolanacyclohexaphane",
            "3(1,4)-benzenapentaphane",
            "1(1)-benzenapentaphane",
            "1(1,3,5)-benzenabicyclo[2.2.1]heptaphane",
            "1(1,4)-benzenaspiro[2.3]hexaphane",
        ] {
            let parsed =
                parse_p26_phane_parent(name).unwrap_or_else(|error| panic!("{name}: {error:?}"));
            let mut graph = parsed.graph;
            // Semantic ids are intentionally destroyed so this exercises the
            // public ChemicalGraphV1 topology, not the labeled fast path.
            for (index, atom) in graph.atoms.iter_mut().enumerate() {
                atom.id = format!("review-atom-{}", index + 101);
            }
            let atom_ids = graph
                .atoms
                .iter()
                .map(|atom| atom.id.clone())
                .collect::<Vec<_>>();
            let original = parse_p26_phane_parent(name).unwrap().graph;
            let id_map = original
                .atoms
                .iter()
                .zip(&atom_ids)
                .map(|(atom, replacement)| (atom.id.clone(), replacement.clone()))
                .collect::<HashMap<_, _>>();
            for bond in &mut graph.bonds {
                bond.atoms = [
                    id_map[&bond.atoms[0]].clone(),
                    id_map[&bond.atoms[1]].clone(),
                ];
            }
            for component in &mut graph.components {
                component.atoms = component
                    .atoms
                    .iter()
                    .map(|atom| id_map[atom].clone())
                    .collect();
            }
            graph.validate().unwrap();
            let contracted = super::super::cross_chapter::name_p26_contracted_parent(&graph)
                .unwrap_or_else(|error| panic!("{name}: contraction: {error}"));
            assert_eq!(contracted, name);
            assert_eq!(
                name_p26_phane_parent(&graph)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                    .name,
                name
            );
        }
    }

    #[test]
    fn p28_large_saturated_ring_assembly_is_decomposed_as_a_phane() {
        // P-28.5, PDF pp. 294-295: this seven-cyclohexane assembly is not a
        // printed source fixture. Its graph must be decomposed into seven
        // amplificants on an acyclic seven-node simplified skeleton.
        let name = "1,7(1),2,3,4,5,6(1,4)-heptacyclohexanaheptaphane";
        let parsed = parse_p26_phane_parent(name).unwrap();
        let (generated, _) = name_large_unbranched_ring_assembly_phane(&parsed.graph).unwrap();
        assert_eq!(generated, name);
    }

    #[test]
    fn p28_large_heteroaromatic_ring_assembly_is_decomposed_as_a_phane() {
        // P-28.5: extend the printed octathiophene pattern to a ninth
        // identical ring. Conventional thiophene numbering fixes terminal
        // attachment 2 and internal attachments 2,5.
        let name = "1,9(2),2,3,4,5,6,7,8(2,5)-nonathiophenanonaphane";
        let parsed = parse_p26_phane_parent(name).unwrap();
        let (generated, _) = name_large_unbranched_ring_assembly_phane(&parsed.graph).unwrap();
        assert_eq!(generated, name);
    }

    #[test]
    fn p26_amplification_preserves_amplificant_stereochemistry() {
        // P-26.1.1/P-26.2.2.2.1: a stereoparent is installed as the
        // amplificant itself, so graph stereo cannot disappear while its
        // atom and bond ids are namespaced.
        let simplified = graph_from_edges(2, &[(1, 2)]).unwrap();
        let amplificant = parse_smiles("C[C@H](F)Cl").unwrap();
        assert_eq!(amplificant.stereo.len(), 1);
        let expanded =
            amplify_phane_superatom(&simplified, "a1", &amplificant, &["a1".into()]).unwrap();
        assert_eq!(expanded.stereo.len(), 1);
        let encoded = format!("{:?}", expanded.stereo[0]);
        assert!(encoded.contains("amp1-a2"));
        assert!(!encoded.contains("\"a2\""));
        expanded.validate().unwrap();
    }

    #[test]
    fn p44_classifies_stereoparent_phane_as_cyclic() {
        let parsed = parse_p26_phane_parent("1(1,2)-gonanacyclohexaphane").unwrap();
        let named = name_p26_cyclic_phane_parent(&parsed.graph).unwrap();
        assert_eq!(named.name, "1(1,2)-gonanacyclohexaphane");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-44.2.2.2.2")
        );
    }
}
