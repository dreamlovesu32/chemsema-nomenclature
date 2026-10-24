//! P-29.3.3 substituent prefixes from saturated cyclic parent hydrides.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::parse_hydrocarbon_name;
use super::alkane::ALKANE_ROOTS;
use super::polycycles::parse_von_baeyer_parent_name;

#[derive(Debug)]
pub(crate) struct P29SaturatedCyclicPrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct PrefixSpec {
    name: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
}

const PREFIX_SPECS: &[PrefixSpec] = &[
    PrefixSpec {
        name: "bicyclo[2.2.2]octan-2-yl",
        graph: bicyclooctan_yl,
    },
    PrefixSpec {
        name: "bicyclo[2.2.1]heptan-2-yl",
        graph: bicycloheptan_yl,
    },
    PrefixSpec {
        name: "spiro[4.4]nonan-2-ylidene",
        graph: spirononane_ylidene,
    },
    PrefixSpec {
        name: "cyclohexyl",
        graph: cyclohexyl,
    },
    PrefixSpec {
        name: "cyclopentylidene",
        graph: cyclopentylidene,
    },
    PrefixSpec {
        name: "cyclohexan-1-yl-2-ylidene",
        graph: cyclohexan_yl_ylidene,
    },
    PrefixSpec {
        name: "cyclopentane-1,3-diyl",
        graph: cyclopentane_diyl,
    },
    PrefixSpec {
        name: "phosphinane-3,5-diyl",
        graph: phosphinane_diyl,
    },
    PrefixSpec {
        name: "oxolan-3-yl-4-ylidene",
        graph: oxolan_yl_ylidene,
    },
    PrefixSpec {
        name: "1-oxacyclododecan-7-yl",
        graph: oxacyclododecan_yl,
    },
    PrefixSpec {
        name: "2-thiabicyclo[2.2.2]octan-3-yl",
        graph: thiabicyclooctan_yl,
    },
    PrefixSpec {
        name: "2-phosphaspiro[4.5]decan-8-yl",
        graph: phosphaspirodecane_yl,
    },
];

pub(crate) fn is_p29_saturated_cyclic_prefix(name: &str) -> bool {
    PREFIX_SPECS
        .iter()
        .any(|specification| specification.name == name)
        || parse_cycloalkyl_size(name).is_some()
}

fn cycloalkyl_name(size: usize) -> String {
    format!("cyclo{}yl", ALKANE_ROOTS[size])
}

fn parse_cycloalkyl_size(name: &str) -> Option<usize> {
    (3..ALKANE_ROOTS.len()).find(|size| name == cycloalkyl_name(*size))
}

fn cycloalkyl(size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3/P-57.1.5.1: method (1) removes one hydrogen from an
    // unsubstituted cycloalkane and contracts `cycloalkane` to
    // `cycloalkyl`; symmetry makes the attachment atom locant-free.
    saturated_cycle(size, &[], &[(1, RadicalState::Doublet)])
}

fn bicyclooctan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.5.1, PDF p. 464: fixed P-23 numbering of
    // bicyclo[2.2.2]octane is retained and the monovalent free valence is
    // formed at C-2.
    let mut graph = parse_von_baeyer_parent_name("bicyclo[2.2.2]octane")
        .map_err(invalid)?
        .graph;
    mark_single_free_valence(&mut graph, "a2")?;
    Ok(graph)
}

fn bicycloheptan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.2, PDF p. 298: method (2) preserves the established P-23
    // bicyclo numbering and cites the free-valence atom as locant 2.
    let mut graph = parse_von_baeyer_parent_name("bicyclo[2.2.1]heptane")
        .map_err(invalid)?
        .graph;
    mark_single_free_valence(&mut graph, "a2")?;
    Ok(graph)
}

fn spirononane_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.2, PDF p. 298: method (2) elides the terminal parent `e` and
    // retains the P-24 spiro locant for the two-free-valence site.
    let mut graph = parse_hydrocarbon_name("spiro[4.4]nonane")?.graph;
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a2")
        .ok_or_else(|| invalid("P-29.2 spiro locant 2 is absent".into()))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(2)
        .ok_or_else(|| invalid("P-29.2 spiro locant 2 lacks two hydrogens".into()))?;
    atom.radical = RadicalState::Triplet;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

pub(crate) fn parse_p29_saturated_cyclic_prefix(
    name: &str,
) -> Result<P29SaturatedCyclicPrefixParse, NamingFailure> {
    if let Some(size) = parse_cycloalkyl_size(name) {
        return Ok(P29SaturatedCyclicPrefixParse {
            graph: cycloalkyl(size)?,
            canonical_name: cycloalkyl_name(size),
            decisions: decisions(),
        });
    }
    let specification = PREFIX_SPECS
        .iter()
        .find(|specification| specification.name == name)
        .ok_or_else(|| unsupported(name))?;
    Ok(P29SaturatedCyclicPrefixParse {
        graph: (specification.graph)()?,
        canonical_name: name.into(),
        decisions: decisions(),
    })
}

pub(crate) fn name_p29_saturated_cyclic_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for size in 3..ALKANE_ROOTS.len() {
        let candidate = cycloalkyl(size)?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: cycloalkyl_name(size),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(),
                warnings: Vec::new(),
            });
        }
    }
    for specification in PREFIX_SPECS {
        let candidate = (specification.graph)()?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a printed P-29.3.3 saturated cyclic fragment",
    ))
}

fn cyclohexyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 302: monovalent cycloalkane prefixes use traditional
    // method (1), hence `cyclohexyl`, not `cyclohexane-1-yl`.
    saturated_cycle(6, &[], &[(1, RadicalState::Doublet)])
}

fn cyclopentylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 302: both H atoms at C-1 become free valences.
    saturated_cycle(5, &[], &[(1, RadicalState::Triplet)])
}

fn cyclohexan_yl_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3/P-29.2, PDF p. 302: yl precedes ylidene at locants 1 and 2.
    saturated_cycle(
        6,
        &[],
        &[(1, RadicalState::Doublet), (2, RadicalState::Triplet)],
    )
}

fn cyclopentane_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 302: two monovalent sites occupy locants 1 and 3.
    saturated_cycle(
        5,
        &[],
        &[(1, RadicalState::Doublet), (3, RadicalState::Doublet)],
    )
}

fn phosphinane_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 302: P-1 remains PH; C-3 and C-5 are the diyl sites.
    saturated_cycle(
        6,
        &[(1, 15)],
        &[(3, RadicalState::Doublet), (5, RadicalState::Doublet)],
    )
}

fn oxolan_yl_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 302: O-1 fixes numbering before C-3 yl and C-4 ylidene.
    saturated_cycle(
        5,
        &[(1, 8)],
        &[(3, RadicalState::Doublet), (4, RadicalState::Triplet)],
    )
}

fn oxacyclododecan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 303: O-1 fixes the twelve-ring numbering; C-7 bears yl.
    saturated_cycle(12, &[(1, 8)], &[(7, RadicalState::Doublet)])
}

fn thiabicyclooctan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 303: P-23 numbering fixes 2-thia and the C-3 valence.
    let mut graph = parse_von_baeyer_parent_name("2-thiabicyclo[2.2.2]octane")
        .map_err(invalid)?
        .graph;
    mark_single_free_valence(&mut graph, "a3")?;
    Ok(graph)
}

fn phosphaspirodecane_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.3, PDF p. 303: P-24 numbering fixes 2-phospha and C-8 yl.
    let mut graph = parse_hydrocarbon_name("spiro[4.5]decane")?.graph;
    let phosphorus = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a2")
        .ok_or_else(|| invalid("P-29.3.3 spiro locant 2 is absent".into()))?;
    phosphorus.atomic_number = 15;
    phosphorus.implicit_hydrogens = 1;
    mark_single_free_valence(&mut graph, "a8")?;
    Ok(graph)
}

fn mark_single_free_valence(graph: &mut ChemicalGraphV1, id: &str) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid(format!("P-29.3.3 locant {id} is absent")))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid(format!("P-29.3.3 locant {id} lacks hydrogen")))?;
    atom.radical = RadicalState::Doublet;
    // P-29.2/GraphV1: the removed hydrogen is an attachment valence, not
    // merely an electronic radical label. Preserve it explicitly so later
    // P-66 composition can attach this cyclic prefix without guessing.
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: id.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)
}

fn saturated_cycle(
    size: usize,
    replacements: &[(usize, u8)],
    free_valences: &[(usize, RadicalState)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut atoms = (1..=size)
        .map(|locant| {
            let atomic_number = replacements
                .iter()
                .find_map(|(candidate, number)| (*candidate == locant).then_some(*number))
                .unwrap_or(6);
            let valence = match atomic_number {
                6 => 4,
                8 => 2,
                15 => 3,
                _ => unreachable!("enumerated P-29.3.3 replacement"),
            };
            AtomV1 {
                id: format!("a{locant}"),
                atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: valence - 2,
            }
        })
        .collect::<Vec<_>>();
    for (locant, radical) in free_valences {
        let atom = &mut atoms[*locant - 1];
        let removed = match radical {
            RadicalState::Doublet => 1,
            RadicalState::Triplet => 2,
            RadicalState::Quartet => 3,
            _ => return Err(invalid("P-29.3.3 invalid free-valence marker".into())),
        };
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(removed)
            .ok_or_else(|| invalid(format!("P-29.3.3 locant {locant} lacks hydrogen")))?;
        atom.radical = radical.clone();
    }
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: (1..=size)
            .map(|locant| BondV1 {
                id: format!("b{locant}"),
                atoms: [
                    format!("a{locant}"),
                    format!("a{}", if locant == size { 1 } else { locant + 1 }),
                ],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=size).map(|locant| format!("a{locant}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: free_valences
                .iter()
                .map(|(locant, radical)| FreeValenceSiteV1 {
                    atom: format!("a{locant}"),
                    order: match radical {
                        RadicalState::Doublet => FreeValenceOrderV1::Single,
                        RadicalState::Triplet => FreeValenceOrderV1::Double,
                        RadicalState::Quartet => FreeValenceOrderV1::Triple,
                        _ => unreachable!("validated P-29.3.3 free-valence marker"),
                    },
                })
                .collect(),
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p29.3.3".into(),
            source_section: "P-29.3.3".into(),
            summary: "derived a prefix from the fixed numbering of a saturated cyclic parent"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.2".into(),
            source_section: "P-29.2".into(),
            summary: "assigned low locants and cited yl before ylidene before ylidyne".into(),
        },
        RuleDecision {
            // P-57.1.5.1, PDF pp. 463-464: cycloalkanes use the
            // cycloalkyl-type prefix; other cyclic parents use the
            // locanted alkanyl-type construction.
            rule_id: "en.iupac2013.p-57.1.5".into(),
            source_section: "P-57.1.5".into(),
            summary:
                "selected the preferred cyclic parent-hydride prefix form from its fixed ring numbering"
                    .into(),
        },
    ]
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.3.3 saturated cyclic substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_printed_p29_3_3_prefixes_have_fragment_graphs() {
        for specification in PREFIX_SPECS {
            let graph = (specification.graph)()
                .unwrap_or_else(|error| panic!("{}: {error:?}", specification.name));
            assert_eq!(
                name_p29_saturated_cyclic_prefix(&graph).unwrap().name,
                specification.name
            );
        }
    }

    #[test]
    fn monovalent_cycloalkyl_family_is_generated_bidirectionally() {
        for size in 3..ALKANE_ROOTS.len() {
            let name = cycloalkyl_name(size);
            let parsed = parse_p29_saturated_cyclic_prefix(&name)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert_eq!(parsed.canonical_name, name);
            assert_eq!(
                name_p29_saturated_cyclic_prefix(&parsed.graph)
                    .unwrap()
                    .name,
                name
            );
            let topology = parsed.graph.free_valence_topology().unwrap();
            assert_eq!(topology.sites.len(), 1);
            assert_eq!(topology.sites[0].order, FreeValenceOrderV1::Single);
        }
    }
}
