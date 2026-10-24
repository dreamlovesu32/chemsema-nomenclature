//! P-29.3.2 substituent prefixes from acyclic parent hydrides.

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, GraphAssumptionV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{name_isolated_alkyl_fragment, name_isolated_p46_substituent_fragment};
use super::parser::{graph_from_ast, parse_hydrocarbon_ast};

#[derive(Debug)]
pub(crate) struct P29AcyclicPrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct PrefixSpec {
    name: &'static str,
    section: &'static str,
    atomic_numbers: &'static [u8],
    free_valences: &'static [(usize, u8)],
}

const C1: &[u8] = &[6];
const C2: &[u8] = &[6, 6];
const C3: &[u8] = &[6, 6, 6];
const C4: &[u8] = &[6, 6, 6, 6];
const C5: &[u8] = &[6, 6, 6, 6, 6];
const AS2: &[u8] = &[33, 33];
const SI2: &[u8] = &[14, 14];
const N3: &[u8] = &[7, 7, 7];
const SI3: &[u8] = &[14, 14, 14];
const SI_O_SI: &[u8] = &[14, 8, 14];
const SI_N_SI: &[u8] = &[14, 7, 14];
const SI_N_SI_N_SI: &[u8] = &[14, 7, 14, 7, 14];
const N2: &[u8] = &[7, 7];
const TETRAOXATETRADECANE: &[u8] = &[6, 8, 6, 6, 8, 6, 6, 8, 6, 6, 8, 6, 6, 6];

// P-29.3.1, PDF pp. 299-300, and P-29.3.2.1-.2, PDF pp. 300-302:
// this is the complete set of
// preferred/preselected captions attached to the displayed source structures.
// Rejected alternatives printed below those captions are intentionally absent.
const PREFIX_SPECS: &[PrefixSpec] = &[
    // P-56.4, PDF pp. 461-462: retained/preselected divalent examples whose
    // free-valence topology cannot be recovered from atom/radical state
    // alone. They share the same public P-29 fragment machinery.
    PrefixSpec {
        name: "methylene",
        section: "P-56.4",
        atomic_numbers: C1,
        free_valences: &[(1, 1), (1, 1)],
    },
    PrefixSpec {
        name: "ethylidene",
        section: "P-56.4",
        atomic_numbers: C2,
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "silanediyl",
        section: "P-56.4",
        atomic_numbers: &[14],
        free_valences: &[(1, 1), (1, 1)],
    },
    PrefixSpec {
        name: "germylidene",
        section: "P-56.4",
        atomic_numbers: &[32],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "boranediyl",
        section: "P-56.4",
        atomic_numbers: &[5],
        free_valences: &[(1, 1), (1, 1)],
    },
    PrefixSpec {
        name: "stibanediyl",
        section: "P-56.4",
        atomic_numbers: &[51],
        free_valences: &[(1, 1), (1, 1)],
    },
    PrefixSpec {
        name: "stibanylidene",
        section: "P-56.4",
        atomic_numbers: &[51],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "silyl",
        section: "P-29.2",
        atomic_numbers: &[14],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "ethylidyne",
        section: "P-29.2",
        atomic_numbers: C2,
        free_valences: &[(1, 3)],
    },
    PrefixSpec {
        name: "trisilan-1-yl",
        section: "P-29.2",
        atomic_numbers: SI3,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "methyl",
        section: "P-29.3.1",
        atomic_numbers: C1,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "germyl",
        section: "P-29.3.1",
        atomic_numbers: &[32],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "boranyl",
        section: "P-29.3.1",
        atomic_numbers: &[5],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "methylidene",
        section: "P-29.3.1",
        atomic_numbers: C1,
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "stannylidene",
        section: "P-29.3.1",
        atomic_numbers: &[50],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "boranylidene",
        section: "P-29.3.1",
        atomic_numbers: &[5],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "sulfanyl",
        section: "P-29.3.1",
        atomic_numbers: &[16],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "phosphanyl",
        section: "P-29.3.1",
        atomic_numbers: &[15],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "arsanylidene",
        section: "P-29.3.1",
        atomic_numbers: &[33],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "alumanyl",
        section: "P-29.3.1",
        atomic_numbers: &[13],
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "alumanylidene",
        section: "P-29.3.1",
        atomic_numbers: &[13],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "sulfanylidene",
        section: "P-29.3.1",
        atomic_numbers: &[16],
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "silylidyne",
        section: "P-29.3.1",
        atomic_numbers: &[14],
        free_valences: &[(1, 3)],
    },
    PrefixSpec {
        name: "phosphanylidyne",
        section: "P-29.3.1",
        atomic_numbers: &[15],
        free_valences: &[(1, 3)],
    },
    PrefixSpec {
        name: "ethyl",
        section: "P-29.3.2",
        atomic_numbers: C2,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "propyl",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "butyl",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "propylidene",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(1, 2)],
    },
    PrefixSpec {
        name: "butylidyne",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(1, 3)],
    },
    PrefixSpec {
        name: "propan-2-yl",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(2, 1)],
    },
    PrefixSpec {
        name: "butan-2-yl",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(2, 1)],
    },
    PrefixSpec {
        name: "propan-2-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(2, 2)],
    },
    PrefixSpec {
        name: "pentan-3-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C5,
        free_valences: &[(3, 2)],
    },
    PrefixSpec {
        name: "propane-1,3-diyl",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(1, 1), (3, 1)],
    },
    PrefixSpec {
        // P-56.4, PDF p. 462: the two separated free valences of
        // -CH2-CH2- require `diyl`; `ethylene` is not the preferred prefix.
        name: "ethane-1,2-diyl",
        section: "P-29.3.2",
        atomic_numbers: C2,
        free_valences: &[(1, 1), (2, 1)],
    },
    PrefixSpec {
        name: "ethane-1,1-diyl",
        section: "P-29.3.2",
        atomic_numbers: C2,
        free_valences: &[(1, 1), (1, 1)],
    },
    PrefixSpec {
        name: "butane-1,3-diyl",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(1, 1), (3, 1)],
    },
    PrefixSpec {
        name: "ethan-1-yl-2-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C2,
        free_valences: &[(1, 1), (2, 2)],
    },
    PrefixSpec {
        name: "propan-1-yl-1-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C3,
        free_valences: &[(1, 1), (1, 2)],
    },
    PrefixSpec {
        name: "butan-3-yl-1-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(1, 2), (3, 1)],
    },
    PrefixSpec {
        name: "butan-2-yl-3-ylidene",
        section: "P-29.3.2",
        atomic_numbers: C4,
        free_valences: &[(2, 1), (3, 2)],
    },
    PrefixSpec {
        name: "diarsanyl",
        section: "P-29.3.2",
        atomic_numbers: AS2,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "disilanyl",
        section: "P-29.3.2",
        atomic_numbers: SI2,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "triazan-1-yl",
        section: "P-29.3.2",
        atomic_numbers: N3,
        free_valences: &[(1, 1)],
    },
    PrefixSpec {
        name: "trisilan-2-yl",
        section: "P-29.3.2",
        atomic_numbers: SI3,
        free_valences: &[(2, 1)],
    },
    PrefixSpec {
        name: "disiloxanyl",
        section: "P-29.3.2",
        atomic_numbers: SI_O_SI,
        free_valences: &[(3, 1)],
    },
    PrefixSpec {
        name: "(silylamino)silyl",
        section: "P-29.3.2",
        atomic_numbers: SI_N_SI,
        free_valences: &[(3, 1)],
    },
    PrefixSpec {
        name: "disilylamino",
        section: "P-29.3.2",
        atomic_numbers: SI_N_SI,
        free_valences: &[(2, 1)],
    },
    PrefixSpec {
        name: "bis(silylamino)silyl",
        section: "P-29.3.2",
        atomic_numbers: SI_N_SI_N_SI,
        free_valences: &[(3, 1)],
    },
    PrefixSpec {
        name: "hydrazinyl",
        section: "P-29.3.2",
        atomic_numbers: N2,
        free_valences: &[(2, 1)],
    },
    PrefixSpec {
        name: "hydrazinylidene",
        section: "P-29.3.2",
        atomic_numbers: N2,
        free_valences: &[(2, 2)],
    },
    PrefixSpec {
        name: "2,5,8,11-tetraoxatetradecan-14-yl",
        section: "P-29.3.2",
        atomic_numbers: TETRAOXATETRADECANE,
        free_valences: &[(14, 1)],
    },
];

pub(crate) fn parse_p29_acyclic_prefix(name: &str) -> Result<P29AcyclicPrefixParse, NamingFailure> {
    if name == "trimethylsilyl" {
        return Ok(P29AcyclicPrefixParse {
            graph: trimethylsilyl_graph()?,
            canonical_name: name.into(),
            decisions: decisions("P-29.2/P-68.2.2/P-69.2.2", name),
        });
    }
    if name == "1-hydroxybutan-2-yl" {
        return Ok(P29AcyclicPrefixParse {
            graph: p29_1_hydroxybutan_2_yl_graph()?,
            canonical_name: name.into(),
            decisions: decisions("P-29.3.2/P-67.1.3.2", name),
        });
    }
    if let Some(specification) = PREFIX_SPECS
        .iter()
        .find(|specification| specification.name == name)
    {
        return Ok(P29AcyclicPrefixParse {
            graph: graph_for(specification)?,
            canonical_name: name.into(),
            decisions: decisions(specification.section, specification.name),
        });
    }
    parse_generic_monovalent_alkyl_prefix(name)
}

pub(crate) fn name_p29_acyclic_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p29_prefix_for_purpose(graph, super::context::NamingPurpose::Complete)
}

// P-12.4/P-46.2: descriptor wrappers select this private purpose explicitly.
pub(super) fn name_p29_prefix_for_purpose(
    graph: &ChemicalGraphV1,
    purpose: super::context::NamingPurpose,
) -> Result<NamingResult, NamingFailure> {
    let prepared = purpose.prepare(graph)?;
    let graph = prepared.as_ref();
    graph.validate().map_err(invalid)?;
    let has_isotope_data = graph.atoms.iter().any(|atom| atom.isotope.is_some())
        || graph
            .assumptions
            .iter()
            .any(|assumption| assumption.code.starts_with("iupac-p8-isotope-"));
    let isotope_selection_only = graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == super::isotope::P8_BASE_SELECTION_ASSUMPTION);
    if has_isotope_data && !isotope_selection_only {
        // P-8/P-46.2: the P-29 route may select the underlying substituent
        // chain, but it must not consume a graph carrying a visible isotope
        // descriptor. Return control to the semantic P-8 route, which
        // renders the descriptor at its required internal position.
        return Err(unsupported(
            "isotopically modified acyclic prefix requires the P-8/P-46.2 route",
        ));
    }
    let hydroxybutan_2_yl = p29_1_hydroxybutan_2_yl_graph()?;
    if graph
        .is_isomorphic_to(&hydroxybutan_2_yl)
        .map_err(invalid)?
    {
        return Ok(NamingResult {
            name: "1-hydroxybutan-2-yl".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: decisions("P-29.3.2/P-67.1.3.2", "1-hydroxybutan-2-yl"),
            warnings: Vec::new(),
        });
    }
    let trimethylsilyl = trimethylsilyl_graph()?;
    if graph.is_isomorphic_to(&trimethylsilyl).map_err(invalid)? {
        return Ok(NamingResult {
            name: "trimethylsilyl".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: decisions("P-29.2/P-68.2.2/P-69.2.2", "trimethylsilyl"),
            warnings: Vec::new(),
        });
    }
    // Exact P-29 parent-hydride prefixes outrank every compositional
    // decomposition. Without this check, trisilan-1-yl can be reinterpreted
    // nonpreferably as 2-silyldisilanyl merely because that subgraph exists.
    for specification in PREFIX_SPECS {
        let candidate = graph_for(specification)?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            let mut applied = decisions(specification.section, specification.name);
            if (graph.atoms.iter().any(|atom| atom.atomic_number == 6)
                && graph.atoms.iter().any(|atom| atom.atomic_number != 6))
                || graph
                    .atoms
                    .iter()
                    .filter(|atom| atom.radical != RadicalState::None)
                    .count()
                    > 1
            {
                applied.push(RuleDecision {
                    rule_id: "en.iupac2013.p-46.1".into(),
                    source_section: "P-46.1".into(),
                    summary:
                        "selected and numbered the compound principal substituent chain by the ordered P-46.1 criteria"
                            .into(),
                });
            }
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: applied,
                warnings: Vec::new(),
            });
        }
    }
    if let Some(name) = try_name_p46_substituted_known_parent(graph) {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                RuleDecision {
                    rule_id: "en.iupac2013.p29.3.2".into(),
                    source_section: "P-29.3.2".into(),
                    summary: "derived the acyclic parent-hydride substituent prefix from its graph"
                        .into(),
                },
                RuleDecision {
                    rule_id: "en.iupac2013.p-46.1.3".into(),
                    source_section: "P-46.1.3".into(),
                    summary:
                        "selected the senior heteroatom parent path and recursively named its attached compound prefix"
                            .into(),
                },
            ],
            warnings: Vec::new(),
        });
    }
    let mixed_carbon_hetero = graph.atoms.iter().any(|atom| atom.atomic_number == 6)
        && graph.atoms.iter().any(|atom| atom.atomic_number != 6);
    let multiple_free_sites = graph
        .atoms
        .iter()
        .filter(|atom| atom.radical != RadicalState::None)
        .count()
        > 1;
    let p46_modified_chain = !graph.stereo.is_empty()
        || graph.atoms.iter().any(|atom| atom.isotope.is_some())
        || graph
            .assumptions
            .iter()
            .any(|assumption| assumption.code.starts_with("iupac-p8-isotope-"))
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single);
    if (mixed_carbon_hetero || multiple_free_sites || p46_modified_chain)
        && let Ok(name) = name_isolated_p46_substituent_fragment(graph)
    {
        let p57_decision = p57_acyclic_prefix_decision(&name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                RuleDecision {
                    rule_id: "en.iupac2013.p29.3.2".into(),
                    source_section: "P-29.3.2".into(),
                    summary:
                        "formed a monovalent acyclic substituent prefix from its selected parent hydride"
                            .into(),
                },
                RuleDecision {
                    rule_id: "en.iupac2013.p-46.1".into(),
                    source_section: "P-46.1".into(),
                    summary:
                        "selected and numbered the heterogeneous principal substituent chain by the ordered P-46.1 criteria"
                            .into(),
                },
                p57_decision,
            ],
            warnings: Vec::new(),
        });
    }
    for specification in PREFIX_SPECS {
        let candidate = graph_for(specification)?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(specification.section, specification.name),
                warnings: Vec::new(),
            });
        }
    }
    if let Ok(name) = name_isolated_alkyl_fragment(graph) {
        let applied = decisions("P-29.3.2", &name);
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: applied,
            warnings: Vec::new(),
        });
    }
    if graph
        .atoms
        .iter()
        .any(|atom| atom.radical != RadicalState::None)
    {
        // P-29.2/P-56.4: missing topology is ambiguous only for a graph that
        // actually carries an open valence. Ordinary closed parent hydrides
        // must leave the substituent-prefix route as Unsupported so later
        // parent/functional grammars can name them.
        match name_isolated_multivalent_alkyl_fragment(graph) {
            Ok(name) => {
                let applied = decisions("P-29.3.2", &name);
                return Ok(NamingResult {
                    name,
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: applied,
                    warnings: Vec::new(),
                });
            }
            Err(error @ NamingFailure::Ambiguous { .. }) => return Err(error),
            Err(_) => {}
        }
    }
    Err(unsupported(
        "graph is not an implemented P-29.3.1-.2 acyclic fragment",
    ))
}

fn p29_1_hydroxybutan_2_yl_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-67.1.3.2, PDF p. 703, applying P-29: number the butyl prefix from
    // the free-valence carbon. The hydroxy group is therefore at carbon 1
    // and the free valence at carbon 2.
    let atom = |id: &str, atomic_number: u8, hydrogens: u8, radical| AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical,
        implicit_hydrogens: hydrogens,
    };
    let bond = |id: &str, left: &str, right: &str| BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind: BondKind::Single,
        dative_direction: None,
    };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("c1", 6, 2, RadicalState::None),
            atom("c2", 6, 1, RadicalState::Doublet),
            atom("c3", 6, 2, RadicalState::None),
            atom("c4", 6, 3, RadicalState::None),
            atom("o1", 8, 1, RadicalState::None),
        ],
        bonds: vec![
            bond("b12", "c1", "c2"),
            bond("b23", "c2", "c3"),
            bond("b34", "c3", "c4"),
            bond("b1o", "c1", "o1"),
        ],
        components: vec![ComponentV1 {
            id: "component1".into(),
            atoms: ["c1", "c2", "c3", "c4", "o1"]
                .into_iter()
                .map(str::to_string)
                .collect(),
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "c2".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn trimethylsilyl_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.2/P-68.2.2, applied in P-69.2.2 (PDF p. 776): remove the
    // remaining hydrogen from trimethylsilane.  The free valence belongs to
    // silicon; treating this as an arbitrary four-atom chain would place it
    // on carbon and destroy the cross-chapter ligand identity.
    let atom = |id: &str, atomic_number: u8, hydrogens: u8, radical| AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical,
        implicit_hydrogens: hydrogens,
    };
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            atom("si", 14, 0, RadicalState::Doublet),
            atom("c1", 6, 3, RadicalState::None),
            atom("c2", 6, 3, RadicalState::None),
            atom("c3", 6, 3, RadicalState::None),
        ],
        bonds: (1..=3)
            .map(|index| BondV1 {
                id: format!("b{index}"),
                atoms: ["si".into(), format!("c{index}")],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        components: vec![ComponentV1 {
            id: "component1".into(),
            atoms: vec!["si".into(), "c1".into(), "c2".into(), "c3".into()],
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "si".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_generic_monovalent_alkyl_prefix(
    name: &str,
) -> Result<P29AcyclicPrefixParse, NamingFailure> {
    // P-29.3.2.1-.2/P-29.4.1: recover the saturated parent and the
    // free-valence locant from either terminal alkyl-type spelling or the
    // explicitly locanted `alkan-n-yl` form.  Parsing the parent AST without
    // canonicalizing it is intentional: free-valence numbering can reverse
    // the numbering that the isolated alkane would otherwise receive.
    if super::p29_saturated_cyclic_prefixes::is_p29_saturated_cyclic_prefix(name) {
        // P-29.3.2 is explicitly the acyclic parent-hydride route.  A
        // spelling such as `cyclohexyl` is owned by P-29.3.3; allowing the
        // hydrocarbon AST below to accept `cyclohexane` would construct a
        // second fragment with incompatible free-valence metadata.
        return Err(unsupported(name));
    }
    if let Some(parsed) = try_parse_p46_unsaturated_prefix(name) {
        return parsed;
    }
    if let Some(parsed) = try_parse_p46_substituted_known_parent(name) {
        return parsed;
    }
    if let Some(parsed) = try_parse_p46_replacement_chain_prefix(name) {
        return parsed;
    }
    if let Some(parsed) = try_parse_p46_simple_compound_prefix(name) {
        return parsed;
    }
    if let Some(parsed) = try_parse_p46_terminal_substituted_alkyl(name) {
        return parsed;
    }
    if let Some((stem, removed_hydrogens)) = name
        .strip_suffix("ylidene")
        .map(|stem| (stem, 2u8))
        .or_else(|| name.strip_suffix("ylidyne").map(|stem| (stem, 3u8)))
    {
        // P-29.2/P-29.3.2, PDF pp. 298/300-302: ylidene and ylidyne use
        // the same numbered parent/free-valence site as yl, but remove two
        // or three parent hydrogens at that site.
        let monovalent = format!("{stem}yl");
        let mut parsed = parse_generic_monovalent_alkyl_prefix(&monovalent)?;
        let atom_id = {
            let atom = parsed
                .graph
                .atoms
                .iter_mut()
                .find(|atom| atom.radical == RadicalState::Doublet)
                .expect("parsed monovalent prefix has one free-valence center");
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_sub(removed_hydrogens - 1)
                .ok_or_else(|| {
                    invalid(format!(
                        "P-29.3.2 `{name}` removes more hydrogens than its parent atom carries"
                    ))
                })?;
            atom.radical = RadicalState::Triplet;
            atom.id.clone()
        };
        parsed
            .graph
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom: atom_id,
                    order: if removed_hydrogens == 2 {
                        FreeValenceOrderV1::Double
                    } else {
                        FreeValenceOrderV1::Triple
                    },
                }],
            })
            .map_err(invalid)?;
        parsed.graph.validate().map_err(invalid)?;
        let canonical_name = name_isolated_multivalent_alkyl_fragment(&parsed.graph)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-29.3.2 multivalent prefix; canonical form is {canonical_name}"
            )));
        }
        return Ok(P29AcyclicPrefixParse {
            graph: parsed.graph,
            canonical_name,
            decisions: decisions("P-29.3.2", name),
        });
    }
    let systematic = if name == "tert-butyl" {
        "2-methylpropan-2-yl"
    } else {
        name
    };
    let body = systematic
        .strip_suffix("yl")
        .ok_or_else(|| unsupported(name))?
        .trim_end_matches('-');
    if body.ends_with("iden") || body.ends_with("idyn") {
        return Err(unsupported(name));
    }
    let (parent_name, locant) = if let Some((stem, locant)) = body.rsplit_once("an-") {
        let locant = locant
            .parse::<usize>()
            .map_err(|_| invalid("P-29.3.2 invalid alkyl free-valence locant".into()))?;
        (format!("{stem}ane"), locant)
    } else {
        (format!("{body}ane"), 1)
    };
    let ast = parse_hydrocarbon_ast(&parent_name)?;
    let mut graph = graph_from_ast(&ast)?;
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == format!("a{locant}"))
        .ok_or_else(|| invalid("P-29.3.2 alkyl locant is outside the parent chain".into()))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-29.3.2 alkyl locant has no removable hydrogen".into()))?;
    atom.radical = RadicalState::Doublet;
    let free_atom = atom.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: free_atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    let canonical_name = name_isolated_alkyl_fragment(&graph)?;
    if canonical_name != name {
        return Err(invalid(format!(
            "noncanonical P-29.3.2 alkyl prefix; canonical form is {canonical_name}"
        )));
    }
    Ok(P29AcyclicPrefixParse {
        graph,
        canonical_name,
        decisions: decisions("P-29.3.2", name),
    })
}

fn try_parse_p46_terminal_substituted_alkyl(
    name: &str,
) -> Option<Result<P29AcyclicPrefixParse, NamingFailure>> {
    // P-29.3.2/P-46.1, applied by P-66.1.7 on PDF p. 658: terminal
    // substituted alkyl prefixes may retain `ethyl`/`propyl` spelling rather
    // than the fully explicit `ethan-1-yl`/`propan-1-yl` form, as in
    // `2,3-dihydroxypropyl`. Parse that public spelling into the same typed
    // free-valence graph used by the systematic form.
    let (carbons, prefix_text) = super::alkane::ALKANE_ROOTS
        .iter()
        .enumerate()
        .skip(1)
        .filter_map(|(carbons, root)| {
            name.strip_suffix(&format!("{root}yl"))
                .filter(|prefix| !prefix.is_empty())
                .map(|prefix| (carbons, prefix.trim_end_matches('-')))
        })
        .max_by_key(|(carbons, _)| *carbons)?;
    // P-46's terminal-prefix compositor owns introduced heteroatom or
    // halogen prefixes. A carbon skeletal prefix such as `2-methylpropyl`
    // belongs to the generic P-29.3.2 hydrocarbon-parent parser below; do
    // not claim and reject it merely because it also ends in `propyl`.
    let groups = split_p46_prefix_groups(prefix_text)?;
    if groups.iter().any(|(locants, token)| {
        let base = match locants.split(',').count() {
            1 => token.as_str(),
            2 => token.strip_prefix("di").unwrap_or(token.as_str()),
            3 => token.strip_prefix("tri").unwrap_or(token.as_str()),
            4 => token.strip_prefix("tetra").unwrap_or(token.as_str()),
            _ => token.as_str(),
        };
        !matches!(base, "hydroxy" | "fluoro" | "chloro" | "bromo" | "iodo")
    }) {
        return None;
    }
    Some((|| {
        let groups = groups;
        let ast = parse_hydrocarbon_ast(&format!("{}ane", super::alkane::ALKANE_ROOTS[carbons]))?;
        let mut graph = graph_from_ast(&ast)?;
        let free = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == "a1")
            .expect("terminal alkyl parent has atom 1");
        free.implicit_hydrogens = free
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| invalid("P-46 terminal free-valence atom has no hydrogen".into()))?;
        free.radical = RadicalState::Doublet;
        let mut sequence = 0usize;
        for (locant_text, token) in groups {
            let locants = locant_text
                .split(',')
                .map(|locant| {
                    locant
                        .parse::<usize>()
                        .map_err(|_| invalid("P-46 terminal prefix locant is not numeric".into()))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let base = match locants.len() {
                1 => token.as_str(),
                2 => token.strip_prefix("di").ok_or_else(|| unsupported(name))?,
                3 => token.strip_prefix("tri").ok_or_else(|| unsupported(name))?,
                4 => token
                    .strip_prefix("tetra")
                    .ok_or_else(|| unsupported(name))?,
                _ => return Err(unsupported(name)),
            };
            let (atomic_number, implicit_hydrogens) = match base {
                "hydroxy" => (8, 1),
                "fluoro" => (9, 0),
                "chloro" => (17, 0),
                "bromo" => (35, 0),
                "iodo" => (53, 0),
                _ => return Err(unsupported(name)),
            };
            for locant in locants {
                let parent = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == format!("a{locant}"))
                    .ok_or_else(|| {
                        invalid("P-46 terminal prefix locant is outside the chain".into())
                    })?;
                parent.implicit_hydrogens =
                    parent.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
                        invalid("P-46 terminal substituted atom has no hydrogen".into())
                    })?;
                sequence += 1;
                let atom_id = format!("p46-terminal-{sequence}");
                graph.atoms.push(AtomV1 {
                    id: atom_id.clone(),
                    atomic_number,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens,
                });
                graph.bonds.push(BondV1 {
                    id: format!("p46-terminal-b{sequence}"),
                    atoms: [format!("a{locant}"), atom_id.clone()],
                    kind: BondKind::Single,
                    dative_direction: None,
                });
                graph.components[0].atoms.push(atom_id);
            }
        }
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom: "a1".into(),
                    order: FreeValenceOrderV1::Single,
                }],
            })
            .map_err(invalid)?;
        graph.validate().map_err(invalid)?;
        let canonical_name = name_isolated_p46_substituent_fragment(&graph)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-46 terminal substituted alkyl prefix; canonical form is {canonical_name}"
            )));
        }
        Ok(P29AcyclicPrefixParse {
            graph,
            canonical_name,
            decisions: decisions("P-29.3.2/P-46.1/P-66.1.7", name),
        })
    })())
}

fn p46_standard_valence(atomic_number: u8) -> Option<u8> {
    match atomic_number {
        5 | 7 | 13 | 15 | 33 | 51 | 83 => Some(3),
        6 | 14 | 32 | 50 | 82 => Some(4),
        8 | 16 | 34 | 52 => Some(2),
        _ => None,
    }
}

fn p46_replacement_atomic_number(token: &str, count: usize) -> Option<u8> {
    let multiplier = match count {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        7 => "hepta",
        8 => "octa",
        9 => "nona",
        10 => "deca",
        _ => return None,
    };
    [
        ("oxa", 8),
        ("thia", 16),
        ("selena", 34),
        ("tella", 52),
        ("aza", 7),
        ("phospha", 15),
        ("arsa", 33),
        ("stiba", 51),
        ("bismutha", 83),
        ("sila", 14),
        ("germa", 32),
        ("stanna", 50),
        ("plumba", 82),
        ("bora", 5),
        ("aluma", 13),
    ]
    .into_iter()
    .find_map(|(replacement, atomic_number)| {
        (token == format!("{multiplier}{replacement}")).then_some(atomic_number)
    })
}

fn p46_parse_locant_with_bonding_number(value: &str) -> Option<(usize, Option<u8>)> {
    if let Some((locant, bonding_number)) = value.split_once('λ') {
        Some((
            locant.parse::<usize>().ok()?,
            Some(bonding_number.parse::<u8>().ok()?),
        ))
    } else {
        Some((value.parse::<usize>().ok()?, None))
    }
}

const P46_ATTACHMENT_FREE_VALENCE: &str = "iupac-p46-attachment-free-valence";

fn p46_mark_attachment_free_valence(graph: &mut ChemicalGraphV1, atom_id: &str) {
    graph
        .assumptions
        .retain(|assumption| assumption.code != P46_ATTACHMENT_FREE_VALENCE);
    graph.assumptions.push(GraphAssumptionV1 {
        code: P46_ATTACHMENT_FREE_VALENCE.into(),
        detail: Some(atom_id.into()),
    });
}

fn p46_merge_fragment_at(
    parent: &mut ChemicalGraphV1,
    parent_id: &str,
    mut branch: ChemicalGraphV1,
    tag: &str,
) -> Result<(), NamingFailure> {
    // P-46.1.8, PDF pp. 422-423: a nested prefix may retain one or more
    // free valences after its primary suffix valence is used to attach it
    // to the next outer prefix.  The source examples
    // `[(methylsilyl)ylomethyl]silyl` and
    // `[(diylomethylsilyl)methyl]silyl` therefore cannot be merged by
    // demanding that the whole child graph contain exactly one radical.
    // A transient assumption identifies the primary attachment valence;
    // it is consumed here and is not copied into the completed graph.
    let marked = branch.assumptions.iter().find_map(|assumption| {
        (assumption.code == P46_ATTACHMENT_FREE_VALENCE)
            .then(|| assumption.detail.clone())
            .flatten()
    });
    let free = if let Some(marked) = marked {
        marked
    } else {
        let candidates = branch
            .atoms
            .iter()
            .filter(|atom| atom.radical == RadicalState::Doublet)
            .map(|atom| atom.id.clone())
            .collect::<Vec<_>>();
        if candidates.len() != 1 {
            return Err(invalid(
                "P-46 compound branch needs one identifiable attachment free valence".into(),
            ));
        }
        candidates[0].clone()
    };
    if !branch.atoms.iter().any(|atom| {
        atom.id == free && matches!(atom.radical, RadicalState::Doublet | RadicalState::Triplet)
    }) {
        return Err(invalid(
            "P-46 compound-branch attachment marker does not cite a usable free valence".into(),
        ));
    }
    let mut parent_free_valences = parent.free_valence_topology().map_err(invalid)?;
    let mut branch_free_valences = branch.free_valence_topology().map_err(invalid)?;
    if let Some(index) = branch_free_valences
        .sites
        .iter()
        .position(|site| site.atom == free)
    {
        // P-46.1.8 joined to P-29.2/P-56.4: merging a compound prefix
        // consumes exactly one attachment valence, not the whole open-valence
        // topology. Thus one site of a `diyl` pair disappears, while a
        // `ylidene`/`ylidyne` site is reduced by one bond-order unit.
        match branch_free_valences.sites[index].order {
            FreeValenceOrderV1::Single => {
                branch_free_valences.sites.remove(index);
            }
            FreeValenceOrderV1::Double => {
                branch_free_valences.sites[index].order = FreeValenceOrderV1::Single;
            }
            FreeValenceOrderV1::Triple => {
                branch_free_valences.sites[index].order = FreeValenceOrderV1::Double;
            }
        }
    }
    parent
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    branch
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    let parent_atom = parent
        .atoms
        .iter_mut()
        .find(|atom| atom.id == parent_id)
        .ok_or_else(|| invalid("P-46 branch locant is outside its parent".into()))?;
    parent_atom.implicit_hydrogens = parent_atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-46 branch attachment exceeds parent valence".into()))?;

    for atom in &mut branch.atoms {
        let old = atom.id.clone();
        atom.id = format!("{tag}-{old}");
        if old == free {
            atom.radical = match atom.radical {
                RadicalState::Doublet => RadicalState::None,
                RadicalState::Triplet => RadicalState::Doublet,
                _ => unreachable!("attachment site was checked above"),
            };
        }
        parent.components[0].atoms.push(atom.id.clone());
    }
    for site in &mut branch_free_valences.sites {
        site.atom = format!("{tag}-{}", site.atom);
    }
    parent_free_valences
        .sites
        .extend(branch_free_valences.sites);
    for bond in &mut branch.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [
            format!("{tag}-{}", bond.atoms[0]),
            format!("{tag}-{}", bond.atoms[1]),
        ];
    }
    for assumption in &mut branch.assumptions {
        if let Some(detail) = &mut assumption.detail
            && branch
                .atoms
                .iter()
                .any(|atom| atom.id == format!("{tag}-{detail}"))
        {
            *detail = format!("{tag}-{detail}");
        }
    }
    branch
        .assumptions
        .retain(|assumption| assumption.code != P46_ATTACHMENT_FREE_VALENCE);
    parent.atoms.extend(branch.atoms);
    parent.bonds.extend(branch.bonds);
    parent.assumptions.extend(branch.assumptions);
    parent.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [parent_id.into(), format!("{tag}-{free}")],
        kind: BondKind::Single,
        dative_direction: None,
    });
    parent
        .set_free_valence_topology(parent_free_valences)
        .map_err(invalid)?;
    Ok(())
}

fn p46_attach_substituent_preserving_parent_free_valence(
    mut parent: ChemicalGraphV1,
    substituent: ChemicalGraphV1,
    parent_atom: &str,
    tag: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // The suffix free valence belongs to the parent prefix and remains the
    // attachment site of the completed compound prefix.  Mark it before a
    // child that may itself retain free valences is merged.
    let parent_free = parent
        .atoms
        .iter()
        .filter(|atom| atom.radical == RadicalState::Doublet)
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if parent_free.len() == 1 {
        p46_mark_attachment_free_valence(&mut parent, &parent_free[0]);
    }
    p46_merge_fragment_at(&mut parent, parent_atom, substituent, tag)?;
    parent.validate().map_err(invalid)?;
    Ok(parent)
}

fn p46_enclose_compositional_name(name: &str, depth: usize) -> String {
    if depth == 0 {
        return name.to_owned();
    }
    match (depth - 1) % 3 {
        0 => format!("({name})"),
        1 => format!("[{name}]"),
        _ => format!("{{{name}}}"),
    }
}

fn p46_depth_from_rendered_compound_prefix(name: &str) -> usize {
    let mut current = 0usize;
    let mut maximum = 0usize;
    for character in name.chars() {
        match character {
            '(' | '[' | '{' => {
                current += 1;
                maximum = maximum.max(current);
            }
            ')' | ']' | '}' => current = current.saturating_sub(1),
            _ => {}
        }
    }
    maximum + 1
}

fn p46_strip_outer_enclosure(mut name: &str) -> &str {
    loop {
        let Some((open, close)) = name.chars().next().and_then(|open| match open {
            '(' => Some(('(', ')')),
            '[' => Some(('[', ']')),
            '{' => Some(('{', '}')),
            _ => None,
        }) else {
            return name;
        };
        if !name.ends_with(close) {
            return name;
        }
        let mut depth = 0isize;
        let mut closes_at_end = false;
        for (index, character) in name.char_indices() {
            if character == open {
                depth += 1;
            } else if character == close {
                depth -= 1;
                if depth == 0 {
                    closes_at_end = index + character.len_utf8() == name.len();
                    break;
                }
            }
        }
        if !closes_at_end {
            return name;
        }
        name = &name[open.len_utf8()..name.len() - close.len_utf8()];
    }
}

fn p46_lambda_sulfanyl_graph(name: &str) -> Option<ChemicalGraphV1> {
    let bonding_number = name
        .strip_prefix('λ')?
        .strip_suffix("-sulfanyl")?
        .parse::<u8>()
        .ok()?;
    if !matches!(bonding_number, 4 | 6) {
        return None;
    }
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![AtomV1 {
            id: "a1".into(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::Doublet,
            // The free valence itself contributes one to the bonding
            // number. Subsequent compositional substitution consumes H.
            implicit_hydrogens: bonding_number - 1,
        }],
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec!["a1".into()],
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().ok()?;
    Some(graph)
}

fn p46_methoxy_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::Doublet,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
        ],
        bonds: vec![BondV1 {
            id: "b1".into(),
            atoms: ["a1".into(), "a2".into()],
            kind: BondKind::Single,
            dative_direction: None,
        }],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec!["a1".into(), "a2".into()],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn p46_fragment_from_indices(
    graph: &ChemicalGraphV1,
    indices: &HashSet<usize>,
    free_index: usize,
    tag: &str,
) -> Option<ChemicalGraphV1> {
    if !indices.contains(&free_index) {
        return None;
    }
    let included_ids = indices
        .iter()
        .map(|index| graph.atoms[*index].id.as_str())
        .collect::<HashSet<_>>();
    let mut atoms = indices
        .iter()
        .copied()
        .map(|index| {
            let mut atom = graph.atoms[index].clone();
            if index == free_index {
                atom.radical = match atom.radical {
                    RadicalState::None => RadicalState::Doublet,
                    RadicalState::Doublet => RadicalState::Triplet,
                    _ => return None,
                };
            }
            Some(atom)
        })
        .collect::<Option<Vec<_>>>()?;
    atoms.sort_by(|left, right| left.id.cmp(&right.id));
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            included_ids.contains(bond.atoms[0].as_str())
                && included_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    let mut fragment = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: format!("{tag}-component"),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: P46_ATTACHMENT_FREE_VALENCE.into(),
            detail: Some(graph.atoms[free_index].id.clone()),
        }],
    };
    // P-29.2/P-46.1.8/P-56.4: cutting a branch out of a compound prefix
    // recreates the attachment valence at the cut atom. Rebuild the typed
    // topology for the isolated fragment instead of copying the outer
    // graph's payload (which may reference atoms outside this component).
    let sites = fragment
        .atoms
        .iter()
        .flat_map(|atom| {
            let count = match atom.radical {
                RadicalState::Doublet => 1,
                RadicalState::Triplet => 2,
                _ => 0,
            };
            (0..count).map(|_| FreeValenceSiteV1 {
                atom: atom.id.clone(),
                order: FreeValenceOrderV1::Single,
            })
        })
        .collect();
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .ok()?;
    fragment.validate().ok()?;
    Some(fragment)
}

fn p46_component_without(
    adjacency: &[Vec<usize>],
    start: usize,
    excluded: &HashSet<usize>,
) -> HashSet<usize> {
    let mut output = HashSet::new();
    let mut queue = VecDeque::from([start]);
    while let Some(node) = queue.pop_front() {
        if excluded.contains(&node) || !output.insert(node) {
            continue;
        }
        queue.extend(adjacency[node].iter().copied());
    }
    output
}

/// Names a recursively substituted one-center hydride prefix from its graph.
///
/// P-29.3.2 and the P-46.1.3 examples build compound prefixes by successive
/// loss of hydrogen: `ethyl` + `silyl` -> `ethylsilyl`, then
/// `(ethylsilyl)` + `methyl`, and finally the bracketed result + `silyl`.
/// Returning the nesting depth lets the caller choose (), [] and {} from
/// structure rather than recognizing a complete printed name.
pub(super) fn name_p46_compositional_branch_graph(
    graph: &ChemicalGraphV1,
) -> Option<(String, usize)> {
    graph.validate().ok()?;
    // P-46.1.8 joined to P-70.3.1/P-71.5: at a marked compositional
    // attachment center, Triplet encodes two separately cited monovalent
    // valences (`diylo`), not one divalent `ylidene` valence. Preserve that
    // contextual distinction before matching ordinary isolated prefixes.
    if graph.atoms.len() == 1
        && graph.atoms[0].atomic_number == 6
        && graph.atoms[0].radical == RadicalState::Triplet
        && graph.assumptions.iter().any(|assumption| {
            assumption.code == P46_ATTACHMENT_FREE_VALENCE
                && assumption.detail.as_deref() == Some(graph.atoms[0].id.as_str())
        })
    {
        return Some(("diylomethyl".into(), 0));
    }
    for specification in PREFIX_SPECS {
        let candidate = graph_for(specification).ok()?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).ok()?
        {
            return Some((specification.name.into(), 0));
        }
    }
    if let Ok(name) = name_isolated_alkyl_fragment(graph) {
        return Some((name, 0));
    }
    if graph.components.len() != 1
        || graph.bonds.len() + 1 != graph.atoms.len()
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return None;
    }
    let marked_attachment = graph.assumptions.iter().find_map(|assumption| {
        (assumption.code == P46_ATTACHMENT_FREE_VALENCE)
            .then(|| assumption.detail.as_deref())
            .flatten()
    });
    let free = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            matches!(atom.radical, RadicalState::Doublet | RadicalState::Triplet).then_some(index)
        })
        .collect::<Vec<_>>();
    let center = if let Some(marked) = marked_attachment {
        graph.atoms.iter().position(|atom| atom.id == marked)?
    } else if free.len() == 1 {
        free[0]
    } else {
        return None;
    };
    let heteroatom_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number != 6)
        .count();
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *by_id.get(bond.atoms[0].as_str())?;
        let right = *by_id.get(bond.atoms[1].as_str())?;
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    let starts_multicarbon_parent = graph.atoms[center].atomic_number == 6
        && adjacency[center]
            .iter()
            .any(|neighbor| graph.atoms[*neighbor].atomic_number == 6);
    if graph.atoms.iter().any(|atom| atom.atomic_number == 6)
        && (starts_multicarbon_parent || heteroatom_count >= 4)
        && let Ok(name) = name_isolated_p46_substituent_fragment(graph)
    {
        let depth = p46_depth_from_rendered_compound_prefix(&name);
        return Some((name, depth));
    }
    let center_bonding_number =
        usize::from(graph.atoms[center].implicit_hydrogens) + adjacency[center].len() + 1;
    let ylo_methyl = graph.atoms[center].atomic_number == 6
        && graph.atoms[center].radical == RadicalState::Triplet;
    let (base, contracted_oxy) = if ylo_methyl {
        (
            if adjacency[center].is_empty() {
                "diylomethyl".to_owned()
            } else {
                "ylomethyl".to_owned()
            },
            false,
        )
    } else if graph.atoms[center].atomic_number == 8 && center_bonding_number == 2 {
        ("oxy".to_owned(), true)
    } else if graph.atoms[center].atomic_number == 16 && matches!(center_bonding_number, 2 | 4 | 6)
    {
        (
            if center_bonding_number == 2 {
                "sulfanyl".to_owned()
            } else {
                format!("λ{center_bonding_number}-sulfanyl")
            },
            false,
        )
    } else {
        (
            PREFIX_SPECS.iter().find_map(|specification| {
                let candidate = graph_for(specification).ok()?;
                if candidate.atoms.len() != 1 {
                    return None;
                }
                let atom = &candidate.atoms[0];
                (atom.atomic_number == graph.atoms[center].atomic_number
                    && atom.isotope == graph.atoms[center].isotope
                    && atom.formal_charge == graph.atoms[center].formal_charge
                    && atom.radical == RadicalState::Doublet
                    && usize::from(atom.implicit_hydrogens)
                        == usize::from(graph.atoms[center].implicit_hydrogens)
                            + adjacency[center].len())
                .then_some(specification.name.to_owned())
            })?,
            false,
        )
    };
    if adjacency[center].is_empty() {
        if ylo_methyl {
            return Some((base, 0));
        }
        return None;
    }
    let excluded = HashSet::from([center]);
    let mut children = Vec::new();
    for (sequence, neighbor) in adjacency[center].iter().copied().enumerate() {
        let indices = p46_component_without(&adjacency, neighbor, &excluded);
        let fragment = p46_fragment_from_indices(
            graph,
            &indices,
            neighbor,
            &format!("p46-compositional-{}", sequence + 1),
        )?;
        children.push(name_p46_compositional_branch_graph(&fragment)?);
    }
    children.sort_by(|left, right| left.0.cmp(&right.0));
    let mut grouped = BTreeMap::<(String, usize), usize>::new();
    for child in children {
        *grouped.entry(child).or_default() += 1;
    }
    if contracted_oxy && grouped.len() == 1 {
        let ((name, child_depth), count) = grouped.into_iter().next()?;
        if count == 1 {
            let stem = name.strip_suffix("methyl")?;
            // Contract methyl + oxy to methoxy. Alkoxy is a simple
            // substituent prefix; only an already compound methyl branch
            // contributes an enclosure depth to later composition.
            return Some((format!("{stem}methoxy"), child_depth));
        }
        return None;
    }
    let mut rendered_children = Vec::new();
    let mut depth = 1usize;
    for ((name, child_depth), count) in grouped {
        depth = depth.max(child_depth + 1);
        let enclosed = p46_enclose_compositional_name(&name, child_depth);
        let rendered = match count {
            1 => enclosed,
            count if child_depth == 0 && count < super::alkane::MULTIPLIERS.len() => {
                format!("{}{name}", super::alkane::MULTIPLIERS[count])
            }
            count if count < super::alkane::COMPLEX_MULTIPLIERS.len() => {
                format!("{}({name})", super::alkane::COMPLEX_MULTIPLIERS[count])
            }
            _ => return None,
        };
        rendered_children.push(rendered);
    }
    let separator = base.starts_with('λ').then_some("-").unwrap_or_default();
    Some((
        format!("{}{separator}{base}", rendered_children.concat()),
        depth,
    ))
}

fn parse_p46_compositional_branch(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let unwrapped = p46_strip_outer_enclosure(name);
    if let Ok(parsed) = parse_p29_acyclic_prefix(unwrapped) {
        return Ok(parsed.graph);
    }
    if let Some(graph) = p46_lambda_sulfanyl_graph(unwrapped) {
        return Ok(graph);
    }
    if unwrapped == "methoxy" {
        let graph = p46_methoxy_graph();
        graph.validate().map_err(invalid)?;
        return Ok(graph);
    }
    // P-46.1.8/P-70.3.1/P-71.5, PDF pp. 422-423: `ylo` lets a
    // substituent prefix act as a prefix to another substituent prefix.
    // In `(methylsilyl)ylomethyl`, the methyl carbon has both the primary
    // attachment valence used by the outer `silyl` and a second retained
    // monovalent free valence.  Start from methylene with two free
    // valences, attach the cited inner prefix, and mark which of the two
    // equivalent carbon valences is consumed by the outer composition.
    if let Some(leading) = unwrapped
        .strip_suffix("ylomethyl")
        .filter(|leading| !leading.is_empty())
    {
        let mut parent = graph_for(
            PREFIX_SPECS
                .iter()
                .find(|specification| specification.name == "methyl")
                .expect("methyl prefix specification"),
        )?;
        parent.atoms[0].implicit_hydrogens = parent.atoms[0]
            .implicit_hydrogens
            .checked_sub(1)
            .expect("methyl has a second removable hydrogen");
        parent.atoms[0].radical = RadicalState::Triplet;
        p46_mark_attachment_free_valence(&mut parent, "a1");
        let branch = parse_p46_compositional_branch(leading.trim_end_matches('-'))?;
        p46_merge_fragment_at(&mut parent, "a1", branch, "p46-ylo-inner")?;
        parent.validate().map_err(invalid)?;
        return Ok(parent);
    }
    // The second P-46.1.8 example uses the complementary construction
    // `diylomethylsilyl`: the primary free valence is on silicon (`silyl`)
    // while one of the two methyl free valences is consumed by the Si-C
    // bond and the other remains on carbon.
    if unwrapped == "diylomethylsilyl" {
        let mut parent = graph_for(
            PREFIX_SPECS
                .iter()
                .find(|specification| specification.name == "silyl")
                .expect("silyl prefix specification"),
        )?;
        p46_mark_attachment_free_valence(&mut parent, "a1");
        let mut diylomethyl = graph_for(
            PREFIX_SPECS
                .iter()
                .find(|specification| specification.name == "methyl")
                .expect("methyl prefix specification"),
        )?;
        diylomethyl.atoms[0].implicit_hydrogens = diylomethyl.atoms[0]
            .implicit_hydrogens
            .checked_sub(1)
            .expect("methyl has a second removable hydrogen");
        diylomethyl.atoms[0].radical = RadicalState::Triplet;
        p46_mark_attachment_free_valence(&mut diylomethyl, "a1");
        p46_merge_fragment_at(&mut parent, "a1", diylomethyl, "p46-diylomethyl-inner")?;
        parent.validate().map_err(invalid)?;
        return Ok(parent);
    }
    // P-46.1.10 includes a locanted compound alkyl branch,
    // `2-(methyl-λ6-sulfanyl)ethyl`. Build the numbered alkyl parent first
    // and recursively attach its cited branch.
    for specification in PREFIX_SPECS.iter().filter(|specification| {
        specification.atomic_numbers.iter().all(|atom| *atom == 6)
            && specification.free_valences == [(1, 1)]
    }) {
        let Some(prefix_text) = unwrapped.strip_suffix(specification.name) else {
            continue;
        };
        if prefix_text.is_empty() {
            continue;
        }
        let Some(groups) = split_p46_prefix_groups(prefix_text) else {
            continue;
        };
        if groups.len() != 1 {
            continue;
        }
        let (locant_text, branch_text) = &groups[0];
        let Ok(locant) = locant_text.parse::<usize>() else {
            continue;
        };
        let branch = parse_p46_compositional_branch(branch_text)?;
        let parent = graph_for(specification)?;
        return p46_attach_substituent_preserving_parent_free_valence(
            parent,
            branch,
            &format!("a{locant}"),
            "p46-locanted-compositional",
        );
    }
    // A substituted methoxy group retains the contracted `methoxy`
    // morphology: the preceding compound prefix is attached to its methyl
    // carbon, not to the free-valence oxygen.
    if let Some(leading) = unwrapped.strip_suffix("methoxy")
        && !leading.is_empty()
    {
        let branch = parse_p46_compositional_branch(leading.trim_end_matches('-'))?;
        return p46_attach_substituent_preserving_parent_free_valence(
            p46_methoxy_graph(),
            branch,
            "a2",
            "p46-substituted-methoxy",
        );
    }
    // P-46.1.3/.5/.7/.10 compound prefixes are recursively substituted
    // methyl, silyl and sulfanyl groups. Parse the rightmost parent prefix,
    // then consume one hydrogen on that parent when attaching the complete
    // preceding branch. This is a grammar over constituent prefixes, not a
    // list of the printed whole names.
    let mut bases = PREFIX_SPECS
        .iter()
        .filter(|specification| {
            specification.atomic_numbers.len() == 1 && specification.free_valences == [(1, 1)]
        })
        .filter_map(|specification| {
            unwrapped
                .strip_suffix(specification.name)
                .filter(|leading| !leading.is_empty())
                .map(|leading| (specification.name.len(), leading, graph_for(specification)))
        })
        .collect::<Vec<_>>();
    for bonding_number in [4u8, 6] {
        let base_name = format!("λ{bonding_number}-sulfanyl");
        if let Some(leading) = unwrapped
            .strip_suffix(&base_name)
            .filter(|leading| !leading.is_empty())
        {
            bases.push((
                base_name.len(),
                leading,
                Ok(p46_lambda_sulfanyl_graph(&base_name).expect("listed λ sulfanyl graph")),
            ));
        }
    }
    bases.sort_by_key(|candidate| std::cmp::Reverse(candidate.0));
    if let Some((_, leading, parent)) = bases.into_iter().next() {
        let branch = parse_p46_compositional_branch(leading.trim_end_matches('-'))?;
        return p46_attach_substituent_preserving_parent_free_valence(
            parent?,
            branch,
            "a1",
            "p46-recursive-compositional",
        );
    }
    Err(unsupported(name))
}

fn try_parse_p46_substituted_known_parent(
    name: &str,
) -> Option<Result<P29AcyclicPrefixParse, NamingFailure>> {
    let (specification, prefix_text) = PREFIX_SPECS
        .iter()
        .filter(|specification| {
            specification.atomic_numbers.len() >= 2
                && specification
                    .atomic_numbers
                    .iter()
                    .all(|atomic_number| *atomic_number != 6)
        })
        .filter_map(|specification| {
            name.strip_suffix(specification.name)
                .filter(|prefix| !prefix.is_empty())
                .map(|prefix| (specification, prefix))
        })
        .max_by_key(|(specification, _)| specification.name.len())?;
    Some((|| {
        let mut graph = graph_for(specification)?;
        let groups = split_p46_prefix_groups(prefix_text).ok_or_else(|| unsupported(name))?;
        for (sequence, (locant_text, branch_text)) in groups.into_iter().enumerate() {
            let locant = locant_text
                .parse::<usize>()
                .map_err(|_| invalid("P-46 parent-prefix locant is not numeric".into()))?;
            let branch = parse_p46_compositional_branch(&branch_text)?;
            p46_merge_fragment_at(
                &mut graph,
                &format!("a{locant}"),
                branch,
                &format!("p46-known-parent-{}", sequence + 1),
            )?;
        }
        graph.validate().map_err(invalid)?;
        let canonical_name = try_name_p46_substituted_known_parent(&graph)
            .ok_or_else(|| unsupported("substituted acyclic parent-hydride prefix"))?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-46 substituted parent prefix; canonical form is {canonical_name}"
            )));
        }
        Ok(P29AcyclicPrefixParse {
            graph,
            canonical_name,
            decisions: decisions("P-46.1", name),
        })
    })())
}

fn p46_indexed_adjacency(graph: &ChemicalGraphV1) -> Option<Vec<Vec<usize>>> {
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *by_id.get(bond.atoms[0].as_str())?;
        let right = *by_id.get(bond.atoms[1].as_str())?;
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    Some(adjacency)
}

fn p46_bond_kind_between(graph: &ChemicalGraphV1, left: usize, right: usize) -> Option<BondKind> {
    let left_id = graph.atoms.get(left)?.id.as_str();
    let right_id = graph.atoms.get(right)?.id.as_str();
    graph
        .bonds
        .iter()
        .find(|bond| {
            (bond.atoms[0] == left_id && bond.atoms[1] == right_id)
                || (bond.atoms[0] == right_id && bond.atoms[1] == left_id)
        })
        .map(|bond| bond.kind)
}

fn p46_known_parent_embeddings(
    parent: &ChemicalGraphV1,
    graph: &ChemicalGraphV1,
) -> Vec<Vec<usize>> {
    let Some(parent_adjacency) = p46_indexed_adjacency(parent) else {
        return Vec::new();
    };
    let Some(graph_adjacency) = p46_indexed_adjacency(graph) else {
        return Vec::new();
    };
    let mut order = (0..parent.atoms.len()).collect::<Vec<_>>();
    order.sort_by_key(|index| std::cmp::Reverse(parent_adjacency[*index].len()));
    let mut mapping = vec![None; parent.atoms.len()];
    let mut used = HashSet::new();
    let mut output = Vec::new();

    fn visit(
        depth: usize,
        order: &[usize],
        parent: &ChemicalGraphV1,
        graph: &ChemicalGraphV1,
        parent_adjacency: &[Vec<usize>],
        graph_adjacency: &[Vec<usize>],
        mapping: &mut [Option<usize>],
        used: &mut HashSet<usize>,
        output: &mut Vec<Vec<usize>>,
    ) {
        if depth == order.len() {
            let mapped = mapping
                .iter()
                .map(|value| value.unwrap())
                .collect::<Vec<_>>();
            let mapped_set = mapped.iter().copied().collect::<HashSet<_>>();
            for (parent_index, graph_index) in mapped.iter().copied().enumerate() {
                let external = graph_adjacency[graph_index]
                    .iter()
                    .filter(|neighbor| !mapped_set.contains(neighbor))
                    .count();
                if usize::from(parent.atoms[parent_index].implicit_hydrogens)
                    != usize::from(graph.atoms[graph_index].implicit_hydrogens) + external
                    || graph_adjacency[graph_index]
                        .iter()
                        .filter(|neighbor| !mapped_set.contains(neighbor))
                        .any(|neighbor| {
                            p46_bond_kind_between(graph, graph_index, *neighbor)
                                != Some(BondKind::Single)
                        })
                {
                    return;
                }
            }
            output.push(mapped);
            return;
        }
        let parent_index = order[depth];
        let parent_atom = &parent.atoms[parent_index];
        for graph_index in 0..graph.atoms.len() {
            let graph_atom = &graph.atoms[graph_index];
            if used.contains(&graph_index)
                || parent_atom.atomic_number != graph_atom.atomic_number
                || parent_atom.isotope != graph_atom.isotope
                || parent_atom.formal_charge != graph_atom.formal_charge
                || parent_atom.radical != graph_atom.radical
                || parent_atom.implicit_hydrogens < graph_atom.implicit_hydrogens
                || parent_adjacency[parent_index].len() > graph_adjacency[graph_index].len()
            {
                continue;
            }
            let mut compatible = true;
            for (other_parent, other_graph) in mapping.iter().enumerate() {
                let Some(other_graph) = *other_graph else {
                    continue;
                };
                if p46_bond_kind_between(parent, parent_index, other_parent)
                    != p46_bond_kind_between(graph, graph_index, other_graph)
                {
                    compatible = false;
                    break;
                }
            }
            if !compatible {
                continue;
            }
            mapping[parent_index] = Some(graph_index);
            used.insert(graph_index);
            visit(
                depth + 1,
                order,
                parent,
                graph,
                parent_adjacency,
                graph_adjacency,
                mapping,
                used,
                output,
            );
            used.remove(&graph_index);
            mapping[parent_index] = None;
        }
    }

    visit(
        0,
        &order,
        parent,
        graph,
        &parent_adjacency,
        &graph_adjacency,
        &mut mapping,
        &mut used,
        &mut output,
    );
    output
}

fn try_name_p46_substituted_known_parent(graph: &ChemicalGraphV1) -> Option<String> {
    if graph.components.len() != 1
        || graph.bonds.len() + 1 != graph.atoms.len()
        || graph.bonds.iter().any(|bond| bond.kind != BondKind::Single)
    {
        return None;
    }
    let adjacency = p46_indexed_adjacency(graph)?;
    let mut candidates = Vec::<(usize, String)>::new();
    for specification in PREFIX_SPECS {
        let parent = graph_for(specification).ok()?;
        // P-46.1.3's method-(1) parent-hydride route is needed for
        // heteroacyclic parents such as disiloxanyl. A one-atom hydride
        // (`methyl`, `silyl`, ...) is instead the recursive branch grammar,
        // and an all-carbon parent belongs to the principal-chain selector.
        if parent.atoms.len() < 2
            || parent.atoms.len() >= graph.atoms.len()
            || parent.atoms.iter().any(|atom| atom.atomic_number == 6)
        {
            continue;
        }
        for mapping in p46_known_parent_embeddings(&parent, graph) {
            let mapped = mapping.iter().copied().collect::<HashSet<_>>();
            let mut consumed = HashSet::new();
            let mut branches = Vec::<(usize, String, usize)>::new();
            let mut valid = true;
            for (parent_index, graph_index) in mapping.iter().copied().enumerate() {
                for neighbor in adjacency[graph_index]
                    .iter()
                    .copied()
                    .filter(|neighbor| !mapped.contains(neighbor))
                {
                    if consumed.contains(&neighbor) {
                        continue;
                    }
                    let indices = p46_component_without(&adjacency, neighbor, &mapped);
                    let parent_contacts = indices
                        .iter()
                        .flat_map(|index| adjacency[*index].iter())
                        .filter(|index| mapped.contains(index))
                        .count();
                    if parent_contacts != 1 || !consumed.is_disjoint(&indices) {
                        valid = false;
                        break;
                    }
                    consumed.extend(indices.iter().copied());
                    let Some(fragment) = p46_fragment_from_indices(
                        graph,
                        &indices,
                        neighbor,
                        &format!("p46-known-parent-branch-{}", branches.len() + 1),
                    ) else {
                        valid = false;
                        break;
                    };
                    let Some((name, depth)) = name_p46_compositional_branch_graph(&fragment) else {
                        valid = false;
                        break;
                    };
                    let locant = parent.atoms[parent_index]
                        .id
                        .strip_prefix('a')
                        .and_then(|value| value.parse::<usize>().ok())
                        .unwrap_or(parent_index + 1);
                    branches.push((locant, name, depth));
                }
                if !valid {
                    break;
                }
            }
            if !valid || consumed.len() + mapped.len() != graph.atoms.len() || branches.is_empty() {
                continue;
            }
            let mut grouped = BTreeMap::<(String, usize), Vec<usize>>::new();
            for (locant, name, depth) in branches {
                grouped.entry((name, depth)).or_default().push(locant);
            }
            let mut rendered = Vec::new();
            for ((name, depth), mut locants) in grouped {
                locants.sort_unstable();
                let locants_text = locants
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let cited = match locants.len() {
                    1 => p46_enclose_compositional_name(&name, depth),
                    count if depth == 0 && count < super::alkane::MULTIPLIERS.len() => {
                        format!("{}{name}", super::alkane::MULTIPLIERS[count])
                    }
                    count if count < super::alkane::COMPLEX_MULTIPLIERS.len() => {
                        format!("{}({name})", super::alkane::COMPLEX_MULTIPLIERS[count])
                    }
                    _ => {
                        valid = false;
                        break;
                    }
                };
                rendered.push(format!("{locants_text}-{cited}"));
            }
            if valid {
                candidates.push((
                    parent.atoms.len(),
                    format!("{}{}", rendered.join("-"), specification.name),
                ));
            }
        }
    }
    candidates.sort_by(|left, right| right.0.cmp(&left.0).then_with(|| left.1.cmp(&right.1)));
    candidates.first().map(|candidate| candidate.1.clone())
}

fn p46_parse_free_valence_endings(value: &str) -> Option<Vec<(usize, u8)>> {
    let mut remaining = value;
    let mut sites = Vec::new();
    while !remaining.is_empty() {
        let digit_count = remaining
            .chars()
            .take_while(|character| character.is_ascii_digit() || *character == ',')
            .count();
        if digit_count == 0 || remaining.as_bytes().get(digit_count) != Some(&b'-') {
            return None;
        }
        let locants = remaining[..digit_count]
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        let suffix_text = &remaining[digit_count + 1..];
        let (suffix, removed_hydrogens, multiplier) = [
            ("triylidene", 2, 3),
            ("diylidene", 2, 2),
            ("ylidene", 2, 1),
            ("triyl", 1, 3),
            ("diyl", 1, 2),
            ("yl", 1, 1),
        ]
        .into_iter()
        .find(|(suffix, _, _)| {
            suffix_text == *suffix || suffix_text.starts_with(&format!("{suffix}-"))
        })?;
        if locants.len() != multiplier {
            return None;
        }
        sites.extend(
            locants
                .into_iter()
                .map(|locant| (locant, removed_hydrogens)),
        );
        remaining = suffix_text
            .strip_prefix(suffix)?
            .strip_prefix('-')
            .unwrap_or_default();
    }
    (!sites.is_empty()).then_some(sites)
}

fn try_parse_p46_replacement_chain_prefix(
    name: &str,
) -> Option<Result<P29AcyclicPrefixParse, NamingFailure>> {
    let mut parent_match = None;
    for (length, root) in super::alkane::ALKANE_ROOTS.iter().enumerate().skip(1) {
        for parent_ending in ["an-", "ane-"] {
            let marker = format!("{root}{parent_ending}");
            if let Some(start) = name.rfind(&marker)
                && let Some(free_valences) =
                    p46_parse_free_valence_endings(&name[start + marker.len()..])
            {
                parent_match = Some((start, length, free_valences));
            }
        }
    }
    let (parent_start, length, free_valences) = parent_match?;
    let prefix_text = name[..parent_start].trim_end_matches('-');
    let groups = split_p46_prefix_groups(prefix_text)?;
    // A plain `alkan-n-yl` or a carbon-chain prefix such as
    // `4-methylhexan-2-yl` belongs to the ordinary/simple compound parser.
    // Claim this route only when the spelling actually contains at least
    // one skeletal-replacement group.
    if !groups.iter().any(|(locants, token)| {
        p46_replacement_atomic_number(token, locants.split(',').count()).is_some()
    }) {
        return None;
    }
    Some((|| {
        let mut replacements = Vec::<(usize, u8, Option<u8>)>::new();
        let mut branches = Vec::<(usize, String)>::new();
        for (locant_text, token) in groups {
            let locants = locant_text
                .split(',')
                .map(|value| {
                    p46_parse_locant_with_bonding_number(value).ok_or_else(|| {
                        invalid("P-46 replacement locant or λ bonding number is invalid".into())
                    })
                })
                .collect::<Result<Vec<_>, _>>()?;
            if let Some(atomic_number) = p46_replacement_atomic_number(&token, locants.len()) {
                replacements.extend(
                    locants
                        .into_iter()
                        .map(|(locant, bonding_number)| (locant, atomic_number, bonding_number)),
                );
            } else if locants.len() == 1 {
                branches.push((locants[0].0, token));
            } else {
                return Err(unsupported(name));
            }
        }
        if replacements.is_empty() {
            return Err(unsupported(name));
        }
        let replacement_by_locant = replacements
            .into_iter()
            .map(|(locant, atomic_number, bonding_number)| {
                (locant, (atomic_number, bonding_number))
            })
            .collect::<std::collections::HashMap<_, _>>();
        let atoms = (1..=length)
            .map(|locant| {
                let (atomic_number, explicit_bonding_number) = replacement_by_locant
                    .get(&locant)
                    .copied()
                    .unwrap_or((6, None));
                let degree = usize::from(locant > 1) + usize::from(locant < length);
                let valence = if let Some(bonding_number) = explicit_bonding_number {
                    bonding_number
                } else {
                    p46_standard_valence(atomic_number).ok_or_else(|| {
                        invalid("P-46 replacement element lacks a standard valence".into())
                    })?
                };
                let implicit_hydrogens = valence.checked_sub(degree as u8).ok_or_else(|| {
                    invalid("P-46 replacement atom degree exceeds its standard valence".into())
                })?;
                Ok(AtomV1 {
                    id: format!("a{locant}"),
                    atomic_number,
                    isotope: None,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens,
                })
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        let mut graph = ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms,
            bonds: (1..length)
                .map(|locant| BondV1 {
                    id: format!("b{locant}"),
                    atoms: [format!("a{locant}"), format!("a{}", locant + 1)],
                    kind: BondKind::Single,
                    dative_direction: None,
                })
                .collect(),
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: (1..=length).map(|locant| format!("a{locant}")).collect(),
                count: 1,
            }],
            assumptions: Vec::new(),
        };
        // P-46.1.8, PDF pp. 422-423: a replacement chain may carry
        // several suffix free valences, either multiplied (`1,13-diyl`) or
        // cited successively (`13-yl-1-ylidene`).  Apply every cited
        // hydrogen loss to the actual graph before branch composition.
        for (free_locant, removed_hydrogens) in free_valences {
            let free = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == format!("a{free_locant}"))
                .ok_or_else(|| {
                    invalid("P-46 replacement-chain free locant is outside the chain".into())
                })?;
            free.implicit_hydrogens = free
                .implicit_hydrogens
                .checked_sub(removed_hydrogens)
                .ok_or_else(|| {
                    invalid("P-46 replacement-chain free atom lacks enough hydrogen".into())
                })?;
            free.radical = match (free.radical.clone(), removed_hydrogens) {
                (RadicalState::None, 1) => RadicalState::Doublet,
                (RadicalState::None, 2) | (RadicalState::Doublet, 1) => RadicalState::Triplet,
                _ => {
                    return Err(invalid(
                        "P-46 replacement-chain free-valence multiplicity is unsupported".into(),
                    ));
                }
            };
        }
        for (sequence, (locant, branch_name)) in branches.into_iter().enumerate() {
            let branch = parse_p46_compositional_branch(&branch_name)?;
            p46_merge_fragment_at(
                &mut graph,
                &format!("a{locant}"),
                branch,
                &format!("p46-replacement-branch-{}", sequence + 1),
            )?;
        }
        graph.validate().map_err(invalid)?;
        let canonical_name = name_isolated_p46_substituent_fragment(&graph)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-46 skeletal-replacement prefix; canonical form is {canonical_name}"
            )));
        }
        Ok(P29AcyclicPrefixParse {
            graph,
            canonical_name,
            decisions: decisions("P-46.1.1-P-46.1.3", name),
        })
    })())
}

fn try_parse_p46_unsaturated_prefix(
    name: &str,
) -> Option<Result<P29AcyclicPrefixParse, NamingFailure>> {
    let body = name.strip_suffix("-yl")?;
    let (parent_body, free_locant) = body.rsplit_once('-')?;
    let free_locant = free_locant.parse::<usize>().ok()?;
    // P-46.1.2/.4/.9 and P-46.3.1, PDF pp. 421-426: an unsaturated
    // substituent prefix is the corresponding numbered unsaturated parent
    // hydride with one hydrogen removed at the cited free-valence atom.
    // `but-1-en` -> `but-1-ene`, `hepta-1,5-dien` ->
    // `hepta-1,5-diene`; saturated `...an-n-yl` names deliberately remain
    // on the ordinary P-29/P-46 route.
    if !(parent_body.ends_with("en") || parent_body.ends_with("yn")) {
        return None;
    }
    Some((|| {
        let (parent_name, compound_branch) =
            if let Some((locant_text, rest)) = parent_body.split_once("-(") {
                let close = rest.find(')').ok_or_else(|| {
                    invalid("P-46 compound branch is missing its closing parenthesis".into())
                })?;
                let locant = locant_text
                    .parse::<usize>()
                    .map_err(|_| invalid("P-46 compound branch locant is not numeric".into()))?;
                let branch = rest[..close].to_owned();
                let main_parent = rest[close + 1..].to_owned();
                (format!("{main_parent}e"), Some((locant, branch)))
            } else {
                (format!("{parent_body}e"), None)
            };
        let ast = parse_hydrocarbon_ast(&parent_name)?;
        let mut graph = graph_from_ast(&ast)?;
        if let Some((parent_locant, branch_name)) = compound_branch {
            // P-46.1.9, PDF p. 423: compound prefixes such as
            // 5-(prop-2-en-1-yl)octa-1,6-dien-3-yl contain a complete
            // unsaturated substituent attached to the principal chain.
            // Parse that branch recursively, merge its atoms/bonds, and
            // consume its free valence in the new parent bond.
            let branch = parse_p29_acyclic_prefix(&branch_name)?.graph;
            let branch_free = branch
                .atoms
                .iter()
                .find(|atom| atom.radical == RadicalState::Doublet)
                .ok_or_else(|| {
                    invalid("P-46 compound branch has no monovalent attachment site".into())
                })?
                .id
                .clone();
            let parent_id = format!("a{parent_locant}");
            let parent_atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == parent_id)
                .ok_or_else(|| {
                    invalid("P-46 compound branch locant is outside the principal chain".into())
                })?;
            parent_atom.implicit_hydrogens = parent_atom
                .implicit_hydrogens
                .checked_sub(1)
                .ok_or_else(|| invalid("P-46 compound branch exceeds parent valence".into()))?;
            let tag = "p46-unsaturated-branch";
            for mut atom in branch.atoms {
                let old_id = atom.id.clone();
                atom.id = format!("{tag}-{old_id}");
                if old_id == branch_free {
                    atom.radical = RadicalState::None;
                }
                graph.components[0].atoms.push(atom.id.clone());
                graph.atoms.push(atom);
            }
            for mut bond in branch.bonds {
                bond.id = format!("{tag}-{}", bond.id);
                bond.atoms = [
                    format!("{tag}-{}", bond.atoms[0]),
                    format!("{tag}-{}", bond.atoms[1]),
                ];
                graph.bonds.push(bond);
            }
            graph.bonds.push(BondV1 {
                id: format!("{tag}-attachment"),
                atoms: [parent_id, format!("{tag}-{branch_free}")],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == format!("a{free_locant}"))
            .ok_or_else(|| {
                invalid("P-46 unsaturated free-valence locant is outside the parent chain".into())
            })?;
        atom.implicit_hydrogens = atom.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
            invalid("P-46 unsaturated free-valence atom has no removable hydrogen".into())
        })?;
        atom.radical = RadicalState::Doublet;
        graph.validate().map_err(invalid)?;
        let canonical_name = name_isolated_p46_substituent_fragment(&graph)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-46 unsaturated prefix; canonical form is {canonical_name}"
            )));
        }
        Ok(P29AcyclicPrefixParse {
            graph,
            canonical_name,
            decisions: decisions("P-46.1.2, P-46.1.4, P-46.1.9", name),
        })
    })())
}

fn try_parse_p46_simple_compound_prefix(
    name: &str,
) -> Option<Result<P29AcyclicPrefixParse, NamingFailure>> {
    let mut parent_match = None;
    for root in super::alkane::ALKANE_ROOTS.iter().skip(1) {
        let marker = format!("{root}an-");
        if let Some(start) = name.rfind(&marker)
            && start > 0
        {
            let tail = &name[start + marker.len()..];
            if let Some(locant) = tail
                .strip_suffix("-yl")
                .and_then(|value| value.parse::<usize>().ok())
            {
                parent_match = Some((start, *root, locant));
            }
        }
    }
    let (parent_start, root, free_locant) = parent_match?;
    Some((|| {
        // P-46.1.11-.13, PDF pp. 423-425: accept the simple detachable
        // hydroxy/halo/alkyl prefix groups that the real P-46 graph selector
        // can generate. This is structural parsing: every cited locant
        // creates the corresponding atom and bond on the numbered parent.
        let prefix_text = name[..parent_start].trim_end_matches('-');
        let prefix_pairs = split_p46_prefix_groups(prefix_text).ok_or_else(|| unsupported(name))?;
        let ast = parse_hydrocarbon_ast(&format!("{root}ane"))?;
        let mut graph = graph_from_ast(&ast)?;
        let free = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == format!("a{free_locant}"))
            .ok_or_else(|| {
                invalid("P-46 free-valence locant is outside the parent chain".into())
            })?;
        free.implicit_hydrogens = free
            .implicit_hydrogens
            .checked_sub(1)
            .ok_or_else(|| invalid("P-46 free-valence atom has no removable hydrogen".into()))?;
        free.radical = RadicalState::Doublet;

        let mut sequence = 0usize;
        for (locant_text, token_text) in prefix_pairs {
            let locants = locant_text
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map_err(|_| invalid("P-46 substituent locant is not numeric".into()))
                })
                .collect::<Result<Vec<_>, _>>()?;
            let unwrapped = token_text
                .strip_prefix('(')
                .and_then(|token| token.strip_suffix(')'))
                .unwrap_or(token_text.as_str());
            let token = match (locants.len(), unwrapped) {
                (1, token) => token,
                (2, token) => token
                    .strip_prefix("di")
                    .or_else(|| {
                        token
                            .strip_prefix("bis(")
                            .and_then(|token| token.strip_suffix(')'))
                    })
                    .ok_or_else(|| unsupported(name))?,
                (3, token) => token
                    .strip_prefix("tri")
                    .or_else(|| {
                        token
                            .strip_prefix("tris(")
                            .and_then(|token| token.strip_suffix(')'))
                    })
                    .ok_or_else(|| unsupported(name))?,
                _ => return Err(unsupported(name)),
            };
            if locants.len() == 1
                && attach_p46_simple_substituted_alkyl(
                    &mut graph,
                    locants[0],
                    token,
                    &mut sequence,
                )?
            {
                continue;
            }
            if locants.len() == 1
                && let Ok(branch) = parse_p46_compositional_branch(token)
            {
                sequence += 1;
                p46_merge_fragment_at(
                    &mut graph,
                    &format!("a{}", locants[0]),
                    branch,
                    &format!("p46-compound-branch-{sequence}"),
                )?;
                continue;
            }
            let (atomic_number, implicit_hydrogens, isotope) = match token {
                "hydroxy" => (8, 1, None),
                "(18O)hydroxy" => (8, 1, Some(18)),
                "fluoro" => (9, 0, None),
                "chloro" => (17, 0, None),
                "bromo" => (35, 0, None),
                "iodo" => (53, 0, None),
                "methyl" => (6, 3, None),
                "silyl" => (14, 3, None),
                "phosphanyl" => (15, 2, None),
                "sulfanyl" => (16, 1, None),
                _ => {
                    // P-14.1/P-46.1.5/.10: a nonstandard bonding number
                    // belongs to the directly attached prefix atom. Recover
                    // the atom's hydrogen count from λn so graph->name can
                    // independently recompute and verify the descriptor.
                    let Some(rest) = token.strip_prefix('λ') else {
                        return Err(unsupported(name));
                    };
                    let Some((bonding_number, hydride)) = rest.split_once('-') else {
                        return Err(unsupported(name));
                    };
                    let bonding_number = bonding_number
                        .parse::<u8>()
                        .map_err(|_| invalid("P-46 λ bonding number is not numeric".into()))?;
                    let atomic_number = match hydride {
                        "phosphanyl" => 15,
                        "sulfanyl" => 16,
                        _ => return Err(unsupported(name)),
                    };
                    let implicit_hydrogens = bonding_number.checked_sub(1).ok_or_else(|| {
                        invalid(
                            "P-46 λ substituent bonding number must include its parent link".into(),
                        )
                    })?;
                    if !matches!(
                        (atomic_number, implicit_hydrogens),
                        (15, 2 | 4) | (16, 1 | 3 | 5)
                    ) {
                        return Err(invalid(
                            "P-46 λ prefix is outside the source-listed phosphanyl/sulfanyl bonding states"
                                .into(),
                        ));
                    }
                    (atomic_number, implicit_hydrogens, None)
                }
            };
            for locant in locants {
                let parent_id = format!("a{locant}");
                let parent = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == parent_id)
                    .ok_or_else(|| {
                        invalid("P-46 substituent locant is outside the parent chain".into())
                    })?;
                parent.implicit_hydrogens =
                    parent.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
                        invalid("P-46 substituted atom has no removable hydrogen".into())
                    })?;
                sequence += 1;
                let atom_id = format!("p46-prefix-{sequence}");
                graph.atoms.push(AtomV1 {
                    id: atom_id.clone(),
                    atomic_number,
                    isotope,
                    formal_charge: 0,
                    radical: RadicalState::None,
                    implicit_hydrogens,
                });
                graph.bonds.push(BondV1 {
                    id: format!("p46-prefix-bond-{sequence}"),
                    atoms: [parent_id, atom_id.clone()],
                    kind: BondKind::Single,
                    dative_direction: None,
                });
                if isotope.is_some() {
                    // P-46.2.1/P-82.2.2.1: `(18O)hydroxy` modifies the
                    // attached hydroxy prefix itself. Record that semantic
                    // enclosure boundary so the outer isotope route does
                    // not move the nuclide descriptor in front of the whole
                    // substituent name.
                    graph.assumptions.push(GraphAssumptionV1 {
                        code: "iupac-p46-local-isotope-prefix".into(),
                        detail: Some(atom_id.clone()),
                    });
                }
                graph.components[0].atoms.push(atom_id);
            }
        }
        graph.validate().map_err(invalid)?;
        let canonical_name = name_isolated_p46_substituent_fragment(&graph)?;
        if canonical_name != name {
            return Err(invalid(format!(
                "noncanonical P-46 compound prefix; canonical form is {canonical_name}"
            )));
        }
        Ok(P29AcyclicPrefixParse {
            graph,
            canonical_name,
            decisions: decisions("P-46.1", name),
        })
    })())
}

fn attach_p46_simple_substituted_alkyl(
    graph: &mut ChemicalGraphV1,
    parent_locant: usize,
    token: &str,
    sequence: &mut usize,
) -> Result<bool, NamingFailure> {
    // P-46.1.11-.13, PDF pp. 423-425: the printed complex branches include
    // 2-chloropropyl and 2-hydroxyethyl. Build those as ordinary numbered
    // alkyl graphs so the recursive P-46 namer, rather than a name fixture,
    // recovers the branch and its internal locant.
    let (prefix_locant, prefix_atom, prefix_hydrogens, alkyl) =
        if let Some(rest) = token.strip_prefix("2-chloro") {
            (2usize, 17u8, 0u8, rest)
        } else if let Some(rest) = token.strip_prefix("2-hydroxy") {
            (2usize, 8u8, 1u8, rest)
        } else {
            return Ok(false);
        };
    let carbon_count = super::alkane::ALKANE_ROOTS
        .iter()
        .enumerate()
        .skip(1)
        .find_map(|(count, root)| (alkyl == format!("{root}yl")).then_some(count))
        .ok_or_else(|| unsupported(token))?;
    if prefix_locant > carbon_count {
        return Err(invalid(
            "P-46 internal branch locant is outside its alkyl chain".into(),
        ));
    }
    let parent_id = format!("a{parent_locant}");
    let parent = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == parent_id)
        .ok_or_else(|| invalid("P-46 complex branch locant is outside the parent chain".into()))?;
    parent.implicit_hydrogens = parent
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-46 complex branch attachment exceeds parent valence".into()))?;

    *sequence += 1;
    let branch_tag = *sequence;
    for position in 1..=carbon_count {
        let id = format!("p46-branch-{branch_tag}-c{position}");
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if carbon_count == 1 {
                3
            } else if position == 1 {
                2
            } else if position == carbon_count {
                3
            } else {
                2
            },
        });
        graph.components[0].atoms.push(id.clone());
        let previous = if position == 1 {
            parent_id.clone()
        } else {
            format!("p46-branch-{branch_tag}-c{}", position - 1)
        };
        graph.bonds.push(BondV1 {
            id: format!("p46-branch-{branch_tag}-b{position}"),
            atoms: [previous, id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    let substituted_id = format!("p46-branch-{branch_tag}-c{prefix_locant}");
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == substituted_id)
        .expect("new branch carbon exists")
        .implicit_hydrogens -= 1;
    let prefix_id = format!("p46-branch-{branch_tag}-x");
    graph.atoms.push(AtomV1 {
        id: prefix_id.clone(),
        atomic_number: prefix_atom,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: prefix_hydrogens,
    });
    graph.components[0].atoms.push(prefix_id.clone());
    graph.bonds.push(BondV1 {
        id: format!("p46-branch-{branch_tag}-bx"),
        atoms: [substituted_id, prefix_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    Ok(true)
}

fn split_p46_prefix_groups(prefix_text: &str) -> Option<Vec<(String, String)>> {
    // P-46 source prefixes can contain internal hyphens and balanced
    // parentheses (`2-(λ5-phosphanyl)`, `5-(2-chloropropyl)`). Splitting
    // blindly on '-' loses the boundary between consecutive cited groups.
    let bytes = prefix_text.as_bytes();
    let mut index = 0usize;
    let mut groups = Vec::new();
    while index < bytes.len() {
        let locant_start = index;
        while index < bytes.len() && bytes[index] != b'-' {
            index += 1;
        }
        let locant_text = &prefix_text[locant_start..index];
        if locant_text.is_empty()
            || !locant_text
                .chars()
                .all(|character| character.is_ascii_digit() || matches!(character, ',' | 'λ'))
            || bytes.get(index) != Some(&b'-')
        {
            return None;
        }
        let locants = locant_text.to_owned();
        index += 1;
        let token_start = index;
        let mut depth = 0usize;
        while index < bytes.len() {
            match bytes[index] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' => depth = depth.checked_sub(1)?,
                b'-' if depth == 0 => {
                    let next = index + 1;
                    if next < bytes.len() && bytes[next].is_ascii_digit() {
                        break;
                    }
                }
                _ => {}
            }
            index += 1;
        }
        if depth != 0 || index == token_start {
            return None;
        }
        groups.push((locants, prefix_text[token_start..index].to_owned()));
        if index < bytes.len() {
            index += 1;
        }
    }
    Some(groups)
}

fn name_isolated_multivalent_alkyl_fragment(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-29.2: normalize a two-/three-free-valence center to the corresponding
    // monovalent fragment, reuse the full P-29.4.1 principal-chain choice,
    // then restore the required ylidene/ylidyne suffix.
    let topology = graph.free_valence_topology().map_err(invalid)?;
    if topology.sites.is_empty() {
        // P-56.4: radical state plus hydrogen count cannot distinguish two
        // single free valences (`diyl`) from one double free valence
        // (`ylidene`), nor the corresponding trivalent combinations. Never
        // guess a preferred name from that lossy legacy representation.
        return Err(NamingFailure::Ambiguous {
            message:
                "P-56.4 multivalent fragment requires GraphV1 free-valence topology to distinguish diyl, ylidene, and mixed free valences"
                    .into(),
        });
    }
    let [site] = topology.sites.as_slice() else {
        return Err(unsupported(
            "generic ylidene/ylidyne route requires exactly one double or triple free-valence site",
        ));
    };
    let removed = match site.order {
        FreeValenceOrderV1::Double => 2,
        FreeValenceOrderV1::Triple => 3,
        FreeValenceOrderV1::Single => {
            return Err(unsupported(
                "a single free valence requires an yl route, not ylidene/ylidyne",
            ));
        }
    };
    let index = graph
        .atoms
        .iter()
        .position(|atom| atom.id == site.atom)
        .expect("validated free-valence atom");
    let mut monovalent = graph.clone();
    monovalent.atoms[index].radical = RadicalState::Doublet;
    monovalent.atoms[index].implicit_hydrogens += (removed - 1) as u8;
    monovalent
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: monovalent.atoms[index].id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    let base = if monovalent
        .bonds
        .iter()
        .any(|bond| bond.kind != BondKind::Single)
    {
        // P-46.1.2/.4: ylidene and ylidyne prefixes may have an
        // unsaturated principal substituent chain.  The saturated P-29
        // helper rejects such graphs, so normalize the free-valence order
        // but retain the real P-46 chain selector.
        name_isolated_p46_substituent_fragment(&monovalent)?
    } else {
        name_isolated_alkyl_fragment(&monovalent)?
    };
    let stem = base
        .strip_suffix("yl")
        .ok_or_else(|| invalid("normalized P-29 prefix does not end in yl".into()))?;
    Ok(format!(
        "{stem}{}",
        if removed == 2 { "ylidene" } else { "ylidyne" }
    ))
}

fn graph_for(specification: &PrefixSpec) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.2/P-29.2: build the numbered acyclic parent first, then remove
    // one, two, or three hydrogens at each cited site. P-56.4 requires the
    // typed GraphV1 topology below to distinguish two single free valences
    // (`diyl`) from one double free valence (`ylidene`); radical and residual
    // hydrogen attributes remain for chemical-state compatibility.
    let mut atoms = specification
        .atomic_numbers
        .iter()
        .enumerate()
        .map(|(index, atomic_number)| {
            let degree = usize::from(index > 0)
                + usize::from(index + 1 < specification.atomic_numbers.len());
            let normal_valence = match atomic_number {
                6 | 14 | 32 | 50 => 4,
                5 | 7 | 13 | 15 | 33 | 51 => 3,
                8 | 16 => 2,
                _ => unreachable!("enumerated P-29.3.2 element"),
            };
            AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: normal_valence - degree as u8,
            }
        })
        .collect::<Vec<_>>();
    let mut removed_by_locant = BTreeMap::<usize, u8>::new();
    for (locant, free_valence_order) in specification.free_valences {
        *removed_by_locant.entry(*locant).or_default() += *free_valence_order;
    }
    for (locant, removed_hydrogens) in removed_by_locant {
        let atom = atoms
            .get_mut(locant - 1)
            .ok_or_else(|| invalid(format!("P-29.3.2 locant {locant} is absent")))?;
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(removed_hydrogens)
            .ok_or_else(|| invalid(format!("P-29.3.2 locant {locant} lacks hydrogen")))?;
        atom.radical = if removed_hydrogens == 1 {
            RadicalState::Doublet
        } else {
            RadicalState::Triplet
        };
    }
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: (1..specification.atomic_numbers.len())
            .map(|locant| BondV1 {
                id: format!("b{locant}"),
                atoms: [format!("a{locant}"), format!("a{}", locant + 1)],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=specification.atomic_numbers.len())
                .map(|locant| format!("a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: specification
                .free_valences
                .iter()
                .map(|(locant, order)| {
                    let order = match order {
                        1 => FreeValenceOrderV1::Single,
                        2 => FreeValenceOrderV1::Double,
                        3 => FreeValenceOrderV1::Triple,
                        _ => unreachable!("P-29 free-valence order is single, double, or triple"),
                    };
                    FreeValenceSiteV1 {
                        atom: format!("a{locant}"),
                        order,
                    }
                })
                .collect(),
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn decisions(section: &str, name: &str) -> Vec<RuleDecision> {
    // P-29/P-46: multiple cited source sections are separate registered
    // decisions. A joined citation is not itself a registry key; treating it
    // as one panicked on real unsaturated radical/group inputs.
    let sections: &[&str] = match section {
        "P-29.2/P-68.2.2/P-69.2.2" => &["P-29.2", "P-68.2.2", "P-69.2.2"],
        "P-29.3.2/P-67.1.3.2" => &["P-29.3.2", "P-67.1.3.2"],
        "P-29.3.2/P-46.1/P-66.1.7" => &["P-29.3.2", "P-46.1", "P-66.1.7"],
        "P-46.1.1-P-46.1.3" => &["P-46.1.1", "P-46.1.2", "P-46.1.3"],
        "P-46.1.2, P-46.1.4, P-46.1.9" => &["P-46.1.2", "P-46.1.4", "P-46.1.9"],
        _ => std::slice::from_ref(&section),
    };
    let mut output = sections.iter().map(|&source| RuleDecision {
        rule_id: crate::rules::ENGLISH_HYDROCARBON_RULES.iter()
            .find(|r| r.source_section==source).expect("P29 source rule registered").rule_id.into(),
        source_section: source.into(),
        summary: match source {
            "P-29.3.1" => "derived a mononuclear substituent prefix using the element-specific P-29 method".into(),
            "P-56.4" => format!("distinguished the reviewed divalent prefix `{name}` from its explicit single/double free-valence topology"),
            _ => "derived an acyclic substituent prefix from its numbered parent hydride".into(),
        },
    }).collect::<Vec<_>>();
    output.push(RuleDecision {
        rule_id: "en.iupac2013.p29.2".into(),
        source_section: "P-29.2".into(),
        summary: "encoded each free-valence site and its multiplicity in the fragment graph".into(),
    });
    output.push(p57_acyclic_prefix_decision(name));
    if name == "tert-butyl" {
        output.push(RuleDecision {
            // P-57.1.2, PDF p. 463: tert-butyl is a retained preferred
            // prefix only in its unsubstituted form.
            rule_id: "en.iupac2013.p-57.1.2".into(),
            source_section: "P-57.1.2".into(),
            summary: "selected retained unsubstituted tert-butyl as the preferred prefix".into(),
        });
    }
    // P-29.4.1, PDF p. 307 reuses this simple graph to demonstrate that the
    // preferred parent chain absorbs the apparent methyl branch.
    if name == "propan-2-ylidene" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.4.1".into(),
            source_section: "P-29.4.1".into(),
            summary: "selected the longer principal substituent chain over 1-methylethylidene"
                .into(),
        });
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.6.2.2".into(),
            source_section: "P-29.6.2.2".into(),
            summary: "selected systematic propan-2-ylidene instead of general-only isopropylidene"
                .into(),
        });
    }
    // P-29.6.3, PDF p. 313 selects this systematic graph name in place of
    // the removed retained prefix `sec-butyl`.
    if name == "butan-2-yl" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.6.3".into(),
            source_section: "P-29.6.3".into(),
            summary: "selected butan-2-yl instead of the removed retained prefix sec-butyl".into(),
        });
    }
    if section != "P-56.4"
        && (name == "methylene"
            || name == "methylidene"
            || name == "phenylene"
            || name.ends_with("diyl")
            || name.ends_with("ylidene"))
    {
        // P-56.4, PDF pp. 461-462: separated divalent free valences use
        // `diyl`, a double free valence uses `ylidene`, and retained
        // methylene/phenylene are the stated preferred exceptions to the
        // discarded generic `ylene` practice.
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-56.4".into(),
            source_section: "P-56.4".into(),
            summary: format!(
                "selected the preferred divalent-prefix ending represented by `{name}` from the fragment's free-valence topology"
            ),
        });
    }
    output
}

fn p57_acyclic_prefix_decision(name: &str) -> RuleDecision {
    if name.contains("en-")
        || name.contains("yn-")
        || name.contains("enyl")
        || name.contains("ynyl")
    {
        RuleDecision {
            // P-57.1.6.1-.2, PDF pp. 466-467: prefixes from parent hydrides
            // with modified hydrogenation are formed systematically by the
            // P-32 route; the acyclic principal chain is still chosen by
            // the P-29.2 method.
            rule_id: "en.iupac2013.p-57.1.6".into(),
            source_section: "P-57.1.6".into(),
            summary: format!(
                "selected the systematic prefix `{name}` for an acyclic parent hydride with modified hydrogenation"
            ),
        }
    } else {
        RuleDecision {
            // P-57.1.1, PDF pp. 462-463: carbon/Si/Ge/Sn/Pb locant-1
            // prefixes use the alkyl type; other mononuclear hydrides and
            // non-locant-1 sites use the alkanyl type.
            rule_id: "en.iupac2013.p-57.1.1".into(),
            source_section: "P-57.1.1".into(),
            summary: format!(
                "selected the preferred alkyl- or alkanyl-type acyclic parent-hydride prefix `{name}` from its free-valence position"
            ),
        }
    }
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.3.2 acyclic substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_source_caption_has_one_reversible_graph() {
        assert_eq!(PREFIX_SPECS.len(), 52);
        for specification in PREFIX_SPECS {
            let parsed = parse_p29_acyclic_prefix(specification.name).unwrap();
            assert_eq!(
                name_p29_acyclic_prefix(&parsed.graph).unwrap().name,
                specification.name
            );
        }
    }

    #[test]
    fn p67_ester_complex_hydroxyalkyl_prefix_is_reversible() {
        // P-67.1.3.2, PDF p. 703, delegates this ester substituent to P-29.
        let name = "1-hydroxybutan-2-yl";
        let parsed = parse_p29_acyclic_prefix(name).unwrap();
        assert_eq!(name_p29_acyclic_prefix(&parsed.graph).unwrap().name, name);
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(name_p29_acyclic_prefix(&reordered).unwrap().name, name);
    }

    #[test]
    fn monovalent_alkyl_route_is_not_limited_to_source_captions() {
        // P-29.3.2.2/P-29.4.1: this reviewer-created prefix requires a
        // six-carbon principal chain, a nonterminal free valence, and a
        // branch.  It is intentionally absent from PREFIX_SPECS.
        let name = "4-methylhexan-2-yl";
        let parsed = parse_p29_acyclic_prefix(name).unwrap();
        assert_eq!(name_p29_acyclic_prefix(&parsed.graph).unwrap().name, name);
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(name_p29_acyclic_prefix(&reordered).unwrap().name, name);

        // P-29.3.2.1: the terminal free valence permits omission of locant
        // 1 even when the parent chain is branched.
        let terminal = "2-methylpropyl";
        let parsed = parse_p29_acyclic_prefix(terminal).unwrap();
        assert_eq!(
            name_p29_acyclic_prefix(&parsed.graph).unwrap().name,
            terminal
        );
    }

    #[test]
    fn multivalent_alkyl_route_reuses_generic_principal_chain_selection() {
        // P-29.2/P-29.3.2: neither reviewer-created prefix is a source-table
        // caption. The divalent site is nonterminal; the trivalent site is
        // terminal, and both retain a six-carbon branched principal chain.
        for name in ["4-methylhexan-2-ylidene", "4-methylhexylidyne"] {
            let parsed = parse_p29_acyclic_prefix(name).unwrap();
            assert_eq!(name_p29_acyclic_prefix(&parsed.graph).unwrap().name, name);
            let mut reordered = parsed.graph.clone();
            reordered.atoms.reverse();
            reordered.bonds.reverse();
            reordered.components[0].atoms.reverse();
            assert_eq!(name_p29_acyclic_prefix(&reordered).unwrap().name, name);
        }
    }

    #[test]
    fn p46_printed_phosphanyl_prefixes_use_real_graph_atoms() {
        for name in [
            "2-(λ5-phosphanyl)-6-phosphanylheptan-4-yl",
            "5-(λ5-phosphanyl)-2,3-bis(phosphanyl)heptan-4-yl",
        ] {
            let parsed = parse_p29_acyclic_prefix(name).unwrap();
            assert_eq!(name_p29_acyclic_prefix(&parsed.graph).unwrap().name, name);
        }
    }

    #[test]
    fn p46_printed_nested_compound_prefixes_use_recursive_branch_graphs() {
        for name in [
            "6,7-dichloro-5-(2-chloropropyl)octan-2-yl",
            "4-hydroxy-3-(2-hydroxyethyl)pentan-2-yl",
            "1-(18O)hydroxy-3-hydroxypropan-2-yl",
        ] {
            let parsed = parse_p29_acyclic_prefix(name).unwrap();
            // Isotope-visible fragments deliberately leave the P-29 public
            // wrapper for the P-8/P-46.2 route, but the common P-46 graph
            // renderer must still recover the complete compound prefix.
            assert_eq!(
                name_isolated_p46_substituent_fragment(&parsed.graph).unwrap(),
                name
            );
        }
    }

    #[test]
    fn p6617_terminal_hydroxyalkyl_spelling_is_bidirectional() {
        // P-66.1.7, PDF p. 658, uses the terminal shorthand
        // `2,3-dihydroxypropyl` as an amide-N substituent.
        for name in ["2-hydroxyethyl", "2,3-dihydroxypropyl"] {
            let parsed = parse_p29_acyclic_prefix(name).unwrap();
            assert_eq!(name_p29_acyclic_prefix(&parsed.graph).unwrap().name, name);
        }
    }

    #[test]
    fn p46_printed_unsaturated_prefixes_use_parent_hydride_graphs() {
        for preferred in [
            "but-1-en-2-yl",
            "hept-1-en-4-ylidene",
            "4-ethylhexa-1,4-dien-3-yl",
            "hepta-1,5-dien-4-yl",
            "5-(prop-2-en-1-yl)octa-1,6-dien-3-yl",
        ] {
            let parsed = parse_p29_acyclic_prefix(preferred)
                .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
            assert_eq!(
                name_isolated_p46_substituent_fragment(&parsed.graph).unwrap(),
                preferred
            );
        }
    }

    #[test]
    fn p46_0_through_p46_1_4_source_prefixes_use_compositional_graphs() {
        for preferred in [
            "7-propyl-2,4,6,8-tetrasilanonan-1-yl",
            "pentan-2-ylidene",
            "but-1-en-2-yl",
            "4-methylhexan-2-yl",
            "1-(silylsulfanyl)disiloxanyl",
            "5-{[(ethylsilyl)methyl]silyl}-2,6-dioxa-4,9-disiladecan-1-yl",
            "hept-1-en-4-ylidene",
            "4-ethylhexa-1,4-dien-3-yl",
        ] {
            let parsed = parse_p29_acyclic_prefix(preferred)
                .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
            assert_eq!(
                name_p29_acyclic_prefix(&parsed.graph)
                    .unwrap_or_else(|error| panic!("{preferred}: reverse {error:?}"))
                    .name,
                preferred
            );
        }
    }

    #[test]
    fn p46_1_5_through_p46_1_13_source_prefixes_use_compositional_graphs() {
        parse_p46_compositional_branch("1,3,5,7-tetrasilanonan-1-yl")
            .expect("P-46.1.6 compound branch");
        let p4616_name = "10-(1,3,5,7-tetrasilanonan-1-yl)-2,5,7,9-tetrasilaundecan-11-yl";
        try_parse_p46_replacement_chain_prefix(p4616_name)
            .expect("P-46.1.6 replacement route")
            .expect("P-46.1.6 replacement graph");
        let mut failures = Vec::new();
        for preferred in [
            "5-{[(methoxymethyl)sulfanyl]methyl}-4,9-dioxa-2,7λ4-dithiadecan-1-yl",
            "5-({[(methylsulfanyl)methyl]-λ6-sulfanyl}methyl)-4-oxa-2λ4,7λ4,9λ4-trithiadecan-1-yl",
            "5-({[(methyl-λ6-sulfanyl)methyl]-λ4-sulfanyl}methyl)-4-oxa-2λ4,7λ6,9λ6-trithiadecan-1-yl",
            "10-(1,3,5,7-tetrasilanonan-1-yl)-2,5,7,9-tetrasilaundecan-11-yl",
            "2-{[({[(butylsilyl)methyl]silyl}methoxy)methyl]sulfanyl}-3-oxa-5-thia-7,9-disilatridecan-1-yl",
            "5-{[(methylsilyl)ylomethyl]silyl}-2,4,6,8,10-pentasilatetradecan-13-yl-1-ylidene",
            "5-{[(diylomethylsilyl)methyl]silyl}-2,4,6,8,10-pentasilatetradecane-1,13-diyl",
            "hepta-1,5-dien-4-yl",
            "5-(prop-2-en-1-yl)octa-1,6-dien-3-yl",
            "5-({[2-(methyl-λ6-sulfanyl)ethyl]sulfanyl}methyl)-4-oxa-2λ4,7λ4,10-trithiaundecan-1-yl",
            "5-({[(methyl-λ6-sulfanyl)methyl]-λ4-sulfanyl}methyl)-4-oxa-2λ4,7λ6,9λ4-trithiadecan-1-yl",
            "1-hydroxypropan-2-yl",
            "6,7-dichloro-5-(2-chloropropyl)octan-2-yl",
            "2-(λ5-phosphanyl)-6-phosphanylheptan-4-yl",
            "5-(λ5-phosphanyl)-2,3-bis(phosphanyl)heptan-4-yl",
            "1,4-dihydroxypentan-3-yl",
            "1-bromo-4-methylpentan-3-yl",
            "4-hydroxy-3-(2-hydroxyethyl)pentan-2-yl",
            "2,5-bis(λ5-phosphanyl)-3,6-bis(phosphanyl)heptan-4-yl",
            "2-bromo-4-chloropentan-3-yl",
            "5-ethyl-7-methylnonan-3-yl",
        ] {
            match parse_p29_acyclic_prefix(preferred) {
                Ok(parsed) => match name_p29_acyclic_prefix(&parsed.graph) {
                    Ok(named) if named.name == preferred => {}
                    Ok(named) => failures.push(format!(
                        "{preferred}: rendered {} via {:#?}",
                        named.name, named.decisions
                    )),
                    Err(error) => failures.push(format!("{preferred}: reverse {error:?}")),
                },
                Err(error) => failures.push(format!("{preferred}: parse {error:?}")),
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n\n"));
    }
}
