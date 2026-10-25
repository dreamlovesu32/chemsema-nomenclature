use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use super::fundamentals::{basic_numerical_term, parse_basic_numerical_term};
use super::isotope::P8_BASE_SELECTION_ASSUMPTION;
use super::preferred::{
    FreeValence, FreeValenceOrder, P46_PRINCIPAL_CHAIN_CRITERIA, P46Heteroatom, P46IsotopicUnit,
    P46NonstandardBondingAtom, P46PrincipalSubstituentChainProfile, P46SubstituentMethod,
    P444IsotopicUnit, P444StereogenicUnit, P5141AcyclicSkeletalReplacementProfile,
    SubstituentLocant, compare_iupac_alphanumerical_names, compare_p44_4_1_11_isotopic_units,
    compare_p44_4_1_12_stereogenic_units, compare_p46_principal_chain_profiles,
    p51_4_1_acyclic_skeletal_replacement_criteria_met, p51_4_1_heterounit_count_for_chain,
};
use super::stereo::{P9_BASE_SELECTION_ASSUMPTION, p46_chain_stereodescriptors};
use crate::graph::{BondKind, ChemicalGraphV1, IndexedGraph, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(super) const ALKANE_ROOTS: [&str; 21] = [
    "", "meth", "eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "undec", "dodec",
    "tridec", "tetradec", "pentadec", "hexadec", "heptadec", "octadec", "nonadec", "icos",
];

pub(super) const ALKANE_STEM_LIMIT: usize = 9999;

pub(super) const MULTIPLIERS: [&str; 21] = [
    "",
    "",
    "di",
    "tri",
    "tetra",
    "penta",
    "hexa",
    "hepta",
    "octa",
    "nona",
    "deca",
    "undeca",
    "dodeca",
    "trideca",
    "tetradeca",
    "pentadeca",
    "hexadeca",
    "heptadeca",
    "octadeca",
    "nonadeca",
    "icosa",
];

pub(super) const COMPLEX_MULTIPLIERS: [&str; 21] = [
    "",
    "",
    "bis",
    "tris",
    "tetrakis",
    "pentakis",
    "hexakis",
    "heptakis",
    "octakis",
    "nonakis",
    "decakis",
    "undecakis",
    "dodecakis",
    "tridecakis",
    "tetradecakis",
    "pentadecakis",
    "hexadecakis",
    "heptadecakis",
    "octadecakis",
    "nonadecakis",
    "icosakis",
];

pub(super) fn alkane_root(carbons: usize) -> Option<String> {
    match carbons {
        1..=20 => Some(ALKANE_ROOTS[carbons].to_owned()),
        21..=ALKANE_STEM_LIMIT => {
            let mut term = basic_numerical_term(carbons).ok()?;
            if !term.ends_with('a') {
                return None;
            }
            term.pop();
            Some(term)
        }
        _ => None,
    }
}

pub(super) fn alkane_parent_name(carbons: usize) -> Option<String> {
    Some(format!("{}ane", alkane_root(carbons)?))
}

/// P-21.2.1/P-14.2.1: decode the written stem, rather than regenerating
/// every chain length for each token. This is lexical number morphology,
/// not a molecule/name answer cache or a preferred-parent decision.
pub(super) fn parse_alkane_root(root: &str) -> Option<usize> {
    if let Some(count) = ALKANE_ROOTS.iter().position(|candidate| *candidate == root) {
        return (count > 0).then_some(count);
    }
    let number = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    // P-21.2.1: retain the existing C1--20 spellings, including icos;
    // the basic numerical vocabulary does not authorize extra synonyms.
    (number > 20
        && number <= ALKANE_STEM_LIMIT
        && alkane_root(number).as_deref() == Some(root))
        .then_some(number)
}

#[derive(Debug, Clone)]
pub(super) struct Substituent {
    pub(super) locant: usize,
    pub(super) base_name: String,
    pub(super) alphabet_key: String,
    pub(super) complex: bool,
}

#[derive(Debug, Clone)]
pub(super) struct PrefixGroup {
    /// P-16.5.2.4: derived nested prefixes already using parentheses.
    /// Intrinsic parent-hydride brackets do not set this flag.
    pub use_square_brackets: bool,
    pub(super) base_name: String,
    pub(super) complex: bool,
    pub(super) locants: Vec<usize>,
}

#[derive(Debug, Clone)]
pub(super) struct SubstituentName {
    pub(super) rendered: String,
    pub(super) alphabet_key: String,
    pub(super) complex: bool,
}

#[derive(Debug, Clone)]
struct SubstituentCandidate {
    path_len: usize,
    free_valence_locant: usize,
    substituents: Vec<Substituent>,
    rendered_name: String,
}

#[derive(Debug, Clone)]
struct UnsaturatedCandidate {
    substituents: Vec<Substituent>,
    multiple_locants: Vec<usize>,
    double_locants: Vec<usize>,
    substituent_locants: Vec<usize>,
    citation_locants: Vec<usize>,
    isotopic_units: Vec<P444IsotopicUnit>,
    stereogenic_units: Vec<P444StereogenicUnit>,
    prefix_stereodescriptor_key: Vec<u8>,
    rendered_name: String,
}

#[derive(Debug, Clone)]
struct HydrocarbonSubstituentCandidate {
    principal_nodes: Vec<usize>,
    method: P46SubstituentMethod,
    skeletal_atoms: usize,
    heteroatoms: Vec<P46Heteroatom>,
    nonstandard_bonding_atoms: Vec<P46NonstandardBondingAtom>,
    high_bonding_number_substituents: Vec<P46NonstandardBondingAtom>,
    free_valences: Vec<FreeValence>,
    substituents: Vec<Substituent>,
    multiple_locants: Vec<usize>,
    double_locants: Vec<usize>,
    isotopic_units: Vec<P46IsotopicUnit>,
    z_double_bonds: usize,
    r_chirality_centers: usize,
    rendered_name: String,
}

pub(super) fn name_acyclic_hydrocarbon(
    graph: &ChemicalGraphV1,
    purpose: super::context::NamingPurpose,
) -> Result<NamingResult, NamingFailure> {
    if graph.bonds.iter().all(|bond| bond.kind == BondKind::Single) {
        return name_alkane_for_purpose(graph, purpose);
    }

    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_unsaturated_hydrocarbon_scope(graph, &indexed)?;

    let paths = longest_paths(&indexed.adjacency);
    let parent_length = paths.first().map_or(1, Vec::len);
    if parent_length > ALKANE_STEM_LIMIT {
        return Err(NamingFailure::Unsupported {
            feature: format!("acyclic hydrocarbon parent chain with {parent_length} carbons"),
            rule_area: "English hydrocarbon stem table beyond Table 1.4".into(),
        });
    }

    let max_multiple_bonds = paths
        .iter()
        .map(|path| path_multiple_bond_count(path, &indexed))
        .max()
        .unwrap_or(0);
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_multiple_bond_count(path, &indexed) == max_multiple_bonds)
        .collect();
    let max_double_bonds = paths
        .iter()
        .map(|path| path_double_bond_count(path, &indexed))
        .max()
        .unwrap_or(0);
    let paths: Vec<Vec<usize>> = paths
        .into_iter()
        .filter(|path| path_double_bond_count(path, &indexed) == max_double_bonds)
        .collect();

    let mut candidates = Vec::new();
    let mut unsupported_branch = false;
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            match build_unsaturated_candidate(&oriented, &indexed) {
                Some(candidate) => candidates.push(candidate),
                None => unsupported_branch = true,
            }
        }
    }
    if unsupported_branch {
        return Err(NamingFailure::Unsupported {
            feature: "unsaturated or multiply attached substituent on a remaining senior parent candidate".into(),
            rule_area: "Blue Book P-32 and P-46 unsaturated substituent nomenclature".into(),
        });
    }
    candidates.sort_by(compare_unsaturated_candidates);
    if candidates.len() > 1
        && compare_unsaturated_candidates(&candidates[0], &candidates[1]).is_eq()
        && candidates[0].rendered_name != candidates[1].rendered_name
    {
        return Err(NamingFailure::Ambiguous {
            message: "P-44/P-45 source criteria tied two different acyclic hydrocarbon names"
                .into(),
        });
    }
    let winner = candidates.first().ok_or_else(|| NamingFailure::Ambiguous {
        message: "no English acyclic hydrocarbon naming candidate survived".into(),
    })?;

    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.hydrocarbon.acyclic.scope".into(),
            source_section: "P-31.1.2".into(),
            summary: "validated one connected neutral acyclic carbon hydride with single, double, or triple bonds".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.3.2".into(),
            source_section: "P-44.3.2".into(),
            summary: format!("selected a longest parent chain containing {parent_length} carbons"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.1".into(),
            source_section: "P-44.4.1.1".into(),
            summary: format!("retained longest chains with {max_multiple_bonds} multiple bonds"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.2".into(),
            source_section: "P-44.4.1.2".into(),
            summary: format!("retained chains with {max_double_bonds} double bonds"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p31.1.1.1".into(),
            source_section: "P-31.1.1".into(),
            summary: format!(
                "assigned multiple-bond locants {:?}, with double-bond locants {:?}",
                winner.multiple_locants, winner.double_locants
            ),
        },
    ];
    if graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P8_BASE_SELECTION_ASSUMPTION)
    {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.11".into(),
            source_section: "P-44.4.1.11".into(),
            summary: "preserved P-8 isotope annotations through unsaturated parent selection and numbering".into(),
        });
    }
    if !winner.substituents.is_empty() {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p45.2".into(),
            source_section: "P-45.2.1-P-45.2.3".into(),
            summary: "applied prefix count, prefix locants, and citation-order locants after unsaturation criteria".into(),
        });
    }
    let graph_multiple_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind != BondKind::Single)
        .count();
    if graph_multiple_bonds > max_multiple_bonds {
        decisions.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p32.1.1".into(),
                source_section: "P-32.1.1".into(),
                summary: "formed unsaturated substituent prefixes with free-valence locants senior to unsaturation locants".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p46.1.unsaturated".into(),
                source_section: "P-46.1".into(),
                summary: "recursively selected longest unsaturated substituent chains before multiple-bond criteria".into(),
            },
        ]);
    }
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p31.1.2.2.1".into(),
        source_section: "P-31.1.2.1-P-31.1.2.2.1".into(),
        summary: "constructed the preferred acyclic alkene, alkyne, or enyne name".into(),
    });
    decisions.push(RuleDecision {
        // P-54.1, PDF p. 455: the first method for changing the degree
        // of hydrogenation of an acyclic parent hydride replaces `ane`
        // by `ene` and/or `yne`.
        rule_id: "en.iupac2013.p-54.1".into(),
        source_section: "P-54.1".into(),
        summary:
            "modified the acyclic parent-hydride ending from ane to ene and/or yne for its preferred unsaturated name"
                .into(),
    });
    if winner.rendered_name == "acetylene" {
        // P-52.2.1.1, PDF p. 441: acetylene is the retained PIN only for
        // HC≡CH itself; substitution is excluded from preferred-name
        // construction and therefore remains on the systematic ethynyl/
        // ethyne routes.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.1".into(),
            source_section: "P-52.2.1".into(),
            summary:
                "selected the retained acetylene PIN for unsubstituted HC≡CH and preserved its no-substitution boundary"
                    .into(),
        });
    }

    Ok(NamingResult {
        name: winner.rendered_name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct Candidate {
    principal_suffix_locants: Vec<usize>,
    substituents: Vec<Substituent>,
    locants_sorted: Vec<usize>,
    citation_locants: Vec<usize>,
    isotopic_units: Vec<P444IsotopicUnit>,
    stereogenic_units: Vec<P444StereogenicUnit>,
    prefix_stereodescriptor_key: Vec<u8>,
    rendered_name: String,
}

struct AlkaneSelection {
    winner: Candidate,
    parent_length: usize,
    max_substituents: usize,
}

pub fn name_alkane(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_alkane_for_purpose(graph, super::context::NamingPurpose::Complete)
}

// P-12.4/graph contract 3.5: only internal descriptor wrappers may request
// a base name that intentionally omits their descriptor from this partial pass.
fn name_alkane_for_purpose(
    graph: &ChemicalGraphV1,
    purpose: super::context::NamingPurpose,
) -> Result<NamingResult, NamingFailure> {
    let prepared = purpose.prepare(graph)?;
    let graph = prepared.as_ref();
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_alkane_scope(graph, &indexed)?;
    let selection = select_alkane_candidate(graph, &indexed, &[])?;
    let parent_length = selection.parent_length;
    let max_substituents = selection.max_substituents;
    let winner = &selection.winner;

    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.alkane.scope".into(),
            source_section: "P-15.1.7.1".into(),
            summary: "validated one connected, neutral, acyclic saturated hydrocarbon".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p21.2.1".into(),
            source_section: "P-21.2.1".into(),
            summary: format!(
                "formed the saturated acyclic hydrocarbon parent from a {parent_length}-carbon chain using retained C2-C4 names or the Table 1.4 numerical term"
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p44.3.2".into(),
            source_section: "P-44.3.2".into(),
            summary: format!("selected a longest parent chain containing {parent_length} carbons"),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.1".into(),
            source_section: "P-45.2.1".into(),
            summary: format!(
                "retained parent candidates with {max_substituents} substituent groups cited as prefixes"
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.2".into(),
            source_section: "P-45.2.2".into(),
            summary: format!(
                "selected lower substituent locant set {:?}",
                winner.locants_sorted
            ),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p45.2.3".into(),
            source_section: "P-45.2.3".into(),
            summary: format!(
                "compared locants in order of citation {:?}",
                winner.citation_locants
            ),
        },
    ];
    if parent_length <= 4 {
        // P-52.2.1.1, PDF p. 441: methane through butane are the
        // explicitly retained preferred hydrocarbon parent-hydride names.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.1".into(),
            source_section: "P-52.2.1".into(),
            summary: format!("selected the retained C{parent_length} hydrocarbon PIN parent name"),
        });
        // P-53, PDF p. 455: methane, ethane, propane, and butane are the
        // long-established retained acyclic parent-hydride names. Their
        // parent use is unrestricted, so this also applies when C2-C4 is the
        // selected parent chain of a substituted hydrocarbon.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-53".into(),
            source_section: "P-53".into(),
            summary: format!(
                "selected the unrestricted retained C{parent_length} acyclic parent-hydride name"
            ),
        });
    }
    if graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P8_BASE_SELECTION_ASSUMPTION)
    {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.11".into(),
            source_section: "P-44.4.1.11".into(),
            summary: "preserved P-8 isotope annotations while selecting and numbering the preferred parent chain".into(),
        });
    }
    if graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P9_BASE_SELECTION_ASSUMPTION)
    {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p44.4.1.12".into(),
            source_section: "P-44.4.1.12".into(),
            summary: "used graph-derived CIP descriptors in the final parent-chain comparison before P-45".into(),
        });
    }
    if winner.substituents.iter().any(|item| item.complex) {
        decisions.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p46.1".into(),
                source_section: "P-46.1".into(),
                summary: "recursively selected and numbered principal chains in compound alkyl substituents".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p57.1".into(),
                source_section: "P-57.1.1-P-57.1.4".into(),
                summary: "used preferred alkyl substituent prefixes, including retained tert-butyl where applicable".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p14.5.2".into(),
                source_section: "P-14.5.2".into(),
                summary: "ordered compound substituent prefixes by the first letter of the complete prefix name".into(),
            },
        ]);
        if graph.atoms.iter().any(|atom| atom.isotope.is_some()) {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p46.2".into(),
                source_section: "P-46.2.1-P-46.2.2".into(),
                summary:
                    "used isotope annotations in the ordered principal-substituent-chain comparison"
                        .into(),
            });
        }
    }
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p15.1.7.1".into(),
        source_section: "P-15.1.7.1.1-P-15.1.7.1.5".into(),
        summary: "constructed the preferred English alkane name".into(),
    });

    Ok(NamingResult {
        name: winner.rendered_name.clone(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

// P-44.3.2 and P-45.2.1-.3: keep the selected, oriented parent path as a
// reusable result.  Chapter 6 suffix parents must use this same parent-chain
// selection and numbering program rather than a second local path heuristic.
fn select_alkane_candidate(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    principal_suffix_atoms: &[usize],
) -> Result<AlkaneSelection, NamingFailure> {
    // P-44.1.1 precedes P-44.3: when a suffix site is supplied, the parent
    // chain must contain that principal characteristic group before chain
    // length and the later P-45 prefix criteria are considered.
    let paths = if principal_suffix_atoms.is_empty() {
        longest_paths(&indexed.adjacency)
    } else {
        longest_paths_with_principal_sites(&indexed.adjacency, principal_suffix_atoms)
    };
    let parent_length = paths.first().map_or(1, Vec::len);
    if parent_length > ALKANE_STEM_LIMIT {
        return Err(NamingFailure::Unsupported {
            feature: format!("alkane parent chain with {parent_length} carbons"),
            rule_area: "English alkane stem table beyond Table 1.4".into(),
        });
    }

    let max_substituents = paths
        .iter()
        .map(|path| substituent_count(path, &indexed.adjacency))
        .max()
        .unwrap_or(0);
    // P-44.4.1.11-.12 precede the P-45 prefix comparisons. When the P-8 or
    // P-9 semantic wrapper preserves descriptors for parent selection, do
    // not discard a longest chain merely because another has more prefixes.
    let p44_descriptor_selection = graph.assumptions.iter().any(|assumption| {
        matches!(
            assumption.code.as_str(),
            P8_BASE_SELECTION_ASSUMPTION | P9_BASE_SELECTION_ASSUMPTION
        )
    });
    let parent_paths: Vec<Vec<usize>> = if p44_descriptor_selection {
        paths
    } else {
        paths
            .into_iter()
            .filter(|path| substituent_count(path, &indexed.adjacency) == max_substituents)
            .collect()
    };

    let mut candidates = Vec::new();
    let mut unsupported_complex = false;
    for path in parent_paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            match build_candidate(&oriented, indexed, principal_suffix_atoms) {
                Ok(candidate) => candidates.push(candidate),
                Err(()) => unsupported_complex = true,
            }
        }
    }
    if unsupported_complex {
        return Err(NamingFailure::Unsupported {
            feature: "compound or complex alkyl substituent on a remaining senior parent candidate"
                .into(),
            rule_area: "Blue Book P-46 recursive substituent-chain selection".into(),
        });
    }

    candidates.sort_by(compare_candidates);
    if candidates.len() > 1
        && compare_candidates(&candidates[0], &candidates[1]).is_eq()
        && candidates[0].rendered_name != candidates[1].rendered_name
    {
        return Err(NamingFailure::Ambiguous {
            message: "P-44/P-45 source criteria tied two different alkane names".into(),
        });
    }
    let winner = candidates
        .into_iter()
        .next()
        .ok_or_else(|| NamingFailure::Ambiguous {
            message: "no English alkane naming candidate survived".into(),
        })?;
    Ok(AlkaneSelection {
        winner,
        parent_length,
        max_substituents,
    })
}

// P-44/P-45 cross-chapter service for suffix nomenclature: return the locant
// assigned by the actual preferred alkane parent selection program.
pub(super) fn alkane_parent_with_principal_suffix(
    graph: &ChemicalGraphV1,
    atom_id: &str,
) -> Result<(String, usize), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_alkane_scope(graph, &indexed)?;
    let suffix_atom = indexed
        .atoms
        .iter()
        .position(|atom| atom.id == atom_id)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: format!("principal suffix atom {atom_id} is absent from the parent graph"),
        })?;
    let (name, locants) = alkane_parent_with_principal_suffix_indices(
        graph,
        &indexed,
        std::slice::from_ref(&suffix_atom),
    )?;
    Ok((name, locants[0]))
}

// P-44.1.1/P-61.1 multi-suffix cross-chapter service. The parent first
// maximizes how many principal characteristic groups it contains, then uses
// the normal acyclic parent and numbering cascades.
pub(super) fn alkane_parent_with_principal_suffixes(
    graph: &ChemicalGraphV1,
    atom_ids: &[String],
) -> Result<(String, Vec<usize>), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    validate_alkane_scope(graph, &indexed)?;
    let suffix_atoms = atom_ids
        .iter()
        .map(|atom_id| {
            indexed
                .atoms
                .iter()
                .position(|atom| atom.id == *atom_id)
                .ok_or_else(|| NamingFailure::InvalidInput {
                    message: format!(
                        "principal suffix atom {atom_id} is absent from the parent graph"
                    ),
                })
        })
        .collect::<Result<Vec<_>, _>>()?;
    alkane_parent_with_principal_suffix_indices(graph, &indexed, &suffix_atoms)
}

fn alkane_parent_with_principal_suffix_indices(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    suffix_atoms: &[usize],
) -> Result<(String, Vec<usize>), NamingFailure> {
    let selection = select_alkane_candidate(graph, indexed, suffix_atoms)?;
    if selection.winner.principal_suffix_locants.len() != suffix_atoms.len() {
        return Err(NamingFailure::Unsupported {
            feature:
                "one or more principal suffix sites cannot lie on the selected acyclic parent chain"
                    .into(),
            rule_area: "P-44.1.1 maximum principal-characteristic-group count".into(),
        });
    }
    Ok((
        selection.winner.rendered_name,
        selection.winner.principal_suffix_locants,
    ))
}

fn validate_alkane_scope(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<(), NamingFailure> {
    let isotope_selection_only = original
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P8_BASE_SELECTION_ASSUMPTION);
    let stereo_selection_only = original
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P9_BASE_SELECTION_ASSUMPTION);
    if original.components.len() != 1 || original.components[0].count != 1 {
        return Err(unsupported(
            "multiple components",
            "P-15 alkane nomenclature",
        ));
    }
    if !original.stereo.is_empty() && !stereo_selection_only {
        return Err(unsupported(
            "stereochemical elements",
            "P-9 stereochemistry",
        ));
    }
    for atom in &graph.atoms {
        if atom.atomic_number != 6 {
            return Err(unsupported(
                "noncarbon atom",
                "parent hydrides beyond hydrocarbons",
            ));
        }
        if atom.isotope.is_some() && !isotope_selection_only {
            return Err(unsupported(
                "isotopic modification",
                "P-8 isotopic modification",
            ));
        }
        if atom.formal_charge != 0 || atom.radical != RadicalState::None {
            return Err(unsupported("charge or radical", "P-7 radicals and ions"));
        }
    }
    if original
        .bonds
        .iter()
        .any(|bond| bond.kind != BondKind::Single)
    {
        return Err(unsupported(
            "multiple or aromatic bond",
            "P-31 unsaturated hydrocarbons",
        ));
    }
    if !graph.is_connected() {
        return Err(NamingFailure::InvalidInput {
            message: "single declared component is disconnected".into(),
        });
    }
    if original.bonds.len() + 1 != original.atoms.len() {
        return Err(unsupported(
            "cyclic hydrocarbon",
            "P-22 and later cyclic parent hydrides",
        ));
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        let degree = graph.adjacency[index].len();
        if degree > 4 || degree + usize::from(atom.implicit_hydrogens) != 4 {
            return Err(NamingFailure::InvalidInput {
                message: format!("atom {} has invalid saturated carbon valence", atom.id),
            });
        }
    }
    Ok(())
}

fn validate_unsaturated_hydrocarbon_scope(
    original: &ChemicalGraphV1,
    graph: &IndexedGraph,
) -> Result<(), NamingFailure> {
    let isotope_selection_only = original
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P8_BASE_SELECTION_ASSUMPTION);
    let stereo_selection_only = original
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P9_BASE_SELECTION_ASSUMPTION);
    if original.components.len() != 1 || original.components[0].count != 1 {
        return Err(unsupported(
            "multiple components",
            "P-31 acyclic hydrocarbon nomenclature",
        ));
    }
    if !original.stereo.is_empty() && !stereo_selection_only {
        return Err(unsupported(
            "stereochemical elements",
            "P-9 stereochemistry",
        ));
    }
    for atom in &graph.atoms {
        if atom.atomic_number != 6 {
            return Err(unsupported(
                "noncarbon atom",
                "parent hydrides beyond hydrocarbons",
            ));
        }
        if atom.isotope.is_some() && !isotope_selection_only {
            return Err(unsupported(
                "isotopic modification",
                "P-8 isotopic modification",
            ));
        }
        if atom.formal_charge != 0 || atom.radical != RadicalState::None {
            return Err(unsupported("charge or radical", "P-7 radicals and ions"));
        }
    }
    if original.bonds.iter().any(|bond| {
        !matches!(
            bond.kind,
            BondKind::Single | BondKind::Double | BondKind::Triple
        )
    }) {
        return Err(unsupported(
            "aromatic, dative, or bond order above three",
            "acyclic hydrocarbon multiple-bond endings",
        ));
    }
    if !graph.is_connected() {
        return Err(NamingFailure::InvalidInput {
            message: "single declared component is disconnected".into(),
        });
    }
    if original.bonds.len() + 1 != original.atoms.len() {
        return Err(unsupported(
            "cyclic hydrocarbon",
            "P-22 and later cyclic parent hydrides",
        ));
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        let bond_order_sum: usize = graph.adjacency[index]
            .iter()
            .map(|neighbor| match graph.bond_kind(index, *neighbor) {
                Some(BondKind::Single) => 1,
                Some(BondKind::Double) => 2,
                Some(BondKind::Triple) => 3,
                _ => 0,
            })
            .sum();
        if bond_order_sum + usize::from(atom.implicit_hydrogens) != 4 {
            return Err(NamingFailure::InvalidInput {
                message: format!("atom {} has invalid carbon valence", atom.id),
            });
        }
    }
    Ok(())
}

fn path_multiple_bond_count(path: &[usize], graph: &IndexedGraph) -> usize {
    path.windows(2)
        .filter(|edge| graph.bond_kind(edge[0], edge[1]) != Some(BondKind::Single))
        .count()
}

fn path_double_bond_count(path: &[usize], graph: &IndexedGraph) -> usize {
    path.windows(2)
        .filter(|edge| graph.bond_kind(edge[0], edge[1]) == Some(BondKind::Double))
        .count()
}

fn unsupported(feature: &str, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}

fn longest_paths(adjacency: &[Vec<usize>]) -> Vec<Vec<usize>> {
    if adjacency.len() == 1 {
        return vec![vec![0]];
    }
    let leaves: Vec<usize> = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 1).then_some(node))
        .collect();
    let mut paths = Vec::new();
    let mut longest = 0usize;
    for (left_index, &left) in leaves.iter().enumerate() {
        for &right in &leaves[left_index + 1..] {
            let path = path_between(left, right, adjacency).expect("connected tree has a path");
            match path.len().cmp(&longest) {
                Ordering::Greater => {
                    longest = path.len();
                    paths.clear();
                    paths.push(path);
                }
                Ordering::Equal => paths.push(path),
                Ordering::Less => {}
            }
        }
    }
    paths
}

// P-44.1.1 then P-44.3.2: enumerate the acyclic chains that contain the
// principal suffix site and retain the longest of those chains. A global
// graph diameter can omit a suffix-bearing short branch and is therefore
// not a valid parent candidate domain.
fn longest_paths_with_principal_sites(
    adjacency: &[Vec<usize>],
    required: &[usize],
) -> Vec<Vec<usize>> {
    if adjacency.len() == 1 {
        return required
            .contains(&0)
            .then(|| vec![vec![0]])
            .unwrap_or_default();
    }
    let leaves = adjacency
        .iter()
        .enumerate()
        .filter_map(|(node, neighbors)| (neighbors.len() == 1).then_some(node))
        .collect::<Vec<_>>();
    let mut paths = Vec::new();
    let mut most_sites = 0usize;
    let mut longest = 0usize;
    for (left_index, &left) in leaves.iter().enumerate() {
        for &right in &leaves[left_index + 1..] {
            let path = path_between(left, right, adjacency).expect("connected tree has a path");
            let site_count = required.iter().filter(|atom| path.contains(atom)).count();
            match site_count.cmp(&most_sites) {
                Ordering::Greater => {
                    most_sites = site_count;
                    longest = path.len();
                    paths.clear();
                    paths.push(path);
                }
                Ordering::Equal => match path.len().cmp(&longest) {
                    Ordering::Greater => {
                        longest = path.len();
                        paths.clear();
                        paths.push(path);
                    }
                    Ordering::Equal => paths.push(path),
                    Ordering::Less => {}
                },
                Ordering::Less => {}
            }
        }
    }
    paths
}

fn path_between(start: usize, target: usize, adjacency: &[Vec<usize>]) -> Option<Vec<usize>> {
    if start >= adjacency.len() || target >= adjacency.len() {
        return None;
    }
    let mut parent = vec![None; adjacency.len()];
    let mut visited = vec![false; adjacency.len()];
    let mut queue = VecDeque::from([start]);
    visited[start] = true;
    while let Some(node) = queue.pop_front() {
        if node == target {
            break;
        }
        for &neighbor in &adjacency[node] {
            if !visited[neighbor] {
                visited[neighbor] = true;
                parent[neighbor] = Some(node);
                queue.push_back(neighbor);
            }
        }
    }
    if !visited[target] {
        return None;
    }
    let mut path = Vec::new();
    let mut node = target;
    path.push(node);
    while node != start {
        node = parent[node]?;
        path.push(node);
    }
    path.reverse();
    Some(path)
}

fn substituent_count(path: &[usize], adjacency: &[Vec<usize>]) -> usize {
    let parent: HashSet<usize> = path.iter().copied().collect();
    path.iter()
        .map(|&node| {
            adjacency[node]
                .iter()
                .filter(|neighbor| !parent.contains(neighbor))
                .count()
        })
        .sum()
}

fn build_candidate(
    path: &[usize],
    graph: &IndexedGraph,
    principal_suffix_atoms: &[usize],
) -> Result<Candidate, ()> {
    let parent: HashSet<usize> = path.iter().copied().collect();
    let mut substituents = Vec::new();
    let mut prefix_stereo = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if parent.contains(&neighbor) {
                continue;
            }
            let named = name_hydrocarbon_substituent(neighbor, node, graph).ok_or(())?;
            prefix_stereo.push((
                named.alphabet_key.clone(),
                named.rendered.clone(),
                position + 1,
                p45_branch_stereodescriptors(neighbor, &parent, graph).ok_or(())?,
            ));
            substituents.push(Substituent {
                locant: position + 1,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }
    let mut locants_sorted: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    locants_sorted.sort_unstable();

    let groups = group_substituents(&substituents);
    let citation_locants: Vec<usize> = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let rendered_name = render_name(path.len(), &groups).ok_or(())?;
    let parent_locants = path
        .iter()
        .enumerate()
        .map(|(index, atom)| (graph.atoms[*atom].id.as_str(), index + 1))
        .collect();
    let mut principal_suffix_locants = principal_suffix_atoms
        .iter()
        .filter_map(|atom| {
            path.iter()
                .position(|node| node == atom)
                .map(|index| index + 1)
        })
        .collect::<Vec<_>>();
    principal_suffix_locants.sort_unstable();
    Ok(Candidate {
        principal_suffix_locants,
        substituents,
        locants_sorted,
        citation_locants,
        isotopic_units: p44_parent_isotopic_units(path, graph),
        stereogenic_units: super::stereo::p44_parent_stereogenic_units(
            &graph.source,
            &parent_locants,
        )
        .map_err(|_| ())?,
        prefix_stereodescriptor_key: p45_prefix_stereodescriptor_key(prefix_stereo),
        rendered_name,
    })
}

fn p45_branch_stereodescriptors(
    root: usize,
    parent: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Option<Vec<&'static str>> {
    let mut branch = HashSet::new();
    let mut stack = vec![root];
    while let Some(node) = stack.pop() {
        if parent.contains(&node) || !branch.insert(node) {
            continue;
        }
        stack.extend(
            graph.adjacency[node]
                .iter()
                .filter_map(|next| (!parent.contains(next)).then_some(*next)),
        );
    }
    let atom_ids = branch
        .iter()
        .map(|atom| graph.atoms[*atom].id.as_str())
        .collect();
    super::stereo::p45_prefix_stereodescriptors(&graph.source, &atom_ids).ok()
}

fn p45_prefix_stereodescriptor_key(
    mut prefixes: Vec<(String, String, usize, Vec<&'static str>)>,
) -> Vec<u8> {
    // P-45.6.3: arrange descriptors by the already established prefix
    // citation order, then compare R before S. E/Z belongs to the preceding
    // P-44.4 parent cascade or to P-46 selection inside a prefix.
    prefixes.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1.cmp(&right.1))
            .then_with(|| left.2.cmp(&right.2))
    });
    prefixes
        .into_iter()
        .flat_map(|(_, _, _, descriptors)| {
            descriptors
                .into_iter()
                .filter_map(|descriptor| match descriptor {
                    "R" | "r" => Some(0),
                    "S" | "s" => Some(1),
                    _ => None,
                })
        })
        .collect()
}

fn p44_parent_isotopic_units(path: &[usize], graph: &IndexedGraph) -> Vec<P444IsotopicUnit> {
    // P-44.4.1.11: distinguish isotope-modified atoms in the candidate
    // parent from isotope-modified substituent groups attached to it.
    let principal = path.iter().copied().collect::<HashSet<_>>();
    let mut units = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        if let Some(mass_number) = graph.atoms[node].isotope {
            units.push(P444IsotopicUnit {
                locant: super::fundamentals::Locant::Arabic(position + 1),
                atomic_number: graph.atoms[node].atomic_number,
                mass_number,
                modified_group: None,
            });
        }
        for &neighbor in &graph.adjacency[node] {
            if principal.contains(&neighbor) {
                continue;
            }
            let branch = branch_component(neighbor, node, &graph.adjacency);
            for branch_atom in branch {
                if let Some(mass_number) = graph.atoms[branch_atom].isotope {
                    units.push(P444IsotopicUnit {
                        locant: super::fundamentals::Locant::Arabic(position + 1),
                        atomic_number: graph.atoms[branch_atom].atomic_number,
                        mass_number,
                        modified_group: Some(neighbor + 1),
                    });
                }
            }
        }
    }
    units
}

fn alkyl_name(carbons: usize) -> Option<String> {
    Some(format!("{}yl", alkane_root(carbons)?))
}

fn render_name(parent_carbons: usize, groups: &[PrefixGroup]) -> Option<String> {
    let parent = alkane_parent_name(parent_carbons)?;
    if groups.is_empty() {
        return Some(parent);
    }
    Some(format!("{}{parent}", render_prefix_groups(groups)?))
}

pub(super) fn group_substituents(substituents: &[Substituent]) -> Vec<PrefixGroup> {
    let mut grouped = BTreeMap::<(String, String, bool), Vec<usize>>::new();
    for substituent in substituents {
        grouped
            .entry((
                substituent.alphabet_key.clone(),
                substituent.base_name.clone(),
                substituent.complex,
            ))
            .or_default()
            .push(substituent.locant);
    }
    let mut groups = grouped
        .into_iter()
        .map(|((alphabet_key, base_name, complex), mut locants)| {
            locants.sort_unstable();
            (
                alphabet_key,
                PrefixGroup {
                    use_square_brackets: false,
                    base_name,
                    complex,
                    locants,
                },
            )
        })
        .collect::<Vec<_>>();
    groups.sort_by(|(left_key, left), (right_key, right)| {
        // P-14.5/P-46.1.11-.13: nondetachable descriptors such as λ do
        // not create a different alphabetic prefix name. When the base
        // names tie, cite the higher bonding-number form first and then
        // use locants; this reproduces both printed phosphanyl examples
        // instead of depending on Unicode ordering.
        // P-14.5.1/.2/.4: compare complete own-group words while ignoring
        // attachment N locants; raw text order cannot rank substituted anilino.
        super::preferred::compare_iupac_alphanumerical_names(left_key, right_key)
            .then_with(|| {
                let lambda = |name: &str| {
                    name.strip_prefix('λ')
                        .and_then(|tail| tail.split_once('-'))
                        .and_then(|(number, _)| number.parse::<u8>().ok())
                        .unwrap_or(0)
                };
                lambda(&right.base_name).cmp(&lambda(&left.base_name))
            })
            .then_with(|| left.locants.cmp(&right.locants))
            .then_with(|| left.base_name.cmp(&right.base_name))
    });
    groups.into_iter().map(|(_, group)| group).collect()
}

pub(super) fn render_prefix_groups(groups: &[PrefixGroup]) -> Option<String> {
    let mut prefixes = Vec::new();
    for group in groups {
        let locants = group
            .locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let parent_hydride_prefix_uses_complex_multiplier = matches!(
            group.base_name.as_str(),
            "silyl" | "phosphanyl" | "sulfanyl"
        ) && group.locants.len() > 1;
        // P-16.3.4(c,d)/P-52.2.8: a SIMPLE multiplied prefix beginning
        // with a numerical term (including di) or dec uses the basic
        // multiplier and parentheses. An actually substituted component
        // still requires P-16.3.5(a) complex multiplication:
        // `1,2-di(tridecyl)benzene`, not the ambiguous `ditridecyl...`.
        let prefix_begins_with_numerical_term = group.locants.len() > 1
            && !group.complex
            && (group.base_name.starts_with("dec")
                || MULTIPLIERS
                    .iter()
                    .filter(|term| !term.is_empty())
                    .any(|term| group.base_name.starts_with(term)));
        let prefix = if prefix_begins_with_numerical_term {
            let multiplier = MULTIPLIERS.get(group.locants.len())?;
            format!("{locants}-{multiplier}({})", group.base_name)
        } else if group.complex || parent_hydride_prefix_uses_complex_multiplier {
            if group.locants.len() == 1 {
                // P-16.6/P-46.1.3: nested compound prefixes advance
                // through parentheses, square brackets and braces. The
                // branch renderer already preserves its inner enclosures;
                // choose the next outer pair from that structure.
                let enclosed = if group.use_square_brackets {
                    format!("[{}]", group.base_name)
                } else if group.base_name.starts_with('{') {
                    format!("({})", group.base_name)
                } else if group.base_name.starts_with('[') {
                    format!("{{{}}}", group.base_name)
                } else if group.base_name.starts_with('(') {
                    format!("[{}]", group.base_name)
                } else {
                    format!("({})", group.base_name)
                };
                format!("{locants}-{enclosed}")
            } else {
                let multiplier = COMPLEX_MULTIPLIERS.get(group.locants.len())?;
                if group.use_square_brackets {
                    format!("{locants}-{multiplier}[{}]", group.base_name)
                } else {
                    format!("{locants}-{multiplier}({})", group.base_name)
                }
            }
        } else {
            let multiplier = MULTIPLIERS.get(group.locants.len())?;
            format!("{locants}-{multiplier}{}", group.base_name)
        };
        prefixes.push(prefix);
    }
    Some(prefixes.join("-"))
}

fn build_unsaturated_candidate(
    path: &[usize],
    graph: &IndexedGraph,
) -> Option<UnsaturatedCandidate> {
    let parent: HashSet<usize> = path.iter().copied().collect();
    let mut substituents = Vec::new();
    let mut prefix_stereo = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if parent.contains(&neighbor) {
                continue;
            }
            let named = name_hydrocarbon_substituent(neighbor, node, graph)?;
            prefix_stereo.push((
                named.alphabet_key.clone(),
                named.rendered.clone(),
                position + 1,
                p45_branch_stereodescriptors(neighbor, &parent, graph)?,
            ));
            substituents.push(Substituent {
                locant: position + 1,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }

    let mut double_locants = Vec::new();
    let mut triple_locants = Vec::new();
    for (index, edge) in path.windows(2).enumerate() {
        match graph.bond_kind(edge[0], edge[1])? {
            BondKind::Single => {}
            BondKind::Double => double_locants.push(index + 1),
            BondKind::Triple => triple_locants.push(index + 1),
            _ => return None,
        }
    }
    let mut multiple_locants = double_locants.clone();
    multiple_locants.extend(&triple_locants);
    multiple_locants.sort_unstable();
    let mut substituent_locants: Vec<usize> = substituents.iter().map(|item| item.locant).collect();
    substituent_locants.sort_unstable();

    let groups = group_substituents(&substituents);
    let citation_locants = groups
        .iter()
        .flat_map(|group| group.locants.iter().copied())
        .collect();
    let parent_name = render_unsaturated_parent(
        path.len(),
        &double_locants,
        &triple_locants,
        groups.is_empty(),
    )?;
    let rendered_name = if groups.is_empty() {
        parent_name
    } else {
        format!("{}{parent_name}", render_prefix_groups(&groups)?)
    };
    let parent_locants = path
        .iter()
        .enumerate()
        .map(|(index, atom)| (graph.atoms[*atom].id.as_str(), index + 1))
        .collect();
    Some(UnsaturatedCandidate {
        substituents,
        multiple_locants,
        double_locants,
        substituent_locants,
        citation_locants,
        isotopic_units: p44_parent_isotopic_units(path, graph),
        stereogenic_units: super::stereo::p44_parent_stereogenic_units(
            &graph.source,
            &parent_locants,
        )
        .ok()?,
        prefix_stereodescriptor_key: p45_prefix_stereodescriptor_key(prefix_stereo),
        rendered_name,
    })
}

fn component_edges_are_single(component: &HashSet<usize>, graph: &IndexedGraph) -> bool {
    component.iter().all(|&left| {
        graph.adjacency[left].iter().all(|&right| {
            !component.contains(&right) || graph.bond_kind(left, right) == Some(BondKind::Single)
        })
    })
}

pub(super) fn name_hydrocarbon_substituent(
    attachment: usize,
    external_parent: usize,
    graph: &IndexedGraph,
) -> Option<SubstituentName> {
    let external_bond = graph.bond_kind(attachment, external_parent)?;
    let component = branch_component(attachment, external_parent, &graph.adjacency);
    let contains_isotope = component
        .iter()
        .any(|node| graph.atoms[*node].isotope.is_some());
    if external_bond == BondKind::Single
        && component_edges_are_single(&component, graph)
        && !contains_isotope
        && component
            .iter()
            .all(|node| graph.atoms[*node].atomic_number == 6)
    {
        return name_alkyl_substituent(attachment, external_parent, &graph.adjacency);
    }

    // P-46.1, PDF pp. 420-425: do not prefilter by length or
    // unsaturation. In method (2), heteroatom count precedes length, and
    // nonstandard bonding numbers also precede several locant criteria.
    // Every path containing the free-valence atom must therefore reach the
    // ordered P-46 comparator.
    let paths = p46_paths_containing(attachment, &component, graph);

    let mut candidates = Vec::new();
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            for method in [
                P46SubstituentMethod::AlkylMethod1,
                P46SubstituentMethod::AlkanylMethod2,
            ] {
                let free_site = [(
                    attachment,
                    match external_bond {
                        BondKind::Single => FreeValenceOrder::Single,
                        BondKind::Double => FreeValenceOrder::Double,
                        BondKind::Triple => FreeValenceOrder::Triple,
                        _ => continue,
                    },
                )];
                if let Some(candidate) = build_hydrocarbon_substituent_candidate(
                    &oriented, &free_site, method, &component, graph,
                ) {
                    candidates.push(candidate);
                }
            }
        }
    }
    candidates.sort_by(compare_hydrocarbon_substituent_candidates);
    if candidates.len() > 1
        && compare_hydrocarbon_substituent_candidates(&candidates[0], &candidates[1]).is_eq()
        && candidates[0].rendered_name != candidates[1].rendered_name
    {
        // P-46 contains no final raw-spelling fallback. An unresolved pair
        // must propagate as unsupported rather than depend on atom order.
        return None;
    }
    let winner = candidates.first()?;
    let simple_retained = matches!(
        winner.rendered_name.as_str(),
        "ethenyl" | "ethynyl" | "methylidene" | "ethylidene" | "methylidyne"
    );
    Some(SubstituentName {
        rendered: winner.rendered_name.clone(),
        alphabet_key: alphabetic_prefix_key(&winner.rendered_name),
        complex: !simple_retained,
    })
}

// P-29.2/P-46.1: source qualification compares the written chain and
// numbering against structural candidates within an admitted method. It
// never compares the input text with a preferred output or admits a graph.
pub(super) fn carbon_attachment_source_qualified(
    ast:&super::parser::EnglishHydrocarbonNameAst,attachment:usize,
) -> bool {
    let super::parser::EnglishHydrocarbonParentAst::Acyclic {carbons}=ast.parent else {return false;};
    let Ok(graph)=super::parser::graph_from_ast(ast) else {return false;};
    if graph.atoms.len()>20 || attachment==0 || attachment>carbons {return false;}
    let Ok(indexed)=IndexedGraph::from_chemical_graph(&graph) else {return false;};
    let Some(written)=(1..=carbons).map(|i|indexed.atoms.iter().position(|a|a.id==format!("a{i}"))).collect::<Option<Vec<_>>>() else {return false;};
    let site=written[attachment-1];
    if indexed.atoms[site].implicit_hydrogens==0 {return false;}
    let component=(0..indexed.atoms.len()).collect::<HashSet<_>>();
    let paths=p46_paths_containing(site,&component,&indexed);
    for method in [P46SubstituentMethod::AlkylMethod1,P46SubstituentMethod::AlkanylMethod2] {
        let sites=[(site,FreeValenceOrder::Single)];
        let Some(source)=build_hydrocarbon_substituent_candidate_for_source(&written,&sites,method,&component,&indexed,true) else {continue;};
        let beaten=paths.iter().any(|path| {
            [path.clone(),path.iter().rev().copied().collect()].into_iter().any(|p| {
                build_hydrocarbon_substituent_candidate_for_source(&p,&sites,method,&component,&indexed,true)
                    .is_some_and(|candidate|compare_hydrocarbon_substituent_candidates(&candidate,&source).is_lt())
            })
        });
        if !beaten {return true;}
    }
    false
}

fn build_hydrocarbon_substituent_candidate(
    path: &[usize],
    free_sites: &[(usize, FreeValenceOrder)],
    method: P46SubstituentMethod,
    component: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Option<HydrocarbonSubstituentCandidate> {
    build_hydrocarbon_substituent_candidate_for_source(path,free_sites,method,component,graph,false)
}

// P-29.2/P-57.1.1.1: General permits simple endpoint method2 even
// where preferred construction selects an alkyl-type prefix instead.
fn build_hydrocarbon_substituent_candidate_for_source(
    path:&[usize],free_sites:&[(usize,FreeValenceOrder)],method:P46SubstituentMethod,
    component:&HashSet<usize>,graph:&IndexedGraph,allow_general_endpoint:bool,
) -> Option<HydrocarbonSubstituentCandidate> {
    // P-15.4.3.1 joined to P-46: O, S, Se, Te, N and the halogens may
    // occur inside an acyclic skeletal-replacement chain but cannot be its
    // terminal skeletal atoms. Without this boundary a hydroxy group is
    // incorrectly swallowed into an `oxa...` principal chain.
    if !p46_terminal_chain_atom_is_allowed(graph.atoms[*path.first()?].atomic_number)
        || !p46_terminal_chain_atom_is_allowed(graph.atoms[*path.last()?].atomic_number)
    {
        return None;
    }
    let principal: HashSet<usize> = path.iter().copied().collect();
    let free_valences = free_sites
        .iter()
        .map(|(node, order)| {
            Some(FreeValence {
                locant: path.iter().position(|candidate| candidate == node)? + 1,
                order: *order,
            })
        })
        .collect::<Option<Vec<_>>>()?;
    let free_valence_locant = free_valences.first()?.locant;
    // P-46.0, PDF p. 420: method (1) starts from an alkyl group and
    // therefore has its suffix free valence at position 1. Method (2)
    // starts from an alkanyl group, admits `yl`/`ylidene`, and excludes
    // `ylidyne`. A compound method-(2) name may still end in `an-1-yl`;
    // the position-1 exclusion in the introduction applies to *simple*
    // alkanyl groups, as the printed heteroacyclic examples demonstrate.
    // This renderer constructs carbon-chain skeletal-replacement names;
    // method-(1) hetero-parent prefixes such as `disiloxanyl` belong to the
    // parent-hydride route and must not be fabricated as carbon alkyl names.
    if (method == P46SubstituentMethod::AlkylMethod1
        && free_valences.iter().any(|site| site.locant != 1))
        || (method == P46SubstituentMethod::AlkanylMethod2
            && free_valences
                .iter()
                .any(|site| site.order == FreeValenceOrder::Triple))
        || (method == P46SubstituentMethod::AlkylMethod1
            && path
                .iter()
                .any(|node| graph.atoms[*node].atomic_number != 6))
    {
        return None;
    }
    let mut substituents = Vec::new();
    let mut high_bonding_number_substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &graph.adjacency[node] {
            if principal.contains(&neighbor) || !component.contains(&neighbor) {
                continue;
            }
            let named = name_p46_attached_substituent(neighbor, node, graph)
                .or_else(|| name_p46_compositional_attached_substituent(neighbor, node, graph))
                .or_else(|| name_hydrocarbon_substituent(neighbor, node, graph))?;
            // P-46.1.11-.12, PDF p. 423: the comparison concerns the
            // bonding number of the atom of each substituent that is
            // directly attached to the candidate principal chain.  Derive
            // it from the actual graph; the chain locant, not an internal
            // substituent locant, is the locant compared by P-46.
            high_bonding_number_substituents.push(P46NonstandardBondingAtom {
                locant: position + 1,
                bonding_number: p46_graph_bonding_number(neighbor, graph)?,
            });
            substituents.push(Substituent {
                locant: position + 1,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }

    let mut double_locants = Vec::new();
    let mut triple_locants = Vec::new();
    for (index, edge) in path.windows(2).enumerate() {
        match graph.bond_kind(edge[0], edge[1])? {
            BondKind::Single => {}
            BondKind::Double => double_locants.push(index + 1),
            BondKind::Triple => triple_locants.push(index + 1),
            _ => return None,
        }
    }
    let mut multiple_locants = double_locants.clone();
    multiple_locants.extend(&triple_locants);
    multiple_locants.sort_unstable();
    let groups = group_substituents(&substituents);
    let compound = free_valences.len() > 1
        || !substituents.is_empty()
        || path
            .iter()
            .any(|node| graph.atoms[*node].atomic_number != 6);
    if method == P46SubstituentMethod::AlkanylMethod2 && free_valence_locant == 1 && !compound && !allow_general_endpoint {
        return None;
    }
    let mut hydrocarbon_stem =
        render_p46_free_valence_stem(path.len(), &double_locants, &triple_locants, &free_valences)?;
    let heteroatoms = path
        .iter()
        .enumerate()
        .filter_map(|(index, node)| {
            (graph.atoms[*node].atomic_number != 6).then_some(P46Heteroatom {
                locant: index + 1,
                atomic_number: graph.atoms[*node].atomic_number,
            })
        })
        .collect::<Vec<_>>();
    let path_atomic_numbers = path
        .iter()
        .map(|node| graph.atoms[*node].atomic_number)
        .collect::<Vec<_>>();
    if method == P46SubstituentMethod::AlkanylMethod2
        && !heteroatoms.is_empty()
        && !p51_4_1_acyclic_skeletal_replacement_criteria_met(
            P5141AcyclicSkeletalReplacementProfile {
                // P-46.0/P-51.4.1: a heterogeneous method-(2) path is a
                // skeletal-replacement construction.  It is not available
                // merely because a heteroatom can be placed on a graph
                // path; the four-heterounit PIN threshold must first be met.
                // This is why the printed P-46.1.11 phosphorus examples
                // retain phosphanyl prefixes rather than becoming one- or
                // two-phospha chains.
                // P-51.4.1.1, PDF pp. 434-435: eligibility is based on named
                // heterounits, not on the raw number of heteroatoms.  For
                // example -S-S- and -SiH2-O-SiH2- are each one unit.
                heterounits: p51_4_1_heterounit_count_for_chain(&path_atomic_numbers)?,
                unbranched_chain: true,
                contains_carbon: path
                    .iter()
                    .any(|node| graph.atoms[*node].atomic_number == 6),
                heteroatoms_part_of_principal_group: false,
                suffix_group_count_preserved: true,
                terminal_atomic_numbers: [
                    graph.atoms[*path.first()?].atomic_number,
                    graph.atoms[*path.last()?].atomic_number,
                ],
            },
        )
    {
        return None;
    }
    // P-46.1.5/.10, PDF pp. 422-423: λ bonding numbers are properties of
    // the actual skeletal atoms on the proposed chain.  They participate in
    // selection before substituent count and are also retained in the
    // rendered skeletal-replacement prefix.
    let nonstandard_bonding_atoms = path
        .iter()
        .enumerate()
        .filter_map(|(index, node)| {
            let atom = &graph.atoms[*node];
            let bonding_number = p46_graph_bonding_number(*node, graph)?;
            (bonding_number != p46_standard_bonding_number(atom.atomic_number)?).then_some(
                P46NonstandardBondingAtom {
                    locant: index + 1,
                    bonding_number,
                },
            )
        })
        .collect::<Vec<_>>();
    // P-46.1.1/.3 examples on PDF p. 421 include compound method-(2)
    // substituents such as `...decan-1-yl`. A heterogeneous principal path
    // therefore retains the explicit locant 1 instead of collapsing to the
    // simple method-(1) `...decyl` morphology.
    if method == P46SubstituentMethod::AlkanylMethod2
        && !heteroatoms.is_empty()
        && free_valence_locant == 1
        && double_locants.is_empty()
        && triple_locants.is_empty()
        && free_valences.len() == 1
    {
        hydrocarbon_stem = format!(
            "{}an-1-{}",
            alkane_root(path.len())?,
            p46_free_valence_suffix(free_valences[0].order)
        );
    }
    let replacement_prefixes =
        render_p46_replacement_prefixes(&heteroatoms, &nonstandard_bonding_atoms)?;
    let isotopic_units = p46_substituent_isotopic_units(path, component, graph);
    let mut chain_isotope_counts = BTreeMap::<(usize, u8, u16), usize>::new();
    for unit in isotopic_units
        .iter()
        .filter(|unit| unit.modified_substituent_group.is_none())
    {
        *chain_isotope_counts
            .entry((unit.locant, unit.atomic_number, unit.mass_number))
            .or_default() += 1;
    }
    let chain_isotope_descriptors = chain_isotope_counts
        .into_iter()
        .map(|((locant, atomic_number, mass_number), count)| {
            let symbol = p46_atomic_symbol(atomic_number)?;
            // P-8.2/P-46.2, PDF p. 425: repeated labeled atoms at one
            // cited position are one nuclide descriptor whose count follows
            // the element symbol (`[4-2H2]`), not duplicated bracket groups.
            Some(format!(
                "[{locant}-{mass_number}{symbol}{}]",
                (count > 1).then_some(count.to_string()).unwrap_or_default()
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    // P-46.2.1-.2, PDF p. 425: isotopic modification participates in
    // principal-chain choice and remains visible in the selected prefix.
    // A skeletal atom descriptor is cited immediately before the affected
    // substituent parent name.
    let isotope_selection_only = graph
        .source
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P8_BASE_SELECTION_ASSUMPTION);
    let visible_chain_isotopes = if isotope_selection_only {
        String::new()
    } else {
        chain_isotope_descriptors.concat()
    };
    let stem = format!("{visible_chain_isotopes}{replacement_prefixes}{hydrocarbon_stem}");
    let mut rendered_name = if groups.is_empty() {
        stem
    } else {
        let detachable_prefixes = render_prefix_groups(&groups)?;
        // P-46.1.1/.3, PDF p. 421: an ordinary detachable prefix is
        // joined directly to a parent stem (`4-methylhexan-2-yl`), but a
        // following locanted skeletal-replacement prefix starts a new
        // hyphen-delimited unit (`7-propyl-2,4,6,8-tetrasila...`).
        if replacement_prefixes.is_empty() {
            format!("{detachable_prefixes}{stem}")
        } else {
            format!("{detachable_prefixes}-{stem}")
        }
    };
    let chain_locants = path
        .iter()
        .enumerate()
        .map(|(index, node)| (graph.atoms[*node].id.as_str(), index + 1))
        .collect::<HashMap<_, _>>();
    let stereodescriptors = p46_chain_stereodescriptors(&graph.source, &chain_locants).ok()?;
    let z_double_bonds = stereodescriptors
        .iter()
        .filter(|(_, descriptor)| *descriptor == "Z")
        .count();
    let r_chirality_centers = stereodescriptors
        .iter()
        .filter(|(_, descriptor)| *descriptor == "R")
        .count();
    let stereo_selection_only = graph
        .source
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P9_BASE_SELECTION_ASSUMPTION);
    if !stereodescriptors.is_empty() && !stereo_selection_only {
        rendered_name = format!(
            "({}){rendered_name}",
            stereodescriptors
                .iter()
                .map(|(locant, descriptor)| format!("{locant}{descriptor}"))
                .collect::<Vec<_>>()
                .join(",")
        );
    }
    Some(HydrocarbonSubstituentCandidate {
        principal_nodes: {
            let mut nodes = path.to_vec();
            nodes.sort_unstable();
            nodes
        },
        method,
        skeletal_atoms: path.len(),
        heteroatoms,
        nonstandard_bonding_atoms,
        high_bonding_number_substituents,
        free_valences,
        substituents,
        multiple_locants,
        double_locants,
        isotopic_units,
        z_double_bonds,
        r_chirality_centers,
        rendered_name,
    })
}

fn p46_terminal_chain_atom_is_allowed(atomic_number: u8) -> bool {
    matches!(
        atomic_number,
        5 | 6 | 13 | 14 | 15 | 31 | 32 | 33 | 49 | 50 | 51 | 81 | 82 | 83
    )
}

fn name_p46_attached_substituent(
    attachment: usize,
    chain_atom: usize,
    graph: &IndexedGraph,
) -> Option<SubstituentName> {
    let branch = branch_component(attachment, chain_atom, &graph.adjacency)
        .into_iter()
        // Temporary external atoms are used only to account for the bond
        // order of each free valence during principal-chain comparison.
        // A free valence retained inside this attached compound prefix is
        // rendered as `ylo`; its temporary carbon is not a methyl branch.
        .filter(|index| {
            !graph.source.atoms[*index]
                .id
                .starts_with("p46-external-parent-")
        })
        .collect::<HashSet<_>>();
    if branch.len() != 1 || graph.bond_kind(attachment, chain_atom)? != BondKind::Single {
        return None;
    }
    let atom = &graph.atoms[attachment];
    let bonding_number = p46_graph_bonding_number(attachment, graph)?;
    let standard = p46_standard_bonding_number(atom.atomic_number)?;
    let lambda = (bonding_number != standard).then(|| format!("λ{bonding_number}-"));
    let complex = lambda.is_some();
    // P-46.1.11-.13, PDF pp. 423-425, repeatedly compare hydroxy,
    // halogen, phosphanyl and hydrocarbyl prefixes attached to candidate
    // chains. These are detachable prefixes, not one-atom skeletal chains.
    let base = match (atom.atomic_number, atom.implicit_hydrogens) {
        (8, 1) => "hydroxy".to_owned(),
        (9, 0) => "fluoro".to_owned(),
        (17, 0) => "chloro".to_owned(),
        (35, 0) => "bromo".to_owned(),
        (53, 0) => "iodo".to_owned(),
        (14, 3) => "silyl".to_owned(),
        (15, 2 | 4) => format!("{}phosphanyl", lambda.unwrap_or_default()),
        (16, 1 | 3 | 5) => format!("{}sulfanyl", lambda.unwrap_or_default()),
        _ => return None,
    };
    let alphabet_key = alphabetic_prefix_key(&base);
    let rendered = if let Some(mass_number) = atom.isotope {
        format!(
            "({mass_number}{}){base}",
            p46_atomic_symbol(atom.atomic_number)?
        )
    } else {
        base
    };
    Some(SubstituentName {
        alphabet_key,
        rendered,
        // P-16.5/P-46.1.11: a λ descriptor makes the hydride-derived
        // prefix complex; it is enclosed and uses bis/tris on repetition.
        complex,
    })
}

fn name_p46_compositional_attached_substituent(
    attachment: usize,
    chain_atom: usize,
    graph: &IndexedGraph,
) -> Option<SubstituentName> {
    if graph.bond_kind(attachment, chain_atom)? != BondKind::Single {
        return None;
    }
    let branch = branch_component(attachment, chain_atom, &graph.adjacency)
        .into_iter()
        // Temporary external atoms account for retained free valences in
        // the selector; they are not skeletal atoms of this branch.
        .filter(|index| {
            !graph.source.atoms[*index]
                .id
                .starts_with("p46-external-parent-")
        })
        .collect::<HashSet<_>>();
    if branch.len() < 2 {
        return None;
    }
    let included_ids = branch
        .iter()
        .map(|index| graph.source.atoms[*index].id.as_str())
        .collect::<HashSet<_>>();
    let mut atoms = branch
        .iter()
        .copied()
        .map(|index| {
            let mut atom = graph.source.atoms[index].clone();
            if let Some((_, order)) = graph.source.assumptions.iter().find_map(|assumption| {
                if assumption.code != "iupac-p46-retained-free-valence" {
                    return None;
                }
                let (id, order) = assumption.detail.as_deref()?.split_once('|')?;
                (id == atom.id).then_some((id, order))
            }) {
                atom.radical = match order {
                    "single" => RadicalState::Doublet,
                    "double" | "triple" => RadicalState::Triplet,
                    _ => return None,
                };
            }
            if index == attachment {
                // P-46.1.8: cutting the bond to the principal chain adds
                // the primary suffix valence. If this atom already retains
                // a ylo free valence, the fragment center becomes divalent
                // (Triplet encoding) rather than being rejected.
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
        .source
        .bonds
        .iter()
        .filter(|bond| {
            included_ids.contains(bond.atoms[0].as_str())
                && included_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    let fragment = ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![crate::graph::ComponentV1 {
            id: "p46-compositional-attached".into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: vec![crate::graph::GraphAssumptionV1 {
            code: "iupac-p46-attachment-free-valence".into(),
            detail: Some(graph.source.atoms[attachment].id.clone()),
        }],
    };
    let (rendered, depth) =
        super::p29_acyclic_prefixes::name_p46_compositional_branch_graph(&fragment)?;
    Some(SubstituentName {
        alphabet_key: alphabetic_prefix_key(&rendered),
        rendered,
        complex: depth > 0,
    })
}

fn p46_standard_bonding_number(atomic_number: u8) -> Option<u8> {
    // P-14.1.2/Table 1.3 supplies the standard bonding number used by the
    // λ test in P-46.1.5 and P-46.1.10.
    match atomic_number {
        5 | 13 | 31 | 49 | 81 => Some(3),
        6 | 14 | 32 | 50 | 82 => Some(4),
        7 | 15 | 33 | 51 | 83 => Some(3),
        8 | 16 | 34 | 52 | 84 => Some(2),
        9 | 17 | 35 | 53 | 85 => Some(1),
        _ => None,
    }
}

fn p46_atomic_symbol(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        1 => Some("H"),
        5 => Some("B"),
        6 => Some("C"),
        7 => Some("N"),
        8 => Some("O"),
        9 => Some("F"),
        13 => Some("Al"),
        14 => Some("Si"),
        15 => Some("P"),
        16 => Some("S"),
        17 => Some("Cl"),
        31 => Some("Ga"),
        32 => Some("Ge"),
        33 => Some("As"),
        34 => Some("Se"),
        35 => Some("Br"),
        49 => Some("In"),
        50 => Some("Sn"),
        51 => Some("Sb"),
        52 => Some("Te"),
        53 => Some("I"),
        81 => Some("Tl"),
        82 => Some("Pb"),
        83 => Some("Bi"),
        _ => None,
    }
}

fn p46_graph_bonding_number(node: usize, graph: &IndexedGraph) -> Option<u8> {
    // P-14.1.1: bonding number is the sum of bond equivalents to skeletal
    // neighbours and attached hydrogens.  Aromatic and dative bonds cannot
    // be silently coerced in this acyclic P-46 route.
    graph.adjacency[node]
        .iter()
        .try_fold(graph.atoms[node].implicit_hydrogens, |sum, neighbor| {
            let order = match graph.bond_kind(node, *neighbor)? {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                BondKind::Quadruple => 4,
                BondKind::Aromatic | BondKind::Dative => return None,
            };
            sum.checked_add(order)
        })
}

fn p46_substituent_isotopic_units(
    path: &[usize],
    component: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Vec<P46IsotopicUnit> {
    // P-46.2.1-.2: atoms on the principal substituent chain and atoms in
    // attached modified groups participate at different stages.
    let principal = path.iter().copied().collect::<HashSet<_>>();
    let mut units = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        if let Some(mass_number) = graph.atoms[node].isotope {
            units.push(P46IsotopicUnit {
                locant: position + 1,
                atomic_number: graph.atoms[node].atomic_number,
                mass_number,
                modified_substituent_group: None,
            });
        }
        for &neighbor in &graph.adjacency[node] {
            if principal.contains(&neighbor) || !component.contains(&neighbor) {
                continue;
            }
            let branch = branch_component(neighbor, node, &graph.adjacency);
            for branch_atom in branch {
                if let Some(mass_number) = graph.atoms[branch_atom].isotope {
                    units.push(P46IsotopicUnit {
                        locant: position + 1,
                        atomic_number: graph.atoms[branch_atom].atomic_number,
                        mass_number,
                        modified_substituent_group: Some(neighbor + 1),
                    });
                }
            }
        }
    }
    // P-46.2 examples use square-bracket isotope-label descriptors. P-8
    // stores those labels as graph assumptions rather than changing the
    // natural-isotope atom field; map their source locants onto each
    // candidate chain so they still participate in P-46 selection.
    for assumption in &graph.source.assumptions {
        if !matches!(
            assumption.code.as_str(),
            "iupac-p8-isotope-label" | "iupac-p8-isotope-hydrogen"
        ) {
            continue;
        }
        let Some(detail) = assumption.detail.as_deref() else {
            continue;
        };
        let Some((source_locant, atomic_number, mass_number, count)) =
            parse_p46_isotope_assumption(detail)
        else {
            continue;
        };
        let atom_id = format!("a{source_locant}");
        let Some((position, _)) = path
            .iter()
            .enumerate()
            .find(|(_, node)| graph.atoms[**node].id == atom_id)
        else {
            continue;
        };
        for _ in 0..count {
            units.push(P46IsotopicUnit {
                locant: position + 1,
                atomic_number,
                mass_number,
                modified_substituent_group: None,
            });
        }
    }
    units
}

fn parse_p46_isotope_assumption(detail: &str) -> Option<(usize, u8, u16, usize)> {
    let (locant, nuclide) = detail.split_once('-')?;
    let locant = locant.parse::<usize>().ok()?;
    let mass_end = nuclide
        .char_indices()
        .take_while(|(_, character)| character.is_ascii_digit())
        .map(|(index, character)| index + character.len_utf8())
        .last()?;
    let mass_number = nuclide[..mass_end].parse::<u16>().ok()?;
    let symbol_end = nuclide[mass_end..]
        .char_indices()
        .take_while(|(_, character)| character.is_ascii_alphabetic())
        .map(|(index, character)| mass_end + index + character.len_utf8())
        .last()?;
    let atomic_number = match &nuclide[mass_end..symbol_end] {
        "H" => 1,
        "B" => 5,
        "C" => 6,
        "N" => 7,
        "O" => 8,
        "S" => 16,
        "Cl" => 17,
        "Br" => 35,
        "I" => 53,
        _ => return None,
    };
    let count = if symbol_end == nuclide.len() {
        1
    } else {
        nuclide[symbol_end..].parse::<usize>().ok()?
    };
    Some((locant, atomic_number, mass_number, count))
}

fn render_p46_replacement_prefixes(
    heteroatoms: &[P46Heteroatom],
    nonstandard_bonding_atoms: &[P46NonstandardBondingAtom],
) -> Option<String> {
    // P-46.1.1/.3/.6/.7 joined to the skeletal-replacement vocabulary of
    // P-21/P-22: a principal substituent path is a skeletal path, not
    // necessarily an all-carbon path. Replacement prefixes are cited in the
    // same senior-heteroatom order used by the P-46 selector.
    if heteroatoms.is_empty() {
        return Some(String::new());
    }
    let replacement_prefix = |atomic_number| match atomic_number {
        8 => Some("oxa"),
        16 => Some("thia"),
        34 => Some("selena"),
        52 => Some("tellura"),
        7 => Some("aza"),
        15 => Some("phospha"),
        33 => Some("arsa"),
        51 => Some("stiba"),
        83 => Some("bisma"),
        14 => Some("sila"),
        32 => Some("germa"),
        50 => Some("stanna"),
        82 => Some("plumba"),
        5 => Some("bora"),
        13 => Some("aluma"),
        31 => Some("galla"),
        49 => Some("inda"),
        81 => Some("thalla"),
        _ => None,
    };
    let mut by_element = BTreeMap::<usize, (u8, Vec<usize>)>::new();
    for heteroatom in heteroatoms {
        let rank = super::preferred::p46_heteroatom_rank(heteroatom.atomic_number)?;
        by_element
            .entry(rank)
            .or_insert_with(|| (heteroatom.atomic_number, Vec::new()))
            .1
            .push(heteroatom.locant);
    }
    let mut groups = Vec::new();
    for (_, (atomic_number, mut locants)) in by_element {
        locants.sort_unstable();
        let prefix = replacement_prefix(atomic_number)?;
        let multiplied = match locants.len() {
            1 => prefix.to_owned(),
            count if count < MULTIPLIERS.len() => format!("{}{prefix}", MULTIPLIERS[count]),
            _ => return None,
        };
        groups.push(format!(
            "{}-{multiplied}",
            locants
                .iter()
                .map(|locant| {
                    // P-15.4.1.2/P-46.1.5: λ follows its locant
                    // immediately, before the hyphen and replacement
                    // prefix. Standard sites in the same multiplied group
                    // retain an undecorated locant.
                    nonstandard_bonding_atoms
                        .iter()
                        .find(|site| site.locant == *locant)
                        .map_or_else(
                            || locant.to_string(),
                            |site| format!("{locant}λ{}", site.bonding_number),
                        )
                })
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    Some(groups.join("-"))
}

fn p46_free_valence_suffix(order: FreeValenceOrder) -> &'static str {
    match order {
        FreeValenceOrder::Single => "yl",
        FreeValenceOrder::Double => "ylidene",
        FreeValenceOrder::Triple => "ylidyne",
    }
}

fn render_p46_free_valence_stem(
    skeletal_atoms: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    free_valences: &[FreeValence],
) -> Option<String> {
    if free_valences.len() == 1 {
        return render_unsaturated_substituent_stem(
            skeletal_atoms,
            double_locants,
            triple_locants,
            free_valences[0].locant,
            p46_free_valence_suffix(free_valences[0].order),
        );
    }
    if free_valences.is_empty() || !double_locants.is_empty() || !triple_locants.is_empty() {
        return None;
    }

    // P-46.1.8, PDF pp. 422-423: compare yl, ylidene and ylidyne locants
    // in that order and preserve every free-valence site in the selected
    // compound prefix. Equal suffix kinds use the ordinary multiplicative
    // ending (`diyl`, `diylidene`, ...); mixed kinds are cited successively.
    let mut groups = Vec::new();
    for order in [
        FreeValenceOrder::Single,
        FreeValenceOrder::Double,
        FreeValenceOrder::Triple,
    ] {
        let mut locants = free_valences
            .iter()
            .filter_map(|site| (site.order == order).then_some(site.locant))
            .collect::<Vec<_>>();
        if locants.is_empty() {
            continue;
        }
        locants.sort_unstable();
        let suffix = p46_free_valence_suffix(order);
        let ending = if locants.len() == 1 {
            suffix.to_owned()
        } else {
            format!("{}{suffix}", MULTIPLIERS.get(locants.len())?)
        };
        groups.push(format!(
            "{}-{ending}",
            locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    let root = alkane_root(skeletal_atoms)?;
    if groups.len() == 1 {
        Some(format!("{root}ane-{}", groups[0]))
    } else {
        Some(format!("{root}an-{}", groups.join("-")))
    }
}

pub(super) fn render_unsaturated_substituent_stem(
    carbons: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    free_valence_locant: usize,
    suffix: &str,
) -> Option<String> {
    // P-32.1.1: unsaturated acyclic substituent prefixes cite the free-valence locant, including
    // locant 1, and free-valence locants are senior to double-/triple-bond locants when choosing
    // the preferred prefix form. P-32.3 keeps vinyl/allyl/isopropenyl/styryl as retained names with
    // restricted preferred-name use; this renderer emits the systematic preferred alternatives.
    if double_locants.is_empty() && triple_locants.is_empty() {
        return match (carbons, free_valence_locant, suffix) {
            (_, 1, "yl") => alkyl_name(carbons),
            (1, 1, "ylidene") => Some("methylidene".into()),
            (2, 1, "ylidene") => Some("ethylidene".into()),
            (1, 1, "ylidyne") => Some("methylidyne".into()),
            _ => Some(format!(
                "{}an-{free_valence_locant}-{suffix}",
                alkane_root(carbons)?
            )),
        };
    }
    if suffix == "yl" && free_valence_locant == 1 {
        match (carbons, double_locants, triple_locants) {
            (2, [1], []) => return Some("ethenyl".into()),
            (2, [], [1]) => return Some("ethynyl".into()),
            _ => {}
        }
    }

    let root = alkane_root(carbons)?;
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(double_locants, "ene", true)?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(triple_locants, "yne", true)?);
    }
    name.push_str(&format!("-{free_valence_locant}-{suffix}"));
    Some(name)
}

fn compare_hydrocarbon_substituent_candidates(
    left: &HydrocarbonSubstituentCandidate,
    right: &HydrocarbonSubstituentCandidate,
) -> Ordering {
    let profile = |candidate: &HydrocarbonSubstituentCandidate| {
        P46PrincipalSubstituentChainProfile {
            name: candidate.rendered_name.clone(),
            // P-46.0: a terminal free valence uses method (1), whereas a
            // nonterminal `alkan-n-yl`/unsaturated analogue is method (2).
            // Treating every candidate as method (1) incorrectly disabled
            // the method-(2)-only heteroatom and locant criteria.
            method: candidate.method,
            skeletal_atoms: candidate.skeletal_atoms,
            heteroatoms: candidate.heteroatoms.clone(),
            multiple_bonds: candidate.multiple_locants.len(),
            double_bonds: candidate.double_locants.len(),
            multiple_bond_locants: candidate.multiple_locants.clone(),
            double_bond_locants: candidate.double_locants.clone(),
            free_valences: candidate.free_valences.clone(),
            nonstandard_bonding_atoms: candidate.nonstandard_bonding_atoms.clone(),
            substituents: candidate
                .substituents
                .iter()
                .map(|substituent| SubstituentLocant {
                    name: substituent.base_name.clone(),
                    locant: substituent.locant,
                })
                .collect(),
            high_bonding_number_substituents: candidate.high_bonding_number_substituents.clone(),
            isotopic_units: candidate.isotopic_units.clone(),
            z_double_bonds: candidate.z_double_bonds,
            r_chirality_centers: candidate.r_chirality_centers,
        }
    };
    let left_profile = profile(left);
    let right_profile = profile(right);
    if left.method == right.method && left.principal_nodes == right.principal_nodes {
        // P-46.1 chooses the *set of atoms* in the principal chain. The
        // two orientations of that same chain are numberings, not two
        // competing chains, and therefore follow P-14.4. In particular,
        // P-46.1.7's senior-heteroatom criterion must not be reapplied to
        // reverse one already selected chain after the combined
        // heteroatom-locant set ties.
        let sorted = |mut values: Vec<usize>| {
            values.sort_unstable();
            values
        };
        let hetero_locants = |candidate: &HydrocarbonSubstituentCandidate| {
            sorted(
                candidate
                    .heteroatoms
                    .iter()
                    .map(|atom| atom.locant)
                    .collect(),
            )
        };
        let free_locants = |candidate: &HydrocarbonSubstituentCandidate,
                            order: FreeValenceOrder| {
            sorted(
                candidate
                    .free_valences
                    .iter()
                    .filter_map(|site| (site.order == order).then_some(site.locant))
                    .collect(),
            )
        };
        let substituent_locants = |candidate: &HydrocarbonSubstituentCandidate| {
            sorted(
                candidate
                    .substituents
                    .iter()
                    .map(|substituent| substituent.locant)
                    .collect(),
            )
        };
        let alphabetized_substituents = |candidate: &HydrocarbonSubstituentCandidate| {
            let mut values = candidate
                .substituents
                .iter()
                .map(|substituent| (substituent.alphabet_key.clone(), substituent.locant))
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        };
        let highest_bonding_substituents = |candidate: &HydrocarbonSubstituentCandidate| {
            let highest = candidate
                .high_bonding_number_substituents
                .iter()
                .map(|site| site.bonding_number)
                .max();
            sorted(
                candidate
                    .high_bonding_number_substituents
                    .iter()
                    .filter_map(|site| {
                        (Some(site.bonding_number) == highest).then_some(site.locant)
                    })
                    .collect(),
            )
        };
        let nonstandard = |candidate: &HydrocarbonSubstituentCandidate| {
            let mut values = candidate
                .nonstandard_bonding_atoms
                .iter()
                .map(|site| (site.locant, std::cmp::Reverse(site.bonding_number)))
                .collect::<Vec<_>>();
            values.sort_unstable();
            values
        };
        let mut ordering = hetero_locants(left).cmp(&hetero_locants(right));
        for order in [
            FreeValenceOrder::Single,
            FreeValenceOrder::Double,
            FreeValenceOrder::Triple,
        ] {
            ordering =
                ordering.then_with(|| free_locants(left, order).cmp(&free_locants(right, order)));
        }
        ordering = ordering
            .then_with(|| left.multiple_locants.cmp(&right.multiple_locants))
            .then_with(|| left.double_locants.cmp(&right.double_locants))
            .then_with(|| substituent_locants(left).cmp(&substituent_locants(right)))
            .then_with(|| alphabetized_substituents(left).cmp(&alphabetized_substituents(right)))
            .then_with(|| {
                highest_bonding_substituents(left).cmp(&highest_bonding_substituents(right))
            })
            .then_with(|| nonstandard(left).cmp(&nonstandard(right)))
            .then_with(|| {
                compare_p46_principal_chain_profiles(
                    &left_profile,
                    &right_profile,
                    super::preferred::P46PrincipalChainCriterion::LowestIsotopicallyModifiedLocants,
                )
            });
        return ordering;
    }
    for criterion in P46_PRINCIPAL_CHAIN_CRITERIA {
        let ordering = if *criterion
            == super::preferred::P46PrincipalChainCriterion::GreaterNonstandardBondingAtomsThenHigherBondingNumber
        {
            // P-46.1.5's first comparison is the number of nonstandard
            // skeletal atoms. The "same skeletal atom" higher-λ clause
            // must not aggregate λ values belonging to different candidate
            // paths: the first P-46.1.10 printed example deliberately lets
            // locants 2,7 outrank the alternative 2,10 even though that
            // alternative contains a different λ6 sulfur. Higher λ is
            // compared later at a common locant (P-46.1.10).
            right
                .nonstandard_bonding_atoms
                .len()
                .cmp(&left.nonstandard_bonding_atoms.len())
        } else {
            compare_p46_principal_chain_profiles(&left_profile, &right_profile, *criterion)
        };
        if !ordering.is_eq() {
            return ordering;
        }
    }
    // P-46.1.13 is already represented in the profile's alphabetized
    // substituent locants. If every P-46 criterion ties, no raw spelling
    // comparison is authorized.
    Ordering::Equal
}

fn render_unsaturated_parent(
    carbons: usize,
    double_locants: &[usize],
    triple_locants: &[usize],
    unsubstituted: bool,
) -> Option<String> {
    // P-31.1.1/P-31.1.2: unsaturation in otherwise saturated acyclic parent hydrides is rendered
    // by changing `ane` to `ene`/`yne`; the lower multiple-bond locants are cited, `ene` precedes
    // `yne`, and retained/unsubstitutable parent names are handled only for the exact supported
    // unsubstituted parents below.
    if double_locants.is_empty() && triple_locants.is_empty() {
        return alkane_parent_name(carbons);
    }
    if unsubstituted {
        match (carbons, double_locants, triple_locants) {
            (2, [1], []) => return Some("ethene".into()),
            // P-31.1.2.1: acetylene is retained as the PIN for HC#CH, but substitution or
            // carbon-chain extension must use systematic `ethyn-`/`ethyne` forms in those routes.
            (2, [], [1]) => return Some("acetylene".into()),
            (3, [1], []) => return Some("propene".into()),
            (3, [], [1]) => return Some("propyne".into()),
            // P-31.1.2.1: `allene` is retained only for general
            // nomenclature. Its PIN is the fully locanted systematic
            // `propa-1,2-diene`, so this case deliberately falls through to
            // the ordinary multiplied-unsaturation renderer below.
            _ => {}
        }
    }

    let root = alkane_root(carbons)?;
    let multiplied = double_locants.len() > 1 || triple_locants.len() > 1;
    let mut name = format!("{root}{}", if multiplied { "a-" } else { "-" });
    if !double_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(
            double_locants,
            "ene",
            !triple_locants.is_empty(),
        )?);
    }
    if !double_locants.is_empty() && !triple_locants.is_empty() {
        name.push('-');
    }
    if !triple_locants.is_empty() {
        name.push_str(&render_unsaturation_ending(triple_locants, "yne", false)?);
    }
    Some(name)
}

fn render_unsaturation_ending(
    locants: &[usize],
    ending: &str,
    followed_by_vowel: bool,
) -> Option<String> {
    // P-31.1.1.1-.2: cite lower bond locants, add the multiplicative ending
    // for repeated bonds, retain its final `a`, and elide the final `e` of
    // `ene` only when the following `yne` begins with a vowel.
    let locants_text = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let mut ending_text = if locants.len() == 1 {
        ending.to_owned()
    } else {
        format!("{}{ending}", MULTIPLIERS.get(locants.len())?)
    };
    if followed_by_vowel && ending_text.ends_with('e') {
        ending_text.pop();
    }
    Some(format!("{locants_text}-{ending_text}"))
}

fn compare_unsaturated_candidates(
    left: &UnsaturatedCandidate,
    right: &UnsaturatedCandidate,
) -> Ordering {
    // P-31.1.1.1: minimize all multiple-bond locants as one set before the
    // double-bond locants; only later criteria may compare substituents.
    left.multiple_locants
        .cmp(&right.multiple_locants)
        .then_with(|| left.double_locants.cmp(&right.double_locants))
        .then_with(|| {
            // P-44.4.1.11 follows the hydrogenation-change locants and
            // precedes all P-45 detachable-prefix comparisons.
            compare_p44_4_1_11_isotopic_units(&left.isotopic_units, &right.isotopic_units)
        })
        .then_with(|| {
            // P-44.4.1.12 is the last parent criterion and therefore
            // precedes every P-45 detachable-prefix comparison.
            compare_p44_4_1_12_stereogenic_units(&left.stereogenic_units, &right.stereogenic_units)
        })
        .then_with(|| right.substituents.len().cmp(&left.substituents.len()))
        .then_with(|| left.substituent_locants.cmp(&right.substituent_locants))
        .then_with(|| left.citation_locants.cmp(&right.citation_locants))
        .then_with(|| {
            // P-45.5 compares alphanumerical content, not raw Unicode or
            // punctuation spelling.
            compare_iupac_alphanumerical_names(&left.rendered_name, &right.rendered_name)
        })
        .then_with(|| {
            left.prefix_stereodescriptor_key
                .cmp(&right.prefix_stereodescriptor_key)
        })
}

fn name_alkyl_substituent(
    attachment: usize,
    external_parent: usize,
    adjacency: &[Vec<usize>],
) -> Option<SubstituentName> {
    let component = branch_component(attachment, external_parent, adjacency);
    let paths = paths_containing(attachment, &component, adjacency);
    let max_length = paths.iter().map(Vec::len).max()?;
    let mut candidates = Vec::new();
    for path in paths.into_iter().filter(|path| path.len() == max_length) {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            candidates.push(build_substituent_candidate(
                &oriented, attachment, &component, adjacency,
            )?);
        }
    }
    candidates.sort_by(compare_substituent_candidates);
    if candidates.len() > 1
        && compare_substituent_candidates(&candidates[0], &candidates[1]).is_eq()
        && candidates[0].rendered_name != candidates[1].rendered_name
    {
        return None;
    }
    let winner = candidates.first()?;
    let rendered = if winner.rendered_name == "2-methylpropan-2-yl" {
        "tert-butyl".to_owned()
    } else {
        winner.rendered_name.clone()
    };
    let alphabet_key = if rendered == "tert-butyl" {
        "butyl-tert".to_owned()
    } else {
        alphabetic_prefix_key(&rendered)
    };
    Some(SubstituentName {
        rendered,
        alphabet_key,
        complex: winner.rendered_name != "2-methylpropan-2-yl"
            && (winner.free_valence_locant != 1 || !winner.substituents.is_empty()),
    })
}

pub(super) fn name_isolated_alkyl_fragment(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-29.3.2.1-.2/P-29.4.1, PDF pp. 300-307: an isolated monovalent
    // carbon fragment is numbered as though its free valence were the bond
    // to an external parent.  Reuse the same recursive principal-chain
    // selection as an embedded alkyl substituent instead of recognizing a
    // finite caption table.
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1
        || graph.bonds.len() + 1 != graph.atoms.len()
        || graph.stereo.len() > 0
        || graph
            .bonds
            .iter()
            .any(|bond| bond.kind != crate::graph::BondKind::Single)
        || graph.atoms.iter().any(|atom| {
            atom.atomic_number != 6
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || !matches!(atom.radical, RadicalState::None | RadicalState::Doublet)
        })
    {
        return Err(NamingFailure::Unsupported {
            feature: "P-29 monovalent alkyl route requires one neutral saturated carbon tree"
                .into(),
            rule_area: "P-29.3.2/P-29.4.1 alkyl substituent prefixes".into(),
        });
    }
    let free = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.radical == RadicalState::Doublet).then_some(index))
        .collect::<Vec<_>>();
    if free.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: "P-29 monovalent alkyl route requires exactly one free valence".into(),
            rule_area: "P-29.3.2/P-29.4.1 alkyl substituent prefixes".into(),
        });
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        let parent_hydrogens = 4usize
            .checked_sub(indexed.adjacency[index].len())
            .ok_or_else(|| NamingFailure::InvalidInput {
                message: "P-29 alkyl carbon has degree above four".into(),
            })?;
        let expected = parent_hydrogens.saturating_sub(usize::from(index == free[0]));
        if atom.implicit_hydrogens as usize != expected {
            return Err(NamingFailure::Unsupported {
                feature: "fragment hydrogens do not encode one hydrogen-derived free valence"
                    .into(),
                rule_area: "P-29.2 free-valence derivation".into(),
            });
        }
    }
    let mut adjacency = indexed.adjacency.clone();
    let external = adjacency.len();
    adjacency.push(vec![free[0]]);
    adjacency[free[0]].push(external);
    name_alkyl_substituent(free[0], external, &adjacency)
        .map(|named| named.rendered)
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "alkyl principal-chain selection produced no candidate".into(),
            rule_area: "P-29.4.1 compound substituent principal chain".into(),
        })
}

pub(super) fn name_isolated_p46_substituent_fragment(
    graph: &ChemicalGraphV1,
) -> Result<String, NamingFailure> {
    // P-29.3.2/P-46.0-.1: run a heterogeneous monovalent acyclic fragment
    // through the same graph-derived principal-substituent-chain selector as
    // an embedded substituent. The temporary external carbon represents the
    // parent bond and is removed from the returned name.
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1
        || graph.bonds.len() + 1 != graph.atoms.len()
        || graph.atoms.iter().any(|atom| {
            (atom.atomic_number != 6
                && !matches!(atom.atomic_number, 9 | 17 | 35 | 53)
                && super::preferred::p46_heteroatom_rank(atom.atomic_number).is_none())
                || atom.formal_charge != 0
                || !matches!(
                    atom.radical,
                    RadicalState::None | RadicalState::Doublet | RadicalState::Triplet
                )
        })
        || graph.bonds.iter().any(|bond| {
            !matches!(
                bond.kind,
                BondKind::Single | BondKind::Double | BondKind::Triple
            )
        })
    {
        return Err(NamingFailure::Unsupported {
            feature: "P-46 isolated route requires one neutral acyclic C/heteroatom fragment"
                .into(),
            rule_area: "P-29.3.2/P-46 principal substituent chain".into(),
        });
    }
    let original = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut free_sites = Vec::new();
    for (index, atom) in graph.atoms.iter().enumerate() {
        let order = match atom.radical {
            RadicalState::None => continue,
            RadicalState::Doublet => FreeValenceOrder::Single,
            RadicalState::Triplet => {
                let standard =
                    p46_standard_bonding_number(atom.atomic_number).ok_or_else(|| {
                        NamingFailure::Unsupported {
                            feature: "P-46 free-valence atom lacks a standard bonding number"
                                .into(),
                            rule_area: "P-46.1.8".into(),
                        }
                    })?;
                let present = p46_graph_bonding_number(index, &original).ok_or_else(|| {
                    NamingFailure::Unsupported {
                        feature: "P-46 free-valence bonding number cannot be derived".into(),
                        rule_area: "P-46.1.8".into(),
                    }
                })?;
                match standard.checked_sub(present) {
                    Some(2) => FreeValenceOrder::Double,
                    Some(3) => FreeValenceOrder::Triple,
                    _ => {
                        return Err(NamingFailure::Unsupported {
                            feature:
                                "P-46 triplet radical does not encode ylidene or ylidyne valence"
                                    .into(),
                            rule_area: "P-46.1.8".into(),
                        });
                    }
                }
            }
            RadicalState::Singlet | RadicalState::Quartet => {
                return Err(NamingFailure::Unsupported {
                    feature: "P-46 isolated route does not use singlet/quartet radical encoding"
                        .into(),
                    rule_area: "P-46.1.8".into(),
                });
            }
        };
        free_sites.push((index, order));
    }
    if free_sites.is_empty() {
        return Err(NamingFailure::Unsupported {
            feature: "P-46 isolated route requires at least one free valence".into(),
            rule_area: "P-29.3.2/P-46 principal substituent chain".into(),
        });
    }
    let mut attached = graph.clone();
    attached
        .assumptions
        .extend(
            free_sites
                .iter()
                .map(|(site, order)| crate::graph::GraphAssumptionV1 {
                    code: "iupac-p46-retained-free-valence".into(),
                    detail: Some(format!(
                        "{}|{}",
                        attached.atoms[*site].id,
                        match order {
                            FreeValenceOrder::Single => "single",
                            FreeValenceOrder::Double => "double",
                            FreeValenceOrder::Triple => "triple",
                        }
                    )),
                }),
        );
    for (sequence, (site, order)) in free_sites.iter().copied().enumerate() {
        attached.atoms[site].radical = RadicalState::None;
        let external_id = format!("p46-external-parent-{}", sequence + 1);
        let bond_kind = match order {
            FreeValenceOrder::Single => BondKind::Single,
            FreeValenceOrder::Double => BondKind::Double,
            FreeValenceOrder::Triple => BondKind::Triple,
        };
        attached.atoms.push(crate::graph::AtomV1 {
            id: external_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: match order {
                FreeValenceOrder::Single => 3,
                FreeValenceOrder::Double => 2,
                FreeValenceOrder::Triple => 1,
            },
        });
        attached.bonds.push(crate::graph::BondV1 {
            id: format!("p46-external-bond-{}", sequence + 1),
            atoms: [attached.atoms[site].id.clone(), external_id.clone()],
            kind: bond_kind,
            dative_direction: None,
        });
        attached.components[0].atoms.push(external_id);
    }
    let indexed = IndexedGraph::from_chemical_graph(&attached)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let component = (0..graph.atoms.len()).collect::<HashSet<_>>();
    let mut candidates = Vec::new();
    // P-46.1.8, PDF pp. 422-423: not every free valence has to lie on the
    // principal substituent chain. A free valence inside an attached
    // compound prefix is cited there with `ylo`; only the free valences on
    // the candidate path contribute to that path's suffix. Enumerate paths
    // from every free site and let the P-46 criteria select the principal
    // chain instead of requiring one path to contain all free sites.
    let mut seen_paths = HashSet::new();
    for (origin, _) in free_sites.iter().copied() {
        for path in p46_paths_containing(origin, &component, &indexed) {
            let mut path_key = path.clone();
            path_key.sort_unstable();
            if !seen_paths.insert(path_key) {
                continue;
            }
            let path_free_sites = free_sites
                .iter()
                .copied()
                .filter(|(site, _)| path.contains(site))
                .collect::<Vec<_>>();
            for oriented in [path.clone(), path.into_iter().rev().collect()] {
                for method in [
                    P46SubstituentMethod::AlkylMethod1,
                    P46SubstituentMethod::AlkanylMethod2,
                ] {
                    if let Some(candidate) = build_hydrocarbon_substituent_candidate(
                        &oriented,
                        &path_free_sites,
                        method,
                        &component,
                        &indexed,
                    ) {
                        candidates.push(candidate);
                    }
                }
            }
        }
    }
    candidates.sort_by(compare_hydrocarbon_substituent_candidates);
    if candidates.len() > 1
        && compare_hydrocarbon_substituent_candidates(&candidates[0], &candidates[1]).is_eq()
        && candidates[0].rendered_name != candidates[1].rendered_name
    {
        return Err(NamingFailure::Unsupported {
            feature: "P-46 criteria leave differently rendered multivalent chains tied".into(),
            rule_area: "P-46.1".into(),
        });
    }
    candidates
        .first()
        .map(|candidate| candidate.rendered_name.clone())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "P-46 heterogeneous principal-chain criteria did not select one candidate"
                .into(),
            rule_area: "P-46.1".into(),
        })
}

fn branch_component(
    attachment: usize,
    external_parent: usize,
    adjacency: &[Vec<usize>],
) -> HashSet<usize> {
    fn visit(node: usize, parent: usize, adjacency: &[Vec<usize>], output: &mut HashSet<usize>) {
        output.insert(node);
        for &neighbor in &adjacency[node] {
            if neighbor != parent {
                visit(neighbor, node, adjacency, output);
            }
        }
    }
    let mut component = HashSet::new();
    visit(attachment, external_parent, adjacency, &mut component);
    component
}

pub(super) fn paths_containing(
    required: usize,
    component: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Vec<Vec<usize>> {
    let mut nodes: Vec<usize> = component.iter().copied().collect();
    nodes.sort_unstable();
    let mut paths = Vec::new();
    for (left_index, &left) in nodes.iter().enumerate() {
        for &right in &nodes[left_index..] {
            // A principal chain cannot stop while an unused skeletal
            // neighbour can extend it. Restrict enumeration to maximal
            // paths (leaf-to-leaf, or the sole atom of a one-atom
            // component). This is not a longest-chain prefilter: branched
            // alternatives of different lengths remain, so the earlier
            // P-46 heteroatom and bonding-number criteria can still win.
            let component_degree = |node: usize| {
                adjacency[node]
                    .iter()
                    .filter(|neighbor| component.contains(neighbor))
                    .count()
            };
            if component.len() > 1
                && (left == right || component_degree(left) != 1 || component_degree(right) != 1)
            {
                continue;
            }
            if let Some(path) = path_between_within(left, right, component, adjacency)
                && path.contains(&required)
            {
                paths.push(path);
            }
        }
    }
    paths
}

fn p46_paths_containing(
    required: usize,
    component: &HashSet<usize>,
    graph: &IndexedGraph,
) -> Vec<Vec<usize>> {
    let mut nodes = component.iter().copied().collect::<Vec<_>>();
    nodes.sort_unstable();
    let mut paths = Vec::new();
    for (left_index, &left) in nodes.iter().enumerate() {
        if !p46_terminal_chain_atom_is_allowed(graph.atoms[left].atomic_number) {
            continue;
        }
        for &right in &nodes[left_index..] {
            if !p46_terminal_chain_atom_is_allowed(graph.atoms[right].atomic_number) {
                continue;
            }
            let Some(path) = path_between_within(left, right, component, &graph.adjacency) else {
                continue;
            };
            if !path.contains(&required) {
                continue;
            }
            let left_next = path.get(1).copied();
            let right_next = path
                .len()
                .checked_sub(2)
                .and_then(|index| path.get(index))
                .copied();
            let has_direct_eligible_extension = |endpoint: usize, path_neighbor: Option<usize>| {
                graph.adjacency[endpoint].iter().copied().any(|neighbor| {
                    component.contains(&neighbor)
                        && Some(neighbor) != path_neighbor
                        && p46_terminal_chain_atom_is_allowed(graph.atoms[neighbor].atomic_number)
                })
            };
            if has_direct_eligible_extension(left, left_next)
                || has_direct_eligible_extension(right, right_next)
            {
                continue;
            }
            // A carbon path may stop before O/S/Se/Te/N even when another
            // allowed terminal lies beyond that heteroatom. P-51.4.1 can
            // make the longer skeletal-replacement construction
            // ineligible; candidate construction decides that question.
            paths.push(path);
        }
    }
    paths
}

fn path_between_within(
    start: usize,
    target: usize,
    allowed: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Option<Vec<usize>> {
    fn visit(
        node: usize,
        parent: Option<usize>,
        target: usize,
        allowed: &HashSet<usize>,
        adjacency: &[Vec<usize>],
        path: &mut Vec<usize>,
    ) -> bool {
        path.push(node);
        if node == target {
            return true;
        }
        for &neighbor in &adjacency[node] {
            if Some(neighbor) != parent
                && allowed.contains(&neighbor)
                && visit(neighbor, Some(node), target, allowed, adjacency, path)
            {
                return true;
            }
        }
        path.pop();
        false
    }
    let mut path = Vec::new();
    visit(start, None, target, allowed, adjacency, &mut path).then_some(path)
}

fn build_substituent_candidate(
    path: &[usize],
    attachment: usize,
    component: &HashSet<usize>,
    adjacency: &[Vec<usize>],
) -> Option<SubstituentCandidate> {
    let principal: HashSet<usize> = path.iter().copied().collect();
    let free_valence_locant = path.iter().position(|node| *node == attachment)? + 1;
    let mut substituents = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        for &neighbor in &adjacency[node] {
            if principal.contains(&neighbor) || !component.contains(&neighbor) {
                continue;
            }
            let named = name_alkyl_substituent(neighbor, node, adjacency)?;
            substituents.push(Substituent {
                locant: position + 1,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }
    let groups = group_substituents(&substituents);
    let stem = if free_valence_locant == 1 {
        alkyl_name(path.len())?
    } else {
        format!("{}an-{free_valence_locant}-yl", alkane_root(path.len())?)
    };
    let rendered_name = if groups.is_empty() {
        stem
    } else {
        format!("{}{stem}", render_prefix_groups(&groups)?)
    };
    Some(SubstituentCandidate {
        path_len: path.len(),
        free_valence_locant,
        substituents,
        rendered_name,
    })
}

fn compare_substituent_candidates(
    left: &SubstituentCandidate,
    right: &SubstituentCandidate,
) -> Ordering {
    let profile = |candidate: &SubstituentCandidate| P46PrincipalSubstituentChainProfile {
        name: candidate.rendered_name.clone(),
        // P-46.0: `alkyl` method (1) fixes the free valence at locant 1;
        // a nonterminal free valence is the locanted `alkanyl` method (2).
        method: if candidate.free_valence_locant == 1 {
            P46SubstituentMethod::AlkylMethod1
        } else {
            P46SubstituentMethod::AlkanylMethod2
        },
        skeletal_atoms: candidate.path_len,
        heteroatoms: Vec::new(),
        multiple_bonds: 0,
        double_bonds: 0,
        multiple_bond_locants: Vec::new(),
        double_bond_locants: Vec::new(),
        free_valences: vec![FreeValence {
            locant: candidate.free_valence_locant,
            order: FreeValenceOrder::Single,
        }],
        nonstandard_bonding_atoms: Vec::new(),
        substituents: candidate
            .substituents
            .iter()
            .map(|substituent| SubstituentLocant {
                name: substituent.base_name.clone(),
                locant: substituent.locant,
            })
            .collect(),
        high_bonding_number_substituents: Vec::new(),
        isotopic_units: Vec::new(),
        z_double_bonds: 0,
        r_chirality_centers: 0,
    };
    let left_profile = profile(left);
    let right_profile = profile(right);
    for criterion in P46_PRINCIPAL_CHAIN_CRITERIA {
        let ordering =
            compare_p46_principal_chain_profiles(&left_profile, &right_profile, *criterion);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    Ordering::Equal
}

fn alphabetic_prefix_key(name: &str) -> String {
    name.find(|character: char| character.is_ascii_alphabetic())
        .map_or_else(|| name.to_owned(), |start| name[start..].to_owned())
}

fn compare_candidates(left: &Candidate, right: &Candidate) -> Ordering {
    // P-44.4.1.11 is a parent-structure criterion and therefore precedes
    // every P-45 name-selection comparison below.
    compare_p44_4_1_11_isotopic_units(&left.isotopic_units, &right.isotopic_units).then_with(|| {
        compare_p44_4_1_12_stereogenic_units(&left.stereogenic_units, &right.stereogenic_units)
            .then_with(|| {
                // P-61.1/P-14.4: after the parent has survived P-44, the
                // principal suffix receives lower locants before saturation,
                // unsaturation, or substituent-prefix locants are compared.
                left.principal_suffix_locants
                    .cmp(&right.principal_suffix_locants)
                    .then_with(|| {
                        // P-45.2.1: the ordinary path is prefiltered to the maximum
                        // prefix count, but isotope/stereo-aware P-44 selection retains
                        // every longest chain until the parent cascade is exhausted.
                        right
                            .substituents
                            .len()
                            .cmp(&left.substituents.len())
                            .then_with(|| left.locants_sorted.cmp(&right.locants_sorted))
                            .then_with(|| left.citation_locants.cmp(&right.citation_locants))
                            .then_with(|| {
                                compare_iupac_alphanumerical_names(
                                    &left.rendered_name,
                                    &right.rendered_name,
                                )
                            })
                            .then_with(|| {
                                left.prefix_stereodescriptor_key
                                    .cmp(&right.prefix_stereodescriptor_key)
                            })
                    })
            })
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_numeric_components_do_not_override_complex_multiplier_semantics() {
        // P-16.3.4(c,d), P-16.3.5(a): these are different component
        // semantics, even when both spellings begin with a numerical term.
        for (word, complex, expected) in [
            ("dithiochloryl", false, "1,2-di(dithiochloryl)"),
            ("tridecyl", false, "1,2-di(tridecyl)"),
            ("decyl", false, "1,2-di(decyl)"),
            ("dimethylamino", true, "1,2-bis(dimethylamino)"),
            ("trimethylsilyl", true, "1,2-bis(trimethylsilyl)"),
        ] {
            let group = PrefixGroup {
                use_square_brackets: false,
                base_name: word.into(),
                complex,
                locants: vec![1, 2],
            };
            assert_eq!(render_prefix_groups(&[group]).unwrap(), expected);
        }
    }

    fn adjacency(edges: &[(usize, usize)], nodes: usize) -> Vec<Vec<usize>> {
        let mut graph = vec![Vec::new(); nodes];
        for &(left, right) in edges {
            graph[left].push(right);
            graph[right].push(left);
        }
        graph
    }

    #[test]
    fn p57_preferred_alkyl_prefixes_are_selected() {
        let propan_2_yl = adjacency(&[(0, 1), (0, 2), (0, 3)], 4);
        assert_eq!(
            name_alkyl_substituent(0, 3, &propan_2_yl)
                .expect("propan-2-yl")
                .rendered,
            "propan-2-yl"
        );

        let tert_butyl = adjacency(&[(0, 1), (0, 2), (0, 3), (0, 4)], 5);
        let named = name_alkyl_substituent(0, 4, &tert_butyl).expect("tert-butyl");
        assert_eq!(named.rendered, "tert-butyl");
        assert!(
            !named.complex,
            "retained tert-butyl is cited without parentheses"
        );
    }

    #[test]
    fn p46_selects_longest_chain_then_lowest_free_valence_locant() {
        let graph = adjacency(&[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (1, 7)], 8);
        assert_eq!(
            name_alkyl_substituent(1, 7, &graph)
                .expect("P-46 compound substituent")
                .rendered,
            "4-methylhexan-2-yl"
        );
    }

    #[test]
    fn p46_real_path_renders_acyclic_skeletal_replacement_prefixes() {
        let mut fragment = crate::english::p29_acyclic_prefixes::parse_p29_acyclic_prefix(
            "2,5,8,11-tetraoxatetradecan-14-yl",
        )
        .unwrap()
        .graph;
        let attachment = fragment
            .atoms
            .iter()
            .position(|atom| atom.radical == RadicalState::Doublet)
            .unwrap();
        fragment.atoms[attachment].radical = RadicalState::None;
        let external = fragment.atoms.len();
        fragment.atoms.push(crate::graph::AtomV1 {
            id: "external-parent".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        });
        fragment.bonds.push(crate::graph::BondV1 {
            id: "external-bond".into(),
            atoms: [
                fragment.atoms[attachment].id.clone(),
                "external-parent".into(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
        fragment.components[0].atoms.push("external-parent".into());
        let indexed = IndexedGraph::from_chemical_graph(&fragment).unwrap();
        assert_eq!(
            name_hydrocarbon_substituent(attachment, external, &indexed)
                .unwrap()
                .rendered,
            "2,5,8,11-tetraoxatetradecan-14-yl"
        );
    }

    #[test]
    fn p46_real_path_derives_and_renders_nonstandard_lambda_bonding_number() {
        let mut fragment = crate::english::p29_acyclic_prefixes::parse_p29_acyclic_prefix(
            "2,5,8,11-tetraoxatetradecan-14-yl",
        )
        .unwrap()
        .graph;
        let attachment = fragment
            .atoms
            .iter()
            .position(|atom| atom.radical == RadicalState::Doublet)
            .unwrap();
        let first_oxygen = fragment
            .atoms
            .iter()
            .position(|atom| atom.atomic_number == 8)
            .unwrap();
        fragment.atoms[first_oxygen].atomic_number = 16;
        fragment.atoms[first_oxygen].implicit_hydrogens = 2;
        fragment.atoms[attachment].radical = RadicalState::None;
        let external = fragment.atoms.len();
        fragment.atoms.push(crate::graph::AtomV1 {
            id: "external-parent".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        });
        fragment.bonds.push(crate::graph::BondV1 {
            id: "external-bond".into(),
            atoms: [
                fragment.atoms[attachment].id.clone(),
                "external-parent".into(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
        fragment.components[0].atoms.push("external-parent".into());
        let indexed = IndexedGraph::from_chemical_graph(&fragment).unwrap();
        let named = name_hydrocarbon_substituent(attachment, external, &indexed)
            .unwrap()
            .rendered;
        assert!(
            named.contains("λ4-thia"),
            "P-46.1.5/P-46.1.10 λ descriptor was lost: {named}"
        );
    }

    #[test]
    fn p46_real_path_names_hydroxy_branch_used_by_substituent_criteria() {
        let mut fragment =
            crate::english::p29_acyclic_prefixes::parse_p29_acyclic_prefix("pentan-3-yl")
                .unwrap()
                .graph;
        fragment.atoms[0].implicit_hydrogens -= 1;
        fragment.atoms.push(crate::graph::AtomV1 {
            id: "hydroxy-o".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        fragment.bonds.push(crate::graph::BondV1 {
            id: "hydroxy-bond".into(),
            atoms: [fragment.atoms[0].id.clone(), "hydroxy-o".into()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        fragment.components[0].atoms.push("hydroxy-o".into());
        assert_eq!(
            name_isolated_p46_substituent_fragment(&fragment).unwrap(),
            "1-hydroxypentan-3-yl"
        );
    }

    #[test]
    fn p46_real_path_retains_selected_chain_isotope_descriptor() {
        let mut fragment =
            crate::english::p29_acyclic_prefixes::parse_p29_acyclic_prefix("butan-2-yl")
                .unwrap()
                .graph;
        fragment.atoms[0].isotope = Some(14);
        assert_eq!(
            name_isolated_p46_substituent_fragment(&fragment).unwrap(),
            "[1-14C]butan-2-yl"
        );
    }

    #[test]
    fn p46_real_path_retains_all_multivalent_free_valences() {
        for expected in ["propane-1,3-diyl", "ethan-1-yl-2-ylidene"] {
            let fragment = crate::english::p29_acyclic_prefixes::parse_p29_acyclic_prefix(expected)
                .unwrap()
                .graph;
            assert_eq!(
                name_isolated_p46_substituent_fragment(&fragment).unwrap(),
                expected
            );
        }
    }

    #[test]
    fn p46_real_path_renders_selected_chain_stereodescriptor() {
        let mut fragment = crate::smiles::parse_smiles("CC=CCCCC").unwrap();
        fragment.atoms[3].implicit_hydrogens -= 1;
        fragment.atoms[3].radical = RadicalState::Doublet;
        let double_bond = fragment
            .bonds
            .iter()
            .find(|bond| bond.kind == BondKind::Double)
            .unwrap()
            .id
            .clone();
        fragment
            .stereo
            .push(crate::graph::StereoElementV1::DoubleBond {
                id: "p46-db-stereo".into(),
                bond: double_bond,
                left_reference: fragment.atoms[0].id.clone(),
                right_reference: fragment.atoms[3].id.clone(),
                relation: crate::graph::DoubleBondRelationV1::Opposite,
            });
        assert_eq!(
            name_isolated_p46_substituent_fragment(&fragment).unwrap(),
            "(2E)hept-2-en-4-yl"
        );
    }

    #[test]
    fn p32_unsaturated_preferred_prefix_morphology_is_rendered() {
        assert_eq!(
            render_unsaturated_substituent_stem(4, &[3], &[], 1, "yl").as_deref(),
            Some("but-3-en-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(3, &[2], &[], 1, "yl").as_deref(),
            Some("prop-2-en-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(3, &[1], &[], 2, "yl").as_deref(),
            Some("prop-1-en-2-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(4, &[], &[3], 1, "yl").as_deref(),
            Some("but-3-yn-1-yl")
        );
        assert_eq!(
            render_unsaturated_substituent_stem(7, &[1], &[6], 4, "yl").as_deref(),
            Some("hept-1-en-6-yn-4-yl")
        );
    }
}
