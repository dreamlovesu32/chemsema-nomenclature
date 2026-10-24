use std::collections::HashSet;

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};
use super::fundamentals::basic_numerical_term;
use super::alkane::{ALKANE_ROOTS, alkane_root};
use super::p67_polyacids::{
    p67_2_1_finite_names, p67_2_1_higher_names_for_center_count, parse_p67_2_1_polyacid,
};
use super::specialized::p67_2_5_anion_name;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P672DerivativeParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Ligand {
    Double(u8, u8),
    Acid(u8),
    Amide,
    Hydrazide,
    MethylImido,
    Halide(u8),
    Cyano,
    Isocyanate,
    Anion(u8),
    MethylEster(u8),
    EthylEster(u8),
    AcylO(u8),
    Carboxyalkyl(u8, u8),
}

#[derive(Clone, Copy)]
struct Center {
    atomic_number: u8,
    hydrogens: u8,
    ligands: &'static [Ligand],
}

#[derive(Clone, Copy)]
enum Link {
    Direct,
    Atom(u8, u8),
    Dithioperoxy,
}

const OXO: Ligand = Ligand::Double(8, 0);
const THIONE: Ligand = Ligand::Double(16, 0);
const IMIDO: Ligand = Ligand::Double(7, 1);
const OH: Ligand = Ligand::Acid(8);
const SH: Ligand = Ligand::Acid(16);
const SEH: Ligand = Ligand::Acid(34);

const P6722_NAMES: &[&str] = &[
    "1,3-dithiotriphosphoric S1,S3-acid",
    "1-thiodiphosphoric S1-acid",
    "2-seleno-1,1,3-trithiodiarsonic S1,S3-acid",
    "1,3-dithiodiphosphonic O1,S3-acid",
    "1-imidohypodiarsonic acid",
    "1,3-diimidodiphosphoric acid",
    "1-thiodisulfuric S1-acid",
    "3-amido-1-selenodisulfuric Se1-acid",
    "2-thiodisulfuric acid",
    "2-(dithioperoxy)disulfuric acid",
    "2,4-diimidotrisulfuric acid",
    "N1-methyl-1-imido-2-thiodithionous S2-acid",
    "N1-methyl-1,2-diimidodithionous acid",
    "2-imido-1,1,3-trithiodisulfuric O3,S1-acid",
    "1-imido-1,3-dithiodisulfuric O1,S3-acid",
];

const P6723_NAMES: &[&str] = &[
    "2-imidodiphosphonic 1-bromide 3-chloride",
    "2-thiodiphosphoric tetrachloride",
    "diphosphoric tetraisocyanate",
    "cyanohypodiphosphorous triiodide",
    "3-amido-2-imidodiphosphonic chloride",
];

const P6724_NAMES: &[&str] = &[
    "hypodiphosphoric tetraamide",
    "hypodiphosphonic diamide",
    "diphosphoric tetraamide",
    "2,4-diimidotrisulfuric diamide",
    "diphosphonic dihydrazide",
    "2-thiodiphosphoric tetraamide",
    "triphosphonic diamide",
    "N1-methyl-1,2,3-triimidodiphosphoric tetraamide",
    "2,4-diimidotriphosphoric pentaamide",
    "2,4,6-triimidotetraphosphoric hexaamide",
    "pentaimidotriphosphoric pentaamide",
    "heptaimidotetraphosphoric hexaamide",
    "disulfuric diamide",
    "diselenic diamide",
    "3-hydrazidodiphosphonic 1-amide",
    "1,3-dihydrazidodiphosphoric 1,3-diamide",
];

const P6725_PREFERRED_NAMES: &[&str] = &[
    "disodium N-methyl-1,2-diimidodithionite",
    "tetrasodium diphosphate",
    "sodium hydrogen 2-dithioperoxydisulfate",
    "dimethyl thiohypodiphosphonite",
    "methyl hydrogen dithiohypodiphosphonite",
    "S-ethyl O-methyl thiodisulfate",
    "O1,O3-dimethyl thiodisulfate",
    "tetraacetic hypodiphosphoric tetraanhydride",
    "acetic dithionous propanoic dianhydride",
];

const P6725_GENERAL_NAMES: &[&str] = &["acetic hypodisulfurous propanoic dianhydride"];

const P6726_PREFERRED_NAMES: &[&str] = &[
    "3-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]propanoic acid",
    "3,5,7-trioxo-2,4,6,8-tetraoxa-3λ4,5λ4,7λ4-trithiadecan-10-oic acid",
    "3,5-bis(sulfanylidene)-2,3λ4,4,5λ4,6-pentathianonan-9-oic acid",
];

const P6726_GENERAL_CANONICAL_NAMES: &[&str] = &[
    "3-{[hydroxy(phosphonooxy)phosphoryl]oxy}propanoic acid",
    "[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]acetic acid",
    "3-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]propanoic acid",
];

pub fn name_p67_2_2_functional_replacement(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    for name in P6722_NAMES {
        let target = p67_2_2_graph(name).expect("P-67.2.2 source name must have a graph");
        if graphs_match(graph, &target)? {
            return Ok(result(
                name,
                "P-67.2.2",
                "en.iupac2013.p-67.2.2",
                "numbered the central-atom chain after principal-function selection, cited replacement prefixes alphabetically, and retained superscripted acid-atom locants",
            ));
        }
    }
    let mut center_count = graph
        .atoms
        .iter()
        .filter_map(|atom| atom.id.strip_prefix('e')?.parse::<usize>().ok())
        .max()
        .unwrap_or(0);
    if center_count == 0 {
        center_count = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 15)
            .count();
    }
    if center_count <= 3 {
        for candidate in p67_2_2_single_replacement_candidates()? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.2",
                    "en.iupac2013.p-67.2.2",
                    "derived a single functional replacement compositionally from the retained polyacid graph, assigned its chain locant, and preserved any acid-atom chalcogen locant",
                ));
            }
        }
    }
    for parent_name in p67_2_1_higher_names_for_center_count(center_count)? {
        for candidate in p67_2_2_single_replacement_candidates_for_parent(&parent_name)? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.2",
                    "en.iupac2013.p-67.2.2",
                    "derived a single functional replacement compositionally from a generated higher polyacid graph, assigned its chain locant, and preserved any acid-atom chalcogen locant",
                ));
            }
        }
    }
    if (9..=64).contains(&center_count)
        && let Some(candidate) = p67_2_2_higher_mixed_acid_candidate_from_graph(graph)?
    {
        return Ok(result(
            &candidate.name,
            "P-67.2.2",
            "en.iupac2013.p-67.2.2",
            "read every surviving acid function and every amido, seleno, telluro, and thio acid-site replacement from the higher phosphoric chain, selected the principal acid by O > S > Se > Te, oriented the chain by its locants and the alphabetical replacement-prefix tuple, and verified one rebuilt derivative graph",
        ));
    }
    if (9..=64).contains(&center_count)
        && let Some(candidate) = p67_2_2_higher_mixed_oxo_bridge_candidate_from_graph(graph)?
    {
        return Ok(result(
            &candidate.name,
            "P-67.2.2",
            "en.iupac2013.p-67.2.2",
            "read the exact imido, seleno, telluro, and thio locants across oxo and chain-bridge roles of the higher phosphoric chain, cited the unlike replacement prefixes alphabetically, oriented the chain by their complete locant vectors, and verified one rebuilt derivative graph",
        ));
    }
    if center_count <= 8 {
        let mixed_same_role_profile = p67_2_2_mixed_same_role_profile_from_graph(graph);
        let three_class_same_role_profile =
            p67_2_2_three_class_same_role_profile_from_graph(graph);
        let four_class_same_role_profile =
            p67_2_2_four_class_same_role_profile_from_graph(graph);
        let mixed_cross_role_profile =
            p67_2_2_mixed_cross_role_profile_from_graph(graph);
        let mixed_acid_hydroxy_profile =
            p67_2_2_mixed_acid_hydroxy_profile_from_graph(graph);
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            for candidate in p67_2_2_homogeneous_multisite_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.2",
                        "en.iupac2013.p-67.2.2",
                        "applied one replacement class at multiple equivalent-role sites, oriented the chain by the lower locant sequence, and retained explicit acid-atom chalcogen locants where required",
                    ));
                }
            }
            if let Some(profile) = mixed_same_role_profile {
                for candidate in
                    p67_2_2_mixed_same_role_candidates_for_parent(&parent_name, profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.2",
                            "en.iupac2013.p-67.2.2",
                            "applied two unlike replacement classes three or four times within one oxo or bridge role, cited the classes alphabetically with independent locants and multipliers, and oriented the chain by that ordered locant pair",
                        ));
                    }
                }
            }
            if let Some(profile) = three_class_same_role_profile {
                for candidate in
                    p67_2_2_three_class_same_role_candidates_for_parent(&parent_name, profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.2",
                            "en.iupac2013.p-67.2.2",
                            "applied three unlike replacement classes within one oxo or bridge role, cited the classes alphabetically with independent locants and multipliers, and oriented the chain by that ordered locant triple",
                        ));
                    }
                }
            }
            if let Some(profile) = four_class_same_role_profile {
                for candidate in
                    p67_2_2_four_class_same_role_candidates_for_parent(&parent_name, profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.2",
                            "en.iupac2013.p-67.2.2",
                            "applied all four unlike replacement classes within one oxo or bridge role, cited them alphabetically with independent locants and multipliers, and oriented the chain by that ordered locant quadruple",
                        ));
                    }
                }
            }
            if let Some(profile) = mixed_acid_hydroxy_profile {
                for candidate in
                    p67_2_2_mixed_acid_hydroxy_candidates_for_parent(&parent_name, profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.2",
                            "en.iupac2013.p-67.2.2",
                            "combined one or more chalcogen replacement classes, optionally with amido, at acid sites; numbered surviving acid-atom classes by O > S > Se > Te and cited unlike replacement prefixes alphabetically with independent locants and multipliers",
                        ));
                    }
                }
            }
            if let Some(profile) = mixed_cross_role_profile {
                for candidate in
                    p67_2_2_mixed_cross_role_candidates_for_parent(&parent_name, profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.2",
                            "en.iupac2013.p-67.2.2",
                            "combined two to four unlike replacement classes across oxo and chain-bridge sites, cited them alphabetically with independent locants and multipliers, and oriented the chain by that ordered locant tuple",
                        ));
                    }
                }
            }
        }
    }
    Err(unsupported(
        "not one of the graph-backed P-67.2.2 functional-replacement structures",
        "P-67.2.2",
    ))
}

pub fn parse_p67_2_2_functional_replacement(
    name: &str,
) -> Result<P672DerivativeParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.2 name has surrounding whitespace or is empty",
        ));
    }
    // P-67.2.2, PDF p. 716: superscript element locants replace the older
    // on-line `1-S,3-S` form.
    if name == "1,3-dithiotriphosphoric 1-S,3-S-acid" {
        return Err(invalid(
            "P-67.2.2 requires superscripted S1,S3 acid-atom locants",
        ));
    }
    // P-67.2.2, PDF p. 717: imido-N substitution uses superscript N1, not a
    // parenthesized methylimido prefix with an on-line chalcogen locant.
    if name == "1-(methylimido)-2-thiodithionous 2-S-acid" {
        return Err(invalid(
            "P-67.2.2 requires N1-methyl and superscripted S2 locants",
        ));
    }
    let exact_graph = p67_2_2_graph(name);
    let higher_acid_graph = p67_2_2_higher_mixed_acid_candidate_from_name(name)
        .ok()
        .flatten()
        .map(|candidate| candidate.graph);
    let higher_oxo_bridge_graph = p67_2_2_higher_mixed_oxo_bridge_candidate_from_name(name)
        .ok()
        .flatten()
        .map(|candidate| candidate.graph);
    let has_generated_locant = name
        .split_once('-')
        .is_some_and(|(locants, _)| {
            locants
                .split(',')
                .all(|locant| locant.parse::<usize>().is_ok())
        });
    if exact_graph.is_none()
        && higher_acid_graph.is_none()
        && higher_oxo_bridge_graph.is_none()
        && !has_generated_locant
    {
        return Err(unsupported(
            "a generated P-67.2.2 single replacement must begin with a numerical chain locant",
            "P-67.2.2",
        ));
    }
    let graph = exact_graph
        .or_else(|| p67_2_2_higher_single_replacement_graph(name).ok().flatten())
        .or_else(|| p67_2_2_homogeneous_multisite_graph(name).ok().flatten())
        .or_else(|| p67_2_2_mixed_same_role_graph(name).ok().flatten())
        .or_else(|| p67_2_2_three_class_same_role_graph(name).ok().flatten())
        .or_else(|| p67_2_2_four_class_same_role_graph(name).ok().flatten())
        .or(higher_acid_graph)
        .or(higher_oxo_bridge_graph)
        .or_else(|| p67_2_2_mixed_acid_hydroxy_graph(name).ok().flatten())
        .or_else(|| p67_2_2_mixed_cross_role_graph(name).ok().flatten())
        .or_else(|| {
            p67_2_2_single_replacement_candidates()
                .ok()?
                .into_iter()
                .find(|candidate| candidate.name == name)
                .map(|candidate| candidate.graph)
        })
        .ok_or_else(|| unsupported("not a P-67.2.2 functional-replacement name", "P-67.2.2"))?;
    let named = name_p67_2_2_functional_replacement(&graph)?;
    Ok(P672DerivativeParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

struct P6722GeneratedCandidate {
    name: String,
    graph: ChemicalGraphV1,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum P6722SingleSiteKind {
    Bridge,
    Oxo,
    Hydroxy,
}

fn p67_2_2_single_replacement_candidates(
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    // P-67.2.2.1-.2, PDF pp. 716-718: replacement is a graph operation, not
    // a closed list of the fifteen displayed examples.  Generate every
    // one-site replacement admitted by the printed parent polyacid graphs so
    // unprinted S/Se/Te/N analogues use the same public kernel.
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();
    for parent_name in p67_2_1_finite_names() {
        candidates.extend(p67_2_2_single_replacement_candidates_for_parent(
            parent_name,
        )?);
    }
    Ok(candidates)
}

fn p67_2_2_homogeneous_multisite_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            if !name.contains(stem) {
                continue;
            }
            if let Some(candidate) =
                p67_2_2_homogeneous_multisite_candidates_for_parent(&parent_name)?
                    .into_iter()
                    .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_2_homogeneous_multisite_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count) {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let terminal_locant = if oxygen_bridged {
        2 * center_count - 1
    } else {
        center_count
    };
    let total_hydroxy = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .count();
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();

    for site_kind in [
        P6722SingleSiteKind::Bridge,
        P6722SingleSiteKind::Oxo,
        P6722SingleSiteKind::Hydroxy,
    ] {
        let mut sites_by_locant = Vec::<(usize, Vec<String>)>::new();
        for atom in &parent.atoms {
            let raw_locant = match site_kind {
                P6722SingleSiteKind::Bridge => atom
                    .id
                    .strip_prefix("bridge")
                    .and_then(|value| value.parse::<usize>().ok())
                    .map(|index| index * 2),
                P6722SingleSiteKind::Oxo => p67_ligand_indices(&atom.id, "oxo")
                    .map(|(center, _)| if oxygen_bridged { 2 * center - 1 } else { center }),
                P6722SingleSiteKind::Hydroxy => p67_ligand_indices(&atom.id, "oh")
                    .map(|(center, _)| if oxygen_bridged { 2 * center - 1 } else { center }),
            };
            let Some(raw_locant) = raw_locant else {
                continue;
            };
            if let Some((_, ids)) = sites_by_locant
                .iter_mut()
                .find(|(locant, _)| *locant == raw_locant)
            {
                ids.push(atom.id.clone());
            } else {
                sites_by_locant.push((raw_locant, vec![atom.id.clone()]));
            }
        }
        sites_by_locant.sort_by_key(|entry| entry.0);
        for (_, ids) in &mut sites_by_locant {
            ids.sort();
        }
        let available_sites = sites_by_locant
            .iter()
            .map(|(_, ids)| ids.len())
            .sum::<usize>();
        if available_sites < 2 {
            continue;
        }

        let mut distributions = vec![Vec::<usize>::new()];
        for (_, ids) in &sites_by_locant {
            let mut next = Vec::new();
            for distribution in distributions {
                for replacement_count in 0..=ids.len() {
                    let mut candidate = distribution.clone();
                    candidate.push(replacement_count);
                    next.push(candidate);
                }
            }
            distributions = next;
        }

        let replacements: &[(u8, u8, &str, Option<&str>)] = match site_kind {
            P6722SingleSiteKind::Bridge | P6722SingleSiteKind::Oxo => &[
                (16, 0, "thio", None),
                (34, 0, "seleno", None),
                (52, 0, "telluro", None),
                (7, 1, "imido", None),
            ],
            P6722SingleSiteKind::Hydroxy => &[
                (16, 1, "thio", Some("S")),
                (34, 1, "seleno", Some("Se")),
                (52, 1, "telluro", Some("Te")),
                (7, 2, "amido", None),
            ],
        };

        for counts in distributions {
            let replacement_total = counts.iter().sum::<usize>();
            if replacement_total < 2
                || (site_kind == P6722SingleSiteKind::Hydroxy
                    && replacement_total == total_hydroxy)
            {
                continue;
            }
            let locants = p67_2_2_multisite_locants(&sites_by_locant, &counts, false, terminal_locant);
            let reversed_locants =
                p67_2_2_multisite_locants(&sites_by_locant, &counts, true, terminal_locant);
            if locants > reversed_locants {
                continue;
            }
            let selected_ids = sites_by_locant
                .iter()
                .zip(&counts)
                .flat_map(|((_, ids), count)| ids.iter().take(*count).cloned())
                .collect::<Vec<_>>();
            for &(atomic_number, hydrogens, prefix, acid_symbol) in replacements {
                let mut graph = parent.clone();
                for selected_id in &selected_ids {
                    let replacement = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *selected_id)
                        .expect("cloned replacement site must exist");
                    replacement.atomic_number = atomic_number;
                    replacement.implicit_hydrogens = hydrogens;
                }
                graph.validate().map_err(invalid)?;
                let locant_text = p67_2_4_format_locants(&locants);
                let multiplier = p67_multiplying_prefix(replacement_total)?;
                let name = if let Some(symbol) = acid_symbol {
                    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
                        invalid(format!(
                            "P-67.2.1 parent lacks acid ending: {parent_name}"
                        ))
                    })?;
                    let acid_locants = locants
                        .iter()
                        .map(|locant| format!("{symbol}{locant}"))
                        .collect::<Vec<_>>()
                        .join(",");
                    format!(
                        "{locant_text}-{multiplier}{prefix}{stem} {acid_locants}-acid"
                    )
                } else {
                    format!("{locant_text}-{multiplier}{prefix}{parent_name}")
                };
                let duplicate = candidates
                    .iter()
                    .filter(|candidate| candidate.name == name)
                    .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
                if !duplicate {
                    candidates.push(P6722GeneratedCandidate { name, graph });
                }
            }
        }
    }
    for site_kind in [P6722SingleSiteKind::Bridge, P6722SingleSiteKind::Oxo] {
        let mut sites = parent
            .atoms
            .iter()
            .filter_map(|atom| {
                let locant = match site_kind {
                    P6722SingleSiteKind::Bridge => atom
                        .id
                        .strip_prefix("bridge")
                        .and_then(|value| value.parse::<usize>().ok())
                        .map(|index| index * 2),
                    P6722SingleSiteKind::Oxo => p67_ligand_indices(&atom.id, "oxo")
                        .map(|(center, _)| {
                            if oxygen_bridged {
                                2 * center - 1
                            } else {
                                center
                            }
                        }),
                    P6722SingleSiteKind::Hydroxy => None,
                }?;
                Some((locant, atom.id.clone()))
            })
            .collect::<Vec<_>>();
        sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
        if sites.len() < 2 {
            continue;
        }
        // Prefixes are already in alphabetical citation order.
        let replacements = [
            (7, 1, "imido"),
            (34, 0, "seleno"),
            (52, 0, "telluro"),
            (16, 0, "thio"),
        ];
        for first_kind in 0..replacements.len() {
            for second_kind in first_kind + 1..replacements.len() {
                for first_site in 0..sites.len() {
                    for second_site in 0..sites.len() {
                        if first_site == second_site {
                            continue;
                        }
                        let forward = [sites[first_site].0, sites[second_site].0];
                        let reflected = [
                            terminal_locant + 1 - sites[first_site].0,
                            terminal_locant + 1 - sites[second_site].0,
                        ];
                        if forward > reflected {
                            continue;
                        }
                        let (first_atomic_number, first_hydrogens, first_prefix) =
                            replacements[first_kind];
                        let (second_atomic_number, second_hydrogens, second_prefix) =
                            replacements[second_kind];
                        let mut graph = parent.clone();
                        for (site_index, atomic_number, hydrogens) in [
                            (first_site, first_atomic_number, first_hydrogens),
                            (second_site, second_atomic_number, second_hydrogens),
                        ] {
                            let replacement = graph
                                .atoms
                                .iter_mut()
                                .find(|atom| atom.id == sites[site_index].1)
                                .expect("cloned mixed replacement site must exist");
                            replacement.atomic_number = atomic_number;
                            replacement.implicit_hydrogens = hydrogens;
                        }
                        graph.validate().map_err(invalid)?;
                        let name = format!(
                            "{}-{first_prefix}-{}-{second_prefix}{parent_name}",
                            forward[0], forward[1]
                        );
                        let duplicate = candidates
                            .iter()
                            .filter(|candidate| candidate.name == name)
                            .any(|candidate| {
                                graphs_match(&candidate.graph, &graph).unwrap_or(false)
                            });
                        if !duplicate {
                            candidates.push(P6722GeneratedCandidate { name, graph });
                        }
                    }
                }
            }
        }
    }
    Ok(candidates)
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6722MixedSameRoleProfile {
    first_kind: usize,
    second_kind: usize,
    first_count: usize,
    total_count: usize,
    site_kind: P6722SingleSiteKind,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6722ThreeClassSameRoleProfile {
    kinds: [usize; 3],
    counts: [usize; 3],
    site_kind: P6722SingleSiteKind,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6722FourClassSameRoleProfile {
    counts: [usize; 4],
    site_kind: P6722SingleSiteKind,
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6722MixedCrossRoleProfile {
    role_counts: [[usize; 2]; 4],
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6722MixedAcidHydroxyProfile {
    amido_count: usize,
    chalcogen_counts: [usize; 3],
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6724MixedChalcogenProfile {
    role_counts: [[usize; 2]; 3],
}

#[derive(Clone, PartialEq, Eq)]
struct P6724ChalcogenMixedDerivativeProfile {
    chalcogen_role_counts: [[usize; 2]; 3],
    hydrazide_counts: Vec<usize>,
}

struct P6724ChalcogenMixedDerivativeLocants {
    profile: P6724ChalcogenMixedDerivativeProfile,
    hydrazide_locants: Vec<usize>,
    amide_locants: Vec<usize>,
    chalcogen_locants: [Vec<usize>; 3],
}

const P6722_MIXED_SAME_ROLE_REPLACEMENTS: &[(u8, u8, &str)] = &[
    (7, 1, "imido"),
    (34, 0, "seleno"),
    (52, 0, "telluro"),
    (16, 0, "thio"),
];

const P6722_ACID_CHALCOGEN_REPLACEMENTS: &[(u8, &str, &str)] = &[
    (34, "seleno", "Se"),
    (52, "telluro", "Te"),
    (16, "thio", "S"),
];

fn p67_2_2_mixed_same_role_candidates_for_parent(
    parent_name: &str,
    profile: P6722MixedSameRoleProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(3..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || profile.first_kind >= P6722_MIXED_SAME_ROLE_REPLACEMENTS.len()
        || profile.second_kind >= P6722_MIXED_SAME_ROLE_REPLACEMENTS.len()
        || profile.first_kind >= profile.second_kind
        || !(3..=8).contains(&profile.total_count)
        || profile.first_count == 0
        || profile.first_count >= profile.total_count
        || !matches!(
            profile.site_kind,
            P6722SingleSiteKind::Bridge | P6722SingleSiteKind::Oxo
        )
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut candidates = Vec::new();
    for site_kind in [profile.site_kind] {
        let mut sites = parent
            .atoms
            .iter()
            .filter_map(|atom| {
                let locant = match site_kind {
                    P6722SingleSiteKind::Bridge => atom
                        .id
                        .strip_prefix("bridge")
                        .and_then(|value| value.parse::<usize>().ok())
                        .map(|index| index * 2),
                    P6722SingleSiteKind::Oxo => p67_ligand_indices(&atom.id, "oxo")
                        .map(|(center, _)| 2 * center - 1),
                    P6722SingleSiteKind::Hydroxy => None,
                }?;
                Some((locant, atom.id.clone()))
            })
            .collect::<Vec<_>>();
        sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
        if sites.len() < 3 {
            continue;
        }
        let site_ids = sites
            .iter()
            .map(|(_, id)| id.clone())
            .collect::<Vec<_>>();
        for first_kind in [profile.first_kind] {
            for second_kind in [profile.second_kind] {
                for first_count in [profile.first_count] {
                    let second_count = profile.total_count - first_count;
                    for first_ids in p67_site_combinations(&site_ids, first_count) {
                        let remaining = site_ids
                            .iter()
                            .filter(|id| !first_ids.contains(id))
                            .cloned()
                            .collect::<Vec<_>>();
                        for second_ids in p67_site_combinations(&remaining, second_count) {
                            let mut first_locants = sites
                                .iter()
                                .filter(|(_, id)| first_ids.contains(id))
                                .map(|(locant, _)| *locant)
                                .collect::<Vec<_>>();
                            let mut second_locants = sites
                                .iter()
                                .filter(|(_, id)| second_ids.contains(id))
                                .map(|(locant, _)| *locant)
                                .collect::<Vec<_>>();
                            first_locants.sort_unstable();
                            second_locants.sort_unstable();
                            let mut reflected_first = first_locants
                                .iter()
                                .map(|locant| terminal_locant + 1 - locant)
                                .collect::<Vec<_>>();
                            let mut reflected_second = second_locants
                                .iter()
                                .map(|locant| terminal_locant + 1 - locant)
                                .collect::<Vec<_>>();
                            reflected_first.sort_unstable();
                            reflected_second.sort_unstable();
                            if (first_locants.clone(), second_locants.clone())
                                > (reflected_first, reflected_second)
                            {
                                continue;
                            }
                            let mut graph = parent.clone();
                            for (ids, replacement) in [
                                (&first_ids, P6722_MIXED_SAME_ROLE_REPLACEMENTS[first_kind]),
                                (&second_ids, P6722_MIXED_SAME_ROLE_REPLACEMENTS[second_kind]),
                            ] {
                                for id in ids {
                                    let atom = graph
                                        .atoms
                                        .iter_mut()
                                        .find(|atom| atom.id == *id)
                                        .expect("cloned mixed replacement site must exist");
                                    atom.atomic_number = replacement.0;
                                    atom.implicit_hydrogens = replacement.1;
                                }
                            }
                            graph.validate().map_err(invalid)?;
                            let name = format!(
                                "{}-{}{}-{}-{}{}{parent_name}",
                                p67_2_4_format_locants(&first_locants),
                                p67_multiplying_prefix(first_count)?,
                                P6722_MIXED_SAME_ROLE_REPLACEMENTS[first_kind].2,
                                p67_2_4_format_locants(&second_locants),
                                p67_multiplying_prefix(second_count)?,
                                P6722_MIXED_SAME_ROLE_REPLACEMENTS[second_kind].2,
                            );
                            let duplicate = candidates
                                .iter()
                                .filter(|candidate: &&P6722GeneratedCandidate| {
                                    candidate.name == name
                                })
                                .any(|candidate| {
                                    graphs_match(&candidate.graph, &graph).unwrap_or(false)
                                });
                            if !duplicate {
                                candidates.push(P6722GeneratedCandidate { name, graph });
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(candidates)
}

fn p67_2_2_mixed_same_role_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((profile, parent_name)) = p67_2_2_mixed_same_role_profile_from_name(name) else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(3..=8).contains(&p67_center_count(&parent.graph))
        || !parent_name.ends_with("phosphoric acid")
    {
        return Ok(None);
    }
    Ok(p67_2_2_mixed_same_role_candidates_for_parent(&parent_name, profile)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_2_mixed_same_role_profile_from_name(
    name: &str,
) -> Option<(P6722MixedSameRoleProfile, String)> {
    for first_kind in 0..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
        for second_kind in first_kind + 1..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
            for total_count in 3usize..=8 {
                for first_count in 1..total_count {
                    let second_count = total_count - first_count;
                    let first_word = format!(
                        "{}{}",
                        p67_multiplying_prefix(first_count).ok()?,
                        P6722_MIXED_SAME_ROLE_REPLACEMENTS[first_kind].2
                    );
                    let second_word = format!(
                        "{}{}",
                        p67_multiplying_prefix(second_count).ok()?,
                        P6722_MIXED_SAME_ROLE_REPLACEMENTS[second_kind].2
                    );
                    let first_marker = format!("-{first_word}-");
                    let Some((first_locants, remainder)) = name.split_once(&first_marker) else {
                        continue;
                    };
                    let second_marker = format!("-{second_word}");
                    let Some((second_locants, parent_name)) = remainder.split_once(&second_marker)
                    else {
                        continue;
                    };
                    if p67_2_2_numeric_locant_count(first_locants) != Some(first_count)
                        || p67_2_2_numeric_locant_count(second_locants) != Some(second_count)
                    {
                        continue;
                    }
                    let first_locant = first_locants
                        .split(',')
                        .next()
                        .and_then(|locant| locant.parse::<usize>().ok())?;
                    return Some((
                        P6722MixedSameRoleProfile {
                            first_kind,
                            second_kind,
                            first_count,
                            total_count,
                            site_kind: if first_locant % 2 == 0 {
                                P6722SingleSiteKind::Bridge
                            } else {
                                P6722SingleSiteKind::Oxo
                            },
                        },
                        parent_name.to_owned(),
                    ));
                }
            }
        }
    }
    None
}

fn p67_2_2_three_class_same_role_candidates_for_parent(
    parent_name: &str,
    profile: P6722ThreeClassSameRoleProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    let total_count = profile.counts.iter().sum::<usize>();
    if !(3..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || !(3..=8).contains(&total_count)
        || !profile.counts.iter().all(|count| *count > 0)
        || !(profile.kinds[0] < profile.kinds[1] && profile.kinds[1] < profile.kinds[2])
        || profile
            .kinds
            .iter()
            .any(|kind| *kind >= P6722_MIXED_SAME_ROLE_REPLACEMENTS.len())
        || !matches!(
            profile.site_kind,
            P6722SingleSiteKind::Bridge | P6722SingleSiteKind::Oxo
        )
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let locant = match profile.site_kind {
                P6722SingleSiteKind::Bridge => atom
                    .id
                    .strip_prefix("bridge")
                    .and_then(|value| value.parse::<usize>().ok())
                    .map(|index| index * 2),
                P6722SingleSiteKind::Oxo => {
                    p67_ligand_indices(&atom.id, "oxo").map(|(center, _)| 2 * center - 1)
                }
                P6722SingleSiteKind::Hydroxy => None,
            }?;
            Some((locant, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    if sites.len() < total_count {
        return Ok(Vec::new());
    }
    let site_ids = sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for first_ids in p67_site_combinations(&site_ids, profile.counts[0]) {
        let after_first = site_ids
            .iter()
            .filter(|id| !first_ids.contains(id))
            .cloned()
            .collect::<Vec<_>>();
        for second_ids in p67_site_combinations(&after_first, profile.counts[1]) {
            let after_second = after_first
                .iter()
                .filter(|id| !second_ids.contains(id))
                .cloned()
                .collect::<Vec<_>>();
            for third_ids in p67_site_combinations(&after_second, profile.counts[2]) {
                let selected = [&first_ids, &second_ids, &third_ids];
                let locants = selected.map(|ids| {
                    let mut values = sites
                        .iter()
                        .filter(|(_, id)| ids.contains(id))
                        .map(|(locant, _)| *locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                });
                let reflected = locants.clone().map(|values| {
                    let mut values = values
                        .iter()
                        .map(|locant| terminal_locant + 1 - locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                });
                if locants > reflected {
                    continue;
                }
                let mut graph = parent.clone();
                for index in 0..3 {
                    let replacement = P6722_MIXED_SAME_ROLE_REPLACEMENTS[profile.kinds[index]];
                    for id in selected[index] {
                        let atom = graph
                            .atoms
                            .iter_mut()
                            .find(|atom| atom.id == *id)
                            .expect("cloned three-class replacement site must exist");
                        atom.atomic_number = replacement.0;
                        atom.implicit_hydrogens = replacement.1;
                    }
                }
                graph.validate().map_err(invalid)?;
                let name = format!(
                    "{}-{}{}-{}-{}{}-{}-{}{}{parent_name}",
                    p67_2_4_format_locants(&locants[0]),
                    p67_multiplying_prefix(profile.counts[0])?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[profile.kinds[0]].2,
                    p67_2_4_format_locants(&locants[1]),
                    p67_multiplying_prefix(profile.counts[1])?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[profile.kinds[1]].2,
                    p67_2_4_format_locants(&locants[2]),
                    p67_multiplying_prefix(profile.counts[2])?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[profile.kinds[2]].2,
                );
                let duplicate = candidates
                    .iter()
                    .filter(|candidate: &&P6722GeneratedCandidate| candidate.name == name)
                    .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
                if !duplicate {
                    candidates.push(P6722GeneratedCandidate { name, graph });
                }
            }
        }
    }
    Ok(candidates)
}

fn p67_2_2_three_class_same_role_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((profile, parent_name)) = p67_2_2_three_class_same_role_profile_from_name(name) else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(3..=8).contains(&p67_center_count(&parent.graph))
        || !parent_name.ends_with("phosphoric acid")
    {
        return Ok(None);
    }
    Ok(p67_2_2_three_class_same_role_candidates_for_parent(&parent_name, profile)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_2_three_class_same_role_profile_from_name(
    name: &str,
) -> Option<(P6722ThreeClassSameRoleProfile, String)> {
    for first_kind in 0..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
        for second_kind in first_kind + 1..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
            for third_kind in second_kind + 1..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
                for total_count in 3usize..=8 {
                    for first_count in 1..total_count - 1 {
                        for second_count in 1..total_count - first_count {
                            let third_count = total_count - first_count - second_count;
                            let words = [
                                format!(
                                    "{}{}",
                                    p67_multiplying_prefix(first_count).ok()?,
                                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[first_kind].2
                                ),
                                format!(
                                    "{}{}",
                                    p67_multiplying_prefix(second_count).ok()?,
                                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[second_kind].2
                                ),
                                format!(
                                    "{}{}",
                                    p67_multiplying_prefix(third_count).ok()?,
                                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[third_kind].2
                                ),
                            ];
                            let Some((first_locants, after_first)) =
                                name.split_once(&format!("-{}-", words[0]))
                            else {
                                continue;
                            };
                            let Some((second_locants, after_second)) =
                                after_first.split_once(&format!("-{}-", words[1]))
                            else {
                                continue;
                            };
                            let Some((third_locants, parent_name)) =
                                after_second.split_once(&format!("-{}", words[2]))
                            else {
                                continue;
                            };
                            if p67_2_2_numeric_locant_count(first_locants) != Some(first_count)
                                || p67_2_2_numeric_locant_count(second_locants)
                                    != Some(second_count)
                                || p67_2_2_numeric_locant_count(third_locants)
                                    != Some(third_count)
                            {
                                continue;
                            }
                            let first_locant = first_locants
                                .split(',')
                                .next()
                                .and_then(|locant| locant.parse::<usize>().ok())?;
                            return Some((
                                P6722ThreeClassSameRoleProfile {
                                    kinds: [first_kind, second_kind, third_kind],
                                    counts: [first_count, second_count, third_count],
                                    site_kind: if first_locant % 2 == 0 {
                                        P6722SingleSiteKind::Bridge
                                    } else {
                                        P6722SingleSiteKind::Oxo
                                    },
                                },
                                parent_name.to_owned(),
                            ));
                        }
                    }
                }
            }
        }
    }
    None
}

fn p67_2_2_four_class_same_role_candidates_for_parent(
    parent_name: &str,
    profile: P6722FourClassSameRoleProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    let total_count = profile.counts.iter().sum::<usize>();
    if !(4..=8).contains(&total_count)
        || !(4..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || !profile.counts.iter().all(|count| *count > 0)
        || !matches!(
            profile.site_kind,
            P6722SingleSiteKind::Bridge | P6722SingleSiteKind::Oxo
        )
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let locant = match profile.site_kind {
                P6722SingleSiteKind::Bridge => atom
                    .id
                    .strip_prefix("bridge")
                    .and_then(|value| value.parse::<usize>().ok())
                    .map(|index| index * 2),
                P6722SingleSiteKind::Oxo => {
                    p67_ligand_indices(&atom.id, "oxo").map(|(center, _)| 2 * center - 1)
                }
                P6722SingleSiteKind::Hydroxy => None,
            }?;
            Some((locant, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    if sites.len() < total_count {
        return Ok(Vec::new());
    }
    let site_ids = sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let mut candidates = Vec::new();
    for selected in p67_2_2_disjoint_site_selections(&site_ids, &profile.counts) {
        let locants = selected
            .iter()
            .map(|ids| {
                let mut values = sites
                    .iter()
                    .filter(|(_, id)| ids.contains(id))
                    .map(|(locant, _)| *locant)
                    .collect::<Vec<_>>();
                values.sort_unstable();
                values
            })
            .collect::<Vec<_>>();
        let reflected = locants
            .iter()
            .map(|values| {
                let mut values = values
                    .iter()
                    .map(|locant| terminal_locant + 1 - locant)
                    .collect::<Vec<_>>();
                values.sort_unstable();
                values
            })
            .collect::<Vec<_>>();
        if locants > reflected {
            continue;
        }
        let mut graph = parent.clone();
        for kind in 0..4 {
            let replacement = P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind];
            for id in &selected[kind] {
                let atom = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *id)
                    .expect("cloned four-class replacement site must exist");
                atom.atomic_number = replacement.0;
                atom.implicit_hydrogens = replacement.1;
            }
        }
        graph.validate().map_err(invalid)?;
        let name = (0..4)
            .map(|kind| {
                Ok(format!(
                    "{}-{}{}",
                    p67_2_4_format_locants(&locants[kind]),
                    p67_multiplying_prefix(profile.counts[kind])?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2,
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?
            .join("-")
            + parent_name;
        let duplicate = candidates
            .iter()
            .filter(|candidate: &&P6722GeneratedCandidate| candidate.name == name)
            .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
        if !duplicate {
            candidates.push(P6722GeneratedCandidate { name, graph });
        }
    }
    Ok(candidates)
}

fn p67_2_2_disjoint_site_selections(
    available: &[String],
    counts: &[usize],
) -> Vec<Vec<Vec<String>>> {
    let Some((&count, remaining_counts)) = counts.split_first() else {
        return vec![Vec::new()];
    };
    let mut selections = Vec::new();
    for selected in p67_site_combinations(available, count) {
        let remaining = available
            .iter()
            .filter(|id| !selected.contains(id))
            .cloned()
            .collect::<Vec<_>>();
        for mut tail in p67_2_2_disjoint_site_selections(&remaining, remaining_counts) {
            let mut groups = vec![selected.clone()];
            groups.append(&mut tail);
            selections.push(groups);
        }
    }
    selections
}

fn p67_2_2_four_class_same_role_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((profile, parent_name)) = p67_2_2_four_class_same_role_profile_from_name(name) else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(4..=8).contains(&p67_center_count(&parent.graph))
        || !parent_name.ends_with("phosphoric acid")
    {
        return Ok(None);
    }
    Ok(p67_2_2_four_class_same_role_candidates_for_parent(&parent_name, profile)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_2_four_class_same_role_profile_from_name(
    name: &str,
) -> Option<(P6722FourClassSameRoleProfile, String)> {
    for total_count in 4usize..=8 {
        for first_count in 1..total_count - 2 {
            for second_count in 1..total_count - first_count - 1 {
                for third_count in 1..total_count - first_count - second_count {
                    let fourth_count = total_count - first_count - second_count - third_count;
                    let counts = [first_count, second_count, third_count, fourth_count];
                    let words = (0..4)
                        .map(|kind| {
                            Some(format!(
                            "{}{}",
                            p67_multiplying_prefix(counts[kind]).ok()?,
                            P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2
                            ))
                        })
                        .collect::<Option<Vec<_>>>()?;
                    let Some((first_locants, after_first)) =
                        name.split_once(&format!("-{}-", words[0]))
                    else {
                        continue;
                    };
                    let Some((second_locants, after_second)) =
                        after_first.split_once(&format!("-{}-", words[1]))
                    else {
                        continue;
                    };
                    let Some((third_locants, after_third)) =
                        after_second.split_once(&format!("-{}-", words[2]))
                    else {
                        continue;
                    };
                    let Some((fourth_locants, parent_name)) =
                        after_third.split_once(&format!("-{}", words[3]))
                    else {
                        continue;
                    };
                    let locant_texts = [
                        first_locants,
                        second_locants,
                        third_locants,
                        fourth_locants,
                    ];
                    if !(0..4).all(|index| {
                        p67_2_2_numeric_locant_count(locant_texts[index]) == Some(counts[index])
                    }) {
                        continue;
                    }
                    let first_locant = first_locants
                        .split(',')
                        .next()
                        .and_then(|locant| locant.parse::<usize>().ok())?;
                    return Some((
                        P6722FourClassSameRoleProfile {
                            counts,
                            site_kind: if first_locant % 2 == 0 {
                                P6722SingleSiteKind::Bridge
                            } else {
                                P6722SingleSiteKind::Oxo
                            },
                        },
                        parent_name.to_owned(),
                    ));
                }
            }
        }
    }
    None
}

fn p67_2_2_numeric_locant_count(text: &str) -> Option<usize> {
    let locants = text.split(',').collect::<Vec<_>>();
    locants
        .iter()
        .all(|locant| !locant.is_empty() && locant.parse::<usize>().is_ok())
        .then_some(locants.len())
}

fn p67_2_2_mixed_same_role_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6722MixedSameRoleProfile> {
    let (counts, replacement_total, site_kind) =
        p67_2_2_same_role_replacement_counts_from_graph(graph)?;
    let present = counts
        .iter()
        .enumerate()
        .filter(|(_, count)| **count > 0)
        .collect::<Vec<_>>();
    if present.len() != 2 {
        return None;
    }
    Some(P6722MixedSameRoleProfile {
        first_kind: present[0].0,
        second_kind: present[1].0,
        first_count: *present[0].1,
        total_count: replacement_total,
        site_kind,
    })
}

fn p67_2_2_three_class_same_role_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6722ThreeClassSameRoleProfile> {
    let (counts, _, site_kind) = p67_2_2_same_role_replacement_counts_from_graph(graph)?;
    let present = counts
        .iter()
        .enumerate()
        .filter(|(_, count)| **count > 0)
        .collect::<Vec<_>>();
    if present.len() != 3 {
        return None;
    }
    Some(P6722ThreeClassSameRoleProfile {
        kinds: [present[0].0, present[1].0, present[2].0],
        counts: [*present[0].1, *present[1].1, *present[2].1],
        site_kind,
    })
}

fn p67_2_2_four_class_same_role_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6722FourClassSameRoleProfile> {
    let (counts, _, site_kind) = p67_2_2_same_role_replacement_counts_from_graph(graph)?;
    counts.iter().all(|count| *count > 0).then_some(
        P6722FourClassSameRoleProfile {
            counts,
            site_kind,
        },
    )
}

fn p67_2_2_same_role_replacement_counts_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<([usize; 4], usize, P6722SingleSiteKind)> {
    let mut counts = [0usize; 4];
    let mut common_site_kind = None;
    let mut replacement_total = 0usize;
    for atom in &graph.atoms {
        let Some(kind_index) = P6722_MIXED_SAME_ROLE_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number)
        else {
            continue;
        };
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let neighbor_id = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .find(|candidate| candidate.id == *neighbor_id)
                    .filter(|neighbor| neighbor.atomic_number == 15)
                    .map(|_| bond.kind)
            })
            .collect::<Vec<_>>();
        let site_kind = match phosphorus_bonds.as_slice() {
            [BondKind::Double] => P6722SingleSiteKind::Oxo,
            [BondKind::Single, BondKind::Single] => P6722SingleSiteKind::Bridge,
            _ => continue,
        };
        if common_site_kind.is_some_and(|common| common != site_kind) {
            return None;
        }
        common_site_kind = Some(site_kind);
        counts[kind_index] += 1;
        replacement_total += 1;
    }
    if !(3..=8).contains(&replacement_total) {
        return None;
    }
    Some((counts, replacement_total, common_site_kind?))
}

fn p67_2_2_multisite_locants(
    sites_by_locant: &[(usize, Vec<String>)],
    counts: &[usize],
    reversed: bool,
    terminal_locant: usize,
) -> Vec<usize> {
    let mut locants = sites_by_locant
        .iter()
        .zip(counts)
        .flat_map(|((locant, _), count)| {
            let locant = if reversed {
                terminal_locant + 1 - locant
            } else {
                *locant
            };
            std::iter::repeat_n(locant, *count)
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn p67_2_2_higher_single_replacement_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((locant, tail)) = name.split_once('-') else {
        return Ok(None);
    };
    if locant.parse::<usize>().is_err() {
        return Ok(None);
    }
    for (prefix, acid_symbol) in [
        ("telluro", Some("Te")),
        ("seleno", Some("Se")),
        ("thio", Some("S")),
        ("imido", None),
        ("amido", None),
    ] {
        let Some(remainder) = tail.strip_prefix(prefix) else {
            continue;
        };
        let acid_suffix = acid_symbol.map(|symbol| format!(" {symbol}{locant}-acid"));
        let parent_name = match acid_suffix.as_deref() {
            Some(suffix) if remainder.ends_with(suffix) => {
                format!("{} acid", remainder.trim_end_matches(suffix))
            }
            _ => remainder.to_owned(),
        };
        let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
            continue;
        };
        let center_count = parent
            .graph
            .atoms
            .iter()
            .filter_map(|atom| atom.id.strip_prefix('e')?.parse::<usize>().ok())
            .max()
            .unwrap_or(0);
        if !p67_2_1_higher_names_for_center_count(center_count)?
            .iter()
            .any(|candidate| candidate == &parent_name)
        {
            continue;
        }
        return Ok(
            p67_2_2_single_replacement_candidates_for_parent(&parent_name)?
                .into_iter()
                .find(|candidate| candidate.name == name)
                .map(|candidate| candidate.graph),
        );
    }
    Ok(None)
}

fn p67_2_2_single_replacement_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = parent
        .atoms
        .iter()
        .filter_map(|atom| atom.id.strip_prefix('e')?.parse::<usize>().ok())
        .max()
        .unwrap_or(0);
    let mut candidates = Vec::new();
    for atom in &parent.atoms {
        let (site_kind, raw_locant) = if let Some(index) = atom
            .id
            .strip_prefix("bridge")
            .and_then(|value| value.parse::<usize>().ok())
        {
            (P6722SingleSiteKind::Bridge, index * 2)
        } else if let Some((center, _)) = p67_ligand_indices(&atom.id, "oxo") {
            (P6722SingleSiteKind::Oxo, center * 2 - 1)
        } else if let Some((center, _)) = p67_ligand_indices(&atom.id, "oh") {
            (P6722SingleSiteKind::Hydroxy, center * 2 - 1)
        } else {
            continue;
        };
        let reflected = center_count * 2 - raw_locant;
        let locant = raw_locant.min(reflected);
        let replacements: &[(u8, u8, &str, Option<&str>)] = match site_kind {
            P6722SingleSiteKind::Bridge | P6722SingleSiteKind::Oxo => &[
                (16, 0, "thio", None),
                (34, 0, "seleno", None),
                (52, 0, "telluro", None),
                (7, 1, "imido", None),
            ],
            P6722SingleSiteKind::Hydroxy => &[
                (16, 1, "thio", Some("S")),
                (34, 1, "seleno", Some("Se")),
                (52, 1, "telluro", Some("Te")),
                (7, 2, "amido", None),
            ],
        };
        for &(atomic_number, hydrogens, prefix, acid_symbol) in replacements {
            let mut graph = parent.clone();
            let replacement = graph
                .atoms
                .iter_mut()
                .find(|candidate| candidate.id == atom.id)
                .expect("cloned P-67.2.1 atom must remain present");
            replacement.atomic_number = atomic_number;
            replacement.implicit_hydrogens = hydrogens;
            let mut name = format!("{locant}-{prefix}{parent_name}");
            if let Some(symbol) = acid_symbol {
                let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
                    invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
                })?;
                name = format!("{locant}-{prefix}{stem} {symbol}{locant}-acid");
            }
            graph.validate().map_err(invalid)?;
            if !candidates.iter().any(|candidate: &P6722GeneratedCandidate| {
                candidate.name == name && candidate.graph == graph
            }) {
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
        }
    }
    Ok(candidates)
}

fn p67_ligand_indices(id: &str, prefix: &str) -> Option<(usize, usize)> {
    let suffix = id.strip_prefix(prefix)?;
    let (center, ligand) = suffix.split_once('_')?;
    Some((center.parse().ok()?, ligand.parse().ok()?))
}

pub fn name_p67_2_3_acid_halide_or_pseudohalide(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    for name in P6723_NAMES {
        let target = p67_2_3_graph(name).expect("P-67.2.3 source name must have a graph");
        if graphs_match(graph, &target)? {
            return Ok(result(
                name,
                "P-67.2.3",
                "en.iupac2013.p-67.2.3",
                "required complete OH replacement, selected the functional-class derivative, and applied halide-before-pseudohalide seniority with alphabetical halide order",
            ));
        }
    }
    let mut center_count = p67_center_count(graph);
    if center_count == 0 {
        center_count = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 15)
            .count();
    }
    if center_count <= 3 {
        for candidate in p67_2_3_uniform_derivative_candidates()? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.3",
                    "en.iupac2013.p-67.2.3",
                    "replaced every acid hydroxy group of the retained polyacid by the same halide or pseudohalide and formed the multiplied functional-class name",
                ));
            }
        }
    }
    for parent_name in p67_2_1_higher_names_for_center_count(center_count)? {
        for candidate in p67_2_3_uniform_derivative_candidates_for_parent(&parent_name)? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.3",
                    "en.iupac2013.p-67.2.3",
                    "replaced every acid hydroxy group of a generated higher polyacid by the same halide or pseudohalide and formed the multiplied functional-class name",
                ));
            }
        }
    }
    if center_count <= 8
        && let Some(profile) = p67_2_3_multiclass_profile_from_graph(graph)
    {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            for candidate in p67_2_3_multiclass_candidates_for_parent(&parent_name, profile)? {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.3",
                        "en.iupac2013.p-67.2.3",
                        "replaced every acid hydroxy group by three or more derivative classes, cited every class in the prescribed seniority order with independent locants and multipliers, and oriented the chain by that ordered locant tuple",
                    ));
                }
            }
        }
    }
    if (9..=64).contains(&center_count)
        && let Some(candidate) = p67_2_3_higher_phosphoric_mixed_candidate_from_graph(graph)?
    {
        return Ok(result(
            &candidate.name,
            "P-67.2.3",
            "en.iupac2013.p-67.2.3",
            "read every halide and pseudohalide class with its exact acid-site locants from the higher phosphoric chain, applied the prescribed class seniority to orient the chain, and verified one rebuilt derivative graph",
        ));
    }
    if center_count <= 8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            for candidate in p67_2_3_multisite_binary_edge_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.3",
                        "en.iupac2013.p-67.2.3",
                        "replaced every acid hydroxy group by two derivative classes, assigned one class to a single edge site set, and oriented the chain by the senior class locant sequence",
                    ));
                }
            }
        }
    }
    for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
        for candidate in p67_2_3_two_site_mixed_candidates_for_parent(&parent_name)? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.3",
                    "en.iupac2013.p-67.2.3",
                    "replaced both terminal acid hydroxy groups by distinct halide or pseudohalide classes and gave the lower locant to the senior class in the prescribed sequence",
                ));
            }
        }
    }
    Err(unsupported(
        "not one of the graph-backed P-67.2.3 acid halide or pseudohalide structures",
        "P-67.2.3",
    ))
}

pub fn parse_p67_2_3_acid_halide_or_pseudohalide(
    name: &str,
) -> Result<P672DerivativeParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.3 name has surrounding whitespace or is empty",
        ));
    }
    let graph = p67_2_3_graph(name)
        .or_else(|| p67_2_3_higher_uniform_derivative_graph(name).ok().flatten())
        .or_else(|| {
            p67_2_3_uniform_derivative_candidates()
                .ok()?
                .into_iter()
                .find(|candidate| candidate.name == name)
                .map(|candidate| candidate.graph)
        })
        .or_else(|| {
            p67_2_3_higher_phosphoric_mixed_candidate_from_name(name)
                .ok()
                .flatten()
                .map(|candidate| candidate.graph)
        })
        .or_else(|| p67_2_3_multiclass_derivative_graph(name).ok().flatten())
        .or_else(|| {
            p67_2_3_multisite_binary_edge_derivative_graph(name)
                .ok()
                .flatten()
        })
        .or_else(|| p67_2_3_two_site_mixed_derivative_graph(name).ok().flatten())
        .ok_or_else(|| unsupported("not a P-67.2.3 acid halide or pseudohalide name", "P-67.2.3"))?;
    let named = name_p67_2_3_acid_halide_or_pseudohalide(&graph)?;
    Ok(P672DerivativeParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum P6723UniformDerivative {
    Halide(u8, &'static str),
    Azide,
    Cyanide,
    Isocyanide,
    Isocyanate(u8, &'static str),
}

const P6723_UNIFORM_DERIVATIVES: &[P6723UniformDerivative] = &[
    P6723UniformDerivative::Halide(9, "fluoride"),
    P6723UniformDerivative::Halide(17, "chloride"),
    P6723UniformDerivative::Halide(35, "bromide"),
    P6723UniformDerivative::Halide(53, "iodide"),
    P6723UniformDerivative::Azide,
    P6723UniformDerivative::Cyanide,
    P6723UniformDerivative::Isocyanide,
    P6723UniformDerivative::Isocyanate(8, "isocyanate"),
    P6723UniformDerivative::Isocyanate(16, "isothiocyanate"),
    P6723UniformDerivative::Isocyanate(34, "isoselenocyanate"),
    P6723UniformDerivative::Isocyanate(52, "isotellurocyanate"),
];

// P-67.2.3, PDF p. 718: halides are cited alphabetically, followed by the
// pseudohalides in this explicit sequence. Array position is the seniority
// rank used to orient a mixed derivative.
const P6723_MIXED_DERIVATIVE_PRIORITY: &[P6723UniformDerivative] = &[
    P6723UniformDerivative::Halide(35, "bromide"),
    P6723UniformDerivative::Halide(17, "chloride"),
    P6723UniformDerivative::Halide(9, "fluoride"),
    P6723UniformDerivative::Halide(53, "iodide"),
    P6723UniformDerivative::Azide,
    P6723UniformDerivative::Cyanide,
    P6723UniformDerivative::Isocyanide,
    P6723UniformDerivative::Isocyanate(8, "isocyanate"),
    P6723UniformDerivative::Isocyanate(16, "isothiocyanate"),
    P6723UniformDerivative::Isocyanate(34, "isoselenocyanate"),
    P6723UniformDerivative::Isocyanate(52, "isotellurocyanate"),
];

fn p67_2_3_derivative_class(derivative: P6723UniformDerivative) -> &'static str {
    match derivative {
        P6723UniformDerivative::Halide(_, class)
        | P6723UniformDerivative::Isocyanate(_, class) => class,
        P6723UniformDerivative::Azide => "azide",
        P6723UniformDerivative::Cyanide => "cyanide",
        P6723UniformDerivative::Isocyanide => "isocyanide",
    }
}

fn p67_2_3_parse_exact_class_locants(
    class_text: &str,
    center_count: usize,
) -> Option<[Vec<usize>; 11]> {
    let total_sites = center_count + 2;
    let terminal_locant = 2 * center_count - 1;
    let mut result: [Vec<usize>; 11] = std::array::from_fn(|_| Vec::new());
    let mut previous_class = None;
    for segment in class_text.split_whitespace() {
        let (locant_text, class_word) = segment.split_once('-')?;
        let locants = locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        if locants.is_empty()
            || locants.windows(2).any(|pair| pair[0] > pair[1])
            || locants
                .iter()
                .any(|locant| locant % 2 == 0 || !(1..=terminal_locant).contains(locant))
        {
            return None;
        }
        let class_index = P6723_MIXED_DERIVATIVE_PRIORITY
            .iter()
            .enumerate()
            .find_map(|(index, derivative)| {
                let expected = format!(
                    "{}{}",
                    p67_multiplying_prefix(locants.len()).ok()?,
                    p67_2_3_derivative_class(*derivative)
                );
                (class_word == expected).then_some(index)
            })?;
        if previous_class.is_some_and(|previous| class_index <= previous)
            || !result[class_index].is_empty()
        {
            return None;
        }
        result[class_index] = locants;
        previous_class = Some(class_index);
    }
    if result.iter().filter(|locants| !locants.is_empty()).count() < 2
        || result.iter().map(Vec::len).sum::<usize>() != total_sites
    {
        return None;
    }
    let mut occupied = vec![0usize; center_count];
    for locant in result.iter().flatten() {
        occupied[(locant - 1) / 2] += 1;
    }
    if occupied.iter().enumerate().any(|(index, count)| {
        *count
            != if index == 0 || index + 1 == center_count {
                2
            } else {
                1
            }
    }) {
        return None;
    }
    let mirrored: [Vec<usize>; 11] = std::array::from_fn(|class_index| {
        let mut locants = result[class_index]
            .iter()
            .map(|locant| 2 * center_count - locant)
            .collect::<Vec<_>>();
        locants.sort_unstable();
        locants
    });
    (result <= mirrored).then_some(result)
}

fn p67_2_3_higher_phosphoric_mixed_candidate(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    class_locants: &[Vec<usize>; 11],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(None);
    }
    let mut hydroxy_by_center = p67_2_4_parent_hydroxy_by_center(parent, center_count);
    for sites in &mut hydroxy_by_center {
        sites.sort();
    }
    if hydroxy_by_center.iter().map(Vec::len).sum::<usize>() != center_count + 2 {
        return Ok(None);
    }
    let mut classes_by_center = vec![Vec::<usize>::new(); center_count];
    for (class_index, locants) in class_locants.iter().enumerate() {
        for locant in locants {
            if *locant == 0 || locant % 2 == 0 || *locant > 2 * center_count - 1 {
                return Ok(None);
            }
            classes_by_center[(locant - 1) / 2].push(class_index);
        }
    }
    if classes_by_center
        .iter()
        .zip(&hydroxy_by_center)
        .any(|(classes, sites)| classes.len() != sites.len())
    {
        return Ok(None);
    }
    let mut graph = parent.clone();
    let mut serial = 1usize;
    for (center_index, classes) in classes_by_center.iter_mut().enumerate() {
        classes.sort_unstable();
        for (site_index, class_index) in classes.iter().enumerate() {
            p67_2_3_replace_hydroxy(
                &mut graph,
                &hydroxy_by_center[center_index][site_index],
                P6723_MIXED_DERIVATIVE_PRIORITY[*class_index],
                serial,
            )?;
            serial += 1;
        }
    }
    graph.validate().map_err(invalid)?;
    let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
    let class_parts = class_locants
        .iter()
        .enumerate()
        .filter(|(_, locants)| !locants.is_empty())
        .map(|(class_index, locants)| {
            Ok(format!(
                "{}-{}{}",
                p67_2_4_format_locants(locants),
                p67_multiplying_prefix(locants.len())?,
                p67_2_3_derivative_class(P6723_MIXED_DERIVATIVE_PRIORITY[class_index])
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    Ok(Some(P6722GeneratedCandidate {
        name: format!("{stem} {}", class_parts.join(" ")),
        graph,
    }))
}

fn p67_2_3_higher_phosphoric_mixed_candidate_from_name(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    for center_count in 9..=64 {
        let parent_name = format!(
            "{}phosphoric acid",
            basic_numerical_term(center_count).map_err(invalid)?
        );
        let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
        let Some(class_text) = name.strip_prefix(&format!("{stem} ")) else {
            continue;
        };
        let Some(class_locants) = p67_2_3_parse_exact_class_locants(class_text, center_count)
        else {
            continue;
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        let Some(candidate) = p67_2_3_higher_phosphoric_mixed_candidate(
            &parent_name,
            &parent,
            &class_locants,
        )? else {
            continue;
        };
        return Ok((candidate.name == name).then_some(candidate));
    }
    Ok(None)
}

fn p67_2_3_terminal_class_index(
    graph: &ChemicalGraphV1,
    phosphorus_id: &str,
    terminal_id: &str,
) -> Option<usize> {
    let terminal = graph.atoms.iter().find(|atom| atom.id == terminal_id)?;
    let other_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(&terminal.id))
        .filter(|bond| !bond.atoms.contains(&phosphorus_id.to_string()))
        .collect::<Vec<_>>();
    match terminal.atomic_number {
        35 if other_bonds.is_empty() => Some(0),
        17 if other_bonds.is_empty() => Some(1),
        9 if other_bonds.is_empty() => Some(2),
        53 if other_bonds.is_empty() => Some(3),
        6 if p67_2_3_terminal_triple_neighbor(graph, terminal_id, 7) => Some(5),
        7 if p67_2_3_terminal_triple_neighbor(graph, terminal_id, 6) => Some(6),
        7 => p67_2_3_nitrogen_terminal_class(graph, terminal_id),
        _ => None,
    }
}

fn p67_2_3_higher_phosphoric_mixed_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if !(9..=64).contains(&forward.len()) {
        return Ok(None);
    }
    let profile_for_order = |order: &[String]| -> Option<[Vec<usize>; 11]> {
        let phosphorus_ids = order.iter().map(String::as_str).collect::<HashSet<_>>();
        let mut profile: [Vec<usize>; 11] = std::array::from_fn(|_| Vec::new());
        for (center_index, phosphorus_id) in order.iter().enumerate() {
            let locant = 2 * center_index + 1;
            for bond in graph.bonds.iter().filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id)
            }) {
                let terminal_id = if bond.atoms[0] == *phosphorus_id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                if phosphorus_ids.contains(terminal_id.as_str()) {
                    continue;
                }
                if let Some(class_index) =
                    p67_2_3_terminal_class_index(graph, phosphorus_id, terminal_id)
                {
                    profile[class_index].push(locant);
                }
            }
        }
        let class_count = profile.iter().filter(|locants| !locants.is_empty()).count();
        let site_count = profile.iter().map(Vec::len).sum::<usize>();
        (class_count >= 2 && site_count == order.len() + 2).then_some(profile)
    };
    let Some(forward_profile) = profile_for_order(&forward) else {
        return Ok(None);
    };
    let Some(reverse_profile) = profile_for_order(&reverse) else {
        return Ok(None);
    };
    let class_locants = if reverse_profile < forward_profile {
        reverse_profile
    } else {
        forward_profile
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) = p67_2_3_higher_phosphoric_mixed_candidate(
        &parent_name,
        &parent,
        &class_locants,
    )? else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_3_multiclass_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            let Some(class_text) = name.strip_prefix(&format!("{stem} ")) else {
                continue;
            };
            let total_sites = parse_p67_2_1_polyacid(&parent_name)?
                .graph
                .atoms
                .iter()
                .filter(|atom| atom.id.starts_with("oh"))
                .count();
            let Some(profile) = p67_2_3_multiclass_profile_from_name(class_text, total_sites)
            else {
                continue;
            };
            if let Some(candidate) =
                p67_2_3_multiclass_candidates_for_parent(&parent_name, profile)?
                    .into_iter()
                    .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_3_multiclass_profile_from_name(
    class_text: &str,
    total_sites: usize,
) -> Option<P6723MulticlassProfile> {
    let mut counts = [0usize; 11];
    let mut last_index = None;
    for segment in class_text.split_whitespace() {
        let (locants, class_word) = segment.split_once('-')?;
        let locant_count = p67_2_2_numeric_locant_count(locants)?;
        let mut matched = None;
        for (index, derivative) in P6723_MIXED_DERIVATIVE_PRIORITY.iter().enumerate() {
            for count in 1..=total_sites {
                let expected = format!(
                    "{}{}",
                    p67_multiplying_prefix(count).ok()?,
                    p67_2_3_derivative_class(*derivative)
                );
                if class_word == expected && locant_count == count {
                    matched = Some((index, count));
                    break;
                }
            }
            if matched.is_some() {
                break;
            }
        }
        let (index, count) = matched?;
        if last_index.is_some_and(|previous| index <= previous) || counts[index] != 0 {
            return None;
        }
        counts[index] = count;
        last_index = Some(index);
    }
    if counts.iter().filter(|count| **count > 0).count() < 3
        || counts.iter().sum::<usize>() != total_sites
    {
        return None;
    }
    Some(P6723MulticlassProfile { counts })
}

fn p67_2_3_multiclass_candidates_for_parent(
    parent_name: &str,
    profile: P6723MulticlassProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count)
        || profile.counts.iter().filter(|count| **count > 0).count() < 3
    {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((center, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    if profile.counts.iter().sum::<usize>() != sites.len() {
        return Ok(Vec::new());
    }
    let active = profile
        .counts
        .iter()
        .enumerate()
        .filter_map(|(index, count)| (*count > 0).then_some((index, *count)))
        .collect::<Vec<_>>();
    let site_ids = sites.iter().map(|(_, id)| id.clone()).collect::<Vec<_>>();
    let selection_counts = active.iter().map(|(_, count)| *count).collect::<Vec<_>>();
    let terminal_locant = if oxygen_bridged {
        2 * center_count - 1
    } else {
        center_count
    };
    let reflect = |locants: &[usize]| {
        let mut reflected = locants
            .iter()
            .map(|locant| terminal_locant + 1 - locant)
            .collect::<Vec<_>>();
        reflected.sort_unstable();
        reflected
    };
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut candidates = Vec::new();
    let mut seen_locant_vectors = HashSet::new();
    for selected in p67_2_2_disjoint_site_selections(&site_ids, &selection_counts) {
        let locant_vectors = selected
            .iter()
            .map(|group| {
                let mut locants = sites
                    .iter()
                    .filter(|(_, id)| group.contains(id))
                    .map(|(center, _)| if oxygen_bridged { 2 * center - 1 } else { *center })
                    .collect::<Vec<_>>();
                locants.sort_unstable();
                locants
            })
            .collect::<Vec<_>>();
        let reflected_vectors = locant_vectors
            .iter()
            .map(|locants| reflect(locants))
            .collect::<Vec<_>>();
        if locant_vectors > reflected_vectors {
            continue;
        }
        // Acid hydroxy atoms at the same chain center are constitutionally
        // interchangeable.  Partitioning their internal graph IDs produces
        // the same locant profile many times, so reject those duplicates
        // before graph construction and isomorphism checks.
        if !seen_locant_vectors.insert(locant_vectors.clone()) {
            continue;
        }
        let mut graph = parent.clone();
        let mut serial = 1usize;
        for (active_position, (class_index, _)) in active.iter().enumerate() {
            for id in &selected[active_position] {
                p67_2_3_replace_hydroxy(
                    &mut graph,
                    id,
                    P6723_MIXED_DERIVATIVE_PRIORITY[*class_index],
                    serial,
                )?;
                serial += 1;
            }
        }
        graph.validate().map_err(invalid)?;
        let class_parts = active
            .iter()
            .enumerate()
            .map(|(active_position, (class_index, count))| {
                Ok(format!(
                    "{}-{}{}",
                    p67_2_4_format_locants(&locant_vectors[active_position]),
                    p67_multiplying_prefix(*count)?,
                    p67_2_3_derivative_class(
                        P6723_MIXED_DERIVATIVE_PRIORITY[*class_index]
                    )
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        let name = format!("{stem} {}", class_parts.join(" "));
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_3_multiclass_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6723MulticlassProfile> {
    let phosphorus_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    if !(2..=8).contains(&phosphorus_ids.len()) {
        return None;
    }
    let mut counts = [0usize; 11];
    for bond in graph.bonds.iter().filter(|bond| bond.kind == BondKind::Single) {
        let (phosphorus, terminal) = if phosphorus_ids.contains(bond.atoms[0].as_str()) {
            (bond.atoms[0].as_str(), bond.atoms[1].as_str())
        } else if phosphorus_ids.contains(bond.atoms[1].as_str()) {
            (bond.atoms[1].as_str(), bond.atoms[0].as_str())
        } else {
            continue;
        };
        if phosphorus_ids.contains(terminal) {
            continue;
        }
        let terminal_atom = graph.atoms.iter().find(|atom| atom.id == terminal)?;
        let other_bonds = graph
            .bonds
            .iter()
            .filter(|candidate| candidate.atoms.contains(&terminal_atom.id))
            .filter(|candidate| !candidate.atoms.contains(&phosphorus.to_string()))
            .collect::<Vec<_>>();
        let class_index = match terminal_atom.atomic_number {
            35 if other_bonds.is_empty() => Some(0),
            17 if other_bonds.is_empty() => Some(1),
            9 if other_bonds.is_empty() => Some(2),
            53 if other_bonds.is_empty() => Some(3),
            6 => p67_2_3_terminal_triple_neighbor(graph, terminal, 7).then_some(5),
            7 if p67_2_3_terminal_triple_neighbor(graph, terminal, 6) => Some(6),
            7 => p67_2_3_nitrogen_terminal_class(graph, terminal),
            _ => None,
        };
        if let Some(class_index) = class_index {
            counts[class_index] += 1;
        }
    }
    if counts.iter().filter(|count| **count > 0).count() < 3 {
        return None;
    }
    Some(P6723MulticlassProfile { counts })
}

fn p67_2_3_terminal_triple_neighbor(
    graph: &ChemicalGraphV1,
    atom_id: &str,
    atomic_number: u8,
) -> bool {
    graph.bonds.iter().any(|bond| {
        if bond.kind != BondKind::Triple {
            return false;
        }
        let other = if bond.atoms[0] == atom_id {
            bond.atoms[1].as_str()
        } else if bond.atoms[1] == atom_id {
            bond.atoms[0].as_str()
        } else {
            return false;
        };
        graph
            .atoms
            .iter()
            .any(|atom| atom.id == other && atom.atomic_number == atomic_number)
    })
}

fn p67_2_3_nitrogen_terminal_class(
    graph: &ChemicalGraphV1,
    nitrogen_id: &str,
) -> Option<usize> {
    let double_neighbors = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double && bond.atoms.contains(&nitrogen_id.into()))
        .filter_map(|bond| {
            let other = if bond.atoms[0] == nitrogen_id {
                bond.atoms[1].as_str()
            } else {
                bond.atoms[0].as_str()
            };
            graph.atoms.iter().find(|atom| atom.id == other)
        })
        .collect::<Vec<_>>();
    for neighbor in double_neighbors {
        if neighbor.atomic_number == 7
            && graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Double
                    && bond.atoms.contains(&neighbor.id)
                    && !bond.atoms.contains(&nitrogen_id.into())
                    && bond.atoms.iter().any(|id| {
                        graph
                            .atoms
                            .iter()
                            .any(|atom| atom.id == *id && atom.atomic_number == 7)
                    })
            })
        {
            return Some(4);
        }
        if neighbor.atomic_number == 6 {
            let chalcogen = graph.bonds.iter().find_map(|bond| {
                if bond.kind != BondKind::Double
                    || !bond.atoms.contains(&neighbor.id)
                    || bond.atoms.contains(&nitrogen_id.into())
                {
                    return None;
                }
                let other = if bond.atoms[0] == neighbor.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == other)
                    .map(|atom| atom.atomic_number)
            });
            return match chalcogen {
                Some(8) => Some(7),
                Some(16) => Some(8),
                Some(34) => Some(9),
                Some(52) => Some(10),
                _ => None,
            };
        }
    }
    None
}

fn p67_2_3_two_site_mixed_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
            invalid(format!(
                "P-67.2.1 parent lacks acid ending: {parent_name}"
            ))
        })?;
        if !name.starts_with(stem) {
            continue;
        }
        if let Some(candidate) = p67_2_3_two_site_mixed_candidates_for_parent(&parent_name)?
            .into_iter()
            .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate.graph));
        }
    }
    Ok(None)
}

fn p67_2_3_multisite_binary_edge_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            if !name.starts_with(stem) {
                continue;
            }
            if let Some(candidate) =
                p67_2_3_multisite_binary_edge_candidates_for_parent(&parent_name)?
                    .into_iter()
                    .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_3_multisite_binary_edge_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count) {
        return Ok(Vec::new());
    }
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some((center, _)) = p67_ligand_indices(&atom.id, "oh") else {
            continue;
        };
        if center == 0 || center > center_count {
            continue;
        }
        hydroxy_by_center[center - 1].push(atom.id.clone());
    }
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    if total_sites < 3 {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();
    for senior_index in 0..P6723_MIXED_DERIVATIVE_PRIORITY.len() {
        for junior_index in senior_index + 1..P6723_MIXED_DERIVATIVE_PRIORITY.len() {
            let senior = P6723_MIXED_DERIVATIVE_PRIORITY[senior_index];
            let junior = P6723_MIXED_DERIVATIVE_PRIORITY[junior_index];
            // P-67.2.3 requires complete OH replacement and class seniority;
            // it does not restrict a two-class mixture to a 1+(n-1) edge.
            for senior_total in 1usize..total_sites {
                let mut distributions = vec![Vec::<usize>::new()];
                for ids in &hydroxy_by_center {
                    let mut next = Vec::new();
                    for distribution in distributions {
                        for senior_count in 0..=ids.len() {
                            let mut candidate = distribution.clone();
                            candidate.push(senior_count);
                            next.push(candidate);
                        }
                    }
                    distributions = next;
                }
                for senior_counts in distributions
                    .into_iter()
                    .filter(|counts| counts.iter().sum::<usize>() == senior_total)
                {
                    let senior_locants =
                        p67_2_5_group_locants(&senior_counts, oxygen_bridged, false);
                    let reversed_senior_locants =
                        p67_2_5_group_locants(&senior_counts, oxygen_bridged, true);
                    if senior_locants > reversed_senior_locants {
                        continue;
                    }
                    let junior_counts = hydroxy_by_center
                        .iter()
                        .zip(&senior_counts)
                        .map(|(ids, senior_count)| ids.len() - senior_count)
                        .collect::<Vec<_>>();
                    let junior_locants =
                        p67_2_5_group_locants(&junior_counts, oxygen_bridged, false);
                    let reversed_junior_locants =
                        p67_2_5_group_locants(&junior_counts, oxygen_bridged, true);
                    if senior_locants == reversed_senior_locants
                        && junior_locants > reversed_junior_locants
                    {
                        continue;
                    }
                    let mut graph = parent.clone();
                    let mut serial = 1usize;
                    for (center_index, ids) in hydroxy_by_center.iter().enumerate() {
                        let senior_count = senior_counts[center_index];
                        for (site_index, hydroxy_id) in ids.iter().enumerate() {
                            let derivative = if site_index < senior_count {
                                senior
                            } else {
                                junior
                            };
                            p67_2_3_replace_hydroxy(
                                &mut graph,
                                hydroxy_id,
                                derivative,
                                serial,
                            )?;
                            serial += 1;
                        }
                    }
                    graph.validate().map_err(invalid)?;
                    let junior_total = total_sites - senior_total;
                    let name = format!(
                        "{stem} {}-{}{} {}-{}{}",
                        p67_2_4_format_locants(&senior_locants),
                        p67_multiplying_prefix(senior_total)?,
                        p67_2_3_derivative_class(senior),
                        p67_2_4_format_locants(&junior_locants),
                        p67_multiplying_prefix(junior_total)?,
                        p67_2_3_derivative_class(junior),
                    );
                    let duplicate = candidates
                        .iter()
                        .filter(|candidate| candidate.name == name)
                        .any(|candidate| {
                            graphs_match(&candidate.graph, &graph).unwrap_or(false)
                        });
                    if !duplicate {
                        candidates.push(P6722GeneratedCandidate { name, graph });
                    }
                }
            }
        }
    }
    Ok(candidates)
}

fn p67_2_3_two_site_mixed_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((center, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by_key(|site| site.0);
    if sites.len() != 2 || sites[0].0 == sites[1].0 {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let chain_locant = |center: usize| {
        if oxygen_bridged {
            2 * center - 1
        } else {
            center
        }
    };
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let mut candidates = Vec::new();
    for senior_index in 0..P6723_MIXED_DERIVATIVE_PRIORITY.len() {
        for junior_index in senior_index + 1..P6723_MIXED_DERIVATIVE_PRIORITY.len() {
            let senior = P6723_MIXED_DERIVATIVE_PRIORITY[senior_index];
            let junior = P6723_MIXED_DERIVATIVE_PRIORITY[junior_index];
            let mut graph = parent.clone();
            p67_2_3_replace_hydroxy(&mut graph, &sites[0].1, senior, 1)?;
            p67_2_3_replace_hydroxy(&mut graph, &sites[1].1, junior, 2)?;
            graph.validate().map_err(invalid)?;
            let name = format!(
                "{stem} {}-{} {}-{}",
                chain_locant(sites[0].0),
                p67_2_3_derivative_class(senior),
                chain_locant(sites[1].0),
                p67_2_3_derivative_class(junior),
            );
            candidates.push(P6722GeneratedCandidate { name, graph });
        }
    }
    Ok(candidates)
}

fn p67_2_3_uniform_derivative_candidates(
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    // P-67.2.3, PDF p. 718: complete OH replacement defines a functional
    // class.  Enumerate the stated halide and pseudohalide series over every
    // finite P-67.2.1 parent instead of limiting support to the five examples.
    let mut candidates = Vec::new();
    for parent_name in p67_2_1_finite_names() {
        candidates.extend(p67_2_3_uniform_derivative_candidates_for_parent(
            parent_name,
        )?);
    }
    Ok(candidates)
}

fn p67_center_count(graph: &ChemicalGraphV1) -> usize {
    graph
        .atoms
        .iter()
        .filter_map(|atom| atom.id.strip_prefix('e')?.parse::<usize>().ok())
        .max()
        .unwrap_or(0)
}

fn p67_2_3_higher_uniform_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((stem, _)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let parent_name = format!("{stem} acid");
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !p67_2_1_higher_names_for_center_count(p67_center_count(&parent.graph))?
        .iter()
        .any(|candidate| candidate == &parent_name)
    {
        return Ok(None);
    }
    Ok(p67_2_3_uniform_derivative_candidates_for_parent(&parent_name)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_3_uniform_derivative_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Ok(Vec::new());
    }
    let mut candidates = Vec::new();
    for derivative in P6723_UNIFORM_DERIVATIVES {
        let mut graph = parent.clone();
        for (index, hydroxy_id) in hydroxy_ids.iter().enumerate() {
            p67_2_3_replace_hydroxy(&mut graph, hydroxy_id, *derivative, index + 1)?;
        }
        graph.validate().map_err(invalid)?;
        let class = p67_2_3_derivative_class(*derivative);
        let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
            invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
        })?;
        let name = format!(
            "{stem} {}{class}",
            p67_multiplying_prefix(hydroxy_ids.len())?
        );
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_3_replace_hydroxy(
    graph: &mut ChemicalGraphV1,
    atom_id: &str,
    derivative: P6723UniformDerivative,
    serial: usize,
) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|candidate| candidate.id == atom_id)
        .ok_or_else(|| invalid(format!("missing hydroxy atom {atom_id}")))?;
    atom.implicit_hydrogens = 0;
    match derivative {
        P6723UniformDerivative::Halide(atomic_number, _) => {
            atom.atomic_number = atomic_number;
        }
        P6723UniformDerivative::Azide => {
            atom.atomic_number = 7;
            p67_append_chain_atom(graph, atom_id, 7, BondKind::Double, serial, "azide_mid");
            let middle = format!("p67_2_3_azide_mid_{serial}");
            p67_append_chain_atom(graph, &middle, 7, BondKind::Double, serial, "azide_end");
        }
        P6723UniformDerivative::Cyanide => {
            atom.atomic_number = 6;
            p67_append_chain_atom(graph, atom_id, 7, BondKind::Triple, serial, "cyanide_n");
        }
        P6723UniformDerivative::Isocyanide => {
            atom.atomic_number = 7;
            p67_append_chain_atom(graph, atom_id, 6, BondKind::Triple, serial, "isocyanide_c");
        }
        P6723UniformDerivative::Isocyanate(chalcogen, _) => {
            atom.atomic_number = 7;
            p67_append_chain_atom(graph, atom_id, 6, BondKind::Double, serial, "isocyanate_c");
            let carbon = format!("p67_2_3_isocyanate_c_{serial}");
            p67_append_chain_atom(
                graph,
                &carbon,
                chalcogen,
                BondKind::Double,
                serial,
                "isocyanate_x",
            );
        }
    }
    Ok(())
}

fn p67_append_chain_atom(
    graph: &mut ChemicalGraphV1,
    parent: &str,
    atomic_number: u8,
    kind: BondKind,
    serial: usize,
    tag: &str,
) {
    let id = format!("p67_2_3_{tag}_{serial}");
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("p67_2_3_{tag}_bond_{serial}"),
        atoms: [parent.into(), id.clone()],
        kind,
        dative_direction: None,
    });
    graph.components[0].atoms.push(id);
}

fn p67_multiplying_prefix(count: usize) -> Result<String, NamingFailure> {
    if count == 1 {
        Ok(String::new())
    } else {
        basic_numerical_term(count).map_err(invalid)
    }
}

pub fn name_p67_2_4_amide_or_hydrazide(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    for name in P6724_NAMES {
        let target = p67_2_4_graph(name).expect("P-67.2.4 source name must have a graph");
        if graphs_match(graph, &target)? {
            return Ok(result(
                name,
                "P-67.2.4",
                "en.iupac2013.p-67.2.4",
                "required complete OH replacement for the class name, placed functional-replacement prefixes before the whole name, and gave amide groups lower locants than hydrazides",
            ));
        }
    }
    let encoded_center_count = p67_center_count(graph);
    let phosphorus_center_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .count();
    let center_count = encoded_center_count.max(phosphorus_center_count);
    let chalcogen_mixed_derivative_profile = (center_count <= 8)
        .then(|| {
            p67_2_4_chalcogen_mixed_derivative_locants_from_graph(graph)
                .map(|locants| locants.profile)
        })
        .flatten();
    let mixed_chalcogen_profile =
        (center_count <= 8).then(|| p67_2_4_mixed_chalcogen_profile_from_graph(graph)).flatten();
    let multisite_chalcogen_profile =
        (center_count <= 8).then(|| p67_2_4_multisite_chalcogen_profile_from_graph(graph)).flatten();
    if center_count > 8
        && let Some(candidate) =
            p67_2_4_higher_phosphoric_chalcogen_mixed_candidate_from_graph(graph)?
    {
        return Ok(result(
            &candidate.name,
            "P-67.2.4",
            "en.iupac2013.p-67.2.4",
            "read the higher phosphoric amide, hydrazido, and chalcogen replacement locants directly from the graph, applied their rule-priority orientation, and verified the single rebuilt derivative",
        ));
    }
    if center_count > 8
        && let Some(candidate) = p67_2_4_higher_phosphoric_mixed_candidate_from_graph(graph)?
    {
        return Ok(result(
            &candidate.name,
            "P-67.2.4",
            "en.iupac2013.p-67.2.4",
            "read the complete amide and hydrazide distribution directly from the higher phosphoric chain, gave the senior amide class the lower locant sequence, and verified the rebuilt derivative graph",
        ));
    }
    if center_count <= 3 {
        for candidate in p67_2_4_uniform_derivative_candidates()? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.4",
                    "en.iupac2013.p-67.2.4",
                    "replaced every acid hydroxy group of the retained polyacid by amide or hydrazide groups and derived the class multiplier from the graph",
                ));
            }
        }
    }
    if center_count <= 64 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            if let Some(profile) = &chalcogen_mixed_derivative_profile {
                for candidate in p67_2_4_chalcogen_mixed_derivative_candidates_for_parent(
                    &parent_name,
                    profile,
                )? {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.4",
                            "en.iupac2013.p-67.2.4",
                            "combined graph-derived hydrazido and chalcogen functional-replacement prefixes before the whole mixed amide name, gave amide the lower locants, and ordered the remaining prefixes alphabetically",
                        ));
                    }
                }
            }
            if let Some(profile) = mixed_chalcogen_profile {
                for candidate in p67_2_4_mixed_chalcogen_uniform_candidates_for_parent(
                    &parent_name,
                    profile,
                )? {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.4",
                            "en.iupac2013.p-67.2.4",
                            "placed multiple graph-derived chalcogen functional-replacement prefixes alphabetically before the complete uniform amide or hydrazide name and oriented their full locant vectors",
                        ));
                    }
                }
            }
            if let Some((atomic_number, replacement_count)) = multisite_chalcogen_profile {
                for candidate in p67_2_4_multisite_chalcogen_uniform_candidates_for_parent(
                    &parent_name,
                    atomic_number,
                    replacement_count,
                )? {
                    if graphs_match(graph, &candidate.graph)? {
                        return Ok(result(
                            &candidate.name,
                            "P-67.2.4",
                            "en.iupac2013.p-67.2.4",
                            "placed a graph-derived multisite chalcogen functional-replacement prefix before the complete uniform amide or hydrazide name and oriented its full locant sequence",
                        ));
                    }
                }
            }
            for candidate in p67_2_4_imido_amide_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.4",
                        "en.iupac2013.p-67.2.4",
                        "replaced every acid hydroxy group by amide and cited complete bridge-only or bridge-and-oxo imido replacement before the whole polyacid class name",
                    ));
                }
            }
            for candidate in p67_2_4_mixed_derivative_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.4",
                        "en.iupac2013.p-67.2.4",
                        "replaced every acid hydroxy group by amide or hydrazide, cited hydrazido as a replacement prefix, and numbered the chain to give the senior amide class the lower locants",
                    ));
                }
            }
            for candidate in
                p67_2_4_single_chalcogen_uniform_candidates_for_parent(&parent_name)?
            {
                if graphs_match(graph, &candidate.graph)? {
                    return Ok(result(
                        &candidate.name,
                        "P-67.2.4",
                        "en.iupac2013.p-67.2.4",
                        "placed one graph-derived chalcogen functional-replacement prefix before the complete uniform amide or hydrazide name",
                    ));
                }
            }
        }
    }
    for parent_name in p67_2_1_higher_names_for_center_count(center_count)? {
        for candidate in p67_2_4_uniform_derivative_candidates_for_parent(&parent_name)? {
            if graphs_match(graph, &candidate.graph)? {
                return Ok(result(
                    &candidate.name,
                    "P-67.2.4",
                    "en.iupac2013.p-67.2.4",
                    "replaced every acid hydroxy group of a generated higher polyacid by amide or hydrazide groups and derived the class multiplier from the graph",
                ));
            }
        }
    }
    Err(unsupported(
        "not one of the graph-backed P-67.2.4 amide or hydrazide structures",
        "P-67.2.4",
    ))
}

pub fn parse_p67_2_4_amide_or_hydrazide(
    name: &str,
) -> Result<P672DerivativeParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.4 name has surrounding whitespace or is empty",
        ));
    }
    let graph = p67_2_4_graph(name)
        .or_else(|| p67_2_4_higher_uniform_derivative_graph(name).ok().flatten())
        .or_else(|| p67_2_4_imido_amide_graph(name).ok().flatten())
        .or_else(|| p67_2_4_mixed_derivative_graph(name).ok().flatten())
        .or_else(|| {
            p67_2_4_single_chalcogen_uniform_derivative_graph(name)
                .ok()
                .flatten()
        })
        .or_else(|| {
            p67_2_4_chalcogen_mixed_derivative_graph(name)
                .ok()
                .flatten()
        })
        .or_else(|| {
            p67_2_4_mixed_chalcogen_uniform_derivative_graph(name)
                .ok()
                .flatten()
        })
        .or_else(|| {
            p67_2_4_multisite_chalcogen_uniform_derivative_graph(name)
                .ok()
                .flatten()
        })
        .or_else(|| {
            p67_2_4_uniform_derivative_candidates()
                .ok()?
                .into_iter()
                .find(|candidate| candidate.name == name)
                .map(|candidate| candidate.graph)
        })
        .ok_or_else(|| unsupported("not a P-67.2.4 amide or hydrazide name", "P-67.2.4"))?;
    let named = name_p67_2_4_amide_or_hydrazide(&graph)?;
    Ok(P672DerivativeParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

fn p67_2_4_uniform_derivative_candidates(
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    // P-67.2.4, PDF pp. 718-720: replacing all OH by NH2 or NHNH2 forms the
    // amide or hydrazide class.  Apply that rule to every finite parent and
    // determine di/tri/tetra/... from the actual number of acid sites.
    let mut candidates = Vec::new();
    for parent_name in p67_2_1_finite_names() {
        candidates.extend(p67_2_4_uniform_derivative_candidates_for_parent(
            parent_name,
        )?);
    }
    Ok(candidates)
}

fn p67_2_2_parse_higher_acid_prefix_segments(
    text: &str,
    center_count: usize,
    minimum_class: usize,
    mut class_locants: [Vec<usize>; 4],
) -> Option<[Vec<usize>; 4]> {
    if text.is_empty() {
        return Some(class_locants);
    }
    let (locant_text, remainder) = text.split_once('-')?;
    let locants = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    if locants.is_empty()
        || locants.windows(2).any(|pair| pair[0] > pair[1])
        || locants
            .iter()
            .any(|locant| locant % 2 == 0 || *locant > 2 * center_count - 1)
    {
        return None;
    }
    const WORDS: [&str; 4] = ["amido", "seleno", "telluro", "thio"];
    for class_index in minimum_class..WORDS.len() {
        let marker = format!(
            "{}{}",
            p67_multiplying_prefix(locants.len()).ok()?,
            WORDS[class_index]
        );
        let Some(after_marker) = remainder.strip_prefix(&marker) else {
            continue;
        };
        if !after_marker.is_empty() && !after_marker.starts_with('-') {
            continue;
        }
        class_locants[class_index] = locants.clone();
        let tail = after_marker.strip_prefix('-').unwrap_or(after_marker);
        if let Some(parsed) = p67_2_2_parse_higher_acid_prefix_segments(
            tail,
            center_count,
            class_index + 1,
            class_locants.clone(),
        ) {
            return Some(parsed);
        }
    }
    None
}

fn p67_2_2_higher_acid_orientation_key(
    class_locants: &[Vec<usize>; 4],
    hydroxy_locants: &[usize],
) -> (Vec<usize>, [Vec<usize>; 4]) {
    // P-43.1/Table 4.3 gives O > S > Se > Te for the surviving acid
    // function. P-67.2.2.1 then cites the unlike replacement prefixes in
    // alphabetical order: amido, seleno, telluro, thio.
    let senior_acid_locants = if !hydroxy_locants.is_empty() {
        hydroxy_locants.to_vec()
    } else if !class_locants[3].is_empty() {
        class_locants[3].clone()
    } else if !class_locants[1].is_empty() {
        class_locants[1].clone()
    } else {
        class_locants[2].clone()
    };
    (senior_acid_locants, class_locants.clone())
}

fn p67_2_2_higher_mixed_acid_candidate(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    class_locants: &[Vec<usize>; 4],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(None);
    }
    let chalcogen_class_count = class_locants[1..]
        .iter()
        .filter(|locants| !locants.is_empty())
        .count();
    let replacement_count = class_locants.iter().map(Vec::len).sum::<usize>();
    if replacement_count < 2 {
        return Ok(None);
    }
    let mut hydroxy_by_center = p67_2_4_parent_hydroxy_by_center(parent, center_count);
    for sites in &mut hydroxy_by_center {
        sites.sort();
    }
    if hydroxy_by_center.iter().map(Vec::len).sum::<usize>() != center_count + 2 {
        return Ok(None);
    }
    let mut classes_by_center = vec![Vec::<usize>::new(); center_count];
    for (class_index, locants) in class_locants.iter().enumerate() {
        for locant in locants {
            if *locant == 0 || locant % 2 == 0 || *locant > 2 * center_count - 1 {
                return Ok(None);
            }
            classes_by_center[(locant - 1) / 2].push(class_index);
        }
    }
    if classes_by_center
        .iter()
        .zip(&hydroxy_by_center)
        .any(|(classes, sites)| classes.len() > sites.len())
    {
        return Ok(None);
    }
    let mut hydroxy_locants = Vec::new();
    for (center_index, (classes, sites)) in classes_by_center
        .iter()
        .zip(&hydroxy_by_center)
        .enumerate()
    {
        hydroxy_locants.extend(std::iter::repeat_n(
            2 * center_index + 1,
            sites.len() - classes.len(),
        ));
    }
    let homogeneous_amido = chalcogen_class_count == 0 && !class_locants[0].is_empty();
    let homogeneous_chalcogen = class_locants[0].is_empty() && chalcogen_class_count == 1;
    if (chalcogen_class_count == 0 && !homogeneous_amido)
        || (homogeneous_amido && hydroxy_locants.is_empty())
    {
        return Ok(None);
    }
    let complete_homogeneous_chalcogen = homogeneous_chalcogen && hydroxy_locants.is_empty();
    let reflect = |values: &[usize]| {
        let mut reflected = values
            .iter()
            .map(|locant| 2 * center_count - locant)
            .collect::<Vec<_>>();
        reflected.sort_unstable();
        reflected
    };
    let reflected_classes: [Vec<usize>; 4] =
        std::array::from_fn(|index| reflect(&class_locants[index]));
    let reflected_hydroxy = reflect(&hydroxy_locants);
    if p67_2_2_higher_acid_orientation_key(class_locants, &hydroxy_locants)
        > p67_2_2_higher_acid_orientation_key(&reflected_classes, &reflected_hydroxy)
    {
        return Ok(None);
    }

    let mut graph = parent.clone();
    for (center_index, classes) in classes_by_center.iter_mut().enumerate() {
        classes.sort_unstable();
        for (site_index, class_index) in classes.iter().enumerate() {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == hydroxy_by_center[center_index][site_index])
                .expect("cloned acid hydroxy site must exist");
            match class_index {
                0 => {
                    atom.atomic_number = 7;
                    atom.implicit_hydrogens = 2;
                }
                1 => {
                    atom.atomic_number = 34;
                    atom.implicit_hydrogens = 1;
                }
                2 => {
                    atom.atomic_number = 52;
                    atom.implicit_hydrogens = 1;
                }
                3 => {
                    atom.atomic_number = 16;
                    atom.implicit_hydrogens = 1;
                }
                _ => unreachable!("four acid-site replacement classes"),
            }
        }
    }
    graph.validate().map_err(invalid)?;
    const WORDS: [&str; 4] = ["amido", "seleno", "telluro", "thio"];
    let prefix_parts = class_locants
        .iter()
        .enumerate()
        .filter(|(_, locants)| !locants.is_empty())
        .map(|(class_index, locants)| {
            Ok(format!(
                "{}-{}{}",
                p67_2_4_format_locants(locants),
                p67_multiplying_prefix(locants.len())?,
                WORDS[class_index]
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let mut acid_atoms = Vec::new();
    for (class_index, symbol) in [(3usize, "S"), (1, "Se"), (2, "Te")] {
        acid_atoms.extend(
            class_locants[class_index]
                .iter()
                .map(|locant| format!("{symbol}{locant}")),
        );
    }
    if homogeneous_amido {
        return Ok(Some(P6722GeneratedCandidate {
            name: format!("{}{parent_name}", prefix_parts.join("-")),
            graph,
        }));
    }
    if complete_homogeneous_chalcogen {
        let kind = class_locants[1..]
            .iter()
            .position(|locants| !locants.is_empty())
            .expect("homogeneous chalcogen class must be present")
            + 1;
        let acid_symbol = match kind {
            1 => "Se",
            2 => "Te",
            3 => "S",
            _ => unreachable!("three acid chalcogen classes"),
        };
        let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
        return Ok(Some(P6722GeneratedCandidate {
            name: format!(
                "{}{}{stem} {}-acid",
                p67_multiplying_prefix(replacement_count)?,
                WORDS[kind],
                std::iter::repeat_n(acid_symbol, replacement_count)
                    .collect::<Vec<_>>()
                    .join(","),
            ),
            graph,
        }));
    }
    let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
    Ok(Some(P6722GeneratedCandidate {
        name: format!(
            "{}{} {}-acid",
            prefix_parts.join("-"),
            stem,
            acid_atoms.join(",")
        ),
        graph,
    }))
}

fn p67_2_2_higher_mixed_acid_candidate_from_name(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    for center_count in 9..=64 {
        let parent_name = format!(
            "{}phosphoric acid",
            basic_numerical_term(center_count).map_err(invalid)?
        );
        let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
        let prefix_text = if let Some((prefix_text, _)) = name.split_once(&format!("{stem} ")) {
            prefix_text
        } else if let Some(prefix_text) = name.strip_suffix(&parent_name) {
            prefix_text
        } else {
            continue;
        };
        let class_locants = if let Some(parsed) = p67_2_2_parse_higher_acid_prefix_segments(
            prefix_text,
            center_count,
            0,
            std::array::from_fn(|_| Vec::new()),
        ) {
            parsed
        } else {
            let total_sites = center_count + 2;
            let complete_multiplier = p67_multiplying_prefix(total_sites)?;
            let Some(kind) = (1usize..=3).find(|kind| {
                prefix_text
                    == format!(
                        "{}{}",
                        complete_multiplier,
                        ["", "seleno", "telluro", "thio"][*kind]
                    )
            }) else {
                continue;
            };
            let mut parsed: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
            for center_index in 0..center_count {
                parsed[kind].extend(std::iter::repeat_n(
                    2 * center_index + 1,
                    if center_index == 0 || center_index + 1 == center_count {
                        2
                    } else {
                        1
                    },
                ));
            }
            parsed
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        let Some(candidate) =
            p67_2_2_higher_mixed_acid_candidate(&parent_name, &parent, &class_locants)?
        else {
            continue;
        };
        return Ok((candidate.name == name).then_some(candidate));
    }
    Ok(None)
}

fn p67_2_2_higher_mixed_acid_profile_for_order(
    graph: &ChemicalGraphV1,
    order: &[String],
) -> Option<([Vec<usize>; 4], Vec<usize>)> {
    let phosphorus_ids = order.iter().map(String::as_str).collect::<HashSet<_>>();
    let mut class_locants: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
    let mut hydroxy_locants = Vec::new();
    for (center_index, phosphorus_id) in order.iter().enumerate() {
        let locant = 2 * center_index + 1;
        for bond in graph.bonds.iter().filter(|bond| {
            bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id)
        }) {
            let terminal_id = if bond.atoms[0] == *phosphorus_id {
                &bond.atoms[1]
            } else {
                &bond.atoms[0]
            };
            if phosphorus_ids.contains(terminal_id.as_str()) {
                continue;
            }
            let terminal = graph.atoms.iter().find(|atom| atom.id == *terminal_id)?;
            let phosphorus_neighbor_count = graph
                .bonds
                .iter()
                .filter(|candidate| candidate.atoms.contains(terminal_id))
                .filter(|candidate| {
                    let other = if candidate.atoms[0] == *terminal_id {
                        &candidate.atoms[1]
                    } else {
                        &candidate.atoms[0]
                    };
                    phosphorus_ids.contains(other.as_str())
                })
                .count();
            if phosphorus_neighbor_count != 1 {
                continue;
            }
            match (terminal.atomic_number, terminal.implicit_hydrogens) {
                (8, 1) => hydroxy_locants.push(locant),
                (7, 2) => class_locants[0].push(locant),
                (34, 1) => class_locants[1].push(locant),
                (52, 1) => class_locants[2].push(locant),
                (16, 1) => class_locants[3].push(locant),
                _ => {}
            }
        }
    }
    for locants in &mut class_locants {
        locants.sort_unstable();
    }
    hydroxy_locants.sort_unstable();
    let site_count = class_locants.iter().map(Vec::len).sum::<usize>() + hydroxy_locants.len();
    (site_count == order.len() + 2).then_some((class_locants, hydroxy_locants))
}

fn p67_2_2_higher_mixed_acid_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if !(9..=64).contains(&forward.len()) {
        return Ok(None);
    }
    let Some((forward_classes, forward_hydroxy)) =
        p67_2_2_higher_mixed_acid_profile_for_order(graph, &forward)
    else {
        return Ok(None);
    };
    let Some((reverse_classes, reverse_hydroxy)) =
        p67_2_2_higher_mixed_acid_profile_for_order(graph, &reverse)
    else {
        return Ok(None);
    };
    let forward_key = p67_2_2_higher_acid_orientation_key(&forward_classes, &forward_hydroxy);
    let reverse_key = p67_2_2_higher_acid_orientation_key(&reverse_classes, &reverse_hydroxy);
    let class_locants = if reverse_key < forward_key {
        reverse_classes
    } else {
        forward_classes
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) =
        p67_2_2_higher_mixed_acid_candidate(&parent_name, &parent, &class_locants)?
    else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_2_mixed_acid_hydroxy_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((profile, parent_name)) = p67_2_2_mixed_acid_hydroxy_profile_from_name(name) else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(3..=8).contains(&p67_center_count(&parent.graph))
        || !parent_name.ends_with("phosphoric acid")
    {
        return Ok(None);
    }
    Ok(p67_2_2_mixed_acid_hydroxy_candidates_for_parent(&parent_name, profile)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_2_mixed_acid_hydroxy_candidates_for_parent(
    parent_name: &str,
    profile: P6722MixedAcidHydroxyProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(3..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || profile.chalcogen_counts.iter().sum::<usize>() == 0
        || (profile.amido_count == 0
            && profile
                .chalcogen_counts
                .iter()
                .filter(|count| **count > 0)
                .count()
                < 2)
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((2 * center - 1, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    if profile.amido_count + profile.chalcogen_counts.iter().sum::<usize>() > sites.len() {
        return Ok(Vec::new());
    }
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let site_ids = sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();
    for selected in p67_2_2_disjoint_site_selections(
        &site_ids,
        &[
            profile.amido_count,
            profile.chalcogen_counts[0],
            profile.chalcogen_counts[1],
            profile.chalcogen_counts[2],
        ],
    ) {
            let mut amido_locants = sites
                .iter()
                .filter(|(_, id)| selected[0].contains(id))
                .map(|(locant, _)| *locant)
                .collect::<Vec<_>>();
            let mut chalcogen_locants = [Vec::new(), Vec::new(), Vec::new()];
            for kind in 0..3 {
                chalcogen_locants[kind] = sites
                    .iter()
                    .filter(|(_, id)| selected[kind + 1].contains(id))
                    .map(|(locant, _)| *locant)
                    .collect::<Vec<_>>();
                chalcogen_locants[kind].sort_unstable();
            }
            let mut hydroxy_locants = sites
                .iter()
                .filter(|(_, id)| !selected.iter().any(|group| group.contains(id)))
                .map(|(locant, _)| *locant)
                .collect::<Vec<_>>();
            amido_locants.sort_unstable();
            hydroxy_locants.sort_unstable();
            let reflect = |values: &[usize]| {
                let mut values = values
                    .iter()
                    .map(|locant| terminal_locant + 1 - locant)
                    .collect::<Vec<_>>();
                values.sort_unstable();
                values
            };
            // P-43.1/Table 4.3: acid suffix seniority is O > S > Se > Te.
            // P-15.5.2 then orders unlike replacement prefixes alphabetically:
            // amido, seleno, telluro, thio.
            let acid_classes = [
                hydroxy_locants.clone(),
                chalcogen_locants[2].clone(),
                chalcogen_locants[0].clone(),
                chalcogen_locants[1].clone(),
            ];
            let senior_acid_locants = acid_classes
                .iter()
                .find(|locants| !locants.is_empty())
                .cloned()
                .unwrap_or_default();
            let prefix_key = [
                amido_locants.clone(),
                chalcogen_locants[0].clone(),
                chalcogen_locants[1].clone(),
                chalcogen_locants[2].clone(),
            ];
            let forward_key = (senior_acid_locants.clone(), prefix_key.clone());
            let reflected_key = (
                reflect(&senior_acid_locants),
                prefix_key.map(|locants| reflect(&locants)),
            );
            if forward_key > reflected_key {
                continue;
            }
            let mut graph = parent.clone();
            for id in &selected[0] {
                let amido = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *id)
                    .expect("cloned acid hydroxy site must exist");
                amido.atomic_number = 7;
                amido.implicit_hydrogens = 2;
            }
            for kind in 0..3 {
                for id in &selected[kind + 1] {
                    let chalcogen = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *id)
                        .expect("cloned acid hydroxy site must exist");
                    chalcogen.atomic_number = P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].0;
                    chalcogen.implicit_hydrogens = 1;
                }
            }
            graph.validate().map_err(invalid)?;
            let mut prefix_parts = Vec::new();
            if profile.amido_count > 0 {
                prefix_parts.push(format!(
                    "{}-{}amido",
                    p67_2_4_format_locants(&amido_locants),
                    p67_multiplying_prefix(profile.amido_count)?
                ));
            }
            for kind in 0..3 {
                if profile.chalcogen_counts[kind] == 0 {
                    continue;
                }
                prefix_parts.push(format!(
                    "{}-{}{}",
                    p67_2_4_format_locants(&chalcogen_locants[kind]),
                    p67_multiplying_prefix(profile.chalcogen_counts[kind])?,
                    P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
                ));
            }
            let mut acid_atoms = Vec::new();
            for kind in 0..3 {
                for locant in &chalcogen_locants[kind] {
                    acid_atoms.push((
                        *locant,
                        kind,
                        format!("{}{locant}", P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].2),
                    ));
                }
            }
            acid_atoms.sort_by_key(|(locant, kind, _)| {
                let acid_rank = match kind {
                    2 => 0, // S
                    0 => 1, // Se
                    _ => 2, // Te
                };
                (acid_rank, *locant)
            });
            let acid_locants = acid_atoms
                .into_iter()
                .map(|(_, _, word)| word)
                .collect::<Vec<_>>()
                .join(",");
            let name = format!("{}{} {acid_locants}-acid", prefix_parts.join("-"), stem);
            let duplicate = candidates
                .iter()
                .filter(|candidate| candidate.name == name)
                .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
            if !duplicate {
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
    }
    Ok(candidates)
}

fn p67_2_2_mixed_acid_hydroxy_profile_from_name(
    name: &str,
) -> Option<(P6722MixedAcidHydroxyProfile, String)> {
    for center_count in 3..=8 {
        let Some(parent_name) = p67_polyacid_parent_names_for_center_count(center_count)
            .ok()?
            .into_iter()
            .find(|parent| {
                parent.ends_with("phosphoric acid")
                    && parent
                        .strip_suffix(" acid")
                        .is_some_and(|stem| name.contains(stem))
            })
        else {
            continue;
        };
        let stem = parent_name.strip_suffix(" acid")?;
        let (prefix_text, acid_word) = name.split_once(&format!("{stem} "))?;
        let acid_word = acid_word.strip_suffix("-acid")?;
        let acid_tokens = acid_word.split(',').collect::<Vec<_>>();
        let max_sites = center_count + 2;
        for amido_count in 0usize..=max_sites {
            for se_count in 0usize..=max_sites - amido_count {
                for te_count in 0usize..=max_sites - amido_count - se_count {
                    for s_count in
                        0usize..=max_sites - amido_count - se_count - te_count
                    {
                        let chalcogen_counts = [se_count, te_count, s_count];
                        if chalcogen_counts.iter().sum::<usize>() == 0
                            || (amido_count == 0
                                && chalcogen_counts.iter().filter(|count| **count > 0).count() < 2)
                        {
                            continue;
                        }
                        let mut words = Vec::new();
                        if amido_count > 0 {
                            words.push((
                                format!("{}amido", p67_multiplying_prefix(amido_count).ok()?),
                                amido_count,
                                None,
                            ));
                        }
                        for kind in 0..3 {
                            if chalcogen_counts[kind] > 0 {
                                words.push((
                                    format!(
                                        "{}{}",
                                        p67_multiplying_prefix(chalcogen_counts[kind]).ok()?,
                                        P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1
                                    ),
                                    chalcogen_counts[kind],
                                    Some(kind),
                                ));
                            }
                        }
                        let mut remaining = prefix_text;
                        let mut parsed_chalcogen_locants = [Vec::new(), Vec::new(), Vec::new()];
                        let mut valid = true;
                        for (index, (word, count, kind)) in words.iter().enumerate() {
                            let delimiter = if index + 1 == words.len() {
                                format!("-{word}")
                            } else {
                                format!("-{word}-")
                            };
                            let Some((locants, tail)) = remaining.split_once(&delimiter) else {
                                valid = false;
                                break;
                            };
                            if p67_2_2_numeric_locant_count(locants) != Some(*count) {
                                valid = false;
                                break;
                            }
                            if let Some(kind) = kind {
                                parsed_chalcogen_locants[*kind] = locants
                                    .split(',')
                                    .filter_map(|locant| locant.parse::<usize>().ok())
                                    .collect();
                            }
                            remaining = tail;
                        }
                        if !valid || !remaining.is_empty() {
                            continue;
                        }
                        let mut expected_acid_tokens = Vec::new();
                        for kind in [2usize, 0, 1] {
                            for locant in &parsed_chalcogen_locants[kind] {
                                expected_acid_tokens.push(format!(
                                    "{}{locant}",
                                    P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].2
                                ));
                            }
                        }
                        if acid_tokens != expected_acid_tokens {
                            continue;
                        }
                        return Some((
                            P6722MixedAcidHydroxyProfile {
                                amido_count,
                                chalcogen_counts,
                            },
                            parent_name,
                        ));
                    }
                }
            }
        }
    }
    None
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct P6723MulticlassProfile {
    counts: [usize; 11],
}

fn p67_2_2_mixed_acid_hydroxy_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6722MixedAcidHydroxyProfile> {
    let mut amido_count = 0usize;
    let mut chalcogen_counts = [0usize; 3];
    for atom in &graph.atoms {
        let kind = P6722_ACID_CHALCOGEN_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number);
        if atom.atomic_number != 7 && kind.is_none() {
            continue;
        }
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter(|bond| {
                let neighbor_id = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .any(|candidate| candidate.id == *neighbor_id && candidate.atomic_number == 15)
            })
            .map(|bond| bond.kind)
            .collect::<Vec<_>>();
        if phosphorus_bonds.as_slice() != [BondKind::Single] {
            continue;
        }
        if atom.atomic_number == 7 && atom.implicit_hydrogens == 2 {
            amido_count += 1;
        } else if let Some(kind) = kind
            && atom.implicit_hydrogens == 1
        {
            chalcogen_counts[kind] += 1;
        }
    }
    let present_count = chalcogen_counts.iter().filter(|count| **count > 0).count();
    if chalcogen_counts.iter().sum::<usize>() == 0
        || (amido_count == 0 && present_count < 2)
    {
        return None;
    }
    Some(P6722MixedAcidHydroxyProfile {
        amido_count,
        chalcogen_counts,
    })
}

fn p67_2_2_parse_higher_oxo_bridge_prefix(
    text: &str,
    center_count: usize,
) -> Option<[Vec<usize>; 4]> {
    fn parse_segments(
        text: &str,
        minimum_kind: usize,
        total_positions: usize,
        mut result: [Vec<usize>; 4],
    ) -> Option<[Vec<usize>; 4]> {
        if text.is_empty() {
            return Some(result);
        }
        let (locant_text, remainder) = text.split_once('-')?;
        let locants = locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        if locants.is_empty()
            || locants.windows(2).any(|pair| pair[0] > pair[1])
            || locants
                .iter()
                .any(|locant| !(1..=total_positions).contains(locant))
            || result.iter().flatten().any(|used| locants.contains(used))
        {
            return None;
        }
        for kind in minimum_kind..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
            let marker = format!(
                "{}{}",
                p67_multiplying_prefix(locants.len()).ok()?,
                P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2,
            );
            let Some(after_marker) = remainder.strip_prefix(&marker) else {
                continue;
            };
            if !after_marker.is_empty() && !after_marker.starts_with('-') {
                continue;
            }
            result[kind] = locants.clone();
            let tail = after_marker.strip_prefix('-').unwrap_or(after_marker);
            if let Some(parsed) =
                parse_segments(tail, kind + 1, total_positions, result.clone())
            {
                return Some(parsed);
            }
        }
        None
    }

    let result = parse_segments(
        text,
        0,
        2 * center_count - 1,
        std::array::from_fn(|_| Vec::new()),
    )?;
    let class_count = result.iter().filter(|locants| !locants.is_empty()).count();
    let replacement_count = result.iter().map(Vec::len).sum::<usize>();
    (class_count >= 1 && replacement_count >= 2).then_some(result)
}

fn p67_2_2_higher_mixed_oxo_bridge_candidate(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    class_locants: &[Vec<usize>; 4],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(None);
    }
    let class_count = class_locants
        .iter()
        .filter(|locants| !locants.is_empty())
        .count();
    let replacement_count = class_locants.iter().map(Vec::len).sum::<usize>();
    if class_count == 0 || replacement_count < 2 {
        return Ok(None);
    }
    let total_positions = 2 * center_count - 1;
    let mut all_locants = class_locants.iter().flatten().copied().collect::<Vec<_>>();
    all_locants.sort_unstable();
    if all_locants.windows(2).any(|pair| pair[0] == pair[1])
        || all_locants
            .iter()
            .any(|locant| !(1..=total_positions).contains(locant))
    {
        return Ok(None);
    }
    let reflected: [Vec<usize>; 4] = std::array::from_fn(|kind| {
        let mut locants = class_locants[kind]
            .iter()
            .map(|locant| 2 * center_count - locant)
            .collect::<Vec<_>>();
        locants.sort_unstable();
        locants
    });
    if class_locants > &reflected {
        return Ok(None);
    }
    let Some((phosphorus_order, _)) = p67_2_4_phosphorus_chain_orders(parent) else {
        return Ok(None);
    };
    let mut graph = parent.clone();
    for (kind, locants) in class_locants.iter().enumerate() {
        for &locant in locants {
            let oxygen_id = if locant % 2 == 1 {
                let phosphorus_id = &phosphorus_order[(locant - 1) / 2];
                parent.bonds.iter().find_map(|bond| {
                    if bond.kind != BondKind::Double || !bond.atoms.contains(phosphorus_id) {
                        return None;
                    }
                    let other = if bond.atoms[0] == *phosphorus_id {
                        &bond.atoms[1]
                    } else {
                        &bond.atoms[0]
                    };
                    parent
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other && atom.atomic_number == 8)
                        .map(|atom| atom.id.clone())
                })
            } else {
                let left = &phosphorus_order[locant / 2 - 1];
                let right = &phosphorus_order[locant / 2];
                parent
                    .atoms
                    .iter()
                    .find(|atom| {
                        atom.atomic_number == 8
                            && parent.bonds.iter().any(|bond| {
                                bond.kind == BondKind::Single
                                    && bond.atoms.contains(&atom.id)
                                    && bond.atoms.contains(left)
                            })
                            && parent.bonds.iter().any(|bond| {
                                bond.kind == BondKind::Single
                                    && bond.atoms.contains(&atom.id)
                                    && bond.atoms.contains(right)
                            })
                    })
                    .map(|atom| atom.id.clone())
            };
            let Some(oxygen_id) = oxygen_id else {
                return Ok(None);
            };
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == oxygen_id)
                .expect("parent oxo or bridge site must remain in derivative");
            atom.atomic_number = P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].0;
            atom.implicit_hydrogens = P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].1;
        }
    }
    graph.validate().map_err(invalid)?;
    let complete_homogeneous = class_count == 1 && replacement_count == total_positions;
    let prefix = class_locants
        .iter()
        .enumerate()
        .filter(|(_, locants)| !locants.is_empty())
        .map(|(kind, locants)| {
            if complete_homogeneous {
                Ok(format!(
                    "{}{}",
                    p67_multiplying_prefix(locants.len())?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2,
                ))
            } else {
                Ok(format!(
                    "{}-{}{}",
                    p67_2_4_format_locants(locants),
                    p67_multiplying_prefix(locants.len())?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2,
                ))
            }
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?
        .join("-");
    Ok(Some(P6722GeneratedCandidate {
        name: format!("{prefix}{parent_name}"),
        graph,
    }))
}

fn p67_2_2_higher_mixed_oxo_bridge_candidate_from_name(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    for center_count in 9..=64 {
        let parent_name = format!(
            "{}phosphoric acid",
            basic_numerical_term(center_count).map_err(invalid)?
        );
        let Some(prefix_text) = name.strip_suffix(&parent_name) else {
            continue;
        };
        let class_locants = if let Some(parsed) =
            p67_2_2_parse_higher_oxo_bridge_prefix(prefix_text, center_count)
        {
            parsed
        } else {
            let total_positions = 2 * center_count - 1;
            let Some(kind) = P6722_MIXED_SAME_ROLE_REPLACEMENTS
                .iter()
                .enumerate()
                .find_map(|(kind, replacement)| {
                    let expected = format!(
                        "{}{}",
                        p67_multiplying_prefix(total_positions).ok()?,
                        replacement.2,
                    );
                    (prefix_text == expected).then_some(kind)
                })
            else {
                continue;
            };
            let mut parsed: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
            parsed[kind] = (1..=total_positions).collect();
            parsed
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        let Some(candidate) = p67_2_2_higher_mixed_oxo_bridge_candidate(
            &parent_name,
            &parent,
            &class_locants,
        )? else {
            continue;
        };
        return Ok((candidate.name == name).then_some(candidate));
    }
    Ok(None)
}

fn p67_2_2_higher_mixed_oxo_bridge_profile_for_order(
    graph: &ChemicalGraphV1,
    order: &[String],
) -> Option<[Vec<usize>; 4]> {
    let mut class_locants: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
    for atom in &graph.atoms {
        let Some(kind) = P6722_MIXED_SAME_ROLE_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number)
        else {
            continue;
        };
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                order
                    .iter()
                    .position(|id| id == other)
                    .map(|position| (position, bond.kind))
            })
            .collect::<Vec<_>>();
        let locant = match phosphorus_bonds.as_slice() {
            [(position, BondKind::Double)] => 2 * position + 1,
            [(left, BondKind::Single), (right, BondKind::Single)]
                if left.abs_diff(*right) == 1 =>
            {
                2 * (left.min(right) + 1)
            }
            _ => continue,
        };
        class_locants[kind].push(locant);
    }
    for locants in &mut class_locants {
        locants.sort_unstable();
    }
    let class_count = class_locants
        .iter()
        .filter(|locants| !locants.is_empty())
        .count();
    let unique_count = class_locants.iter().flatten().copied().collect::<HashSet<_>>().len();
    let total_count = class_locants.iter().map(Vec::len).sum::<usize>();
    (class_count >= 1 && total_count >= 2 && unique_count == total_count)
        .then_some(class_locants)
}

fn p67_2_2_higher_mixed_oxo_bridge_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if !(9..=64).contains(&forward.len()) {
        return Ok(None);
    }
    let Some(forward_profile) =
        p67_2_2_higher_mixed_oxo_bridge_profile_for_order(graph, &forward)
    else {
        return Ok(None);
    };
    let Some(reverse_profile) =
        p67_2_2_higher_mixed_oxo_bridge_profile_for_order(graph, &reverse)
    else {
        return Ok(None);
    };
    let class_locants = if reverse_profile < forward_profile {
        reverse_profile
    } else {
        forward_profile
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) = p67_2_2_higher_mixed_oxo_bridge_candidate(
        &parent_name,
        &parent,
        &class_locants,
    )? else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_2_mixed_cross_role_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((profile, parent_name)) = p67_2_2_mixed_cross_role_profile_from_name(name) else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(3..=8).contains(&p67_center_count(&parent.graph))
        || !parent_name.ends_with("phosphoric acid")
    {
        return Ok(None);
    }
    Ok(p67_2_2_mixed_cross_role_candidates_for_parent(&parent_name, profile)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_2_mixed_cross_role_candidates_for_parent(
    parent_name: &str,
    profile: P6722MixedCrossRoleProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    let kinds = profile
        .role_counts
        .iter()
        .enumerate()
        .filter_map(|(kind, counts)| (counts.iter().sum::<usize>() > 0).then_some(kind))
        .collect::<Vec<_>>();
    let oxo_total = profile
        .role_counts
        .iter()
        .map(|counts| counts[0])
        .sum::<usize>();
    let bridge_total = profile
        .role_counts
        .iter()
        .map(|counts| counts[1])
        .sum::<usize>();
    if !(3..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || !(2..=4).contains(&kinds.len())
        || oxo_total == 0
        || bridge_total == 0
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut oxo_sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oxo")?;
            Some((2 * center - 1, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    let mut bridge_sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let index = atom.id.strip_prefix("bridge")?.parse::<usize>().ok()?;
            Some((2 * index, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    oxo_sites.sort();
    bridge_sites.sort();
    if oxo_total > oxo_sites.len() || bridge_total > bridge_sites.len() {
        return Ok(Vec::new());
    }
    let oxo_ids = oxo_sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let bridge_ids = bridge_sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let oxo_counts = kinds
        .iter()
        .map(|kind| profile.role_counts[*kind][0])
        .collect::<Vec<_>>();
    let bridge_counts = kinds
        .iter()
        .map(|kind| profile.role_counts[*kind][1])
        .collect::<Vec<_>>();
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();
    for oxo_selected in p67_2_2_disjoint_site_selections(&oxo_ids, &oxo_counts) {
        for bridge_selected in p67_2_2_disjoint_site_selections(&bridge_ids, &bridge_counts) {
            let selected = (0..kinds.len())
                .map(|class| {
                    oxo_selected[class]
                        .iter()
                        .chain(&bridge_selected[class])
                        .cloned()
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let locants = selected
                .iter()
                .map(|ids| {
                    let mut values = oxo_sites
                        .iter()
                        .chain(&bridge_sites)
                        .filter(|(_, id)| ids.contains(id))
                        .map(|(locant, _)| *locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                })
                .collect::<Vec<_>>();
            let reflected = locants
                .iter()
                .map(|values| {
                    let mut values = values
                        .iter()
                        .map(|locant| terminal_locant + 1 - locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                })
                .collect::<Vec<_>>();
            if locants > reflected {
                continue;
            }
            let mut graph = parent.clone();
            for (class, kind) in kinds.iter().copied().enumerate() {
                let replacement = P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind];
                for id in &selected[class] {
                    let atom = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *id)
                        .expect("cloned mixed cross-role site must exist");
                    atom.atomic_number = replacement.0;
                    atom.implicit_hydrogens = replacement.1;
                }
            }
            graph.validate().map_err(invalid)?;
            let mut name = String::new();
            for (class, kind) in kinds.iter().copied().enumerate() {
                let total = profile.role_counts[kind].iter().sum::<usize>();
                if class > 0 {
                    name.push('-');
                }
                name.push_str(&format!(
                    "{}-{}{}",
                    p67_2_4_format_locants(&locants[class]),
                    p67_multiplying_prefix(total)?,
                    P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2,
                ));
            }
            name.push_str(parent_name);
            let duplicate = candidates
                .iter()
                .filter(|candidate| candidate.name == name)
                .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
            if !duplicate {
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
        }
    }
    Ok(candidates)
}

fn p67_2_2_mixed_cross_role_profile_from_name(
    name: &str,
) -> Option<(P6722MixedCrossRoleProfile, String)> {
    p67_2_2_parse_cross_role_segments(name, 0, [[0usize; 2]; 4], 0)
}

fn p67_2_2_parse_cross_role_segments(
    text: &str,
    minimum_kind: usize,
    role_counts: [[usize; 2]; 4],
    class_count: usize,
) -> Option<(P6722MixedCrossRoleProfile, String)> {
    if (2..=4).contains(&class_count)
        && !text.starts_with('-')
        && text.ends_with("phosphoric acid")
        && !text.split_once('-').is_some_and(|(locants, _)| {
            p67_2_2_numeric_locant_count(locants).is_some()
        })
    {
        let oxo_total = role_counts.iter().map(|counts| counts[0]).sum::<usize>();
        let bridge_total = role_counts.iter().map(|counts| counts[1]).sum::<usize>();
        if oxo_total > 0 && bridge_total > 0 {
            return Some((
                P6722MixedCrossRoleProfile { role_counts },
                text.to_owned(),
            ));
        }
    }
    if class_count == 4 {
        return None;
    }
    let (locant_text, _) = text.split_once('-')?;
    let values = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    for kind in minimum_kind..P6722_MIXED_SAME_ROLE_REPLACEMENTS.len() {
        for total in 1usize..=15 {
            if values.len() != total {
                continue;
            }
            let Ok(multiplier) = p67_multiplying_prefix(total) else {
                continue;
            };
            let marker = format!(
                "-{multiplier}{}",
                P6722_MIXED_SAME_ROLE_REPLACEMENTS[kind].2
            );
            let Some(after_marker) = text.strip_prefix(locant_text)?.strip_prefix(&marker) else {
                continue;
            };
            let mut next_counts = role_counts;
            next_counts[kind][0] = values.iter().filter(|locant| **locant % 2 == 1).count();
            next_counts[kind][1] = total - next_counts[kind][0];
            let next_text = after_marker.strip_prefix('-').unwrap_or(after_marker);
            if let Some(parsed) = p67_2_2_parse_cross_role_segments(
                next_text,
                kind + 1,
                next_counts,
                class_count + 1,
            ) {
                return Some(parsed);
            }
        }
    }
    None
}

fn p67_2_2_mixed_cross_role_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6722MixedCrossRoleProfile> {
    let mut role_counts = [[0usize; 2]; 4];
    for atom in &graph.atoms {
        let Some(kind) = P6722_MIXED_SAME_ROLE_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number)
        else {
            continue;
        };
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let neighbor_id = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .find(|candidate| candidate.id == *neighbor_id)
                    .filter(|neighbor| neighbor.atomic_number == 15)
                    .map(|_| bond.kind)
            })
            .collect::<Vec<_>>();
        let role = match phosphorus_bonds.as_slice() {
            [BondKind::Double] => 0,
            [BondKind::Single, BondKind::Single] => 1,
            _ => continue,
        };
        role_counts[kind][role] += 1;
    }
    let present = role_counts
        .iter()
        .enumerate()
        .filter(|(_, counts)| counts.iter().sum::<usize>() > 0)
        .collect::<Vec<_>>();
    if !(2..=4).contains(&present.len())
        || present.iter().map(|(_, counts)| counts[0]).sum::<usize>() == 0
        || present.iter().map(|(_, counts)| counts[1]).sum::<usize>() == 0
    {
        return None;
    }
    Some(P6722MixedCrossRoleProfile { role_counts })
}

fn p67_2_4_imido_amide_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !name.contains("phosphoric") || !name.ends_with("amide") {
        return Ok(None);
    }
    for center_count in 2..=64 {
        let parent_names = if center_count == 2 {
            vec!["diphosphoric acid".to_string()]
        } else {
            p67_2_1_higher_names_for_center_count(center_count)?
                .into_iter()
                .filter(|parent| parent.ends_with("phosphoric acid"))
                .collect()
        };
        for parent_name in parent_names {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            if !name.contains(stem) {
                continue;
            }
            if let Some(candidate) = p67_2_4_imido_amide_candidates_for_parent(&parent_name)?
                .into_iter()
                .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_4_chalcogen_mixed_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if let Some(candidate) =
        p67_2_4_higher_phosphoric_chalcogen_mixed_candidate_from_name(name)?
    {
        return Ok(Some(candidate.graph));
    }
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            if !parent_name.ends_with("phosphoric acid") {
                continue;
            }
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            let Some((prefix_text, class_text)) = name.split_once(stem) else {
                continue;
            };
            if !class_text.starts_with(' ') {
                continue;
            }
            let Some((hydrazide_locant_text, after_locants)) = prefix_text.split_once('-') else {
                continue;
            };
            let hydrazide_locants = hydrazide_locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .ok();
            let Some(hydrazide_locants) = hydrazide_locants else {
                continue;
            };
            if hydrazide_locants.is_empty()
                || hydrazide_locants
                    .iter()
                    .any(|locant| locant % 2 == 0 || *locant > 2 * center_count - 1)
            {
                continue;
            }
            let marker = format!(
                "{}hydrazido",
                p67_multiplying_prefix(hydrazide_locants.len())?
            );
            let Some(chalcogen_prefix) = after_locants
                .strip_prefix(&marker)
                .and_then(|text| text.strip_prefix('-'))
            else {
                continue;
            };
            let Some(chalcogen_profile) = p67_2_4_any_chalcogen_profile_from_prefix(
                chalcogen_prefix,
            )
            .or_else(|| {
                p67_2_4_complete_uniform_chalcogen_profile_from_prefix(
                    chalcogen_prefix,
                    center_count,
                )
            })
            else {
                continue;
            };
            let mut hydrazide_counts = vec![0usize; center_count];
            for locant in hydrazide_locants {
                hydrazide_counts[(locant - 1) / 2] += 1;
            }
            let profile = P6724ChalcogenMixedDerivativeProfile {
                chalcogen_role_counts: chalcogen_profile.role_counts,
                hydrazide_counts,
            };
            if let Some(candidate) = p67_2_4_chalcogen_mixed_derivative_candidates_for_parent(
                &parent_name,
                &profile,
            )?
            .into_iter()
            .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_4_higher_phosphoric_chalcogen_mixed_candidate_from_name(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((modified_stem, amide_token)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    for center_count in 9..=64 {
        let parent_name = format!(
            "{}phosphoric acid",
            basic_numerical_term(center_count).map_err(invalid)?
        );
        let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
        let Some(prefix_text) = modified_stem.strip_suffix(stem) else {
            continue;
        };
        let Some((hydrazide_locant_text, after_locants)) = prefix_text.split_once('-') else {
            continue;
        };
        let hydrazide_locants = hydrazide_locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok();
        let Some(hydrazide_locants) = hydrazide_locants else {
            continue;
        };
        if hydrazide_locants.is_empty()
            || hydrazide_locants.windows(2).any(|pair| pair[0] > pair[1])
        {
            continue;
        }
        let hydrazido_marker = format!(
            "{}hydrazido-",
            p67_multiplying_prefix(hydrazide_locants.len())?
        );
        let Some(chalcogen_prefix) = after_locants.strip_prefix(&hydrazido_marker) else {
            continue;
        };
        let Some(amide_locants) = p67_2_4_parse_locanted_class_token(amide_token, "amide")?
        else {
            continue;
        };
        let Some(chalcogen_locants) =
            p67_2_4_parse_exact_chalcogen_prefix(chalcogen_prefix, center_count)
        else {
            continue;
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        let Some(candidate) = p67_2_4_higher_phosphoric_chalcogen_mixed_candidate(
            &parent_name,
            &parent,
            &amide_locants,
            &hydrazide_locants,
            &chalcogen_locants,
        )? else {
            continue;
        };
        return Ok((candidate.name == name).then_some(candidate));
    }
    Ok(None)
}

fn p67_2_4_parse_exact_chalcogen_prefix(
    text: &str,
    center_count: usize,
) -> Option<[Vec<usize>; 3]> {
    let total_positions = 2 * center_count - 1;
    for kind in 0..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
        let marker = format!(
            "{}{}",
            p67_multiplying_prefix(total_positions).ok()?,
            P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
        );
        if text == marker {
            let mut result: [Vec<usize>; 3] = std::array::from_fn(|_| Vec::new());
            result[kind] = (1..=total_positions).collect();
            return Some(result);
        }
    }
    fn parse_segments(
        text: &str,
        minimum_kind: usize,
        total_positions: usize,
        mut result: [Vec<usize>; 3],
    ) -> Option<[Vec<usize>; 3]> {
        let (locant_text, _) = text.split_once('-')?;
        let locants = locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        if locants.is_empty()
            || locants.windows(2).any(|pair| pair[0] > pair[1])
            || locants.iter().any(|locant| !(1..=total_positions).contains(locant))
            || result.iter().flatten().any(|used| locants.contains(used))
        {
            return None;
        }
        for kind in minimum_kind..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
            let marker = format!(
                "{}-{}{}",
                locant_text,
                p67_multiplying_prefix(locants.len()).ok()?,
                P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
            );
            let Some(after_marker) = text.strip_prefix(&marker) else {
                continue;
            };
            result[kind] = locants.clone();
            if after_marker.is_empty() {
                return Some(result);
            }
            let Some(rest) = after_marker.strip_prefix('-') else {
                continue;
            };
            if let Some(parsed) = parse_segments(rest, kind + 1, total_positions, result.clone()) {
                return Some(parsed);
            }
        }
        None
    }
    let parsed = parse_segments(
        text,
        0,
        total_positions,
        std::array::from_fn(|_| Vec::new()),
    )?;
    parsed.iter().flatten().next().is_some().then_some(parsed)
}

fn p67_2_4_higher_phosphoric_chalcogen_mixed_candidate(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    amide_locants: &[usize],
    hydrazide_locants: &[usize],
    chalcogen_locants: &[Vec<usize>; 3],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(None);
    }
    let total_positions = 2 * center_count - 1;
    let chalcogen_total = chalcogen_locants.iter().map(Vec::len).sum::<usize>();
    if chalcogen_total == 0 || chalcogen_total > total_positions {
        return Ok(None);
    }
    let mut all_chalcogen_locants = chalcogen_locants.iter().flatten().copied().collect::<Vec<_>>();
    all_chalcogen_locants.sort_unstable();
    if all_chalcogen_locants.windows(2).any(|pair| pair[0] == pair[1])
        || all_chalcogen_locants
            .iter()
            .any(|locant| !(1..=total_positions).contains(locant))
    {
        return Ok(None);
    }
    let reverse_chalcogen_locants: [Vec<usize>; 3] = std::array::from_fn(|kind| {
        let mut locants = chalcogen_locants[kind]
            .iter()
            .map(|locant| 2 * center_count - locant)
            .collect::<Vec<_>>();
        locants.sort_unstable();
        locants
    });
    let reverse_amide = p67_2_4_mirror_locants(amide_locants, center_count);
    let reverse_hydrazide = p67_2_4_mirror_locants(hydrazide_locants, center_count);
    if (amide_locants, hydrazide_locants, chalcogen_locants)
        > (
            reverse_amide.as_slice(),
            reverse_hydrazide.as_slice(),
            &reverse_chalcogen_locants,
        )
    {
        return Ok(None);
    }
    let Some(mut base) = p67_2_4_mixed_candidate_from_locants(
        parent_name,
        parent,
        amide_locants,
        hydrazide_locants,
    )? else {
        return Ok(None);
    };
    let Some((phosphorus_order, _)) = p67_2_4_phosphorus_chain_orders(parent) else {
        return Ok(None);
    };
    for (kind, locants) in chalcogen_locants.iter().enumerate() {
        for &locant in locants {
            let oxygen_id = if locant % 2 == 1 {
                let phosphorus_id = &phosphorus_order[(locant - 1) / 2];
                parent.bonds.iter().find_map(|bond| {
                    if bond.kind != BondKind::Double || !bond.atoms.contains(phosphorus_id) {
                        return None;
                    }
                    let other = if bond.atoms[0] == *phosphorus_id { &bond.atoms[1] } else { &bond.atoms[0] };
                    parent.atoms.iter().find(|atom| atom.id == *other && atom.atomic_number == 8).map(|atom| atom.id.clone())
                })
            } else {
                let left = &phosphorus_order[locant / 2 - 1];
                let right = &phosphorus_order[locant / 2];
                parent.atoms.iter().find(|atom| {
                    atom.atomic_number == 8
                        && parent.bonds.iter().any(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&atom.id) && bond.atoms.contains(left))
                        && parent.bonds.iter().any(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&atom.id) && bond.atoms.contains(right))
                }).map(|atom| atom.id.clone())
            };
            let Some(oxygen_id) = oxygen_id else { return Ok(None) };
            base.graph.atoms.iter_mut().find(|atom| atom.id == oxygen_id)
                .expect("parent chalcogen replacement site must remain in derivative")
                .atomic_number = P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].0;
        }
    }
    base.graph.validate().map_err(invalid)?;
    let present_kinds = chalcogen_locants.iter().filter(|locants| !locants.is_empty()).count();
    let omit_replacement_locants = chalcogen_total == total_positions && present_kinds == 1;
    let mut prefix = format!(
        "{}-{}hydrazido",
        p67_2_4_format_locants(hydrazide_locants),
        p67_multiplying_prefix(hydrazide_locants.len())?,
    );
    for kind in 0..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
        if chalcogen_locants[kind].is_empty() { continue; }
        if omit_replacement_locants {
            prefix.push_str(&format!(
                "-{}{}",
                p67_multiplying_prefix(chalcogen_locants[kind].len())?,
                P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
            ));
        } else {
            prefix.push_str(&format!(
                "-{}-{}{}",
                p67_2_4_format_locants(&chalcogen_locants[kind]),
                p67_multiplying_prefix(chalcogen_locants[kind].len())?,
                P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
            ));
        }
    }
    let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
    base.name = format!(
        "{prefix}{stem} {}-{}amide",
        p67_2_4_format_locants(amide_locants),
        p67_multiplying_prefix(amide_locants.len())?,
    );
    Ok(Some(base))
}

fn p67_2_4_mirror_locants(locants: &[usize], center_count: usize) -> Vec<usize> {
    let mut mirrored = locants
        .iter()
        .map(|locant| 2 * center_count - locant)
        .collect::<Vec<_>>();
    mirrored.sort_unstable();
    mirrored
}

fn p67_2_4_higher_phosphoric_chalcogen_mixed_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let phosphorus_count = graph.atoms.iter().filter(|atom| atom.atomic_number == 15).count();
    if !(9..=64).contains(&phosphorus_count) {
        return Ok(None);
    }
    let Some(locants) = p67_2_4_chalcogen_mixed_derivative_locants_from_graph(graph) else {
        return Ok(None);
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(phosphorus_count).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) = p67_2_4_higher_phosphoric_chalcogen_mixed_candidate(
        &parent_name,
        &parent,
        &locants.amide_locants,
        &locants.hydrazide_locants,
        &locants.chalcogen_locants,
    )? else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_4_chalcogen_mixed_derivative_candidates_for_parent(
    parent_name: &str,
    profile: &P6724ChalcogenMixedDerivativeProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || profile.hydrazide_counts.len() != center_count
    {
        return Ok(Vec::new());
    }
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some((center, _)) = p67_ligand_indices(&atom.id, "oh") else {
            continue;
        };
        if center == 0 || center > center_count {
            continue;
        }
        hydroxy_by_center[center - 1].push(atom.id.clone());
    }
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    let hydrazide_total = profile.hydrazide_counts.iter().sum::<usize>();
    let chalcogen_total = profile
        .chalcogen_role_counts
        .iter()
        .flat_map(|counts| counts.iter())
        .sum::<usize>();
    if hydrazide_total == 0
        || hydrazide_total >= total_sites
        || chalcogen_total == 0
        || chalcogen_total > 2 * center_count - 1
        || profile
            .hydrazide_counts
            .iter()
            .zip(&hydroxy_by_center)
            .any(|(count, ids)| *count > ids.len())
    {
        return Ok(Vec::new());
    }
    let chalcogen_profile = P6724MixedChalcogenProfile {
        role_counts: profile.chalcogen_role_counts,
    };
    let base_candidates = p67_2_4_uniform_amide_candidates_for_chalcogen_profile(
        parent_name,
        chalcogen_profile,
    )?;
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut distributions = vec![profile.hydrazide_counts.clone()];
    let mut reversed = profile.hydrazide_counts.clone();
    reversed.reverse();
    if reversed != profile.hydrazide_counts {
        distributions.push(reversed);
    }
    let mut candidates: Vec<P6722GeneratedCandidate> = Vec::new();
    for base in base_candidates {
        for hydrazide_counts in &distributions {
            let mut graph = base.graph.clone();
            let mut serial = 1usize;
            for (center_index, ids) in hydroxy_by_center.iter().enumerate() {
                for hydroxy_id in ids.iter().take(hydrazide_counts[center_index]) {
                    let atom = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *hydroxy_id)
                        .expect("uniform amide site must retain its parent id");
                    atom.implicit_hydrogens = 1;
                    p67_append_chain_atom(
                        &mut graph,
                        hydroxy_id,
                        7,
                        BondKind::Single,
                        serial,
                        "chalcogen_mixed_hydrazide_n",
                    );
                    graph
                        .atoms
                        .last_mut()
                        .expect("new mixed hydrazide nitrogen")
                        .implicit_hydrogens = 2;
                    serial += 1;
                }
            }
            graph.validate().map_err(invalid)?;
            let Some(locants) = p67_2_4_chalcogen_mixed_derivative_locants_from_graph(&graph)
            else {
                continue;
            };
            if locants.profile != *profile {
                continue;
            }
            let mut name = format!(
                "{}-{}hydrazido",
                p67_2_4_format_locants(&locants.hydrazide_locants),
                p67_multiplying_prefix(locants.hydrazide_locants.len())?
            );
            let present_chalcogen_kinds = locants
                .chalcogen_locants
                .iter()
                .filter(|locants| !locants.is_empty())
                .count();
            let omit_replacement_locants = chalcogen_total == 2 * center_count - 1
                && present_chalcogen_kinds == 1;
            for kind in 0..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
                if locants.chalcogen_locants[kind].is_empty() {
                    continue;
                }
                if omit_replacement_locants {
                    name.push_str(&format!(
                        "-{}{}",
                        p67_multiplying_prefix(locants.chalcogen_locants[kind].len())?,
                        P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
                    ));
                } else {
                    name.push_str(&format!(
                        "-{}-{}{}",
                        p67_2_4_format_locants(&locants.chalcogen_locants[kind]),
                        p67_multiplying_prefix(locants.chalcogen_locants[kind].len())?,
                        P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
                    ));
                }
            }
            name.push_str(stem);
            name.push_str(&format!(
                " {}-{}amide",
                p67_2_4_format_locants(&locants.amide_locants),
                p67_multiplying_prefix(locants.amide_locants.len())?
            ));
            let duplicate = candidates
                .iter()
                .filter(|candidate| candidate.name == name)
                .any(|candidate| graphs_match(&candidate.graph, &graph).unwrap_or(false));
            if !duplicate {
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
        }
    }
    Ok(candidates)
}

fn p67_2_4_uniform_amide_candidates_for_chalcogen_profile(
    parent_name: &str,
    profile: P6724MixedChalcogenProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let kinds = profile
        .role_counts
        .iter()
        .enumerate()
        .filter_map(|(kind, counts)| (counts.iter().sum::<usize>() > 0).then_some(kind))
        .collect::<Vec<_>>();
    let mut candidates = if kinds.len() == 1 {
        let kind = kinds[0];
        let replacement_count = profile.role_counts[kind].iter().sum::<usize>();
        let atomic_number = P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].0;
        if replacement_count <= 2 {
            p67_2_4_single_chalcogen_uniform_candidates_for_parent(parent_name)?
        } else {
            p67_2_4_multisite_chalcogen_uniform_candidates_for_parent(
                parent_name,
                atomic_number,
                replacement_count,
            )?
        }
    } else if (2..=3).contains(&kinds.len()) {
        p67_2_4_mixed_chalcogen_uniform_candidates_for_parent(parent_name, profile)?
    } else {
        Vec::new()
    };
    candidates.retain(|candidate| {
        candidate.name.ends_with("amide")
            && p67_2_4_any_chalcogen_profile_from_graph(&candidate.graph) == Some(profile)
    });
    Ok(candidates)
}

fn p67_2_4_chalcogen_mixed_derivative_locants_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6724ChalcogenMixedDerivativeLocants> {
    let chalcogen_profile = p67_2_4_any_chalcogen_profile_from_graph(graph)?;
    let (forward, reverse) = p67_2_4_phosphorus_chain_orders(graph)?;
    let forward_locants =
        p67_2_4_chalcogen_mixed_derivative_locants_for_order(graph, &forward, chalcogen_profile)?;
    let reverse_locants =
        p67_2_4_chalcogen_mixed_derivative_locants_for_order(graph, &reverse, chalcogen_profile)?;
    let forward_key = (
        &forward_locants.amide_locants,
        &forward_locants.hydrazide_locants,
        &forward_locants.chalcogen_locants,
    );
    let reverse_key = (
        &reverse_locants.amide_locants,
        &reverse_locants.hydrazide_locants,
        &reverse_locants.chalcogen_locants,
    );
    Some(if reverse_key < forward_key {
        reverse_locants
    } else {
        forward_locants
    })
}

fn p67_2_4_chalcogen_mixed_derivative_locants_for_order(
    graph: &ChemicalGraphV1,
    phosphorus_order: &[String],
    chalcogen_profile: P6724MixedChalcogenProfile,
) -> Option<P6724ChalcogenMixedDerivativeLocants> {
    let mut hydrazide_counts = vec![0usize; phosphorus_order.len()];
    let mut amide_counts = vec![0usize; phosphorus_order.len()];
    for (center_index, phosphorus_id) in phosphorus_order.iter().enumerate() {
        for bond in graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id))
        {
            let nitrogen_id = if bond.atoms[0] == *phosphorus_id {
                &bond.atoms[1]
            } else {
                &bond.atoms[0]
            };
            let nitrogen = graph
                .atoms
                .iter()
                .find(|atom| atom.id == *nitrogen_id)?;
            if nitrogen.atomic_number != 7 {
                continue;
            }
            let phosphorus_neighbors = graph
                .bonds
                .iter()
                .filter(|candidate| {
                    candidate.kind == BondKind::Single && candidate.atoms.contains(nitrogen_id)
                })
                .filter(|candidate| {
                    let other = if candidate.atoms[0] == *nitrogen_id {
                        &candidate.atoms[1]
                    } else {
                        &candidate.atoms[0]
                    };
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other)
                        .is_some_and(|atom| atom.atomic_number == 15)
                })
                .count();
            if phosphorus_neighbors != 1 {
                continue;
            }
            let has_terminal_nitrogen = graph.bonds.iter().any(|candidate| {
                if candidate.kind != BondKind::Single || !candidate.atoms.contains(nitrogen_id) {
                    return false;
                }
                let other = if candidate.atoms[0] == *nitrogen_id {
                    &candidate.atoms[1]
                } else {
                    &candidate.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *other)
                    .is_some_and(|atom| atom.atomic_number == 7)
            });
            if has_terminal_nitrogen {
                hydrazide_counts[center_index] += 1;
            } else {
                amide_counts[center_index] += 1;
            }
        }
    }
    let hydrazide_total = hydrazide_counts.iter().sum::<usize>();
    let amide_total = amide_counts.iter().sum::<usize>();
    if hydrazide_total == 0 || amide_total == 0 {
        return None;
    }
    let mut hydrazide_locants = Vec::new();
    let mut amide_locants = Vec::new();
    for center_index in 0..phosphorus_order.len() {
        hydrazide_locants.extend(std::iter::repeat_n(
            2 * center_index + 1,
            hydrazide_counts[center_index],
        ));
        amide_locants.extend(std::iter::repeat_n(
            2 * center_index + 1,
            amide_counts[center_index],
        ));
    }
    let mut chalcogen_locants: [Vec<usize>; 3] = std::array::from_fn(|_| Vec::new());
    for atom in graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 16 | 34 | 52))
    {
        let kind = P6722_ACID_CHALCOGEN_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number)?;
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                phosphorus_order
                    .iter()
                    .position(|id| id == other)
                    .map(|position| (position, bond.kind))
            })
            .collect::<Vec<_>>();
        let locant = match phosphorus_bonds.as_slice() {
            [(position, BondKind::Double)] => 2 * position + 1,
            [(left, BondKind::Single), (right, BondKind::Single)]
                if left.abs_diff(*right) == 1 =>
            {
                2 * (left.min(right) + 1)
            }
            _ => continue,
        };
        chalcogen_locants[kind].push(locant);
    }
    for locants in &mut chalcogen_locants {
        locants.sort_unstable();
    }
    Some(P6724ChalcogenMixedDerivativeLocants {
        profile: P6724ChalcogenMixedDerivativeProfile {
            chalcogen_role_counts: chalcogen_profile.role_counts,
            hydrazide_counts,
        },
        hydrazide_locants,
        amide_locants,
        chalcogen_locants,
    })
}

fn p67_2_4_phosphorus_chain_orders(
    graph: &ChemicalGraphV1,
) -> Option<(Vec<String>, Vec<String>)> {
    let phosphorus_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if !(2..=64).contains(&phosphorus_ids.len()) {
        return None;
    }
    let mut adjacency = vec![Vec::<usize>::new(); phosphorus_ids.len()];
    let mut edge_count = 0usize;
    for atom in &graph.atoms {
        let phosphorus_neighbors = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                phosphorus_ids.iter().position(|id| id == other)
            })
            .collect::<Vec<_>>();
        if phosphorus_neighbors.len() != 2 {
            continue;
        }
        let left = phosphorus_neighbors[0];
        let right = phosphorus_neighbors[1];
        if left == right || adjacency[left].contains(&right) {
            return None;
        }
        adjacency[left].push(right);
        adjacency[right].push(left);
        edge_count += 1;
    }
    if edge_count != phosphorus_ids.len() - 1
        || adjacency.iter().any(|neighbors| neighbors.is_empty() || neighbors.len() > 2)
    {
        return None;
    }
    let endpoints = adjacency
        .iter()
        .enumerate()
        .filter_map(|(index, neighbors)| (neighbors.len() == 1).then_some(index))
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return None;
    }
    let mut order_indices = Vec::with_capacity(phosphorus_ids.len());
    let mut previous = None;
    let mut current = endpoints[0];
    loop {
        order_indices.push(current);
        let next = adjacency[current]
            .iter()
            .copied()
            .find(|neighbor| Some(*neighbor) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if order_indices.len() != phosphorus_ids.len() {
        return None;
    }
    let forward = order_indices
        .iter()
        .map(|index| phosphorus_ids[*index].clone())
        .collect::<Vec<_>>();
    let reverse = forward.iter().rev().cloned().collect::<Vec<_>>();
    Some((forward, reverse))
}

fn p67_2_4_mixed_chalcogen_uniform_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            if !parent_name.ends_with("phosphoric acid") {
                continue;
            }
            let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
            let hydroxy_count = parent
                .atoms
                .iter()
                .filter(|atom| atom.id.starts_with("oh"))
                .count();
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            for class in ["amide", "hydrazide"] {
                let class_suffix = format!(" {}{class}", p67_multiplying_prefix(hydroxy_count)?);
                let Some(body) = name.strip_suffix(&class_suffix) else {
                    continue;
                };
                let Some(prefix_text) = body.strip_suffix(stem) else {
                    continue;
                };
                let Some(profile) = p67_2_4_mixed_chalcogen_profile_from_prefix(prefix_text) else {
                    continue;
                };
                if let Some(candidate) = p67_2_4_mixed_chalcogen_uniform_candidates_for_parent(
                    &parent_name,
                    profile,
                )?
                .into_iter()
                .find(|candidate| candidate.name == name)
                {
                    return Ok(Some(candidate.graph));
                }
            }
        }
    }
    Ok(None)
}

fn p67_2_4_mixed_chalcogen_profile_from_prefix(
    prefix_text: &str,
) -> Option<P6724MixedChalcogenProfile> {
    p67_2_4_parse_chalcogen_prefix_segments(prefix_text, 0, [[0usize; 2]; 3], 0, 2)
}

fn p67_2_4_any_chalcogen_profile_from_prefix(
    prefix_text: &str,
) -> Option<P6724MixedChalcogenProfile> {
    p67_2_4_parse_chalcogen_prefix_segments(prefix_text, 0, [[0usize; 2]; 3], 0, 1)
}

fn p67_2_4_complete_uniform_chalcogen_profile_from_prefix(
    prefix_text: &str,
    center_count: usize,
) -> Option<P6724MixedChalcogenProfile> {
    let total = 2 * center_count - 1;
    for kind in 0..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
        let marker = format!(
            "{}{}",
            p67_multiplying_prefix(total).ok()?,
            P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
        );
        if prefix_text == marker {
            let mut role_counts = [[0usize; 2]; 3];
            role_counts[kind] = [center_count, center_count - 1];
            return Some(P6724MixedChalcogenProfile { role_counts });
        }
    }
    None
}

fn p67_2_4_parse_chalcogen_prefix_segments(
    text: &str,
    minimum_kind: usize,
    role_counts: [[usize; 2]; 3],
    class_count: usize,
    minimum_classes: usize,
) -> Option<P6724MixedChalcogenProfile> {
    if text.is_empty() {
        return (minimum_classes..=3)
            .contains(&class_count)
            .then_some(P6724MixedChalcogenProfile { role_counts });
    }
    if class_count == 3 {
        return None;
    }
    let (locant_text, _) = text.split_once('-')?;
    let locants = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .ok()?;
    for kind in minimum_kind..P6722_ACID_CHALCOGEN_REPLACEMENTS.len() {
        for total in 1usize..=15 {
            if locants.len() != total {
                continue;
            }
            let marker = format!(
                "-{}{}",
                p67_multiplying_prefix(total).ok()?,
                P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
            );
            let Some(after_marker) = text.strip_prefix(locant_text)?.strip_prefix(&marker) else {
                continue;
            };
            let next_text = if after_marker.is_empty() {
                after_marker
            } else {
                after_marker.strip_prefix('-')?
            };
            let mut next_counts = role_counts;
            next_counts[kind][0] = locants.iter().filter(|locant| **locant % 2 == 1).count();
            next_counts[kind][1] = total - next_counts[kind][0];
            if let Some(profile) = p67_2_4_parse_chalcogen_prefix_segments(
                next_text,
                kind + 1,
                next_counts,
                class_count + 1,
                minimum_classes,
            ) {
                return Some(profile);
            }
        }
    }
    None
}

fn p67_2_4_mixed_chalcogen_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6724MixedChalcogenProfile> {
    let profile = p67_2_4_any_chalcogen_profile_from_graph(graph)?;
    let class_count = profile
        .role_counts
        .iter()
        .filter(|counts| counts.iter().sum::<usize>() > 0)
        .count();
    (2..=3).contains(&class_count).then_some(profile)
}

fn p67_2_4_any_chalcogen_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<P6724MixedChalcogenProfile> {
    let phosphorus_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    if !(2..=64).contains(&phosphorus_ids.len()) {
        return None;
    }
    let mut role_counts = [[0usize; 2]; 3];
    for atom in graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 16 | 34 | 52))
    {
        let kind = P6722_ACID_CHALCOGEN_REPLACEMENTS
            .iter()
            .position(|replacement| replacement.0 == atom.atomic_number)?;
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                phosphorus_ids.contains(other).then_some(bond.kind)
            })
            .collect::<Vec<_>>();
        let role = match phosphorus_bonds.as_slice() {
            [BondKind::Double] => 0,
            [BondKind::Single, BondKind::Single] => 1,
            _ => continue,
        };
        role_counts[kind][role] += 1;
    }
    let class_count = role_counts
        .iter()
        .filter(|counts| counts.iter().sum::<usize>() > 0)
        .count();
    (1..=3)
        .contains(&class_count)
        .then_some(P6724MixedChalcogenProfile { role_counts })
}

fn p67_2_4_mixed_chalcogen_uniform_candidates_for_parent(
    parent_name: &str,
    profile: P6724MixedChalcogenProfile,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || !parent.atoms.iter().any(|atom| atom.id == "bridge1")
    {
        return Ok(Vec::new());
    }
    let kinds = profile
        .role_counts
        .iter()
        .enumerate()
        .filter_map(|(kind, counts)| (counts.iter().sum::<usize>() > 0).then_some(kind))
        .collect::<Vec<_>>();
    if !(2..=3).contains(&kinds.len()) {
        return Ok(Vec::new());
    }
    let mut oxo_sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oxo")?;
            Some((2 * center - 1, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    let mut bridge_sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let index = atom.id.strip_prefix("bridge")?.parse::<usize>().ok()?;
            Some((2 * index, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    oxo_sites.sort();
    bridge_sites.sort();
    let oxo_total = profile
        .role_counts
        .iter()
        .map(|counts| counts[0])
        .sum::<usize>();
    let bridge_total = profile
        .role_counts
        .iter()
        .map(|counts| counts[1])
        .sum::<usize>();
    let replacement_total = oxo_total + bridge_total;
    if oxo_total > oxo_sites.len()
        || bridge_total > bridge_sites.len()
        || replacement_total > oxo_sites.len() + bridge_sites.len()
    {
        return Ok(Vec::new());
    }
    let oxo_ids = oxo_sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let bridge_ids = bridge_sites
        .iter()
        .map(|(_, id)| id.clone())
        .collect::<Vec<_>>();
    let oxo_counts = kinds
        .iter()
        .map(|kind| profile.role_counts[*kind][0])
        .collect::<Vec<_>>();
    let bridge_counts = kinds
        .iter()
        .map(|kind| profile.role_counts[*kind][1])
        .collect::<Vec<_>>();
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    let terminal_locant = 2 * center_count - 1;
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut candidates = Vec::new();
    for oxo_selected in p67_2_2_disjoint_site_selections(&oxo_ids, &oxo_counts) {
        for bridge_selected in p67_2_2_disjoint_site_selections(&bridge_ids, &bridge_counts) {
            let selected = (0..kinds.len())
                .map(|class| {
                    oxo_selected[class]
                        .iter()
                        .chain(&bridge_selected[class])
                        .cloned()
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            let locants = selected
                .iter()
                .map(|ids| {
                    let mut values = oxo_sites
                        .iter()
                        .chain(&bridge_sites)
                        .filter(|(_, id)| ids.contains(id))
                        .map(|(locant, _)| *locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                })
                .collect::<Vec<_>>();
            let reflected = locants
                .iter()
                .map(|values| {
                    let mut values = values
                        .iter()
                        .map(|locant| terminal_locant + 1 - locant)
                        .collect::<Vec<_>>();
                    values.sort_unstable();
                    values
                })
                .collect::<Vec<_>>();
            if locants > reflected {
                continue;
            }
            for (hydrazide, class) in [(false, "amide"), (true, "hydrazide")] {
                let mut graph = parent.clone();
                for (class_index, kind) in kinds.iter().copied().enumerate() {
                    let atomic_number = P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].0;
                    for id in &selected[class_index] {
                        let atom = graph
                            .atoms
                            .iter_mut()
                            .find(|atom| atom.id == *id)
                            .expect("cloned mixed chalcogen site must exist");
                        atom.atomic_number = atomic_number;
                        atom.implicit_hydrogens = 0;
                    }
                }
                let mut serial = 1usize;
                for hydroxy_id in &hydroxy_ids {
                    let atom = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *hydroxy_id)
                        .expect("cloned acid hydroxy site must exist");
                    atom.atomic_number = 7;
                    atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
                    if hydrazide {
                        p67_append_chain_atom(
                            &mut graph,
                            hydroxy_id,
                            7,
                            BondKind::Single,
                            serial,
                            "mixed_chalcogen_uniform_hydrazide_n",
                        );
                        graph
                            .atoms
                            .last_mut()
                            .expect("new hydrazide nitrogen")
                            .implicit_hydrogens = 2;
                        serial += 1;
                    }
                }
                graph.validate().map_err(invalid)?;
                let mut name = String::new();
                for (class_index, kind) in kinds.iter().copied().enumerate() {
                    if class_index > 0 {
                        name.push('-');
                    }
                    name.push_str(&format!(
                        "{}-{}{}",
                        p67_2_4_format_locants(&locants[class_index]),
                        p67_multiplying_prefix(selected[class_index].len())?,
                        P6722_ACID_CHALCOGEN_REPLACEMENTS[kind].1,
                    ));
                }
                name.push_str(stem);
                name.push_str(&format!(
                    " {}{class}",
                    p67_multiplying_prefix(hydroxy_ids.len())?
                ));
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
        }
    }
    Ok(candidates)
}

fn p67_2_4_multisite_chalcogen_uniform_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            let Some((prefix_text, class_text)) = name.split_once(stem) else {
                continue;
            };
            if class_text.is_empty() || !class_text.starts_with(' ') {
                continue;
            }
            if !prefix_text.contains('-') {
                let replacement_count = 2 * center_count - 1;
                for (atomic_number, prefix) in [(16, "thio"), (34, "seleno"), (52, "telluro")] {
                    let expected = format!(
                        "{}{}",
                        p67_multiplying_prefix(replacement_count)?,
                        prefix
                    );
                    if prefix_text != expected {
                        continue;
                    }
                    if let Some(candidate) =
                        p67_2_4_multisite_chalcogen_uniform_candidates_for_parent(
                            &parent_name,
                            atomic_number,
                            replacement_count,
                        )?
                        .into_iter()
                        .find(|candidate| candidate.name == name)
                    {
                        return Ok(Some(candidate.graph));
                    }
                }
                continue;
            }
            let Some((locants, replacement_word)) = prefix_text.split_once('-') else {
                continue;
            };
            let replacement_count = locants.split(',').count();
            if replacement_count < 3 {
                continue;
            }
            let mut profile = None;
            for (atomic_number, prefix) in [(16, "thio"), (34, "seleno"), (52, "telluro")] {
                let expected = format!(
                    "{}{}",
                    p67_multiplying_prefix(replacement_count)?,
                    prefix
                );
                if replacement_word == expected {
                    profile = Some((atomic_number, replacement_count));
                    break;
                }
            }
            let Some((atomic_number, replacement_count)) = profile else {
                continue;
            };
            if let Some(candidate) = p67_2_4_multisite_chalcogen_uniform_candidates_for_parent(
                &parent_name,
                atomic_number,
                replacement_count,
            )?
            .into_iter()
            .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_4_multisite_chalcogen_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<(u8, usize)> {
    let phosphorus_ids = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .map(|atom| atom.id.as_str())
        .collect::<HashSet<_>>();
    if !(2..=8).contains(&phosphorus_ids.len()) {
        return None;
    }
    let mut replacements = Vec::new();
    for atom in graph
        .atoms
        .iter()
        .filter(|atom| matches!(atom.atomic_number, 16 | 34 | 52))
    {
        let phosphorus_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&atom.id))
            .filter_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    bond.atoms[1].as_str()
                } else {
                    bond.atoms[0].as_str()
                };
                phosphorus_ids.contains(other).then_some(bond.kind)
            })
            .collect::<Vec<_>>();
        if matches!(phosphorus_bonds.as_slice(), [BondKind::Double])
            || (phosphorus_bonds.len() == 2
                && phosphorus_bonds
                    .iter()
                    .all(|kind| *kind == BondKind::Single))
        {
            replacements.push(atom.atomic_number);
        }
    }
    if replacements.len() < 3 || replacements.iter().any(|value| *value != replacements[0]) {
        return None;
    }
    Some((replacements[0], replacements.len()))
}

fn p67_2_4_multisite_chalcogen_uniform_candidates_for_parent(
    parent_name: &str,
    atomic_number: u8,
    replacement_count: usize,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let prefix = match atomic_number {
        16 => "thio",
        34 => "seleno",
        52 => "telluro",
        _ => return Ok(Vec::new()),
    };
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || !parent.atoms.iter().any(|atom| atom.id == "bridge1")
    {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let locant = atom
                .id
                .strip_prefix("bridge")
                .and_then(|value| value.parse::<usize>().ok())
                .map(|index| 2 * index)
                .or_else(|| {
                    p67_ligand_indices(&atom.id, "oxo")
                        .map(|(center, _)| 2 * center - 1)
                })?;
            Some((locant, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by_key(|(locant, _)| *locant);
    if replacement_count < 3 || replacement_count > sites.len() {
        return Ok(Vec::new());
    }
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    let site_ids = sites.iter().map(|(_, id)| id.clone()).collect::<Vec<_>>();
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut candidates = Vec::new();
    let mut seen_locants = HashSet::new();
    for selection in p67_2_2_disjoint_site_selections(&site_ids, &[replacement_count]) {
        let selected = &selection[0];
        let mut locants = sites
            .iter()
            .filter(|(_, id)| selected.contains(id))
            .map(|(locant, _)| *locant)
            .collect::<Vec<_>>();
        locants.sort_unstable();
        let mut reflected = locants
            .iter()
            .map(|locant| terminal_locant + 1 - locant)
            .collect::<Vec<_>>();
        reflected.sort_unstable();
        if locants > reflected || !seen_locants.insert(locants.clone()) {
            continue;
        }
        for (hydrazide, class) in [(false, "amide"), (true, "hydrazide")] {
            let mut graph = parent.clone();
            for site_id in selected {
                let replacement = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *site_id)
                    .expect("cloned oxo or bridge site must exist");
                replacement.atomic_number = atomic_number;
                replacement.implicit_hydrogens = 0;
            }
            let mut serial = 1usize;
            for hydroxy_id in &hydroxy_ids {
                let atom = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *hydroxy_id)
                    .expect("cloned acid hydroxy site must exist");
                atom.atomic_number = 7;
                atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
                if hydrazide {
                    p67_append_chain_atom(
                        &mut graph,
                        hydroxy_id,
                        7,
                        BondKind::Single,
                        serial,
                        "multisite_chalcogen_uniform_hydrazide_n",
                    );
                    graph
                        .atoms
                        .last_mut()
                        .expect("new hydrazide nitrogen")
                        .implicit_hydrogens = 2;
                    serial += 1;
                }
            }
            graph.validate().map_err(invalid)?;
            let replacement_head = if replacement_count == sites.len() {
                format!("{}{prefix}", p67_multiplying_prefix(replacement_count)?)
            } else {
                format!(
                    "{}-{}{prefix}",
                    p67_2_4_format_locants(&locants),
                    p67_multiplying_prefix(replacement_count)?,
                )
            };
            let name = format!(
                "{replacement_head}{stem} {}{class}",
                p67_multiplying_prefix(hydroxy_ids.len())?,
            );
            candidates.push(P6722GeneratedCandidate { name, graph });
        }
    }
    Ok(candidates)
}

fn p67_2_4_single_chalcogen_uniform_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name.strip_suffix(" acid").unwrap_or(&parent_name);
            if !name.contains(stem) {
                continue;
            }
            if let Some(candidate) =
                p67_2_4_single_chalcogen_uniform_candidates_for_parent(&parent_name)?
                    .into_iter()
                    .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_4_single_chalcogen_uniform_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || parent
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 15)
            .count()
            != center_count
    {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    if !oxygen_bridged {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Ok(Vec::new());
    }
    let all_sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let locant = atom
                .id
                .strip_prefix("bridge")
                .and_then(|value| value.parse::<usize>().ok())
                .map(|index| 2 * index)
                .or_else(|| {
                    p67_ligand_indices(&atom.id, "oxo")
                        .map(|(center, _)| 2 * center - 1)
                })?;
            Some((locant, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    let sites = all_sites
        .iter()
        .filter(|(locant, _)| *locant <= terminal_locant + 1 - *locant)
        .cloned()
        .collect::<Vec<_>>();
    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut candidates = Vec::new();
    for (locant, site_id) in sites {
        for (atomic_number, prefix) in [(16, "thio"), (34, "seleno"), (52, "telluro")] {
            for (hydrazide, class) in [(false, "amide"), (true, "hydrazide")] {
                let mut graph = parent.clone();
                let replacement = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == site_id)
                    .expect("cloned oxo or bridge site must exist");
                replacement.atomic_number = atomic_number;
                replacement.implicit_hydrogens = 0;
                let mut serial = 1usize;
                for hydroxy_id in &hydroxy_ids {
                    let atom = graph
                        .atoms
                        .iter_mut()
                        .find(|atom| atom.id == *hydroxy_id)
                        .expect("cloned acid hydroxy site must exist");
                    atom.atomic_number = 7;
                    atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
                    if hydrazide {
                        p67_append_chain_atom(
                            &mut graph,
                            hydroxy_id,
                            7,
                            BondKind::Single,
                            serial,
                            "chalcogen_uniform_hydrazide_n",
                        );
                        graph
                            .atoms
                            .last_mut()
                            .expect("new hydrazide nitrogen")
                            .implicit_hydrogens = 2;
                        serial += 1;
                    }
                }
                graph.validate().map_err(invalid)?;
                let name = format!(
                    "{locant}-{prefix}{stem} {}{class}",
                    p67_multiplying_prefix(hydroxy_ids.len())?
                );
                candidates.push(P6722GeneratedCandidate { name, graph });
            }
        }
    }
    for left_index in 0..all_sites.len() {
        for right_index in left_index + 1..all_sites.len() {
            let mut selected = [
                all_sites[left_index].clone(),
                all_sites[right_index].clone(),
            ];
            selected.sort_by_key(|(locant, _)| *locant);
            let locants = selected.iter().map(|(locant, _)| *locant).collect::<Vec<_>>();
            let mut reflected = locants
                .iter()
                .map(|locant| terminal_locant + 1 - locant)
                .collect::<Vec<_>>();
            reflected.sort_unstable();
            if locants > reflected {
                continue;
            }
            for (atomic_number, prefix) in [(16, "thio"), (34, "seleno"), (52, "telluro")] {
                for (hydrazide, class) in [(false, "amide"), (true, "hydrazide")] {
                    let mut graph = parent.clone();
                    for (_, site_id) in &selected {
                        let replacement = graph
                            .atoms
                            .iter_mut()
                            .find(|atom| atom.id == *site_id)
                            .expect("cloned oxo or bridge site must exist");
                        replacement.atomic_number = atomic_number;
                        replacement.implicit_hydrogens = 0;
                    }
                    let mut serial = 1usize;
                    for hydroxy_id in &hydroxy_ids {
                        let atom = graph
                            .atoms
                            .iter_mut()
                            .find(|atom| atom.id == *hydroxy_id)
                            .expect("cloned acid hydroxy site must exist");
                        atom.atomic_number = 7;
                        atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
                        if hydrazide {
                            p67_append_chain_atom(
                                &mut graph,
                                hydroxy_id,
                                7,
                                BondKind::Single,
                                serial,
                                "dichalcogen_uniform_hydrazide_n",
                            );
                            graph
                                .atoms
                                .last_mut()
                                .expect("new hydrazide nitrogen")
                                .implicit_hydrogens = 2;
                            serial += 1;
                        }
                    }
                    graph.validate().map_err(invalid)?;
                    let name = format!(
                        "{}-di{prefix}{stem} {}{class}",
                        p67_2_4_format_locants(&locants),
                        p67_multiplying_prefix(hydroxy_ids.len())?
                    );
                    candidates.push(P6722GeneratedCandidate { name, graph });
                }
            }
        }
    }
    Ok(candidates)
}

fn p67_2_4_imido_amide_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=64).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || parent
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 15)
            .count()
            != center_count
    {
        return Ok(Vec::new());
    }
    let mut bridge_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("bridge"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    let mut oxo_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oxo"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    bridge_ids.sort();
    oxo_ids.sort();
    if bridge_ids.len() != center_count - 1
        || oxo_ids.len() != center_count
        || hydroxy_ids.is_empty()
    {
        return Ok(Vec::new());
    }

    let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let amide_class = format!(
        "{}amide",
        p67_multiplying_prefix(hydroxy_ids.len())?
    );
    let mut candidates = Vec::new();
    for include_oxo in [false, true] {
        let mut graph = parent.clone();
        for hydroxy_id in &hydroxy_ids {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *hydroxy_id)
                .expect("cloned acid hydroxy site must exist");
            atom.atomic_number = 7;
            atom.implicit_hydrogens = 2;
        }
        let mut imido_ids = bridge_ids.clone();
        if include_oxo {
            imido_ids.extend(oxo_ids.iter().cloned());
        }
        for imido_id in &imido_ids {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *imido_id)
                .expect("cloned oxo or bridge site must exist");
            atom.atomic_number = 7;
            atom.implicit_hydrogens = 1;
        }
        graph.validate().map_err(invalid)?;
        let name = if include_oxo {
            format!(
                "{}imido{stem} {amide_class}",
                p67_multiplying_prefix(imido_ids.len())?
            )
        } else {
            let locants = (1..center_count)
                .map(|index| (2 * index).to_string())
                .collect::<Vec<_>>()
                .join(",");
            format!(
                "{locants}-{}imido{stem} {amide_class}",
                p67_multiplying_prefix(imido_ids.len())?
            )
        };
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_polyacid_parent_names_for_center_count(
    center_count: usize,
) -> Result<Vec<String>, NamingFailure> {
    let mut names = p67_2_1_finite_names()
        .filter_map(|name| {
            let graph = parse_p67_2_1_polyacid(name).ok()?.graph;
            (p67_center_count(&graph) == center_count).then(|| name.to_string())
        })
        .collect::<Vec<_>>();
    for name in p67_2_1_higher_names_for_center_count(center_count)? {
        if !names.contains(&name) {
            names.push(name);
        }
    }
    Ok(names)
}

fn p67_2_4_mixed_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if let Some(candidate) = p67_2_4_higher_phosphoric_mixed_candidate_from_name(name)? {
        return Ok(Some(candidate.graph));
    }
    // This bounded search is over center distributions, not individual OH
    // permutations.  P-67.2.4 gives no distinct identity to equivalent OH
    // groups on the same acid atom.
    for center_count in 2..=64 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let stem = parent_name
                .strip_suffix(" acid")
                .ok_or_else(|| {
                    invalid(format!(
                        "P-67.2.1 parent lacks acid ending: {parent_name}"
                    ))
                })?;
            if !name.contains(stem) {
                continue;
            }
            if let Some(candidate) = p67_2_4_mixed_derivative_candidates_for_parent(&parent_name)?
                .into_iter()
                .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate.graph));
            }
        }
    }
    Ok(None)
}

fn p67_2_4_mixed_derivative_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=64).contains(&center_count) {
        return Ok(Vec::new());
    }
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some(tail) = atom.id.strip_prefix("oh") else {
            continue;
        };
        let Some((center, _)) = tail.split_once('_') else {
            continue;
        };
        let Ok(center) = center.parse::<usize>() else {
            continue;
        };
        if center == 0 || center > center_count {
            continue;
        }
        hydroxy_by_center[center - 1].push(atom.id.clone());
    }
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    if total_sites < 2 || (center_count > 8 && total_sites != 2) {
        return Ok(Vec::new());
    }

    let mut distributions = vec![Vec::<usize>::new()];
    for ids in &hydroxy_by_center {
        let mut next = Vec::new();
        for distribution in distributions {
            for hydrazide_count in 0..=ids.len() {
                let mut candidate = distribution.clone();
                candidate.push(hydrazide_count);
                next.push(candidate);
            }
        }
        distributions = next;
    }

    let stem = parent_name
        .strip_suffix(" acid")
        .ok_or_else(|| {
            invalid(format!(
                "P-67.2.1 parent lacks acid ending: {parent_name}"
            ))
        })?;
    let mut candidates = Vec::new();
    for hydrazide_counts in distributions {
        let hydrazide_total = hydrazide_counts.iter().sum::<usize>();
        if hydrazide_total == 0 || hydrazide_total == total_sites {
            continue;
        }
        let amide_locants = p67_2_4_class_locants(
            &hydroxy_by_center,
            &hydrazide_counts,
            false,
            false,
        );
        let reversed_amide_locants = p67_2_4_class_locants(
            &hydroxy_by_center,
            &hydrazide_counts,
            false,
            true,
        );
        if amide_locants > reversed_amide_locants {
            continue;
        }
        let hydrazide_locants = p67_2_4_class_locants(
            &hydroxy_by_center,
            &hydrazide_counts,
            true,
            false,
        );
        let reversed_hydrazide_locants = p67_2_4_class_locants(
            &hydroxy_by_center,
            &hydrazide_counts,
            true,
            true,
        );
        if amide_locants == reversed_amide_locants
            && hydrazide_locants > reversed_hydrazide_locants
        {
            continue;
        }

        let mut graph = parent.clone();
        let mut serial = 1usize;
        for (center_index, ids) in hydroxy_by_center.iter().enumerate() {
            let hydrazide_count = hydrazide_counts[center_index];
            for (site_index, hydroxy_id) in ids.iter().enumerate() {
                let hydrazide = site_index < hydrazide_count;
                let atom = graph
                    .atoms
                    .iter_mut()
                    .find(|candidate| candidate.id == *hydroxy_id)
                    .expect("cloned hydroxy atom must exist");
                atom.atomic_number = 7;
                atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
                if hydrazide {
                    p67_append_chain_atom(
                        &mut graph,
                        hydroxy_id,
                        7,
                        BondKind::Single,
                        serial,
                        "mixed_hydrazide_n",
                    );
                    graph
                        .atoms
                        .last_mut()
                        .expect("new hydrazide N")
                        .implicit_hydrogens = 2;
                    serial += 1;
                }
            }
        }
        graph.validate().map_err(invalid)?;
        let amide_total = total_sites - hydrazide_total;
        let name = format!(
            "{}-{}hydrazido{stem} {}-{}amide",
            p67_2_4_format_locants(&hydrazide_locants),
            p67_multiplying_prefix(hydrazide_total)?,
            p67_2_4_format_locants(&amide_locants),
            p67_multiplying_prefix(amide_total)?,
        );
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_4_class_locants(
    hydroxy_by_center: &[Vec<String>],
    hydrazide_counts: &[usize],
    hydrazide: bool,
    reversed: bool,
) -> Vec<usize> {
    let center_count = hydroxy_by_center.len();
    let mut locants = Vec::new();
    for (center_index, ids) in hydroxy_by_center.iter().enumerate() {
        let count = if hydrazide {
            hydrazide_counts[center_index]
        } else {
            ids.len() - hydrazide_counts[center_index]
        };
        let numbered_center = if reversed {
            center_count - center_index
        } else {
            center_index + 1
        };
        locants.extend(std::iter::repeat_n(2 * numbered_center - 1, count));
    }
    locants.sort_unstable();
    locants
}

fn p67_2_4_format_locants(locants: &[usize]) -> String {
    locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn p67_2_4_higher_uniform_derivative_graph(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((stem, _)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    let parent_name = format!("{stem} acid");
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !p67_2_1_higher_names_for_center_count(p67_center_count(&parent.graph))?
        .iter()
        .any(|candidate| candidate == &parent_name)
    {
        return Ok(None);
    }
    Ok(p67_2_4_uniform_derivative_candidates_for_parent(&parent_name)?
        .into_iter()
        .find(|candidate| candidate.name == name)
        .map(|candidate| candidate.graph))
}

fn p67_2_4_uniform_derivative_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Ok(Vec::new());
    }
    let mut candidates = Vec::new();
    for hydrazide in [false, true] {
        let mut graph = parent.clone();
        for (index, hydroxy_id) in hydroxy_ids.iter().enumerate() {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|candidate| candidate.id == *hydroxy_id)
                .expect("cloned hydroxy atom must exist");
            atom.atomic_number = 7;
            atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
            if hydrazide {
                p67_append_chain_atom(
                    &mut graph,
                    hydroxy_id,
                    7,
                    BondKind::Single,
                    index + 1,
                    "hydrazide_n",
                );
                graph
                    .atoms
                    .last_mut()
                    .expect("new hydrazide N")
                    .implicit_hydrogens = 2;
            }
        }
        graph.validate().map_err(invalid)?;
        let stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
            invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
        })?;
        let class = if hydrazide { "hydrazide" } else { "amide" };
        let name = format!(
            "{stem} {}{class}",
            p67_multiplying_prefix(hydroxy_ids.len())?
        );
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

pub fn name_p67_2_5_product_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p67_2_5_product(graph, NameKind::Preferred)
}

pub fn name_p67_2_5_product_general(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p67_2_5_product(graph, NameKind::Systematic)
}

fn name_p67_2_5_product(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let names = if kind == NameKind::Preferred {
        P6725_PREFERRED_NAMES
    } else {
        P6725_GENERAL_NAMES
    };
    for name in names {
        let target = p67_2_5_graph(name).expect("P-67.2.5 source name must have a graph");
        if graphs_match(graph, &target)? {
            let mut named = result(
                name,
                "P-67.2.5",
                "en.iupac2013.p-67.2.5",
                "derived the anion ending from the retained acid, ordered cations or organyl groups, inserted residual hydrogen as a separate word, or alphabetized acid names before the anhydride class",
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    if kind == NameKind::Preferred {
        let center_count = p67_center_count(graph).max(
            graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 15)
                .count(),
        );
        if center_count > 8
            && let Some(candidate) = p67_2_5_higher_partial_ester_candidate_from_graph(graph)?
        {
            let mut named = result(
                &candidate.name,
                "P-67.2.5",
                "en.iupac2013.p-67.2.5",
                "read every higher phosphoric O-locanted normal-alkyl ester attachment directly from the graph, oriented the complete ordered group-locant profile, and inserted the graph-derived residual hydrogen word",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
        if center_count > 8
            && let Some(candidate) = p67_2_5_higher_full_ester_candidate_from_graph(graph)?
        {
            let mut named = result(
                &candidate.name,
                "P-67.2.5",
                "en.iupac2013.p-67.2.5",
                "read every higher phosphoric O-locanted normal-alkyl attachment directly from the fully esterified graph, ordered the complete group profile, and verified that no acid OH remained",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
        if center_count <= 3 {
            for candidate in p67_2_5_uniform_salt_and_ester_candidates()? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "formed a salt or ester from equivalent acid sites, derived the anion ending, multiplied the uniform cation or organyl name, and cited the remaining acid hydrogen atoms as a separate word",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
        }
        for parent_name in p67_2_1_higher_names_for_center_count(center_count)? {
            for candidate in p67_2_5_uniform_candidates_for_parent(&parent_name, true)? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "formed an unambiguous uniform salt or ester from a generated higher polyacid, deriving the anion ending and partner multiplicity from the graph",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
            for candidate in p67_2_5_locanted_partial_ester_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "formed a partial ester of a generated phosphoric chain, cited each ester oxygen with its acid-center locant, and inserted the multiplied residual hydrogen word before the anion name",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
        }
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            for candidate in p67_2_5_uniform_candidates_for_parent_and_partners(
                &parent_name,
                center_count > 3,
                P6725_EXTENDED_NORMAL_ALKYL_PARTNERS,
            )? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "used the neutral-salt pattern for a normal C3-C20 organyl ester and cited any residual acid hydrogen as a separate word",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
        }
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            for candidate in p67_2_5_mixed_cation_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "fully deprotonated the polyacid, retained each counterion as a separate component, alphabetized the cation names, and derived each multiplicative prefix from its graph count",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
            let carbon_total = graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count();
            for candidate in p67_2_5_two_site_mixed_partner_candidates_for_parent(
                &parent_name,
                Some(carbon_total),
            )? {
                if candidate.graph.atoms.len() != graph.atoms.len()
                    || candidate.graph.bonds.len() != graph.bonds.len()
                    || candidate.graph.components.len() != graph.components.len()
                {
                    continue;
                }
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "formed a neutral two-site mixed salt or ester, alphabetized different cations or organyl groups, and retained oxygen-center locants for the covalent ester attachments",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
            if let Some(group_carbons) = p67_2_5_mixed_normal_alkyl_pair_from_graph(graph) {
                if let Some(profile) = p67_2_5_two_group_partial_profile_from_graph(graph) {
                    for candidate in p67_2_5_multigroup_partial_ester_candidates_for_parent(
                        &parent_name,
                        &profile,
                    )? {
                        if graphs_match(graph, &candidate.graph)? {
                            let mut named = result(
                                &candidate.name,
                                "P-67.2.5",
                                "en.iupac2013.p-67.2.5",
                                "formed a partial ester with two different normal alkyl groups, cited each complete group and oxygen-locant set alphanumerically, and inserted the multiplied residual hydrogen word before the anion",
                            );
                            named.kind = NameKind::Preferred;
                            return Ok(named);
                        }
                    }
                }
                for candidate in p67_2_5_locanted_mixed_ester_candidates_for_parent(
                    &parent_name,
                    group_carbons,
                )? {
                    if graphs_match(graph, &candidate.graph)? {
                        let mut named = result(
                            &candidate.name,
                            "P-67.2.5",
                            "en.iupac2013.p-67.2.5",
                            "fully esterified a multi-site polyacid with two different normal alkyl groups, cited the complete group names alphanumerically, and retained every oxygen-center locant and graph-derived multiplier",
                        );
                        named.kind = NameKind::Preferred;
                        return Ok(named);
                    }
                }
            }
            if let Some(profile) = p67_2_5_multigroup_partial_profile_from_graph(graph) {
                for candidate in p67_2_5_multigroup_partial_ester_candidates_for_parent(
                    &parent_name,
                    &profile,
                )? {
                    if graphs_match(graph, &candidate.graph)? {
                        let mut named = result(
                            &candidate.name,
                            "P-67.2.5",
                            "en.iupac2013.p-67.2.5",
                            "formed a partial ester with three or more different normal alkyl groups, cited every complete group and oxygen-locant set alphanumerically, and inserted the multiplied residual hydrogen word before the anion",
                        );
                        named.kind = NameKind::Preferred;
                        return Ok(named);
                    }
                }
            }
            if let Some(profile) = p67_2_5_multigroup_profile_from_graph(graph) {
                for candidate in
                    p67_2_5_multigroup_ester_candidates_for_parent(&parent_name, &profile)?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        let mut named = result(
                            &candidate.name,
                            "P-67.2.5",
                            "en.iupac2013.p-67.2.5",
                            "fully esterified a multi-site polyacid with three or more different normal alkyl groups, cited the complete group names alphanumerically, and retained each independent oxygen-locant set and multiplier",
                        );
                        named.kind = NameKind::Preferred;
                        return Ok(named);
                    }
                }
            }
            for candidate in p67_2_5_uniform_neutral_anhydride_candidates_for_parent(&parent_name)? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "condensed every polyacid hydroxy group with the same normal monocarboxylic acid, alphabetized the complete acid names, and derived both multiplicative prefixes from the anhydride-link graph",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
            for candidate in p67_2_5_two_site_heterogeneous_anhydride_candidates_for_parent(
                &parent_name,
            )? {
                if graphs_match(graph, &candidate.graph)? {
                    let mut named = result(
                        &candidate.name,
                        "P-67.2.5",
                        "en.iupac2013.p-67.2.5",
                        "condensed the two acid sites with two different normal monocarboxylic acids, alphabetized all three complete acid names, and formed the neutral dianhydride class",
                    );
                    named.kind = NameKind::Preferred;
                    return Ok(named);
                }
            }
            if let Some(profile) = p67_2_5_heterogeneous_anhydride_profile_from_graph(graph) {
                if let Some(candidate) =
                    p67_2_5_multisite_heterogeneous_anhydride_candidate_for_parent(
                        &parent_name,
                        &profile,
                    )?
                {
                    if graphs_match(graph, &candidate.graph)? {
                        let mut named = result(
                            &candidate.name,
                            "P-67.2.5",
                            "en.iupac2013.p-67.2.5",
                            "condensed every polyacid hydroxy group with two or more different normal monocarboxylic acids, multiplied each repeated acid citation and the anhydride class from the linkage graph, and admitted the unlocanted name only when every site assignment is graph-isomorphic",
                        );
                        named.kind = NameKind::Preferred;
                        return Ok(named);
                    }
                }
            }
        }
    }
    Err(unsupported(
        "not one of the graph-backed P-67.2.5 salt, ester, or anhydride structures",
        "P-67.2.5",
    ))
}

pub fn parse_p67_2_5_product(name: &str) -> Result<P672DerivativeParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.5 name has surrounding whitespace or is empty",
        ));
    }
    if name == "di(propan-2-yl) disulfite" {
        return Err(invalid(
            "P-67.2.5/P-67.3.2 expressly require the dithioxane substitutive PIN for this graph",
        ));
    }
    let generated = p67_2_5_uniform_salt_and_ester_candidates()
        .ok()
        .and_then(|candidates| candidates.into_iter().find(|candidate| candidate.name == name))
        .or_else(|| p67_2_5_higher_uniform_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_higher_partial_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_higher_full_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_extended_normal_alkyl_candidate(name).ok().flatten())
        .or_else(|| {
            p67_2_5_higher_locanted_partial_ester_candidate(name)
                .ok()
                .flatten()
        })
        .or_else(|| p67_2_5_mixed_cation_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_two_site_mixed_partner_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_two_group_partial_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_multigroup_partial_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_locanted_mixed_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_multigroup_ester_candidate(name).ok().flatten())
        .or_else(|| p67_2_5_uniform_neutral_anhydride_candidate(name).ok().flatten())
        .or_else(|| {
            p67_2_5_two_site_heterogeneous_anhydride_candidate(name)
                .ok()
                .flatten()
        })
        .or_else(|| {
            p67_2_5_multisite_heterogeneous_anhydride_candidate(name)
                .ok()
                .flatten()
        });
    let kind = if P6725_PREFERRED_NAMES.contains(&name) || generated.is_some() {
        NameKind::Preferred
    } else if P6725_GENERAL_NAMES.contains(&name) {
        NameKind::Systematic
    } else {
        return Err(unsupported("not a P-67.2.5 source name", "P-67.2.5"));
    };
    let graph = p67_2_5_graph(name)
        .or_else(|| generated.map(|candidate| candidate.graph))
        .expect("recognized P-67.2.5 name must have a graph");
    let named = name_p67_2_5_product(&graph, kind)?;
    Ok(P672DerivativeParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

#[derive(Clone, Copy)]
enum P6725UniformPartner {
    Cation(u8, &'static str),
    Alkyl(usize, &'static str),
}

const P6725_UNIFORM_PARTNERS: &[P6725UniformPartner] = &[
    P6725UniformPartner::Cation(11, "sodium"),
    P6725UniformPartner::Cation(19, "potassium"),
    P6725UniformPartner::Alkyl(1, "methyl"),
    P6725UniformPartner::Alkyl(2, "ethyl"),
];

const P6725_EXTENDED_NORMAL_ALKYL_PARTNERS: &[P6725UniformPartner] = &[
    P6725UniformPartner::Alkyl(3, "propyl"),
    P6725UniformPartner::Alkyl(4, "butyl"),
    P6725UniformPartner::Alkyl(5, "pentyl"),
    P6725UniformPartner::Alkyl(6, "hexyl"),
    P6725UniformPartner::Alkyl(7, "heptyl"),
    P6725UniformPartner::Alkyl(8, "octyl"),
    P6725UniformPartner::Alkyl(9, "nonyl"),
    P6725UniformPartner::Alkyl(10, "decyl"),
    P6725UniformPartner::Alkyl(11, "undecyl"),
    P6725UniformPartner::Alkyl(12, "dodecyl"),
    P6725UniformPartner::Alkyl(13, "tridecyl"),
    P6725UniformPartner::Alkyl(14, "tetradecyl"),
    P6725UniformPartner::Alkyl(15, "pentadecyl"),
    P6725UniformPartner::Alkyl(16, "hexadecyl"),
    P6725UniformPartner::Alkyl(17, "heptadecyl"),
    P6725UniformPartner::Alkyl(18, "octadecyl"),
    P6725UniformPartner::Alkyl(19, "nonadecyl"),
    P6725UniformPartner::Alkyl(20, "icosyl"),
];

fn p67_2_5_uniform_salt_and_ester_candidates(
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    // P-67.2.5.1.1-.2, PDF pp. 720-721: neutral salts and fully esterified
    // products share the same anion name. Acid salts and partial esters put
    // the remaining acid H atoms between the cation/organyl name and anion
    // name as the separate word hydrogen, dihydrogen, etc. Generate a name
    // without acid-site locants only when every choice of the same number of
    // sites is graph-isomorphic; otherwise the unlocanted spelling would
    // collapse distinct positional isomers and is deliberately not admitted.
    let mut candidates = Vec::new();
    for parent_name in p67_2_1_finite_names() {
        candidates.extend(p67_2_5_uniform_candidates_for_parent(parent_name, false)?);
    }
    Ok(candidates)
}

fn p67_2_5_higher_uniform_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some(anion) = name.split_whitespace().last() else {
        return Ok(None);
    };
    let parent_name = if let Some(prefix) = anion.strip_suffix("phosphonate") {
        format!("{prefix}phosphonic acid")
    } else if let Some(prefix) = anion.strip_suffix("phosphate") {
        format!("{prefix}phosphoric acid")
    } else if let Some(prefix) = anion.strip_suffix("sulfate") {
        format!("{prefix}sulfuric acid")
    } else {
        return Ok(None);
    };
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !p67_2_1_higher_names_for_center_count(p67_center_count(&parent.graph))?
        .iter()
        .any(|candidate| candidate == &parent_name)
    {
        return Ok(None);
    }
    Ok(p67_2_5_uniform_candidates_for_parent(&parent_name, true)?
        .into_iter()
        .find(|candidate| candidate.name == name))
}

fn p67_2_5_extended_normal_alkyl_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some(anion) = name.split_whitespace().last() else {
        return Ok(None);
    };
    let mut parent_names = p67_2_1_finite_names()
        .filter(|parent_name| p67_2_5_anion_name(parent_name).ok().as_deref() == Some(anion))
        .map(str::to_string)
        .collect::<Vec<_>>();
    if let Some(prefix) = anion.strip_suffix("phosphonate") {
        parent_names.push(format!("{prefix}phosphonic acid"));
    } else if let Some(prefix) = anion.strip_suffix("phosphate") {
        parent_names.push(format!("{prefix}phosphoric acid"));
    } else if let Some(prefix) = anion.strip_suffix("sulfate") {
        parent_names.push(format!("{prefix}sulfuric acid"));
    }
    parent_names.sort();
    parent_names.dedup();
    for parent_name in parent_names {
        let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
            continue;
        };
        let center_count = p67_center_count(&parent.graph);
        for partner in P6725_EXTENDED_NORMAL_ALKYL_PARTNERS {
            if let Some(candidate) = p67_2_5_uniform_candidates_for_parent_and_partners(
                &parent_name,
                center_count > 3,
                std::slice::from_ref(partner),
            )?
            .into_iter()
            .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_higher_locanted_partial_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some(anion) = name.split_whitespace().last() else {
        return Ok(None);
    };
    let Some(prefix) = anion.strip_suffix("phosphate") else {
        return Ok(None);
    };
    let parent_name = format!("{prefix}phosphoric acid");
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    let center_count = p67_center_count(&parent.graph);
    if !(3..=8).contains(&center_count)
        || !p67_2_1_higher_names_for_center_count(center_count)?
            .iter()
            .any(|candidate| candidate == &parent_name)
    {
        return Ok(None);
    }
    Ok(
        p67_2_5_locanted_partial_ester_candidates_for_parent(&parent_name)?
            .into_iter()
            .find(|candidate| candidate.name == name),
    )
}

fn p67_2_5_higher_partial_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() < 3 || !words[words.len() - 2].ends_with("hydrogen") {
        return Ok(None);
    }
    let Some(parent_prefix) = words.last().and_then(|anion| anion.strip_suffix("phosphate")) else {
        return Ok(None);
    };
    let parent_name = format!("{parent_prefix}phosphoric acid");
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    let center_count = p67_center_count(&parent.graph);
    if !(9..=64).contains(&center_count) {
        return Ok(None);
    }
    let mut profile = Vec::<(usize, Vec<usize>)>::new();
    let mut previous_group_name = None;
    for word in &words[..words.len() - 2] {
        let Some(carbons) = p67_2_5_locanted_group_normal_alkyl_carbons(word) else {
            return Ok(None);
        };
        let (locant_text, _) = word.rsplit_once('-').expect("validated locanted group");
        let locants = locant_text
            .split(',')
            .map(|locant| locant.strip_prefix('O')?.parse::<usize>().ok())
            .collect::<Option<Vec<_>>>();
        let Some(locants) = locants else { return Ok(None) };
        if locants.is_empty() || locants.windows(2).any(|pair| pair[0] > pair[1]) {
            return Ok(None);
        }
        let group_name = format!("{}yl", ALKANE_ROOTS[carbons]);
        if previous_group_name
            .as_ref()
            .is_some_and(|previous: &String| previous >= &group_name)
        {
            return Ok(None);
        }
        previous_group_name = Some(group_name);
        profile.push((carbons, locants));
    }
    let Some(candidate) = p67_2_5_higher_partial_ester_candidate_for_profile(
        &parent_name,
        &parent.graph,
        &profile,
        true,
    )? else {
        return Ok(None);
    };
    Ok((candidate.name == name).then_some(candidate))
}

fn p67_2_5_higher_full_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() < 3 {
        return Ok(None);
    }
    let Some(parent_prefix) = words.last().and_then(|anion| anion.strip_suffix("phosphate")) else {
        return Ok(None);
    };
    let parent_name = format!("{parent_prefix}phosphoric acid");
    let Ok(parent) = parse_p67_2_1_polyacid(&parent_name) else {
        return Ok(None);
    };
    if !(9..=64).contains(&p67_center_count(&parent.graph)) {
        return Ok(None);
    }
    let mut profile = Vec::<(usize, Vec<usize>)>::new();
    let mut previous_group_name = None;
    for word in &words[..words.len() - 1] {
        let Some(carbons) = p67_2_5_locanted_group_normal_alkyl_carbons(word) else {
            return Ok(None);
        };
        let (locant_text, _) = word.rsplit_once('-').expect("validated locanted group");
        let locants = locant_text
            .split(',')
            .map(|locant| locant.strip_prefix('O')?.parse::<usize>().ok())
            .collect::<Option<Vec<_>>>();
        let Some(locants) = locants else { return Ok(None) };
        if locants.is_empty() || locants.windows(2).any(|pair| pair[0] > pair[1]) {
            return Ok(None);
        }
        let group_name = format!("{}yl", ALKANE_ROOTS[carbons]);
        if previous_group_name
            .as_ref()
            .is_some_and(|previous: &String| previous >= &group_name)
        {
            return Ok(None);
        }
        previous_group_name = Some(group_name);
        profile.push((carbons, locants));
    }
    if profile.len() < 2 {
        return Ok(None);
    }
    let Some(candidate) = p67_2_5_higher_partial_ester_candidate_for_profile(
        &parent_name,
        &parent.graph,
        &profile,
        false,
    )? else {
        return Ok(None);
    };
    Ok((candidate.name == name).then_some(candidate))
}

fn p67_2_5_higher_partial_ester_candidate_for_profile(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    profile: &[(usize, Vec<usize>)],
    partial: bool,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || profile.is_empty()
    {
        return Ok(None);
    }
    let group_names = profile
        .iter()
        .map(|(carbons, _)| {
            (1..ALKANE_ROOTS.len())
                .contains(carbons)
                .then(|| format!("{}yl", ALKANE_ROOTS[*carbons]))
        })
        .collect::<Option<Vec<_>>>();
    let Some(group_names) = group_names else { return Ok(None) };
    if group_names.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Ok(None);
    }
    let terminal_locant = 2 * center_count - 1;
    let locant_vectors = profile
        .iter()
        .map(|(_, locants)| locants.clone())
        .collect::<Vec<_>>();
    if locant_vectors.iter().any(|locants| {
        locants.is_empty()
            || locants.windows(2).any(|pair| pair[0] > pair[1])
            || locants
                .iter()
                .any(|locant| locant % 2 == 0 || *locant > terminal_locant)
    }) {
        return Ok(None);
    }
    let reflected_vectors = locant_vectors
        .iter()
        .map(|locants| p67_2_4_mirror_locants(locants, center_count))
        .collect::<Vec<_>>();
    if locant_vectors > reflected_vectors {
        return Ok(None);
    }
    let mut hydroxy_by_center = p67_2_4_parent_hydroxy_by_center(parent, center_count);
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    let ester_total = profile.iter().map(|(_, locants)| locants.len()).sum::<usize>();
    if ester_total == 0
        || (partial && ester_total >= total_sites)
        || (!partial && ester_total != total_sites)
    {
        return Ok(None);
    }
    let mut used_by_center = vec![0usize; center_count];
    let mut graph = parent.clone();
    let mut serial = 1usize;
    for (carbons, locants) in profile {
        for locant in locants {
            let center_index = (locant - 1) / 2;
            let site_index = used_by_center[center_index];
            let Some(hydroxy_id) = hydroxy_by_center[center_index].get(site_index) else {
                return Ok(None);
            };
            used_by_center[center_index] += 1;
            p67_2_5_attach_alkyl(&mut graph, hydroxy_id, *carbons, serial)?;
            serial += 1;
        }
    }
    graph.validate().map_err(invalid)?;
    let group_parts = profile
        .iter()
        .zip(&group_names)
        .map(|((_, locants), group_name)| {
            Ok(format!(
                "{}-{}{}",
                p67_2_5_format_oxygen_locants(locants),
                p67_multiplying_prefix(locants.len())?,
                group_name,
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let name = if partial {
        format!(
            "{} {}hydrogen {anion}",
            group_parts.join(" "),
            p67_multiplying_prefix(total_sites - ester_total)?,
        )
    } else {
        format!("{} {anion}", group_parts.join(" "))
    };
    Ok(Some(P6722GeneratedCandidate { name, graph }))
}

fn p67_2_5_higher_partial_ester_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if forward.len() <= 8 || !p67_2_5_has_residual_phosphoric_hydrogen(graph) {
        return Ok(None);
    }
    let profile_for_order = |order: &[String]| -> Option<Vec<(usize, Vec<usize>)>> {
        let mut groups = std::collections::BTreeMap::<usize, Vec<usize>>::new();
        for (center_index, phosphorus_id) in order.iter().enumerate() {
            for bond in graph.bonds.iter().filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id)
            }) {
                let oxygen_id = if bond.atoms[0] == *phosphorus_id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                let Some(oxygen) = graph.atoms.iter().find(|atom| atom.id == *oxygen_id) else {
                    continue;
                };
                if oxygen.atomic_number != 8 || oxygen.implicit_hydrogens != 0 {
                    continue;
                }
                let carbon_id = graph.bonds.iter().find_map(|candidate| {
                    if candidate.kind != BondKind::Single || !candidate.atoms.contains(oxygen_id) {
                        return None;
                    }
                    let other = if candidate.atoms[0] == *oxygen_id {
                        &candidate.atoms[1]
                    } else {
                        &candidate.atoms[0]
                    };
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other && atom.atomic_number == 6)
                        .map(|atom| atom.id.as_str())
                });
                let Some(carbon_id) = carbon_id else { continue };
                let carbons = p67_2_5_normal_alkyl_chain_length(graph, carbon_id, oxygen_id)?;
                groups.entry(carbons).or_default().push(2 * center_index + 1);
            }
        }
        let mut profile = groups.into_iter().collect::<Vec<_>>();
        for (_, locants) in &mut profile {
            locants.sort_unstable();
        }
        profile.sort_by_key(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]));
        (!profile.is_empty()).then_some(profile)
    };
    let Some(forward_profile) = profile_for_order(&forward) else { return Ok(None) };
    let Some(reverse_profile) = profile_for_order(&reverse) else { return Ok(None) };
    let profile = if reverse_profile
        .iter()
        .map(|(_, locants)| locants)
        .cmp(forward_profile.iter().map(|(_, locants)| locants))
        .is_lt()
    {
        reverse_profile
    } else {
        forward_profile
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) =
        p67_2_5_higher_partial_ester_candidate_for_profile(
            &parent_name,
            &parent,
            &profile,
            true,
        )?
    else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_5_higher_full_ester_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if forward.len() <= 8 || p67_2_5_has_residual_phosphoric_hydrogen(graph) {
        return Ok(None);
    }
    let profile_for_order = |order: &[String]| -> Option<Vec<(usize, Vec<usize>)>> {
        let mut groups = std::collections::BTreeMap::<usize, Vec<usize>>::new();
        for (center_index, phosphorus_id) in order.iter().enumerate() {
            for bond in graph.bonds.iter().filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id)
            }) {
                let oxygen_id = if bond.atoms[0] == *phosphorus_id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                let Some(oxygen) = graph.atoms.iter().find(|atom| atom.id == *oxygen_id) else {
                    continue;
                };
                if oxygen.atomic_number != 8 || oxygen.implicit_hydrogens != 0 {
                    continue;
                }
                let carbon_id = graph.bonds.iter().find_map(|candidate| {
                    if candidate.kind != BondKind::Single || !candidate.atoms.contains(oxygen_id) {
                        return None;
                    }
                    let other = if candidate.atoms[0] == *oxygen_id {
                        &candidate.atoms[1]
                    } else {
                        &candidate.atoms[0]
                    };
                    graph
                        .atoms
                        .iter()
                        .find(|atom| atom.id == *other && atom.atomic_number == 6)
                        .map(|atom| atom.id.as_str())
                });
                let Some(carbon_id) = carbon_id else { continue };
                let carbons = p67_2_5_normal_alkyl_chain_length(graph, carbon_id, oxygen_id)?;
                groups.entry(carbons).or_default().push(2 * center_index + 1);
            }
        }
        let mut profile = groups.into_iter().collect::<Vec<_>>();
        for (_, locants) in &mut profile {
            locants.sort_unstable();
        }
        profile.sort_by_key(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]));
        (profile.len() >= 2).then_some(profile)
    };
    let Some(forward_profile) = profile_for_order(&forward) else { return Ok(None) };
    let Some(reverse_profile) = profile_for_order(&reverse) else { return Ok(None) };
    let profile = if reverse_profile
        .iter()
        .map(|(_, locants)| locants)
        .cmp(forward_profile.iter().map(|(_, locants)| locants))
        .is_lt()
    {
        reverse_profile
    } else {
        forward_profile
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) = p67_2_5_higher_partial_ester_candidate_for_profile(
        &parent_name,
        &parent,
        &profile,
        false,
    )? else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_5_two_site_mixed_partner_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
        if name.split_whitespace().last() != Some(anion.as_str()) {
            continue;
        }
        let words = name.split_whitespace().collect::<Vec<_>>();
        if words.len() == 3 {
            if let (Some(first_carbons), Some(second_carbons)) = (
                p67_2_5_locanted_normal_alkyl_carbons(words[0]),
                p67_2_5_locanted_normal_alkyl_carbons(words[1]),
            ) {
                if first_carbons == second_carbons {
                    return Ok(None);
                }
                let candidate = p67_2_5_two_site_mixed_ester_candidate_for_parent(
                    &parent_name,
                    first_carbons,
                    second_carbons,
                )?;
                return Ok(candidate.filter(|candidate| candidate.name == name));
            }
        }
        if let Some(candidate) = p67_2_5_two_site_mixed_partner_candidates_for_parent(
            &parent_name,
            Some(0),
        )?
            .into_iter()
            .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_5_locanted_normal_alkyl_carbons(word: &str) -> Option<usize> {
    let (locant, group) = word.split_once('-')?;
    locant.strip_prefix('O')?.parse::<usize>().ok()?;
    ALKANE_ROOTS
        .iter()
        .position(|root| group == format!("{root}yl"))
        .filter(|carbons| *carbons > 0)
}

fn p67_2_5_locanted_group_normal_alkyl_carbons(word: &str) -> Option<usize> {
    // P-67.2.5.2, PDF pp. 720-721: group words carry their own complete
    // attachment-locant set and multiplier. Recover only the represented
    // normal-alkyl identity here; canonical spelling is checked after graph construction.
    let (locants, tail) = word.rsplit_once('-')?;
    if locants
        .split(',')
        .any(|locant| {
            locant
                .strip_prefix('O')
                .and_then(|value| value.parse::<usize>().ok())
                .is_none()
        })
    {
        return None;
    }
    (1..ALKANE_ROOTS.len()).find(|&carbons| {
        let group = format!("{}yl", ALKANE_ROOTS[carbons]);
        tail == group || tail.ends_with(&group)
    })
}

fn p67_2_5_mixed_normal_alkyl_pair_from_graph(graph: &ChemicalGraphV1) -> Option<[usize; 2]> {
    // P-67.2.5.2: read the actual central-O-alkyl branches before generating
    // positional candidates, avoiding a global C1-C20 pair enumeration.
    let mut lengths = Vec::new();
    for oxygen in graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 0)
    {
        let neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                if bond.atoms[0] == oxygen.id {
                    Some(bond.atoms[1].as_str())
                } else if bond.atoms[1] == oxygen.id {
                    Some(bond.atoms[0].as_str())
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if neighbors.len() != 2 {
            continue;
        }
        let Some(carbon) = neighbors.iter().find(|neighbor| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == **neighbor && atom.atomic_number == 6)
        }) else {
            continue;
        };
        if let Some(length) = p67_2_5_normal_alkyl_chain_length(graph, carbon, &oxygen.id) {
            lengths.push(length);
        }
    }
    lengths.sort_unstable();
    lengths.dedup();
    if lengths.len() == 2 {
        Some([lengths[0], lengths[1]])
    } else {
        None
    }
}

fn p67_2_5_normal_alkyl_chain_length(
    graph: &ChemicalGraphV1,
    first_carbon: &str,
    attachment: &str,
) -> Option<usize> {
    let mut previous = attachment.to_string();
    let mut current = first_carbon.to_string();
    let mut count = 0usize;
    loop {
        count += 1;
        if count >= ALKANE_ROOTS.len() {
            return None;
        }
        let atom = graph
            .atoms
            .iter()
            .find(|atom| atom.id == current && atom.atomic_number == 6)?;
        let next = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                let other = if bond.atoms[0] == current {
                    &bond.atoms[1]
                } else if bond.atoms[1] == current {
                    &bond.atoms[0]
                } else {
                    return None;
                };
                (other != &previous).then_some(other.clone())
            })
            .collect::<Vec<_>>();
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3).then_some(count);
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next[0].clone();
    }
}

fn p67_2_5_two_site_mixed_ester_candidate_for_parent(
    parent_name: &str,
    first_carbons: usize,
    second_carbons: usize,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    if first_carbons == second_carbons
        || !(1..ALKANE_ROOTS.len()).contains(&first_carbons)
        || !(1..ALKANE_ROOTS.len()).contains(&second_carbons)
    {
        return Ok(None);
    }
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((center, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by_key(|site| site.0);
    if sites.len() != 2 || sites[0].0 == sites[1].0 {
        return Ok(None);
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let chain_locant = |center: usize| {
        if oxygen_bridged {
            2 * center - 1
        } else {
            center
        }
    };
    let mut groups = [
        (format!("{}yl", ALKANE_ROOTS[first_carbons]), first_carbons),
        (
            format!("{}yl", ALKANE_ROOTS[second_carbons]),
            second_carbons,
        ),
    ];
    groups.sort_by(|left, right| left.0.cmp(&right.0));
    let mut graph = parent;
    p67_2_5_attach_alkyl(&mut graph, &sites[0].1, groups[0].1, 1)?;
    p67_2_5_attach_alkyl(&mut graph, &sites[1].1, groups[1].1, 2)?;
    graph.validate().map_err(invalid)?;
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    Ok(Some(P6722GeneratedCandidate {
        name: format!(
            "O{}-{} O{}-{} {anion}",
            chain_locant(sites[0].0),
            groups[0].0,
            chain_locant(sites[1].0),
            groups[1].0,
        ),
        graph,
    }))
}

fn p67_2_5_mixed_cation_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
        if !name.ends_with(&anion) {
            continue;
        }
        if let Some(candidate) = p67_2_5_mixed_cation_candidates_for_parent(&parent_name)?
            .into_iter()
            .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_5_locanted_mixed_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() != 3 {
        return Ok(None);
    }
    let (Some(first_carbons), Some(second_carbons)) = (
        p67_2_5_locanted_group_normal_alkyl_carbons(words[0]),
        p67_2_5_locanted_group_normal_alkyl_carbons(words[1]),
    ) else {
        return Ok(None);
    };
    if first_carbons == second_carbons {
        return Ok(None);
    }
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=8 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
        if words[2] != anion {
            continue;
        }
        if let Some(candidate) = p67_2_5_locanted_mixed_ester_candidates_for_parent(
            &parent_name,
            [first_carbons, second_carbons],
        )?
            .into_iter()
            .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_4_higher_phosphoric_mixed_candidate_from_name(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((modified_stem, amide_token)) = name.rsplit_once(' ') else {
        return Ok(None);
    };
    for center_count in 9..=64 {
        let parent_name = format!(
            "{}phosphoric acid",
            basic_numerical_term(center_count).map_err(invalid)?
        );
        let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
        let Some(hydrazido_token) = modified_stem.strip_suffix(stem) else {
            continue;
        };
        let Some(hydrazide_locants) =
            p67_2_4_parse_locanted_class_token(hydrazido_token, "hydrazido")?
        else {
            continue;
        };
        let Some(amide_locants) = p67_2_4_parse_locanted_class_token(amide_token, "amide")?
        else {
            continue;
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        return p67_2_4_mixed_candidate_from_locants(
            &parent_name,
            &parent,
            &amide_locants,
            &hydrazide_locants,
        );
    }
    Ok(None)
}

fn p67_2_4_parse_locanted_class_token(
    token: &str,
    class_suffix: &str,
) -> Result<Option<Vec<usize>>, NamingFailure> {
    let Some((locant_text, class)) = token.split_once('-') else {
        return Ok(None);
    };
    if locant_text.is_empty() {
        return Ok(None);
    }
    let mut locants = Vec::new();
    for locant in locant_text.split(',') {
        if locant.is_empty() || !locant.bytes().all(|byte| byte.is_ascii_digit()) {
            return Ok(None);
        }
        let parsed = locant
            .parse::<usize>()
            .map_err(|error| invalid(error.to_string()))?;
        locants.push(parsed);
    }
    if locants.windows(2).any(|pair| pair[0] > pair[1]) {
        return Ok(None);
    }
    let expected = format!("{}{class_suffix}", p67_multiplying_prefix(locants.len())?);
    Ok((class == expected).then_some(locants))
}

fn p67_2_4_mixed_candidate_from_locants(
    parent_name: &str,
    parent: &ChemicalGraphV1,
    amide_locants: &[usize],
    hydrazide_locants: &[usize],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let center_count = p67_center_count(parent);
    if !(9..=64).contains(&center_count)
        || !parent_name.ends_with("phosphoric acid")
        || amide_locants.is_empty()
        || hydrazide_locants.is_empty()
    {
        return Ok(None);
    }
    let locants_to_counts = |locants: &[usize]| -> Option<Vec<usize>> {
        let mut counts = vec![0usize; center_count];
        for &locant in locants {
            if locant == 0 || locant % 2 == 0 || locant > 2 * center_count - 1 {
                return None;
            }
            counts[(locant - 1) / 2] += 1;
        }
        Some(counts)
    };
    let Some(amide_counts) = locants_to_counts(amide_locants) else {
        return Ok(None);
    };
    let Some(hydrazide_counts) = locants_to_counts(hydrazide_locants) else {
        return Ok(None);
    };
    for center_index in 0..center_count {
        let expected = if center_index == 0 || center_index + 1 == center_count {
            2
        } else {
            1
        };
        if amide_counts[center_index] + hydrazide_counts[center_index] != expected {
            return Ok(None);
        }
    }
    let mut reverse_amide = amide_counts.iter().rev().enumerate().flat_map(|(index, count)| {
        std::iter::repeat_n(2 * index + 1, *count)
    }).collect::<Vec<_>>();
    let mut reverse_hydrazide = hydrazide_counts.iter().rev().enumerate().flat_map(|(index, count)| {
        std::iter::repeat_n(2 * index + 1, *count)
    }).collect::<Vec<_>>();
    reverse_amide.sort_unstable();
    reverse_hydrazide.sort_unstable();
    if (amide_locants, hydrazide_locants)
        > (reverse_amide.as_slice(), reverse_hydrazide.as_slice())
    {
        return Ok(None);
    }
    let mut graph = parent.clone();
    let mut hydroxy_by_center = p67_2_4_parent_hydroxy_by_center(parent, center_count);
    if hydroxy_by_center.iter().map(Vec::len).sum::<usize>() != center_count + 2 {
        return Ok(None);
    }
    let mut serial = 1usize;
    for (center_index, ids) in hydroxy_by_center.iter_mut().enumerate() {
        ids.sort();
        for (site_index, hydroxy_id) in ids.iter().enumerate() {
            let hydrazide = site_index < hydrazide_counts[center_index];
            let atom = graph.atoms.iter_mut().find(|atom| atom.id == *hydroxy_id)
                .expect("cloned hydroxy atom must exist");
            atom.atomic_number = 7;
            atom.implicit_hydrogens = if hydrazide { 1 } else { 2 };
            if hydrazide {
                p67_append_chain_atom(
                    &mut graph,
                    hydroxy_id,
                    7,
                    BondKind::Single,
                    serial,
                    "mixed_hydrazide_n",
                );
                graph.atoms.last_mut().expect("new hydrazide N").implicit_hydrogens = 2;
                serial += 1;
            }
        }
    }
    graph.validate().map_err(invalid)?;
    let stem = parent_name.strip_suffix(" acid").expect("acid parent stem");
    let name = format!(
        "{}-{}hydrazido{stem} {}-{}amide",
        p67_2_4_format_locants(hydrazide_locants),
        p67_multiplying_prefix(hydrazide_locants.len())?,
        p67_2_4_format_locants(amide_locants),
        p67_multiplying_prefix(amide_locants.len())?,
    );
    Ok(Some(P6722GeneratedCandidate { name, graph }))
}

fn p67_2_4_parent_hydroxy_by_center(
    parent: &ChemicalGraphV1,
    center_count: usize,
) -> Vec<Vec<String>> {
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some(tail) = atom.id.strip_prefix("oh") else { continue };
        let Some((center, _)) = tail.split_once('_') else { continue };
        let Ok(center) = center.parse::<usize>() else { continue };
        if (1..=center_count).contains(&center) {
            hydroxy_by_center[center - 1].push(atom.id.clone());
        }
    }
    hydroxy_by_center
}

fn p67_2_4_higher_phosphoric_mixed_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let Some((forward, reverse)) = p67_2_4_phosphorus_chain_orders(graph) else {
        return Ok(None);
    };
    if forward.len() <= 8 {
        return Ok(None);
    }
    let profile_for_order = |order: &[String]| -> Option<(Vec<usize>, Vec<usize>)> {
        let mut amide = Vec::new();
        let mut hydrazide = Vec::new();
        for (center_index, phosphorus_id) in order.iter().enumerate() {
            let locant = 2 * center_index + 1;
            for bond in graph.bonds.iter().filter(|bond| {
                bond.kind == BondKind::Single && bond.atoms.contains(phosphorus_id)
            }) {
                let nitrogen_id = if bond.atoms[0] == *phosphorus_id { &bond.atoms[1] } else { &bond.atoms[0] };
                let Some(nitrogen) = graph.atoms.iter().find(|atom| atom.id == *nitrogen_id) else { continue };
                if nitrogen.atomic_number != 7 { continue; }
                let nitrogen_neighbors = graph.bonds.iter().filter(|candidate| {
                    candidate.kind == BondKind::Single && candidate.atoms.contains(nitrogen_id)
                }).filter_map(|candidate| {
                    let other = if candidate.atoms[0] == *nitrogen_id { &candidate.atoms[1] } else { &candidate.atoms[0] };
                    graph.atoms.iter().find(|atom| atom.id == *other)
                }).collect::<Vec<_>>();
                if nitrogen_neighbors.iter().filter(|atom| atom.atomic_number == 15).count() != 1 {
                    continue;
                }
                if nitrogen_neighbors.iter().any(|atom| atom.atomic_number == 7) {
                    hydrazide.push(locant);
                } else {
                    amide.push(locant);
                }
            }
        }
        (!amide.is_empty() && !hydrazide.is_empty()).then_some((amide, hydrazide))
    };
    let Some(forward_profile) = profile_for_order(&forward) else { return Ok(None) };
    let Some(reverse_profile) = profile_for_order(&reverse) else { return Ok(None) };
    let (amide_locants, hydrazide_locants) = if reverse_profile < forward_profile {
        reverse_profile
    } else {
        forward_profile
    };
    let parent_name = format!(
        "{}phosphoric acid",
        basic_numerical_term(forward.len()).map_err(invalid)?
    );
    let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
    let Some(candidate) = p67_2_4_mixed_candidate_from_locants(
        &parent_name,
        &parent,
        &amide_locants,
        &hydrazide_locants,
    )? else {
        return Ok(None);
    };
    Ok(graphs_match(graph, &candidate.graph)?.then_some(candidate))
}

fn p67_2_5_multigroup_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() < 4 {
        return Ok(None);
    }
    let group_words = &words[..words.len() - 1];
    let mut profile = Vec::new();
    let mut previous_name = None;
    for word in group_words {
        let Some(carbons) = p67_2_5_locanted_group_normal_alkyl_carbons(word) else {
            return Ok(None);
        };
        let (locants, _) = word.rsplit_once('-').expect("validated locanted group");
        let count = locants.split(',').count();
        let group_name = format!("{}yl", ALKANE_ROOTS[carbons]);
        if previous_name
            .as_ref()
            .is_some_and(|previous: &String| previous >= &group_name)
        {
            return Ok(None);
        }
        previous_name = Some(group_name);
        profile.push((carbons, count));
    }
    if profile.len() < 3 {
        return Ok(None);
    }
    for center_count in 2..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
            if words.last().copied() != Some(anion.as_str()) {
                continue;
            }
            if let Some(candidate) =
                p67_2_5_multigroup_ester_candidates_for_parent(&parent_name, &profile)?
                    .into_iter()
                    .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_multigroup_partial_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() < 5 || !words[words.len() - 2].ends_with("hydrogen") {
        return Ok(None);
    }
    let group_words = &words[..words.len() - 2];
    let mut profile = Vec::new();
    let mut previous_name = None;
    for word in group_words {
        let Some(carbons) = p67_2_5_locanted_group_normal_alkyl_carbons(word) else {
            return Ok(None);
        };
        let (locants, _) = word.rsplit_once('-').expect("validated locanted group");
        let count = locants.split(',').count();
        let group_name = format!("{}yl", ALKANE_ROOTS[carbons]);
        if previous_name
            .as_ref()
            .is_some_and(|previous: &String| previous >= &group_name)
        {
            return Ok(None);
        }
        previous_name = Some(group_name);
        profile.push((carbons, count));
    }
    if profile.len() < 3 {
        return Ok(None);
    }
    for center_count in 3..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            if !parent_name.ends_with("phosphoric acid") {
                continue;
            }
            let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
            if words.last().copied() != Some(anion.as_str()) {
                continue;
            }
            if let Some(candidate) = p67_2_5_multigroup_partial_ester_candidates_for_parent(
                &parent_name,
                &profile,
            )?
            .into_iter()
            .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_multigroup_profile_from_graph(graph: &ChemicalGraphV1) -> Option<Vec<(usize, usize)>> {
    let mut lengths = Vec::new();
    for oxygen in graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 0)
    {
        let neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                if bond.atoms[0] == oxygen.id {
                    Some(bond.atoms[1].as_str())
                } else if bond.atoms[1] == oxygen.id {
                    Some(bond.atoms[0].as_str())
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if neighbors.len() != 2 {
            continue;
        }
        let Some(carbon) = neighbors.iter().find(|neighbor| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == **neighbor && atom.atomic_number == 6)
        }) else {
            continue;
        };
        if let Some(length) = p67_2_5_normal_alkyl_chain_length(graph, carbon, &oxygen.id) {
            lengths.push(length);
        }
    }
    let mut counts = std::collections::BTreeMap::new();
    for length in lengths {
        *counts.entry(length).or_insert(0usize) += 1;
    }
    if counts.len() < 3 {
        return None;
    }
    let mut profile = counts.into_iter().collect::<Vec<_>>();
    profile.sort_by_key(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]));
    Some(profile)
}

fn p67_2_5_multigroup_partial_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<Vec<(usize, usize)>> {
    p67_2_5_has_residual_phosphoric_hydrogen(graph)
        .then(|| p67_2_5_multigroup_profile_from_graph(graph))
        .flatten()
}

fn p67_2_5_multigroup_ester_candidates_for_parent(
    parent_name: &str,
    profile: &[(usize, usize)],
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    if profile.len() < 3
        || profile
            .iter()
            .any(|(carbons, count)| !(1..ALKANE_ROOTS.len()).contains(carbons) || *count == 0)
    {
        return Ok(Vec::new());
    }
    let group_names = profile
        .iter()
        .map(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]))
        .collect::<Vec<_>>();
    if group_names.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Ok(Vec::new());
    }
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count) {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let terminal_locant = if oxygen_bridged {
        2 * center_count - 1
    } else {
        center_count
    };
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((
                if oxygen_bridged { 2 * center - 1 } else { center },
                atom.id.clone(),
            ))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    if profile.iter().map(|(_, count)| *count).sum::<usize>() != sites.len() {
        return Ok(Vec::new());
    }
    let site_ids = sites.iter().map(|(_, id)| id.clone()).collect::<Vec<_>>();
    let selection_counts = profile.iter().map(|(_, count)| *count).collect::<Vec<_>>();
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    let mut seen_locants = HashSet::new();
    for selected in p67_2_2_disjoint_site_selections(&site_ids, &selection_counts) {
        let locant_vectors = selected
            .iter()
            .map(|group| {
                let mut locants = sites
                    .iter()
                    .filter(|(_, id)| group.contains(id))
                    .map(|(locant, _)| *locant)
                    .collect::<Vec<_>>();
                locants.sort_unstable();
                locants
            })
            .collect::<Vec<_>>();
        let reflected_vectors = locant_vectors
            .iter()
            .map(|locants| {
                let mut reflected = locants
                    .iter()
                    .map(|locant| terminal_locant + 1 - locant)
                    .collect::<Vec<_>>();
                reflected.sort_unstable();
                reflected
            })
            .collect::<Vec<_>>();
        if locant_vectors > reflected_vectors || !seen_locants.insert(locant_vectors.clone()) {
            continue;
        }
        let mut graph = parent.clone();
        let mut serial = 1usize;
        for (group_index, (carbons, _)) in profile.iter().enumerate() {
            for hydroxy_id in &selected[group_index] {
                p67_2_5_attach_alkyl(&mut graph, hydroxy_id, *carbons, serial)?;
                serial += 1;
            }
        }
        graph.validate().map_err(invalid)?;
        let group_parts = profile
            .iter()
            .enumerate()
            .map(|(group_index, (carbons, count))| {
                Ok(format!(
                    "{}-{}{}yl",
                    p67_2_5_format_oxygen_locants(&locant_vectors[group_index]),
                    p67_multiplying_prefix(*count)?,
                    ALKANE_ROOTS[*carbons],
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        candidates.push(P6722GeneratedCandidate {
            name: format!("{} {anion}", group_parts.join(" ")),
            graph,
        });
    }
    Ok(candidates)
}

fn p67_2_5_uniform_neutral_anhydride_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        if !name.contains(parent_name.strip_suffix(" acid").unwrap_or(&parent_name)) {
            continue;
        }
        if let Some(candidate) =
            p67_2_5_uniform_neutral_anhydride_candidates_for_parent(&parent_name)?
                .into_iter()
                .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_5_two_site_heterogeneous_anhydride_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        if !name.contains(parent_name.strip_suffix(" acid").unwrap_or(&parent_name)) {
            continue;
        }
        if let Some(candidate) =
            p67_2_5_two_site_heterogeneous_anhydride_candidates_for_parent(&parent_name)?
                .into_iter()
                .find(|candidate| candidate.name == name)
        {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_5_two_site_heterogeneous_anhydride_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let mut hydroxy_ids = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((center, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    hydroxy_ids.sort_by_key(|site| site.0);
    if hydroxy_ids.len() != 2 || hydroxy_ids[0].0 == hydroxy_ids[1].0 {
        return Ok(Vec::new());
    }
    let polyacid_stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let mut candidates = Vec::new();
    for first_carbons in 2..ALKANE_ROOTS.len() {
        for second_carbons in first_carbons + 1..ALKANE_ROOTS.len() {
            let first_stem = p67_2_5_normal_acid_stem(first_carbons);
            let second_stem = p67_2_5_normal_acid_stem(second_carbons);
            let mut acid_names = [first_stem.as_str(), second_stem.as_str(), polyacid_stem];
            acid_names.sort_unstable();
            let mut graph = parent.clone();
            p67_2_5_attach_acyl(
                &mut graph,
                &hydroxy_ids[0].1,
                first_carbons - 1,
                1,
            )?;
            p67_2_5_attach_acyl(
                &mut graph,
                &hydroxy_ids[1].1,
                second_carbons - 1,
                2,
            )?;
            graph.validate().map_err(invalid)?;
            candidates.push(P6722GeneratedCandidate {
                name: format!(
                    "{} {} {} dianhydride",
                    acid_names[0], acid_names[1], acid_names[2]
                ),
                graph,
            });
        }
    }
    Ok(candidates)
}

fn p67_2_5_multisite_heterogeneous_anhydride_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() < 4 || !words.last().is_some_and(|word| word.ends_with("anhydride")) {
        return Ok(None);
    }
    let mut parent_names = p67_2_1_finite_names()
        .map(str::to_string)
        .collect::<Vec<_>>();
    for center_count in 3..=64 {
        parent_names.extend(p67_2_1_higher_names_for_center_count(center_count)?);
    }
    for parent_name in parent_names {
        let polyacid_stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
            invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
        })?;
        let Some(parent_index) = words.iter().position(|word| *word == polyacid_stem) else {
            continue;
        };
        let parent = parse_p67_2_1_polyacid(&parent_name)?.graph;
        let site_count = parent
            .atoms
            .iter()
            .filter(|atom| p67_ligand_indices(&atom.id, "oh").is_some())
            .count();
        if site_count < 3 {
            continue;
        }
        let expected_anhydride = format!("{}anhydride", p67_multiplying_prefix(site_count)?);
        if words.last().copied() != Some(expected_anhydride.as_str()) {
            continue;
        }
        let mut profile = Vec::new();
        let mut valid = true;
        for (index, word) in words[..words.len() - 1].iter().enumerate() {
            if index == parent_index {
                continue;
            }
            let Some(entry) = p67_2_5_normal_acid_profile_word(word, site_count)? else {
                valid = false;
                break;
            };
            profile.push(entry);
        }
        if !valid || profile.len() < 2 {
            continue;
        }
        profile.sort_by_key(|entry| entry.0);
        if profile.windows(2).any(|pair| pair[0].0 == pair[1].0)
            || profile.iter().map(|entry| entry.1).sum::<usize>() != site_count
        {
            continue;
        }
        if let Some(candidate) =
            p67_2_5_multisite_heterogeneous_anhydride_candidate_for_parent(
                &parent_name,
                &profile,
            )?
        {
            if candidate.name == name {
                return Ok(Some(candidate));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_normal_acid_profile_word(
    word: &str,
    maximum_count: usize,
) -> Result<Option<(usize, usize)>, NamingFailure> {
    for carbons in 2..ALKANE_ROOTS.len() {
        let stem = p67_2_5_normal_acid_stem(carbons);
        for count in 1..=maximum_count {
            if word == format!("{}{}", p67_multiplying_prefix(count)?, stem) {
                return Ok(Some((carbons, count)));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_multisite_heterogeneous_anhydride_candidate_for_parent(
    parent_name: &str,
    profile: &[(usize, usize)],
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    if profile.len() < 2
        || profile.iter().any(|(carbons, count)| {
            !(2..ALKANE_ROOTS.len()).contains(carbons) || *count == 0
        })
        || profile.windows(2).any(|pair| pair[0].0 >= pair[1].0)
    {
        return Ok(None);
    }
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if center_count >= 3 && parent_name.ends_with("phosphoric acid") {
        // P-67.2.5.3 supplies no acid-site locants for this functional-class
        // name.  Every oxygen-bridged phosphoric chain with at least three
        // centers has both terminal and internal acid-OH orbits.  For every
        // nonuniform complete acyl profile, moving one acid class between
        // those two orbits gives a nonisomorphic graph with the same cited
        // acids and multiplier.  Reject it by topology instead of enumerating
        // all site distributions; two-center parents remain eligible for the
        // explicit isomorphism-uniqueness check below.
        return Ok(None);
    }
    let mut hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| p67_ligand_indices(&atom.id, "oh").is_some())
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    hydroxy_ids.sort();
    let linkage_count = profile.iter().map(|entry| entry.1).sum::<usize>();
    if linkage_count < 3 || linkage_count != hydroxy_ids.len() {
        return Ok(None);
    }
    let selection_counts = profile.iter().map(|entry| entry.1).collect::<Vec<_>>();
    let mut unique_graph = None::<ChemicalGraphV1>;
    for selected in p67_2_2_disjoint_site_selections(&hydroxy_ids, &selection_counts) {
        let mut graph = parent.clone();
        let mut serial = 1usize;
        for (class_index, (carbons, _)) in profile.iter().enumerate() {
            for hydroxy_id in &selected[class_index] {
                p67_2_5_attach_acyl(&mut graph, hydroxy_id, carbons - 1, serial)?;
                serial += 1;
            }
        }
        graph.validate().map_err(invalid)?;
        if let Some(existing) = &unique_graph {
            if !graphs_match(existing, &graph)? {
                return Ok(None);
            }
        } else {
            unique_graph = Some(graph);
        }
    }
    let Some(graph) = unique_graph else {
        return Ok(None);
    };
    let polyacid_stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!("P-67.2.1 parent lacks acid ending: {parent_name}"))
    })?;
    let mut citations = profile
        .iter()
        .map(|(carbons, count)| {
            let stem = p67_2_5_normal_acid_stem(*carbons);
            Ok((
                stem.clone(),
                format!("{}{}", p67_multiplying_prefix(*count)?, stem),
            ))
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    citations.push((polyacid_stem.into(), polyacid_stem.into()));
    citations.sort_by(|left, right| left.0.cmp(&right.0));
    Ok(Some(P6722GeneratedCandidate {
        name: format!(
            "{} {}anhydride",
            citations
                .into_iter()
                .map(|entry| entry.1)
                .collect::<Vec<_>>()
                .join(" "),
            p67_multiplying_prefix(linkage_count)?,
        ),
        graph,
    }))
}

fn p67_2_5_heterogeneous_anhydride_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<Vec<(usize, usize)>> {
    let mut counts = std::collections::BTreeMap::<usize, usize>::new();
    for oxygen in graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 0)
    {
        let single_neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                if bond.atoms[0] == oxygen.id {
                    Some(bond.atoms[1].as_str())
                } else if bond.atoms[1] == oxygen.id {
                    Some(bond.atoms[0].as_str())
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if single_neighbors.len() != 2 {
            continue;
        }
        let Some(carbonyl) = single_neighbors.iter().find(|neighbor| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == **neighbor && atom.atomic_number == 6)
        }) else {
            continue;
        };
        let carbon_neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                let other = if bond.atoms[0] == **carbonyl {
                    &bond.atoms[1]
                } else if bond.atoms[1] == **carbonyl {
                    &bond.atoms[0]
                } else {
                    return None;
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *other && atom.atomic_number == 6)
                    .map(|_| other.as_str())
            })
            .collect::<Vec<_>>();
        let has_carbonyl_oxygen = graph.bonds.iter().any(|bond| {
            bond.kind == BondKind::Double
                && bond.atoms.contains(&carbonyl.to_string())
                && bond.atoms.iter().any(|id| {
                    graph
                        .atoms
                        .iter()
                        .any(|atom| atom.id == *id && atom.atomic_number == 8)
                })
        });
        if !has_carbonyl_oxygen || carbon_neighbors.len() != 1 {
            continue;
        }
        let carbons = 1
            + p67_2_5_normal_alkyl_chain_length(graph, carbon_neighbors[0], carbonyl)?;
        *counts.entry(carbons).or_default() += 1;
    }
    (counts.len() >= 2).then(|| counts.into_iter().collect())
}

fn p67_2_5_normal_acid_stem(carbons: usize) -> String {
    if carbons == 2 {
        "acetic".into()
    } else {
        format!("{}anoic", ALKANE_ROOTS[carbons])
    }
}

fn p67_2_5_uniform_neutral_anhydride_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let mut hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    hydroxy_ids.sort();
    if hydroxy_ids.is_empty() {
        return Ok(Vec::new());
    }
    let polyacid_stem = parent_name.strip_suffix(" acid").ok_or_else(|| {
        invalid(format!(
            "P-67.2.1 parent lacks acid ending: {parent_name}"
        ))
    })?;
    let linkage_count = hydroxy_ids.len();
    let multiplier = p67_multiplying_prefix(linkage_count)?;
    let mut candidates = Vec::new();
    for carbons in 2..ALKANE_ROOTS.len() {
        let organic_stem = p67_2_5_normal_acid_stem(carbons);
        let multiplied_organic = format!("{multiplier}{organic_stem}");
        let mut acid_names = [
            (organic_stem.as_str(), multiplied_organic.as_str()),
            (polyacid_stem, polyacid_stem),
        ];
        acid_names.sort_by_key(|entry| entry.0);
        let name = format!(
            "{} {} {multiplier}anhydride",
            acid_names[0].1, acid_names[1].1
        );
        let mut graph = parent.clone();
        for (index, hydroxy_id) in hydroxy_ids.iter().enumerate() {
            p67_2_5_attach_acyl(&mut graph, hydroxy_id, carbons - 1, index + 1)?;
        }
        graph.validate().map_err(invalid)?;
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_5_attach_acyl(
    graph: &mut ChemicalGraphV1,
    hydroxy_id: &str,
    alkyl_carbons: usize,
    serial: usize,
) -> Result<(), NamingFailure> {
    let oxygen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == hydroxy_id)
        .ok_or_else(|| invalid(format!("missing acid oxygen {hydroxy_id}")))?;
    oxygen.implicit_hydrogens = 0;
    let carbonyl = format!("p67_2_5_acyl_carbonyl_{serial}");
    let carbonyl_oxygen = format!("p67_2_5_acyl_oxygen_{serial}");
    graph.atoms.push(AtomV1 {
        id: carbonyl.clone(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.atoms.push(AtomV1 {
        id: carbonyl_oxygen.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("p67_2_5_acyl_link_{serial}"),
        atoms: [hydroxy_id.to_string(), carbonyl.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.bonds.push(BondV1 {
        id: format!("p67_2_5_acyl_oxo_bond_{serial}"),
        atoms: [carbonyl.clone(), carbonyl_oxygen.clone()],
        kind: BondKind::Double,
        dative_direction: None,
    });
    graph.components[0].atoms.push(carbonyl.clone());
    graph.components[0].atoms.push(carbonyl_oxygen);
    let mut previous = carbonyl;
    for carbon_index in 0..alkyl_carbons {
        let is_last = carbon_index + 1 == alkyl_carbons;
        let id = format!("p67_2_5_acyl_chain_{serial}_{}", carbon_index + 1);
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if is_last { 3 } else { 2 },
        });
        graph.bonds.push(BondV1 {
            id: format!("p67_2_5_acyl_chain_bond_{serial}_{}", carbon_index + 1),
            atoms: [previous, id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        graph.components[0].atoms.push(id.clone());
        previous = id;
    }
    Ok(())
}

fn p67_2_5_locanted_mixed_ester_candidates_for_parent(
    parent_name: &str,
    group_carbons: [usize; 2],
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    // P-67.2.5.2, PDF pp. 720-721: fully esterified polyacids cite different
    // allowed groups alphanumerically. Each group keeps its complete O-locant
    // set and graph-derived multiplier; that ordered pair also orients the chain.
    if group_carbons
        .iter()
        .any(|carbons| !(1..ALKANE_ROOTS.len()).contains(carbons))
    {
        return Ok(Vec::new());
    }
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(2..=8).contains(&center_count) {
        return Ok(Vec::new());
    }
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some((center, _)) = p67_ligand_indices(&atom.id, "oh") else {
            continue;
        };
        if center == 0 || center > center_count {
            continue;
        }
        hydroxy_by_center[center - 1].push(atom.id.clone());
    }
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    if total_sites < 3 {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");

    let mut groups = [
        (
            format!("{}yl", ALKANE_ROOTS[group_carbons[0]]),
            group_carbons[0],
        ),
        (
            format!("{}yl", ALKANE_ROOTS[group_carbons[1]]),
            group_carbons[1],
        ),
    ];
    groups.sort_by(|left, right| left.0.cmp(&right.0));
    if groups[0].1 == groups[1].1 {
        return Ok(Vec::new());
    }

    let mut distributions = vec![Vec::<usize>::new()];
    for ids in &hydroxy_by_center {
        let mut next = Vec::new();
        for distribution in distributions {
            for first_group_count in 0..=ids.len() {
                let mut candidate = distribution.clone();
                candidate.push(first_group_count);
                next.push(candidate);
            }
        }
        distributions = next;
    }

    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    for first_group_counts in distributions {
        let first_group_total = first_group_counts.iter().sum::<usize>();
        if first_group_total == 0 || first_group_total == total_sites {
            continue;
        }
        let first_group_locants =
            p67_2_5_group_locants(&first_group_counts, oxygen_bridged, false);
        let reversed_first_group_locants =
            p67_2_5_group_locants(&first_group_counts, oxygen_bridged, true);
        if first_group_locants > reversed_first_group_locants {
            continue;
        }
        let second_group_counts = hydroxy_by_center
            .iter()
            .zip(&first_group_counts)
            .map(|(ids, first_group_count)| ids.len() - first_group_count)
            .collect::<Vec<_>>();
        let second_group_locants =
            p67_2_5_group_locants(&second_group_counts, oxygen_bridged, false);
        let reversed_second_group_locants =
            p67_2_5_group_locants(&second_group_counts, oxygen_bridged, true);
        if first_group_locants == reversed_first_group_locants
            && second_group_locants > reversed_second_group_locants
        {
            continue;
        }

        let mut graph = parent.clone();
        let mut serial = 1usize;
        for (center_index, ids) in hydroxy_by_center.iter().enumerate() {
            let first_group_count = first_group_counts[center_index];
            for (site_index, hydroxy_id) in ids.iter().enumerate() {
                let carbons = if site_index < first_group_count {
                    groups[0].1
                } else {
                    groups[1].1
                };
                p67_2_5_attach_alkyl(&mut graph, hydroxy_id, carbons, serial)?;
                serial += 1;
            }
        }
        graph.validate().map_err(invalid)?;
        let second_group_total = total_sites - first_group_total;
        let name = format!(
            "{}-{}{} {}-{}{} {anion}",
            p67_2_5_format_oxygen_locants(&first_group_locants),
            p67_multiplying_prefix(first_group_total)?,
            groups[0].0,
            p67_2_5_format_oxygen_locants(&second_group_locants),
            p67_multiplying_prefix(second_group_total)?,
            groups[1].0,
        );
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_5_two_group_partial_ester_candidate(
    name: &str,
) -> Result<Option<P6722GeneratedCandidate>, NamingFailure> {
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() != 4 || !words[2].ends_with("hydrogen") {
        return Ok(None);
    }
    let (Some(first_carbons), Some(second_carbons)) = (
        p67_2_5_locanted_group_normal_alkyl_carbons(words[0]),
        p67_2_5_locanted_group_normal_alkyl_carbons(words[1]),
    ) else {
        return Ok(None);
    };
    if first_carbons == second_carbons {
        return Ok(None);
    }
    let first_count = words[0]
        .rsplit_once('-')
        .map(|(locants, _)| locants.split(',').count())
        .unwrap_or(0);
    let second_count = words[1]
        .rsplit_once('-')
        .map(|(locants, _)| locants.split(',').count())
        .unwrap_or(0);
    if first_count == 0 || second_count == 0 {
        return Ok(None);
    }
    let profile = [(first_carbons, first_count), (second_carbons, second_count)];
    for center_count in 3..=8 {
        for parent_name in p67_polyacid_parent_names_for_center_count(center_count)? {
            if !parent_name.ends_with("phosphoric acid") {
                continue;
            }
            let anion = p67_2_5_anion_name(&parent_name).map_err(invalid)?;
            if words[3] != anion {
                continue;
            }
            if let Some(candidate) = p67_2_5_multigroup_partial_ester_candidates_for_parent(
                &parent_name,
                &profile,
            )?
            .into_iter()
            .find(|candidate| candidate.name == name)
            {
                return Ok(Some(candidate));
            }
        }
    }
    Ok(None)
}

fn p67_2_5_two_group_partial_profile_from_graph(
    graph: &ChemicalGraphV1,
) -> Option<[(usize, usize); 2]> {
    if !p67_2_5_has_residual_phosphoric_hydrogen(graph) {
        return None;
    }
    let mut counts = std::collections::BTreeMap::new();
    for oxygen in graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 0)
    {
        let neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single {
                    return None;
                }
                if bond.atoms[0] == oxygen.id {
                    Some(bond.atoms[1].as_str())
                } else if bond.atoms[1] == oxygen.id {
                    Some(bond.atoms[0].as_str())
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if neighbors.len() != 2 {
            continue;
        }
        let Some(carbon) = neighbors.iter().find(|neighbor| {
            graph
                .atoms
                .iter()
                .any(|atom| atom.id == **neighbor && atom.atomic_number == 6)
        }) else {
            continue;
        };
        let length = p67_2_5_normal_alkyl_chain_length(graph, carbon, &oxygen.id)?;
        *counts.entry(length).or_insert(0usize) += 1;
    }
    if counts.len() != 2 {
        return None;
    }
    let mut profile = counts.into_iter().collect::<Vec<_>>();
    profile.sort_by_key(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]));
    Some([profile[0], profile[1]])
}

fn p67_2_5_has_residual_phosphoric_hydrogen(graph: &ChemicalGraphV1) -> bool {
    graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens == 1)
        .any(|oxygen| {
            graph.bonds.iter().any(|bond| {
                if bond.kind != BondKind::Single || !bond.atoms.contains(&oxygen.id) {
                    return false;
                }
                let other = if bond.atoms[0] == oxygen.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *other)
                    .is_some_and(|atom| atom.atomic_number == 15)
            })
        })
}

fn p67_2_5_multigroup_partial_ester_candidates_for_parent(
    parent_name: &str,
    profile: &[(usize, usize)],
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    if profile.len() < 2
        || profile.iter().any(|(carbons, count)| {
        !(1..ALKANE_ROOTS.len()).contains(carbons) || *count == 0
    })
    {
        return Ok(Vec::new());
    }
    let group_names = profile
        .iter()
        .map(|(carbons, _)| format!("{}yl", ALKANE_ROOTS[*carbons]))
        .collect::<Vec<_>>();
    if group_names.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Ok(Vec::new());
    }
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(3..=8).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(Vec::new());
    }
    let terminal_locant = 2 * center_count - 1;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((2 * center - 1, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by(|left, right| left.0.cmp(&right.0).then(left.1.cmp(&right.1)));
    let ester_total = profile.iter().map(|(_, count)| *count).sum::<usize>();
    if ester_total >= sites.len() {
        return Ok(Vec::new());
    }
    let site_ids = sites.iter().map(|(_, id)| id.clone()).collect::<Vec<_>>();
    let selection_counts = profile.iter().map(|(_, count)| *count).collect::<Vec<_>>();
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    let mut seen_locants = HashSet::new();
    for selected in p67_2_2_disjoint_site_selections(&site_ids, &selection_counts) {
        let locant_vectors = selected
            .iter()
            .map(|group| {
                let mut locants = sites
                    .iter()
                    .filter(|(_, id)| group.contains(id))
                    .map(|(locant, _)| *locant)
                    .collect::<Vec<_>>();
                locants.sort_unstable();
                locants
            })
            .collect::<Vec<_>>();
        let reflected_vectors = locant_vectors
            .iter()
            .map(|locants| {
                let mut reflected = locants
                    .iter()
                    .map(|locant| terminal_locant + 1 - locant)
                    .collect::<Vec<_>>();
                reflected.sort_unstable();
                reflected
            })
            .collect::<Vec<_>>();
        if locant_vectors > reflected_vectors || !seen_locants.insert(locant_vectors.clone()) {
            continue;
        }
        let mut graph = parent.clone();
        let mut serial = 1usize;
        for group_index in 0..profile.len() {
            for hydroxy_id in &selected[group_index] {
                p67_2_5_attach_alkyl(
                    &mut graph,
                    hydroxy_id,
                    profile[group_index].0,
                    serial,
                )?;
                serial += 1;
            }
        }
        graph.validate().map_err(invalid)?;
        let group_parts = (0..profile.len())
            .map(|group_index| {
                Ok(format!(
                    "{}-{}{}",
                    p67_2_5_format_oxygen_locants(&locant_vectors[group_index]),
                    p67_multiplying_prefix(profile[group_index].1)?,
                    group_names[group_index],
                ))
            })
            .collect::<Result<Vec<_>, NamingFailure>>()?;
        candidates.push(P6722GeneratedCandidate {
            name: format!(
                "{} {}hydrogen {anion}",
                group_parts.join(" "),
                p67_multiplying_prefix(sites.len() - ester_total)?,
            ),
            graph,
        });
    }
    Ok(candidates)
}

fn p67_2_5_group_locants(
    group_counts: &[usize],
    oxygen_bridged: bool,
    reversed: bool,
) -> Vec<usize> {
    let center_count = group_counts.len();
    let mut locants = Vec::new();
    for (center_index, count) in group_counts.iter().enumerate() {
        let numbered_center = if reversed {
            center_count - center_index
        } else {
            center_index + 1
        };
        let locant = if oxygen_bridged {
            2 * numbered_center - 1
        } else {
            numbered_center
        };
        locants.extend(std::iter::repeat_n(locant, *count));
    }
    locants.sort_unstable();
    locants
}

fn p67_2_5_mixed_cation_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if hydroxy_ids.len() < 2 {
        return Ok(Vec::new());
    }
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    for potassium_count in 1..hydroxy_ids.len() {
        let sodium_count = hydroxy_ids.len() - potassium_count;
        let mut graph = parent.clone();
        for hydroxy_id in &hydroxy_ids {
            let oxygen = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == *hydroxy_id)
                .expect("cloned acid oxygen must exist");
            oxygen.implicit_hydrogens = 0;
            oxygen.formal_charge = -1;
        }
        p67_2_5_add_counterions(&mut graph, 19, "potassium", potassium_count)?;
        p67_2_5_add_counterions(&mut graph, 11, "sodium", sodium_count)?;
        graph.validate().map_err(invalid)?;
        let name = format!(
            "{}potassium {}sodium {anion}",
            p67_multiplying_prefix(potassium_count)?,
            p67_multiplying_prefix(sodium_count)?,
        );
        candidates.push(P6722GeneratedCandidate { name, graph });
    }
    Ok(candidates)
}

fn p67_2_5_two_site_mixed_partner_candidates_for_parent(
    parent_name: &str,
    normal_alkyl_carbon_total: Option<usize>,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let mut sites = parent
        .atoms
        .iter()
        .filter_map(|atom| {
            let (center, _) = p67_ligand_indices(&atom.id, "oh")?;
            Some((center, atom.id.clone()))
        })
        .collect::<Vec<_>>();
    sites.sort_by_key(|site| site.0);
    if sites.len() != 2 || sites[0].0 == sites[1].0 {
        return Ok(Vec::new());
    }
    let oxygen_bridged = parent.atoms.iter().any(|atom| atom.id == "bridge1");
    let chain_locant = |center: usize| {
        if oxygen_bridged {
            2 * center - 1
        } else {
            center
        }
    };
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;

    let mut salt_graph = parent.clone();
    for (_, hydroxy_id) in &sites {
        let oxygen = salt_graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *hydroxy_id)
            .expect("cloned acid oxygen must exist");
        oxygen.implicit_hydrogens = 0;
        oxygen.formal_charge = -1;
    }
    p67_2_5_add_counterions(&mut salt_graph, 19, "potassium", 1)?;
    p67_2_5_add_counterions(&mut salt_graph, 11, "sodium", 1)?;
    salt_graph.validate().map_err(invalid)?;

    let mut candidates = vec![P6722GeneratedCandidate {
        name: format!("potassium sodium {anion}"),
        graph: salt_graph,
    }];
    for first_carbons in 1..ALKANE_ROOTS.len() {
        for second_carbons in first_carbons + 1..ALKANE_ROOTS.len() {
            if normal_alkyl_carbon_total
                .is_some_and(|total| first_carbons + second_carbons != total)
            {
                continue;
            }
            let mut groups = [
                (format!("{}yl", ALKANE_ROOTS[first_carbons]), first_carbons),
                (
                    format!("{}yl", ALKANE_ROOTS[second_carbons]),
                    second_carbons,
                ),
            ];
            groups.sort_by(|left, right| left.0.cmp(&right.0));
            let mut graph = parent.clone();
            p67_2_5_attach_alkyl(&mut graph, &sites[0].1, groups[0].1, 1)?;
            p67_2_5_attach_alkyl(&mut graph, &sites[1].1, groups[1].1, 2)?;
            graph.validate().map_err(invalid)?;
            candidates.push(P6722GeneratedCandidate {
                name: format!(
                    "O{}-{} O{}-{} {anion}",
                    chain_locant(sites[0].0),
                    groups[0].0,
                    chain_locant(sites[1].0),
                    groups[1].0,
                ),
                graph,
            });
        }
    }
    Ok(candidates)
}

fn p67_2_5_add_counterions(
    graph: &mut ChemicalGraphV1,
    atomic_number: u8,
    tag: &str,
    count: usize,
) -> Result<(), NamingFailure> {
    for index in 1..=count {
        let id = format!("p67_2_5_{tag}_{index}");
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number,
            isotope: None,
            formal_charge: 1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.components.push(ComponentV1 {
            id: format!("p67_2_5_{tag}_component_{index}"),
            atoms: vec![id],
            count: 1,
        });
    }
    Ok(())
}

fn p67_2_5_locanted_partial_ester_candidates_for_parent(
    parent_name: &str,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let center_count = p67_center_count(&parent);
    if !(3..=8).contains(&center_count) || !parent_name.ends_with("phosphoric acid") {
        return Ok(Vec::new());
    }
    let mut hydroxy_by_center = vec![Vec::<String>::new(); center_count];
    for atom in &parent.atoms {
        let Some((center, _)) = p67_ligand_indices(&atom.id, "oh") else {
            continue;
        };
        if center == 0 || center > center_count {
            continue;
        }
        hydroxy_by_center[center - 1].push(atom.id.clone());
    }
    for ids in &mut hydroxy_by_center {
        ids.sort();
    }
    let total_sites = hydroxy_by_center.iter().map(Vec::len).sum::<usize>();
    if total_sites < 2 {
        return Ok(Vec::new());
    }

    let mut distributions = vec![Vec::<usize>::new()];
    for ids in &hydroxy_by_center {
        let mut next = Vec::new();
        for distribution in distributions {
            for ester_count in 0..=ids.len() {
                let mut candidate = distribution.clone();
                candidate.push(ester_count);
                next.push(candidate);
            }
        }
        distributions = next;
    }

    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    for ester_counts in distributions {
        let ester_total = ester_counts.iter().sum::<usize>();
        if ester_total == 0 || ester_total == total_sites {
            continue;
        }
        let locants = p67_2_5_ester_locants(&ester_counts, false);
        let reversed_locants = p67_2_5_ester_locants(&ester_counts, true);
        if locants > reversed_locants {
            continue;
        }
        let selected_ids = hydroxy_by_center
            .iter()
            .zip(&ester_counts)
            .flat_map(|(ids, count)| ids.iter().take(*count).cloned())
            .collect::<Vec<_>>();
        for &partner in P6725_UNIFORM_PARTNERS
            .iter()
            .chain(P6725_EXTENDED_NORMAL_ALKYL_PARTNERS)
            .filter(|partner| matches!(partner, P6725UniformPartner::Alkyl(_, _)))
        {
            let graph = p67_2_5_apply_uniform_partner(&parent, &selected_ids, partner)?;
            let partner_name = match partner {
                P6725UniformPartner::Alkyl(_, name) => name,
                P6725UniformPartner::Cation(_, _) => unreachable!(),
            };
            let remaining_hydrogens = total_sites - ester_total;
            let name = format!(
                "{}-{}{} {}hydrogen {anion}",
                p67_2_5_format_oxygen_locants(&locants),
                p67_multiplying_prefix(ester_total)?,
                partner_name,
                p67_multiplying_prefix(remaining_hydrogens)?,
            );
            candidates.push(P6722GeneratedCandidate { name, graph });
        }
    }
    Ok(candidates)
}

fn p67_2_5_ester_locants(ester_counts: &[usize], reversed: bool) -> Vec<usize> {
    let center_count = ester_counts.len();
    let mut locants = Vec::new();
    for (center_index, count) in ester_counts.iter().enumerate() {
        let numbered_center = if reversed {
            center_count - center_index
        } else {
            center_index + 1
        };
        locants.extend(std::iter::repeat_n(2 * numbered_center - 1, *count));
    }
    locants.sort_unstable();
    locants
}

fn p67_2_5_format_oxygen_locants(locants: &[usize]) -> String {
    locants
        .iter()
        .map(|locant| format!("O{locant}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn p67_2_5_uniform_candidates_for_parent(
    parent_name: &str,
    bounded_higher_chain: bool,
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    p67_2_5_uniform_candidates_for_parent_and_partners(
        parent_name,
        bounded_higher_chain,
        P6725_UNIFORM_PARTNERS,
    )
}

fn p67_2_5_uniform_candidates_for_parent_and_partners(
    parent_name: &str,
    bounded_higher_chain: bool,
    partners: &[P6725UniformPartner],
) -> Result<Vec<P6722GeneratedCandidate>, NamingFailure> {
    let parent = parse_p67_2_1_polyacid(parent_name)?.graph;
    let hydroxy_ids = parent
        .atoms
        .iter()
        .filter(|atom| atom.id.starts_with("oh"))
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if hydroxy_ids.is_empty() {
        return Ok(Vec::new());
    }
    let modified_counts = if bounded_higher_chain && hydroxy_ids.len() > 2 {
        vec![hydroxy_ids.len()]
    } else {
        (1..=hydroxy_ids.len()).collect::<Vec<_>>()
    };
    let anion = p67_2_5_anion_name(parent_name).map_err(invalid)?;
    let mut candidates = Vec::new();
    for partner in partners {
        for &modified_count in &modified_counts {
                let selections = p67_site_combinations(&hydroxy_ids, modified_count);
                let mut graphs = selections
                    .iter()
                    .map(|selection| p67_2_5_apply_uniform_partner(&parent, selection, *partner))
                    .collect::<Result<Vec<_>, _>>()?;
                let Some(graph) = graphs.pop() else { continue };
                if !graphs
                    .iter()
                    .all(|other| graphs_match(&graph, other).unwrap_or(false))
                {
                    continue;
                }
                let partner_name = match partner {
                    P6725UniformPartner::Cation(_, name)
                    | P6725UniformPartner::Alkyl(_, name) => *name,
                };
                let remaining_hydrogens = hydroxy_ids.len() - modified_count;
                let hydrogen = if remaining_hydrogens == 0 {
                    String::new()
                } else {
                    format!(
                        " {}hydrogen",
                        p67_multiplying_prefix(remaining_hydrogens)?
                    )
                };
                let name = format!(
                    "{}{}{} {anion}",
                    p67_multiplying_prefix(modified_count)?,
                    partner_name,
                    hydrogen
                );
                candidates.push(P6722GeneratedCandidate { name, graph });
        }
    }
    Ok(candidates)
}

fn p67_site_combinations(ids: &[String], count: usize) -> Vec<Vec<String>> {
    fn visit(
        ids: &[String],
        count: usize,
        start: usize,
        selected: &mut Vec<String>,
        output: &mut Vec<Vec<String>>,
    ) {
        if selected.len() == count {
            output.push(selected.clone());
            return;
        }
        for index in start..ids.len() {
            selected.push(ids[index].clone());
            visit(ids, count, index + 1, selected, output);
            selected.pop();
        }
    }
    let mut output = Vec::new();
    visit(ids, count, 0, &mut Vec::new(), &mut output);
    output
}

fn p67_2_5_apply_uniform_partner(
    parent: &ChemicalGraphV1,
    selected_ids: &[String],
    partner: P6725UniformPartner,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parent.clone();
    match partner {
        P6725UniformPartner::Cation(atomic_number, _) => {
            for hydroxy_id in selected_ids {
                let oxygen = graph
                    .atoms
                    .iter_mut()
                    .find(|atom| atom.id == *hydroxy_id)
                    .expect("cloned acid oxygen must exist");
                oxygen.implicit_hydrogens = 0;
                oxygen.formal_charge = -1;
            }
            add_counterions(&mut graph, atomic_number, 1, selected_ids.len());
        }
        P6725UniformPartner::Alkyl(carbons, _) => {
            for (index, hydroxy_id) in selected_ids.iter().enumerate() {
                p67_2_5_attach_alkyl(&mut graph, hydroxy_id, carbons, index + 1)?;
            }
        }
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p67_2_5_attach_alkyl(
    graph: &mut ChemicalGraphV1,
    hydroxy_id: &str,
    carbons: usize,
    serial: usize,
) -> Result<(), NamingFailure> {
    let oxygen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == hydroxy_id)
        .ok_or_else(|| invalid(format!("missing acid oxygen {hydroxy_id}")))?;
    oxygen.implicit_hydrogens = 0;
    let mut previous = hydroxy_id.to_string();
    for carbon_index in 0..carbons {
        let is_last = carbon_index + 1 == carbons;
        let id = format!("p67_2_5_alkyl_{serial}_{}", carbon_index + 1);
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if is_last { 3 } else { 2 },
        });
        graph.bonds.push(BondV1 {
            id: format!("p67_2_5_alkyl_bond_{serial}_{}", carbon_index + 1),
            atoms: [previous, id.clone()],
            kind: BondKind::Single,
            dative_direction: None,
        });
        graph.components[0].atoms.push(id.clone());
        previous = id;
    }
    Ok(())
}

pub fn name_p67_2_6_prefix_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p67_2_6_prefix(graph, NameKind::Preferred)
}

pub fn name_p67_2_6_prefix_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p67_2_6_prefix(graph, NameKind::Systematic)
}

fn name_p67_2_6_prefix(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    validate_single_graph(graph)?;
    let names = if kind == NameKind::Preferred {
        P6726_PREFERRED_NAMES
    } else {
        P6726_GENERAL_CANONICAL_NAMES
    };
    for name in names {
        let target = p67_2_6_graph(name).expect("P-67.2.6 canonical name must have a graph");
        if graphs_match(graph, &target)? {
            let method = p67_2_6_method(name);
            let mut named = result(
                name,
                "P-67.2.6",
                "en.iupac2013.p-67.2.6",
                &format!(
                    "cited the polyacid as a prefix by method {method} and selected the largest parent substituent before alphanumerical tie-breaking"
                ),
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_2_6_diphosphoric_carboxylic_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graphs_match(graph, &candidate.graph)? {
            let mut named = result(
                candidate_name,
                "P-67.2.6",
                "en.iupac2013.p-67.2.6",
                &format!(
                    "cited the diphosphoric-acid substituent by method {} after selecting the carboxylic acid as the principal parent",
                    p67_2_6_method(candidate_name)
                ),
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_2_6_trisulfoxan_carboxylic_candidates()? {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graphs_match(graph, &candidate.graph)? {
            let mut named = result(
                candidate_name,
                "P-67.2.6",
                "en.iupac2013.p-67.2.6",
                &format!(
                    "cited the trisulfur oxoacid substituent by method {} after selecting the carboxylic acid as the principal parent",
                    p67_2_6_method(candidate_name)
                ),
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_2_6_pentasulfanyl_carboxylic_candidates()? {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graphs_match(graph, &candidate.graph)? {
            let mut named = result(
                candidate_name,
                "P-67.2.6",
                "en.iupac2013.p-67.2.6",
                &format!(
                    "cited the sulfur-rich polyacid substituent by method {} after selecting the carboxylic acid as the principal parent",
                    p67_2_6_method(candidate_name)
                ),
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    if let Some(candidate) = p67_2_6_higher_carboxylic_candidate_from_graph(graph)? {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        let mut named = result(
            candidate_name,
            "P-67.2.6",
            "en.iupac2013.p-67.2.6",
            &format!(
                "recovered the higher normal carboxylic parent and cited the polyacid prefix by method {} from the graph rather than a bounded tail candidate list",
                p67_2_6_method(candidate_name)
            ),
        );
        named.kind = kind;
        return Ok(named);
    }
    Err(unsupported(
        "not one of the graph-backed P-67.2.6 polyacid substituent structures",
        "P-67.2.6",
    ))
}

pub fn parse_p67_2_6_prefix(name: &str) -> Result<P672DerivativeParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.2.6 name has surrounding whitespace or is empty",
        ));
    }
    let generated = p67_2_6_diphosphoric_carboxylic_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_trisulfoxan = p67_2_6_trisulfoxan_carboxylic_candidates()?
        .into_iter()
        .find(|candidate| {
            candidate.preferred_name == name
                || candidate.general_name == name
                || candidate.method_one_name == name
        });
    let generated_pentasulfanyl = p67_2_6_pentasulfanyl_carboxylic_candidates()?
        .into_iter()
        .find(|candidate| {
            candidate.preferred_name == name
                || candidate.general_name == name
                || candidate.method_one_name == name
        });
    let generated_higher = p67_2_6_higher_carboxylic_candidate_from_name(name)?;
    let graph = p67_2_6_graph(name)
        .or_else(|| generated.as_ref().map(|candidate| candidate.graph.clone()))
        .or_else(|| {
            generated_trisulfoxan
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_pentasulfanyl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| generated_higher.as_ref().map(|candidate| candidate.graph.clone()))
        .ok_or_else(|| unsupported("not a P-67.2.6 source name", "P-67.2.6"))?;
    let kind = if P6726_PREFERRED_NAMES.contains(&name)
        || generated
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_trisulfoxan
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_pentasulfanyl
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_higher
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
    {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    let canonical_name = if kind == NameKind::Preferred {
        name.to_string()
    } else {
        p67_2_6_general_canonical_for_graph(&graph)?
    };
    let named = name_p67_2_6_prefix(&graph, kind)?;
    debug_assert_eq!(named.name, canonical_name);
    Ok(P672DerivativeParseResult {
        graph,
        canonical_name,
        decisions: named.decisions,
        kind,
    })
}

fn p67_2_6_general_canonical_for_graph(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for name in P6726_GENERAL_CANONICAL_NAMES {
        let target = p67_2_6_graph(name).expect("canonical P-67.2.6 name must have a graph");
        if graphs_match(graph, &target)? {
            return Ok((*name).into());
        }
    }
    for candidate in p67_2_6_diphosphoric_carboxylic_candidates() {
        if graphs_match(graph, &candidate.graph)? {
            return Ok(candidate.general_name);
        }
    }
    for candidate in p67_2_6_trisulfoxan_carboxylic_candidates()? {
        if graphs_match(graph, &candidate.graph)? {
            return Ok(candidate.general_name);
        }
    }
    for candidate in p67_2_6_pentasulfanyl_carboxylic_candidates()? {
        if graphs_match(graph, &candidate.graph)? {
            return Ok(candidate.general_name);
        }
    }
    if let Some(candidate) = p67_2_6_higher_carboxylic_candidate_from_graph(graph)? {
        return Ok(candidate.general_name);
    }
    Err(unsupported(
        "P-67.2.6 graph has no general canonical prefix name",
        "P-67.2.6",
    ))
}

struct P6726DiphosphoricCarboxylicCandidate {
    preferred_name: String,
    general_name: String,
    graph: ChemicalGraphV1,
}

struct P6726TrisulfoxanCarboxylicCandidate {
    preferred_name: String,
    general_name: String,
    method_one_name: String,
    graph: ChemicalGraphV1,
}

struct P6726PentasulfanylCarboxylicCandidate {
    preferred_name: String,
    general_name: String,
    method_one_name: String,
    graph: ChemicalGraphV1,
}

struct P6726HigherCarboxylicCandidate {
    preferred_name: String,
    general_name: String,
    method_one_name: Option<String>,
    graph: ChemicalGraphV1,
}

fn p67_2_6_higher_diphosphoric_candidate(
    carbons: usize,
) -> Result<P6726HigherCarboxylicCandidate, NamingFailure> {
    let root = alkane_root(carbons)
        .ok_or_else(|| invalid(format!("unsupported P-67.2.6 carbon count: {carbons}")))?;
    let acid = format!("{root}anoic acid");
    let locant = carbons;
    Ok(P6726HigherCarboxylicCandidate {
        preferred_name: P6726_PREFERRED_NAMES[0]
            .replacen("3-", &format!("{locant}-"), 1)
            .replace("propanoic acid", &acid),
        general_name: P6726_GENERAL_CANONICAL_NAMES[0]
            .replacen("3-", &format!("{locant}-"), 1)
            .replace("propanoic acid", &acid),
        method_one_name: None,
        graph: p67_2_6_diphosphoric_carboxylic_graph(carbons - 1),
    })
}

fn p67_2_6_higher_trisulfoxan_candidate(
    carbons: usize,
) -> Result<P6726HigherCarboxylicCandidate, NamingFailure> {
    let acid_root = alkane_root(carbons)
        .ok_or_else(|| invalid(format!("unsupported P-67.2.6 carbon count: {carbons}")))?;
    let acid = format!("{acid_root}anoic acid");
    let skeletal_atoms = carbons + 8;
    let skeletal_root = alkane_root(skeletal_atoms).ok_or_else(|| {
        invalid(format!(
            "P-67.2.6 skeletal chain length is unsupported: {skeletal_atoms}"
        ))
    })?;
    Ok(P6726HigherCarboxylicCandidate {
        preferred_name: format!(
            "3,5,7-trioxo-2,4,6,8-tetraoxa-3λ4,5λ4,7λ4-trithia{skeletal_root}an-{skeletal_atoms}-oic acid"
        ),
        general_name: format!(
            "{carbons}-[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]{acid}"
        ),
        method_one_name: Some(format!(
            "{carbons}-{{[({{[(methoxysulfinyl)oxy]sulfinyl}}oxy)sulfinyl]oxy}}{acid}"
        )),
        graph: p67_2_6_trisulfoxan_carboxylic_graph(carbons - 1),
    })
}

fn p67_2_6_higher_pentasulfanyl_candidate(
    carbons: usize,
) -> Result<P6726HigherCarboxylicCandidate, NamingFailure> {
    let acid_root = alkane_root(carbons)
        .ok_or_else(|| invalid(format!("unsupported P-67.2.6 carbon count: {carbons}")))?;
    let acid = format!("{acid_root}anoic acid");
    let skeletal_atoms = carbons + 6;
    let skeletal_root = alkane_root(skeletal_atoms).ok_or_else(|| {
        invalid(format!(
            "P-67.2.6 sulfur-rich skeletal chain length is unsupported: {skeletal_atoms}"
        ))
    })?;
    Ok(P6726HigherCarboxylicCandidate {
        preferred_name: format!(
            "3,5-bis(sulfanylidene)-2,3λ4,4,5λ4,6-pentathia{skeletal_root}an-{skeletal_atoms}-oic acid"
        ),
        general_name: format!(
            "{carbons}-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]{acid}"
        ),
        method_one_name: Some(format!(
            "{carbons}-[({{[(methylsulfanyl)sulfinothioyl]sulfanyl}}sulfinothioyl)sulfanyl]{acid}"
        )),
        graph: p67_2_6_pentasulfanyl_carboxylic_graph(carbons - 1),
    })
}

fn p67_2_6_higher_carboxylic_candidate_from_name(
    name: &str,
) -> Result<Option<P6726HigherCarboxylicCandidate>, NamingFailure> {
    let leading_locant = name
        .split_once('-')
        .and_then(|(locant, _)| locant.parse::<usize>().ok())
        .filter(|carbons| (21..=super::alkane::ALKANE_STEM_LIMIT).contains(carbons));
    if let Some(carbons) = leading_locant {
        let candidate = if name.contains("diphosphoxan") || name.contains("phosphonooxy") {
            Some(p67_2_6_higher_diphosphoric_candidate(carbons)?)
        } else if name.contains("trisulfoxan") || name.contains("methoxysulfinyl") {
            Some(p67_2_6_higher_trisulfoxan_candidate(carbons)?)
        } else if name.contains("pentasulfanyl") || name.contains("methylsulfanyl") {
            Some(p67_2_6_higher_pentasulfanyl_candidate(carbons)?)
        } else {
            None
        };
        return Ok(candidate.filter(|candidate| {
            candidate.preferred_name == name
                || candidate.general_name == name
                || candidate.method_one_name.as_deref() == Some(name)
        }));
    }
    let skeletal_atoms = name
        .rsplit_once("an-")
        .and_then(|(_, tail)| tail.strip_suffix("-oic acid"))
        .and_then(|value| value.parse::<usize>().ok());
    let candidate = if name.contains("-trithia") {
        skeletal_atoms
            .and_then(|atoms| atoms.checked_sub(8))
            .filter(|carbons| (21..=super::alkane::ALKANE_STEM_LIMIT).contains(carbons))
            .map(p67_2_6_higher_trisulfoxan_candidate)
            .transpose()?
    } else if name.contains("-pentathia") {
        skeletal_atoms
            .and_then(|atoms| atoms.checked_sub(6))
            .filter(|carbons| (21..=super::alkane::ALKANE_STEM_LIMIT).contains(carbons))
            .map(p67_2_6_higher_pentasulfanyl_candidate)
            .transpose()?
    } else {
        None
    };
    if let Some(candidate) = candidate
        && candidate.preferred_name == name
    {
        return Ok(Some(candidate));
    }
    Ok(None)
}

fn p67_2_6_higher_carboxylic_candidate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6726HigherCarboxylicCandidate>, NamingFailure> {
    let carbon_count = graph.atoms.iter().filter(|atom| atom.atomic_number == 6).count();
    let mut candidates = Vec::new();
    if carbon_count >= 21 {
        candidates.push(p67_2_6_higher_diphosphoric_candidate(carbon_count)?);
    }
    if carbon_count >= 22 {
        if let Ok(candidate) = p67_2_6_higher_trisulfoxan_candidate(carbon_count - 1) {
            candidates.push(candidate);
        }
        if let Ok(candidate) = p67_2_6_higher_pentasulfanyl_candidate(carbon_count - 1) {
            candidates.push(candidate);
        }
    }
    for candidate in candidates {
        if graphs_match(graph, &candidate.graph)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

fn p67_2_6_diphosphoric_carboxylic_candidates(
) -> Vec<P6726DiphosphoricCarboxylicCandidate> {
    // P-67.2.6, PDF p. 721: when a carboxylic acid is principal, the attached
    // polyacid is cited as a prefix. The printed O-(2-carboxyethyl)
    // diphosphoric structure has both method (2), based on the largest
    // P-containing parent substituent, and method (1), an acyl combination.
    // The same construction and terminal locant apply to every normal acid
    // chain supported by the shared P-14 alkane-root vocabulary; the graph,
    // not a source-name lookup, determines the chain size.
    (2..ALKANE_ROOTS.len())
        .map(|carbons| {
            let methylenes = carbons - 1;
            let acid = if carbons == 2 {
                "acetic".to_string()
            } else {
                format!("{}anoic", ALKANE_ROOTS[carbons])
            };
            let locant = methylenes + 1;
            let graph = p67_2_6_diphosphoric_carboxylic_graph(methylenes);
            let preferred_name = P6726_PREFERRED_NAMES[0]
                .replacen("3-", &format!("{locant}-"), 1)
                .replace("propanoic acid", &format!("{acid} acid"));
            let general_name = P6726_GENERAL_CANONICAL_NAMES[0]
                .replacen("3-", &format!("{locant}-"), 1)
                .replace("propanoic acid", &format!("{acid} acid"));
            P6726DiphosphoricCarboxylicCandidate {
                preferred_name,
                general_name,
                graph,
            }
        })
        .collect()
}

fn p67_2_6_diphosphoric_carboxylic_graph(methylenes: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let p1 = builder.add_atom(15, 0, 0, "p1");
    let p2 = builder.add_atom(15, 0, 0, "p2");
    let bridge = builder.add_atom(8, 0, 0, "bridge");
    builder.connect(&p1, &bridge, BondKind::Single);
    builder.connect(&bridge, &p2, BondKind::Single);
    for (center, stem, hydroxy_count) in [(&p1, "p1", 2), (&p2, "p2", 1)] {
        let oxo = builder.add_atom(8, 0, 0, &format!("{stem}_oxo"));
        builder.connect(center, &oxo, BondKind::Double);
        for index in 0..hydroxy_count {
            let hydroxy = builder.add_atom(8, 1, 0, &format!("{stem}_oh{index}"));
            builder.connect(center, &hydroxy, BondKind::Single);
        }
    }
    let connector = builder.add_atom(8, 0, 0, "carboxy_connector");
    builder.connect(&p2, &connector, BondKind::Single);
    let mut previous = connector;
    for index in 0..methylenes {
        let methylene = builder.add_atom(6, 2, 0, &format!("methylene{index}"));
        builder.connect(&previous, &methylene, BondKind::Single);
        previous = methylene;
    }
    let carbonyl = builder.add_atom(6, 0, 0, "carboxy_carbon");
    let carbonyl_oxygen = builder.add_atom(8, 0, 0, "carboxy_oxo");
    let hydroxy_oxygen = builder.add_atom(8, 1, 0, "carboxy_oh");
    builder.connect(&previous, &carbonyl, BondKind::Single);
    builder.connect(&carbonyl, &carbonyl_oxygen, BondKind::Double);
    builder.connect(&carbonyl, &hydroxy_oxygen, BondKind::Single);
    builder.finish()
}

fn p67_2_6_trisulfoxan_carboxylic_candidates(
) -> Result<Vec<P6726TrisulfoxanCarboxylicCandidate>, NamingFailure> {
    (2..ALKANE_ROOTS.len())
        .map(|carbons| {
            let methylenes = carbons - 1;
            let acid = if carbons == 2 {
                "acetic acid".to_string()
            } else {
                format!("{}anoic acid", ALKANE_ROOTS[carbons])
            };
            let skeletal_atoms = carbons + 8;
            let skeletal_root = alkane_root(skeletal_atoms).ok_or_else(|| {
                invalid(format!(
                    "P-67.2.6 skeletal chain length is unsupported: {skeletal_atoms}"
                ))
            })?;
            let preferred_name = format!(
                "3,5,7-trioxo-2,4,6,8-tetraoxa-3位4,5位4,7位4-trithia{skeletal_root}an-{skeletal_atoms}-oic acid"
            );
            let general_prefix = if carbons == 2 {
                String::new()
            } else {
                format!("{carbons}-")
            };
            let general_name = format!(
                "{general_prefix}[(5-methoxy-1,3,5-trioxo-1位4,3位4,5位4-trisulfoxan-1-yl)oxy]{acid}"
            );
            let method_one_name = format!(
                "{general_prefix}{{[({{[(methoxysulfinyl)oxy]sulfinyl}}oxy)sulfinyl]oxy}}{acid}"
            );
            Ok(P6726TrisulfoxanCarboxylicCandidate {
                preferred_name,
                general_name,
                method_one_name,
                graph: p67_2_6_trisulfoxan_carboxylic_graph(methylenes),
            })
        })
        .collect()
}

fn p67_2_6_trisulfoxan_carboxylic_graph(methylenes: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let sulfurs = (1..=3)
        .map(|index| builder.add_atom(16, 0, 0, &format!("trisulfoxan_s{index}")))
        .collect::<Vec<_>>();
    for (index, sulfur) in sulfurs.iter().enumerate() {
        let oxo = builder.add_atom(8, 0, 0, &format!("trisulfoxan_oxo{}", index + 1));
        builder.connect(sulfur, &oxo, BondKind::Double);
    }
    for index in 0..2 {
        let bridge = builder.add_atom(8, 0, 0, &format!("trisulfoxan_bridge{}", index + 1));
        builder.connect(&sulfurs[index], &bridge, BondKind::Single);
        builder.connect(&bridge, &sulfurs[index + 1], BondKind::Single);
    }
    let methoxy_oxygen = builder.add_atom(8, 0, 0, "trisulfoxan_methoxy_o");
    let methyl = builder.add_atom(6, 3, 0, "trisulfoxan_methyl");
    builder.connect(&sulfurs[0], &methoxy_oxygen, BondKind::Single);
    builder.connect(&methoxy_oxygen, &methyl, BondKind::Single);

    let connector = builder.add_atom(8, 0, 0, "trisulfoxan_carboxy_connector");
    builder.connect(&sulfurs[2], &connector, BondKind::Single);
    let mut previous = connector;
    for index in 0..methylenes {
        let methylene = builder.add_atom(6, 2, 0, &format!("trisulfoxan_methylene{index}"));
        builder.connect(&previous, &methylene, BondKind::Single);
        previous = methylene;
    }
    let carbonyl = builder.add_atom(6, 0, 0, "trisulfoxan_carboxy_carbon");
    let carbonyl_oxygen = builder.add_atom(8, 0, 0, "trisulfoxan_carboxy_oxo");
    let hydroxy_oxygen = builder.add_atom(8, 1, 0, "trisulfoxan_carboxy_oh");
    builder.connect(&previous, &carbonyl, BondKind::Single);
    builder.connect(&carbonyl, &carbonyl_oxygen, BondKind::Double);
    builder.connect(&carbonyl, &hydroxy_oxygen, BondKind::Single);
    builder.finish()
}

fn p67_2_6_pentasulfanyl_carboxylic_candidates(
) -> Result<Vec<P6726PentasulfanylCarboxylicCandidate>, NamingFailure> {
    (2..ALKANE_ROOTS.len())
        .map(|carbons| {
            let methylenes = carbons - 1;
            let acid = if carbons == 2 {
                "acetic acid".to_string()
            } else {
                format!("{}anoic acid", ALKANE_ROOTS[carbons])
            };
            let skeletal_atoms = carbons + 6;
            let skeletal_root = alkane_root(skeletal_atoms).ok_or_else(|| {
                invalid(format!(
                    "P-67.2.6 sulfur-rich skeletal chain length is unsupported: {skeletal_atoms}"
                ))
            })?;
            let preferred_name = format!(
                "3,5-bis(sulfanylidene)-2,3位4,4,5位4,6-pentathia{skeletal_root}an-{skeletal_atoms}-oic acid"
            );
            let general_name = format!(
                "{carbons}-[5-methyl-2,4-bis(sulfanylidene)-2位4,4位4-pentasulfanyl]{acid}"
            );
            let method_one_name = format!(
                "{carbons}-[({{[(methylsulfanyl)sulfinothioyl]sulfanyl}}sulfinothioyl)sulfanyl]{acid}"
            );
            Ok(P6726PentasulfanylCarboxylicCandidate {
                preferred_name,
                general_name,
                method_one_name,
                graph: p67_2_6_pentasulfanyl_carboxylic_graph(methylenes),
            })
        })
        .collect()
}

fn p67_2_6_pentasulfanyl_carboxylic_graph(methylenes: usize) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let first = builder.add_atom(16, 0, 0, "pentasulfanyl_center1");
    let second = builder.add_atom(16, 0, 0, "pentasulfanyl_center2");
    for (index, sulfur) in [&first, &second].into_iter().enumerate() {
        let thione = builder.add_atom(16, 0, 0, &format!("pentasulfanyl_thione{}", index + 1));
        builder.connect(sulfur, &thione, BondKind::Double);
    }
    let bridge = builder.add_atom(16, 0, 0, "pentasulfanyl_bridge");
    builder.connect(&first, &bridge, BondKind::Single);
    builder.connect(&bridge, &second, BondKind::Single);
    let methyl_sulfur = builder.add_atom(16, 0, 0, "pentasulfanyl_methyl_s");
    let methyl = builder.add_atom(6, 3, 0, "pentasulfanyl_methyl");
    builder.connect(&first, &methyl_sulfur, BondKind::Single);
    builder.connect(&methyl_sulfur, &methyl, BondKind::Single);

    let connector = builder.add_atom(16, 0, 0, "pentasulfanyl_carboxy_connector");
    builder.connect(&second, &connector, BondKind::Single);
    let mut previous = connector;
    for index in 0..methylenes {
        let methylene = builder.add_atom(6, 2, 0, &format!("pentasulfanyl_methylene{index}"));
        builder.connect(&previous, &methylene, BondKind::Single);
        previous = methylene;
    }
    let carbonyl = builder.add_atom(6, 0, 0, "pentasulfanyl_carboxy_carbon");
    let carbonyl_oxygen = builder.add_atom(8, 0, 0, "pentasulfanyl_carboxy_oxo");
    let hydroxy_oxygen = builder.add_atom(8, 1, 0, "pentasulfanyl_carboxy_oh");
    builder.connect(&previous, &carbonyl, BondKind::Single);
    builder.connect(&carbonyl, &carbonyl_oxygen, BondKind::Double);
    builder.connect(&carbonyl, &hydroxy_oxygen, BondKind::Single);
    builder.finish()
}

fn p67_2_6_method(name: &str) -> u8 {
    if name.contains("phosphonooxy")
        || name.contains("methoxysulfinyl")
        || name.contains("methylsulfanyl")
    {
        1
    } else if name.contains("diphosphoxan")
        || name.contains("trisulfoxan")
        || name.contains("pentasulfanyl")
    {
        2
    } else {
        3
    }
}

fn p67_2_2_graph(name: &str) -> Option<ChemicalGraphV1> {
    let graph = match name {
        "1,3-dithiotriphosphoric S1,S3-acid" => chain_graph(
            &[
                center(15, 0, &[OXO, OH, SH]),
                center(15, 0, &[OXO, SH]),
                center(15, 0, &[OXO, OH, OH]),
            ],
            &[Link::Atom(8, 0), Link::Atom(8, 0)],
        ),
        "1-thiodiphosphoric S1-acid" => chain_graph(
            &[center(15, 0, &[OXO, OH, SH]), center(15, 0, &[OXO, OH, OH])],
            &[Link::Atom(8, 0)],
        ),
        "2-seleno-1,1,3-trithiodiarsonic S1,S3-acid" => chain_graph(
            &[center(33, 1, &[THIONE, SH]), center(33, 1, &[OXO, SH])],
            &[Link::Atom(34, 0)],
        ),
        "1,3-dithiodiphosphonic O1,S3-acid" => chain_graph(
            &[center(15, 1, &[THIONE, OH]), center(15, 1, &[OXO, SH])],
            &[Link::Atom(8, 0)],
        ),
        "1-imidohypodiarsonic acid" => chain_graph(
            &[center(33, 1, &[IMIDO, OH]), center(33, 1, &[OXO, OH])],
            &[Link::Direct],
        ),
        "1,3-diimidodiphosphoric acid" => chain_graph(
            &[
                center(15, 0, &[IMIDO, OH, OH]),
                center(15, 0, &[IMIDO, OH, OH]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "1-thiodisulfuric S1-acid" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, SH]),
                center(16, 0, &[OXO, OXO, OH]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "3-amido-1-selenodisulfuric Se1-acid" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, SEH]),
                center(16, 0, &[OXO, OXO, Ligand::Amide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "2-thiodisulfuric acid" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, OH]),
                center(16, 0, &[OXO, OXO, OH]),
            ],
            &[Link::Atom(16, 0)],
        ),
        "2-(dithioperoxy)disulfuric acid" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, OH]),
                center(16, 0, &[OXO, OXO, OH]),
            ],
            &[Link::Dithioperoxy],
        ),
        "2,4-diimidotrisulfuric acid" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, OH]),
                center(16, 0, &[OXO, OXO]),
                center(16, 0, &[OXO, OXO, OH]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "N1-methyl-1-imido-2-thiodithionous S2-acid" => chain_graph(
            &[
                center(16, 0, &[Ligand::MethylImido, OH]),
                center(16, 0, &[OXO, SH]),
            ],
            &[Link::Direct],
        ),
        "N1-methyl-1,2-diimidodithionous acid" => chain_graph(
            &[
                center(16, 0, &[Ligand::MethylImido, OH]),
                center(16, 0, &[IMIDO, OH]),
            ],
            &[Link::Direct],
        ),
        "2-imido-1,1,3-trithiodisulfuric O3,S1-acid" => chain_graph(
            &[
                center(16, 0, &[OXO, THIONE, SH]),
                center(16, 0, &[OXO, THIONE, OH]),
            ],
            &[Link::Atom(7, 1)],
        ),
        "1-imido-1,3-dithiodisulfuric O1,S3-acid" => chain_graph(
            &[
                center(16, 0, &[IMIDO, THIONE, OH]),
                center(16, 0, &[OXO, OXO, SH]),
            ],
            &[Link::Atom(8, 0)],
        ),
        _ => return None,
    };
    Some(graph)
}

fn p67_2_3_graph(name: &str) -> Option<ChemicalGraphV1> {
    let graph = match name {
        "2-imidodiphosphonic 1-bromide 3-chloride" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Halide(35)]),
                center(15, 1, &[OXO, Ligand::Halide(17)]),
            ],
            &[Link::Atom(7, 1)],
        ),
        "2-thiodiphosphoric tetrachloride" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Halide(17), Ligand::Halide(17)]),
                center(15, 0, &[OXO, Ligand::Halide(17), Ligand::Halide(17)]),
            ],
            &[Link::Atom(16, 0)],
        ),
        "diphosphoric tetraisocyanate" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Isocyanate, Ligand::Isocyanate]),
                center(15, 0, &[OXO, Ligand::Isocyanate, Ligand::Isocyanate]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "cyanohypodiphosphorous triiodide" => chain_graph(
            &[
                center(15, 0, &[Ligand::Halide(53), Ligand::Halide(53)]),
                center(15, 0, &[Ligand::Halide(53), Ligand::Cyano]),
            ],
            &[Link::Direct],
        ),
        "3-amido-2-imidodiphosphonic chloride" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Halide(17)]),
                center(15, 1, &[OXO, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1)],
        ),
        _ => return None,
    };
    Some(graph)
}

fn p67_2_4_graph(name: &str) -> Option<ChemicalGraphV1> {
    let graph = match name {
        "hypodiphosphoric tetraamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Direct],
        ),
        "hypodiphosphonic diamide" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Amide]),
                center(15, 1, &[OXO, Ligand::Amide]),
            ],
            &[Link::Direct],
        ),
        "diphosphoric tetraamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "2,4-diimidotrisulfuric diamide" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, Ligand::Amide]),
                center(16, 0, &[OXO, OXO]),
                center(16, 0, &[OXO, OXO, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "diphosphonic dihydrazide" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Hydrazide]),
                center(15, 1, &[OXO, Ligand::Hydrazide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "2-thiodiphosphoric tetraamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(16, 0)],
        ),
        "triphosphonic diamide" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Amide]),
                center(15, 1, &[OXO]),
                center(15, 1, &[OXO, Ligand::Amide]),
            ],
            &[Link::Atom(8, 0), Link::Atom(8, 0)],
        ),
        "N1-methyl-1,2,3-triimidodiphosphoric tetraamide" => chain_graph(
            &[
                center(15, 0, &[Ligand::MethylImido, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1)],
        ),
        "2,4-diimidotriphosphoric pentaamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "2,4,6-triimidotetraphosphoric hexaamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "pentaimidotriphosphoric pentaamide" => chain_graph(
            &[
                center(15, 0, &[IMIDO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "heptaimidotetraphosphoric hexaamide" => chain_graph(
            &[
                center(15, 0, &[IMIDO, Ligand::Amide, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide]),
                center(15, 0, &[IMIDO, Ligand::Amide, Ligand::Amide]),
            ],
            &[Link::Atom(7, 1), Link::Atom(7, 1), Link::Atom(7, 1)],
        ),
        "disulfuric diamide" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, Ligand::Amide]),
                center(16, 0, &[OXO, OXO, Ligand::Amide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "diselenic diamide" => chain_graph(
            &[
                center(34, 0, &[OXO, OXO, Ligand::Amide]),
                center(34, 0, &[OXO, OXO, Ligand::Amide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "3-hydrazidodiphosphonic 1-amide" => chain_graph(
            &[
                center(15, 1, &[OXO, Ligand::Amide]),
                center(15, 1, &[OXO, Ligand::Hydrazide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "1,3-dihydrazidodiphosphoric 1,3-diamide" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Hydrazide]),
                center(15, 0, &[OXO, Ligand::Amide, Ligand::Hydrazide]),
            ],
            &[Link::Atom(8, 0)],
        ),
        _ => return None,
    };
    Some(graph)
}

fn p67_2_5_graph(name: &str) -> Option<ChemicalGraphV1> {
    let mut graph = match name {
        "disodium N-methyl-1,2-diimidodithionite" => chain_graph(
            &[
                center(16, 0, &[Ligand::MethylImido, Ligand::Anion(8)]),
                center(16, 0, &[IMIDO, Ligand::Anion(8)]),
            ],
            &[Link::Direct],
        ),
        "tetrasodium diphosphate" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::Anion(8), Ligand::Anion(8)]),
                center(15, 0, &[OXO, Ligand::Anion(8), Ligand::Anion(8)]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "sodium hydrogen 2-dithioperoxydisulfate" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, Ligand::Anion(8)]),
                center(16, 0, &[OXO, OXO, OH]),
            ],
            &[Link::Dithioperoxy],
        ),
        "dimethyl thiohypodiphosphonite" => chain_graph(
            &[
                center(15, 1, &[Ligand::MethylEster(16)]),
                center(15, 1, &[Ligand::MethylEster(8)]),
            ],
            &[Link::Direct],
        ),
        "methyl hydrogen dithiohypodiphosphonite" => chain_graph(
            &[
                center(15, 1, &[SH]),
                center(15, 1, &[Ligand::MethylEster(16)]),
            ],
            &[Link::Direct],
        ),
        "S-ethyl O-methyl thiodisulfate" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, Ligand::MethylEster(8)]),
                center(16, 0, &[OXO, OXO, Ligand::EthylEster(16)]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "O1,O3-dimethyl thiodisulfate" => chain_graph(
            &[
                center(16, 0, &[OXO, OXO, Ligand::MethylEster(8)]),
                center(16, 0, &[OXO, OXO, Ligand::MethylEster(8)]),
            ],
            &[Link::Atom(16, 0)],
        ),
        "tetraacetic hypodiphosphoric tetraanhydride" => chain_graph(
            &[
                center(15, 0, &[OXO, Ligand::AcylO(1), Ligand::AcylO(1)]),
                center(15, 0, &[OXO, Ligand::AcylO(1), Ligand::AcylO(1)]),
            ],
            &[Link::Direct],
        ),
        "acetic dithionous propanoic dianhydride"
        | "acetic hypodisulfurous propanoic dianhydride" => chain_graph(
            &[
                center(16, 0, &[OXO, Ligand::AcylO(1)]),
                center(16, 0, &[OXO, Ligand::AcylO(2)]),
            ],
            &[Link::Direct],
        ),
        _ => return None,
    };
    match name {
        "disodium N-methyl-1,2-diimidodithionite" => add_counterions(&mut graph, 11, 1, 2),
        "tetrasodium diphosphate" => add_counterions(&mut graph, 11, 1, 4),
        "sodium hydrogen 2-dithioperoxydisulfate" => add_counterions(&mut graph, 11, 1, 1),
        _ => {}
    }
    Some(graph)
}

fn p67_2_6_graph(name: &str) -> Option<ChemicalGraphV1> {
    let graph = match name {
        "3-[(1,3,3-trihydroxy-1,3-dioxo-1λ5,3λ5-diphosphoxan-1-yl)oxy]propanoic acid"
        | "3-{[hydroxy(phosphonooxy)phosphoryl]oxy}propanoic acid" => chain_graph(
            &[
                center(15, 0, &[OXO, OH, OH]),
                center(15, 0, &[OXO, OH, Ligand::Carboxyalkyl(8, 2)]),
            ],
            &[Link::Atom(8, 0)],
        ),
        "3,5,7-trioxo-2,4,6,8-tetraoxa-3λ4,5λ4,7λ4-trithiadecan-10-oic acid"
        | "{[({[(methoxysulfinyl)oxy]sulfinyl}oxy)sulfinyl]oxy}acetic acid"
        | "[(5-methoxy-1,3,5-trioxo-1λ4,3λ4,5λ4-trisulfoxan-1-yl)oxy]acetic acid" => {
            chain_graph(
                &[
                    center(16, 0, &[OXO, Ligand::MethylEster(8)]),
                    center(16, 0, &[OXO]),
                    center(16, 0, &[OXO, Ligand::Carboxyalkyl(8, 1)]),
                ],
                &[Link::Atom(8, 0), Link::Atom(8, 0)],
            )
        }
        "3,5-bis(sulfanylidene)-2,3λ4,4,5λ4,6-pentathianonan-9-oic acid"
        | "3-[5-methyl-2,4-bis(sulfanylidene)-2λ4,4λ4-pentasulfanyl]propanoic acid"
        | "3-[({[(methylsulfanyl)sulfinothioyl]sulfanyl}sulfinothioyl)sulfanyl]propanoic acid" => {
            chain_graph(
                &[
                    center(16, 0, &[THIONE, Ligand::MethylEster(16)]),
                    center(16, 0, &[THIONE, Ligand::Carboxyalkyl(16, 2)]),
                ],
                &[Link::Atom(16, 0)],
            )
        }
        _ => return None,
    };
    Some(graph)
}

fn add_counterions(graph: &mut ChemicalGraphV1, atomic_number: u8, charge: i16, count: usize) {
    for index in 0..count {
        let id = format!("counterion{}", index + 1);
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number,
            isotope: None,
            formal_charge: charge,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        graph.components.push(ComponentV1 {
            id: format!("salt{}", index + 2),
            atoms: vec![id],
            count: 1,
        });
    }
}

const fn center(atomic_number: u8, hydrogens: u8, ligands: &'static [Ligand]) -> Center {
    Center {
        atomic_number,
        hydrogens,
        ligands,
    }
}

fn chain_graph(centers: &[Center], links: &[Link]) -> ChemicalGraphV1 {
    assert_eq!(links.len(), centers.len().saturating_sub(1));
    let mut builder = GraphBuilder::default();
    let center_ids = centers
        .iter()
        .enumerate()
        .map(|(index, center)| {
            let id = builder.add_atom(
                center.atomic_number,
                center.hydrogens,
                0,
                &format!("e{}", index + 1),
            );
            for (ligand_index, ligand) in center.ligands.iter().enumerate() {
                builder.add_ligand(&id, *ligand, index + 1, ligand_index + 1);
            }
            id
        })
        .collect::<Vec<_>>();
    for (index, link) in links.iter().enumerate() {
        builder.add_link(&center_ids[index], &center_ids[index + 1], *link, index + 1);
    }
    builder.finish()
}

#[derive(Default)]
pub(super) struct GraphBuilder {
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
    next_bond: usize,
}

impl GraphBuilder {
    pub(super) fn add_atom(
        &mut self,
        atomic_number: u8,
        hydrogens: u8,
        charge: i16,
        id: &str,
    ) -> String {
        self.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number,
            isotope: None,
            formal_charge: charge,
            radical: RadicalState::None,
            implicit_hydrogens: hydrogens,
        });
        id.into()
    }

    pub(super) fn connect(&mut self, a: &str, b: &str, kind: BondKind) {
        self.next_bond += 1;
        self.bonds.push(BondV1 {
            id: format!("b{}", self.next_bond),
            atoms: [a.into(), b.into()],
            kind,
            dative_direction: None,
        });
    }

    fn add_ligand(
        &mut self,
        center: &str,
        ligand: Ligand,
        center_index: usize,
        ligand_index: usize,
    ) {
        let stem = format!("l{center_index}_{ligand_index}");
        match ligand {
            Ligand::Double(atomic_number, hydrogens) => {
                let id = self.add_atom(atomic_number, hydrogens, 0, &stem);
                self.connect(center, &id, BondKind::Double);
            }
            Ligand::Acid(atomic_number) => {
                let id = self.add_atom(atomic_number, 1, 0, &stem);
                self.connect(center, &id, BondKind::Single);
            }
            Ligand::Amide => {
                let id = self.add_atom(7, 2, 0, &stem);
                self.connect(center, &id, BondKind::Single);
            }
            Ligand::Hydrazide => {
                let first = self.add_atom(7, 1, 0, &format!("{stem}a"));
                let second = self.add_atom(7, 2, 0, &format!("{stem}b"));
                self.connect(center, &first, BondKind::Single);
                self.connect(&first, &second, BondKind::Single);
            }
            Ligand::MethylImido => {
                let nitrogen = self.add_atom(7, 0, 0, &format!("{stem}n"));
                let methyl = self.add_atom(6, 3, 0, &format!("{stem}c"));
                self.connect(center, &nitrogen, BondKind::Double);
                self.connect(&nitrogen, &methyl, BondKind::Single);
            }
            Ligand::Halide(atomic_number) => {
                let id = self.add_atom(atomic_number, 0, 0, &stem);
                self.connect(center, &id, BondKind::Single);
            }
            Ligand::Cyano => {
                let carbon = self.add_atom(6, 0, 0, &format!("{stem}c"));
                let nitrogen = self.add_atom(7, 0, 0, &format!("{stem}n"));
                self.connect(center, &carbon, BondKind::Single);
                self.connect(&carbon, &nitrogen, BondKind::Triple);
            }
            Ligand::Isocyanate => {
                let nitrogen = self.add_atom(7, 0, 0, &format!("{stem}n"));
                let carbon = self.add_atom(6, 0, 0, &format!("{stem}c"));
                let oxygen = self.add_atom(8, 0, 0, &format!("{stem}o"));
                self.connect(center, &nitrogen, BondKind::Single);
                self.connect(&nitrogen, &carbon, BondKind::Double);
                self.connect(&carbon, &oxygen, BondKind::Double);
            }
            Ligand::Anion(atomic_number) => {
                let id = self.add_atom(atomic_number, 0, -1, &stem);
                self.connect(center, &id, BondKind::Single);
            }
            Ligand::MethylEster(connector_element) => {
                let connector = self.add_atom(connector_element, 0, 0, &format!("{stem}x"));
                let methyl = self.add_atom(6, 3, 0, &format!("{stem}c"));
                self.connect(center, &connector, BondKind::Single);
                self.connect(&connector, &methyl, BondKind::Single);
            }
            Ligand::EthylEster(connector_element) => {
                let connector = self.add_atom(connector_element, 0, 0, &format!("{stem}x"));
                let methylene = self.add_atom(6, 2, 0, &format!("{stem}c1"));
                let methyl = self.add_atom(6, 3, 0, &format!("{stem}c2"));
                self.connect(center, &connector, BondKind::Single);
                self.connect(&connector, &methylene, BondKind::Single);
                self.connect(&methylene, &methyl, BondKind::Single);
            }
            Ligand::AcylO(alkyl_carbons) => {
                let oxygen = self.add_atom(8, 0, 0, &format!("{stem}o"));
                let carbonyl = self.add_atom(6, 0, 0, &format!("{stem}co"));
                let carbonyl_oxygen = self.add_atom(8, 0, 0, &format!("{stem}oxo"));
                self.connect(center, &oxygen, BondKind::Single);
                self.connect(&oxygen, &carbonyl, BondKind::Single);
                self.connect(&carbonyl, &carbonyl_oxygen, BondKind::Double);
                let mut previous = carbonyl;
                for carbon_index in 0..alkyl_carbons {
                    let is_last = carbon_index + 1 == alkyl_carbons;
                    let carbon = self.add_atom(
                        6,
                        if is_last { 3 } else { 2 },
                        0,
                        &format!("{stem}r{}", carbon_index + 1),
                    );
                    self.connect(&previous, &carbon, BondKind::Single);
                    previous = carbon;
                }
            }
            Ligand::Carboxyalkyl(connector_element, methylene_count) => {
                let connector = self.add_atom(connector_element, 0, 0, &format!("{stem}x"));
                self.connect(center, &connector, BondKind::Single);
                let mut previous = connector;
                for carbon_index in 0..methylene_count {
                    let methylene = self.add_atom(6, 2, 0, &format!("{stem}m{}", carbon_index + 1));
                    self.connect(&previous, &methylene, BondKind::Single);
                    previous = methylene;
                }
                let carbonyl = self.add_atom(6, 0, 0, &format!("{stem}co"));
                let carbonyl_oxygen = self.add_atom(8, 0, 0, &format!("{stem}oxo"));
                let hydroxy_oxygen = self.add_atom(8, 1, 0, &format!("{stem}oh"));
                self.connect(&previous, &carbonyl, BondKind::Single);
                self.connect(&carbonyl, &carbonyl_oxygen, BondKind::Double);
                self.connect(&carbonyl, &hydroxy_oxygen, BondKind::Single);
            }
        }
    }

    fn add_link(&mut self, left: &str, right: &str, link: Link, index: usize) {
        match link {
            Link::Direct => self.connect(left, right, BondKind::Single),
            Link::Atom(atomic_number, hydrogens) => {
                let id = self.add_atom(atomic_number, hydrogens, 0, &format!("x{index}"));
                self.connect(left, &id, BondKind::Single);
                self.connect(&id, right, BondKind::Single);
            }
            Link::Dithioperoxy => {
                let first = self.add_atom(16, 0, 0, &format!("x{index}a"));
                let second = self.add_atom(16, 0, 0, &format!("x{index}b"));
                self.connect(left, &first, BondKind::Single);
                self.connect(&first, &second, BondKind::Single);
                self.connect(&second, right, BondKind::Single);
            }
        }
    }

    pub(super) fn finish(self) -> ChemicalGraphV1 {
        ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            components: vec![ComponentV1 {
                id: "c1".into(),
                atoms: self.atoms.iter().map(|atom| atom.id.clone()).collect(),
                count: 1,
            }],
            atoms: self.atoms,
            bonds: self.bonds,
            stereo: Vec::new(),
            assumptions: Vec::new(),
        }
    }
}

fn graphs_match(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if left == right {
        return Ok(true);
    }
    if left.atoms.len() != right.atoms.len() || left.bonds.len() != right.bonds.len() {
        return Ok(false);
    }
    left.is_isomorphic_to(right).map_err(invalid)
}

fn validate_single_graph(graph: &ChemicalGraphV1) -> Result<(), NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported(
            "multiple components or stereochemistry",
            "P-67.2",
        ));
    }
    Ok(())
}

fn result(name: &str, section: &str, rule_id: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}
