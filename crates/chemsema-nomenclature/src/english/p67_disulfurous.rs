use super::alkane::{ALKANE_ROOTS, ALKANE_STEM_LIMIT, alkane_root};
use super::fundamentals::parse_basic_numerical_term;
use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6732DisulfurousParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const DIHYDROXY_DITHIOXANE: &str = "1,3-dihydroxy-1λ4,3λ4-dithioxane-1,3-dione";
const DIISOPROPOXY_DITHIOXANE: &str =
    "1,3-bis[(propan-2-yl)oxy]-1λ4,3λ4-dithioxane-1,3-dione";
const DISULFUROUS_ACID: &str = "disulfurous acid";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DithioxaneMultipleBondKind {
    Oxo,
    Imido,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct DithioxaneTerminalProfile {
    terminal_carbons: [Option<usize>; 2],
    multiple_bond_kinds: [DithioxaneMultipleBondKind; 2],
}

pub fn name_p67_3_2_disulfurous_resolution(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for (name, target, summary) in [
        (
            DISULFUROUS_ACID,
            asymmetric_disulfurous_graph(),
            "retained the inorganic name disulfurous acid for its assigned asymmetric direct S-S structure",
        ),
        (
            DIHYDROXY_DITHIOXANE,
            symmetric_dithioxane_hydroxy_graph(),
            "resolved the disulfurous-acid structural conflict by selecting the preselected substitutive dithioxane name",
        ),
        (
            DIISOPROPOXY_DITHIOXANE,
            symmetric_dithioxane_isopropoxy_graph(),
            "used the expressly required substitutive dithioxane PIN for the fully esterified propan-2-yloxy graph instead of a disulfite functional-class name",
        ),
    ] {
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(name, summary));
        }
    }
    if let Some(profile) = dithioxane_terminal_profile(graph) {
        let target = symmetric_dithioxane_terminal_graph(profile);
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(
                &dithioxane_terminal_name(profile),
                match profile.multiple_bond_kinds {
                    [DithioxaneMultipleBondKind::Oxo, DithioxaneMultipleBondKind::Oxo] => {
                        "derived the hydroxy/normal-alkoxy terminal profile from the symmetric O-bridged graph and assigned the alphabetically first prefix locant 1"
                    }
                    [DithioxaneMultipleBondKind::Imido, DithioxaneMultipleBondKind::Imido] => {
                        "derived both normal alkoxy chains from the symmetric O-bridged graph, assigned the alphabetically first prefix locant 1, and applied imido replacement at both oxo sites"
                    }
                    [DithioxaneMultipleBondKind::Oxo, DithioxaneMultipleBondKind::Imido] => {
                        "selected the oxo group as the principal characteristic group, assigned its suffix locant 1, and cited the remaining imino and normal-alkoxy prefixes alphabetically"
                    }
                    [DithioxaneMultipleBondKind::Imido, DithioxaneMultipleBondKind::Oxo] => {
                        unreachable!("mixed profiles are canonicalized with oxo at locant 1")
                    }
                },
            ));
        }
    }
    Err(unsupported(
        "not the assigned asymmetric disulfurous-acid graph or a supported symmetric dithioxane structure",
    ))
}

pub fn parse_p67_3_2_disulfurous_resolution(
    name: &str,
) -> Result<P6732DisulfurousParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.3.2 name has surrounding whitespace or is empty",
        ));
    }
    let graph = match name {
        DISULFUROUS_ACID => asymmetric_disulfurous_graph(),
        DIHYDROXY_DITHIOXANE => symmetric_dithioxane_hydroxy_graph(),
        DIISOPROPOXY_DITHIOXANE => symmetric_dithioxane_isopropoxy_graph(),
        _ => dithioxane_terminal_profile_from_name(name)
            .map(symmetric_dithioxane_terminal_graph)
            .ok_or_else(|| unsupported("not a supported P-67.3.2 source name"))?,
    };
    let named = name_p67_3_2_disulfurous_resolution(&graph)?;
    Ok(P6732DisulfurousParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn asymmetric_disulfurous_graph() -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let s1 = builder.add_atom(16, 0, 0, "s1");
    let s2 = builder.add_atom(16, 0, 0, "s2");
    builder.connect(&s1, &s2, BondKind::Single);
    for (index, sulfur) in [&s1, &s2].into_iter().enumerate() {
        let hydroxy = builder.add_atom(8, 1, 0, &format!("oh{index}"));
        builder.connect(sulfur, &hydroxy, BondKind::Single);
        for oxo_index in 0..=index {
            let oxo = builder.add_atom(8, 0, 0, &format!("oxo{index}_{oxo_index}"));
            builder.connect(sulfur, &oxo, BondKind::Double);
        }
    }
    builder.finish()
}

fn symmetric_dithioxane_hydroxy_graph() -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let s1 = builder.add_atom(16, 0, 0, "s1");
    let bridge = builder.add_atom(8, 0, 0, "o2");
    let s3 = builder.add_atom(16, 0, 0, "s3");
    builder.connect(&s1, &bridge, BondKind::Single);
    builder.connect(&bridge, &s3, BondKind::Single);
    for (index, sulfur) in [&s1, &s3].into_iter().enumerate() {
        let terminal = builder.add_atom(8, 1, 0, &format!("o{index}"));
        builder.connect(sulfur, &terminal, BondKind::Single);
        let multiple = builder.add_atom(8, 0, 0, &format!("x{index}"));
        builder.connect(sulfur, &multiple, BondKind::Double);
    }
    builder.finish()
}

fn symmetric_dithioxane_isopropoxy_graph() -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let s1 = builder.add_atom(16, 0, 0, "s1");
    let bridge = builder.add_atom(8, 0, 0, "o2");
    let s3 = builder.add_atom(16, 0, 0, "s3");
    builder.connect(&s1, &bridge, BondKind::Single);
    builder.connect(&bridge, &s3, BondKind::Single);
    for (index, sulfur) in [&s1, &s3].into_iter().enumerate() {
        let terminal = builder.add_atom(8, 0, 0, &format!("o{index}"));
        builder.connect(sulfur, &terminal, BondKind::Single);
        let central_carbon = builder.add_atom(6, 1, 0, &format!("c{index}_2"));
        builder.connect(&terminal, &central_carbon, BondKind::Single);
        for methyl_index in [1, 3] {
            let methyl = builder.add_atom(6, 3, 0, &format!("c{index}_{methyl_index}"));
            builder.connect(&central_carbon, &methyl, BondKind::Single);
        }
        let oxo = builder.add_atom(8, 0, 0, &format!("x{index}"));
        builder.connect(sulfur, &oxo, BondKind::Double);
    }
    builder.finish()
}

fn symmetric_dithioxane_terminal_graph(profile: DithioxaneTerminalProfile) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let s1 = builder.add_atom(16, 0, 0, "s1");
    let bridge = builder.add_atom(8, 0, 0, "o2");
    let s3 = builder.add_atom(16, 0, 0, "s3");
    builder.connect(&s1, &bridge, BondKind::Single);
    builder.connect(&bridge, &s3, BondKind::Single);
    for (index, ((sulfur, carbons), multiple_bond_kind)) in [&s1, &s3]
        .into_iter()
        .zip(profile.terminal_carbons)
        .zip(profile.multiple_bond_kinds)
        .enumerate()
    {
        let terminal = builder.add_atom(
            8,
            usize::from(carbons.is_none()) as u8,
            0,
            &format!("o{index}"),
        );
        builder.connect(sulfur, &terminal, BondKind::Single);
        let mut previous = terminal;
        let carbon_count = carbons.unwrap_or_default();
        for carbon_index in 0..carbon_count {
            let carbon = builder.add_atom(
                6,
                if carbon_index + 1 == carbon_count {
                    3
                } else {
                    2
                },
                0,
                &format!("c{index}_{}", carbon_index + 1),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
        let (atomic_number, hydrogens) = match multiple_bond_kind {
            DithioxaneMultipleBondKind::Oxo => (8, 0),
            DithioxaneMultipleBondKind::Imido => (7, 1),
        };
        let multiple = builder.add_atom(atomic_number, hydrogens, 0, &format!("x{index}"));
        builder.connect(sulfur, &multiple, BondKind::Double);
    }
    builder.finish()
}

fn dithioxane_terminal_profile(graph: &ChemicalGraphV1) -> Option<DithioxaneTerminalProfile> {
    let sulfurs = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 16)
        .collect::<Vec<_>>();
    if sulfurs.len() != 2 {
        return None;
    }
    let bridge = graph.atoms.iter().find(|atom| {
        atom.atomic_number == 8
            && atom.implicit_hydrogens == 0
            && sulfurs.iter().all(|sulfur| {
                graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&atom.id)
                        && bond.atoms.contains(&sulfur.id)
                })
            })
    })?;
    let mut sites = Vec::new();
    for sulfur in sulfurs {
        let neighbors = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if !bond.atoms.contains(&sulfur.id) {
                    return None;
                }
                let other = if bond.atoms[0] == sulfur.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                let atom = graph.atoms.iter().find(|atom| atom.id == *other)?;
                Some((bond.kind, atom))
            })
            .collect::<Vec<_>>();
        let multiple = neighbors
            .iter()
            .find_map(|(kind, atom)| (*kind == BondKind::Double).then_some(*atom))?;
        let this_kind = match (multiple.atomic_number, multiple.implicit_hydrogens) {
            (8, 0) => DithioxaneMultipleBondKind::Oxo,
            (7, 1) => DithioxaneMultipleBondKind::Imido,
            _ => return None,
        };
        let terminal = neighbors.iter().find_map(|(kind, atom)| {
            (*kind == BondKind::Single
                && atom.id != bridge.id
                && atom.atomic_number == 8
                && atom.implicit_hydrogens <= 1)
                .then_some(*atom)
        })?;
        let first_carbon = graph.bonds.iter().find_map(|bond| {
            if bond.kind != BondKind::Single || !bond.atoms.contains(&terminal.id) {
                return None;
            }
            let other = if bond.atoms[0] == terminal.id {
                &bond.atoms[1]
            } else {
                &bond.atoms[0]
            };
            graph
                .atoms
                .iter()
                .find(|atom| atom.id == *other && atom.atomic_number == 6)
        });
        let terminal_carbons = match (terminal.implicit_hydrogens, first_carbon) {
            (1, None) => None,
            (0, Some(first_carbon)) => {
                Some(normal_chain_length(graph, &first_carbon.id, &terminal.id)?)
            }
            _ => return None,
        };
        sites.push((terminal_carbons, this_kind));
    }
    let profile = canonicalize_dithioxane_terminal_profile(DithioxaneTerminalProfile {
        terminal_carbons: [sites[0].0, sites[1].0],
        multiple_bond_kinds: [sites[0].1, sites[1].1],
    });
    if profile
        .multiple_bond_kinds
        .contains(&DithioxaneMultipleBondKind::Imido)
        && profile.terminal_carbons.iter().any(Option::is_none)
    {
        return None;
    }
    Some(profile)
}

fn normal_chain_length(graph: &ChemicalGraphV1, first: &str, attachment: &str) -> Option<usize> {
    let mut previous = attachment.to_string();
    let mut current = first.to_string();
    let mut count = 0;
    loop {
        count += 1;
        if count > ALKANE_STEM_LIMIT {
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
                if bond.kind != BondKind::Single || !bond.atoms.contains(&current) {
                    return None;
                }
                let other = if bond.atoms[0] == current {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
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

fn normal_alkoxy_name(carbons: usize) -> String {
    let root = alkane_root(carbons).expect("validated normal alkoxy carbon count");
    if carbons <= 4 {
        format!("{root}oxy")
    } else {
        format!("{root}yloxy")
    }
}

fn parse_normal_alkoxy_name(name: &str) -> Option<usize> {
    if let Some(carbons) = (1..ALKANE_ROOTS.len()).find(|&carbons| {
        normal_alkoxy_name(carbons) == name
    }) {
        return Some(carbons);
    }
    let root = name.strip_suffix("yloxy")?;
    let carbons = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    ((21..=ALKANE_STEM_LIMIT).contains(&carbons)
        && alkane_root(carbons).as_deref() == Some(root))
    .then_some(carbons)
}

fn canonicalize_dithioxane_terminal_profile(
    mut profile: DithioxaneTerminalProfile,
) -> DithioxaneTerminalProfile {
    let reverse = match profile.multiple_bond_kinds {
        [DithioxaneMultipleBondKind::Imido, DithioxaneMultipleBondKind::Oxo] => true,
        [first, second] if first == second => {
            let terminal_name = |carbons: Option<usize>| {
                carbons
                    .map(normal_alkoxy_name)
                    .unwrap_or_else(|| "hydroxy".into())
            };
            terminal_name(profile.terminal_carbons[0])
                > terminal_name(profile.terminal_carbons[1])
        }
        _ => false,
    };
    if reverse {
        profile.terminal_carbons.swap(0, 1);
        profile.multiple_bond_kinds.swap(0, 1);
    }
    profile
}

fn dithioxane_terminal_name(profile: DithioxaneTerminalProfile) -> String {
    let profile = canonicalize_dithioxane_terminal_profile(profile);
    let terminal_prefixes = profile.terminal_carbons.map(|carbons| {
        carbons
            .map(normal_alkoxy_name)
            .unwrap_or_else(|| "hydroxy".into())
    });
    let [first, second] = terminal_prefixes;
    let mut prefixes = if first == second {
        vec![(first.clone(), format!("1,3-di{first}"))]
    } else {
        vec![
            (first.clone(), format!("1-{first}")),
            (second.clone(), format!("3-{second}")),
        ]
    };
    if profile.multiple_bond_kinds
        == [
            DithioxaneMultipleBondKind::Oxo,
            DithioxaneMultipleBondKind::Imido,
        ]
    {
        prefixes.push(("imino".into(), "3-imino".into()));
    }
    prefixes.sort_unstable_by(|left, right| left.0.cmp(&right.0));
    let prefixes = prefixes
        .into_iter()
        .map(|(_, cited)| cited)
        .collect::<Vec<_>>()
        .join("-");
    let suffix = match profile.multiple_bond_kinds {
        [DithioxaneMultipleBondKind::Oxo, DithioxaneMultipleBondKind::Oxo] => {
            "dithioxane-1,3-dione"
        }
        [DithioxaneMultipleBondKind::Imido, DithioxaneMultipleBondKind::Imido] => {
            "dithioxane-1,3-diimine"
        }
        [DithioxaneMultipleBondKind::Oxo, DithioxaneMultipleBondKind::Imido] => {
            // P-59.1.9/P-64.7.1 make =O the suffix group; P-59.1.10 gives it
            // locant 1. P-43.1 and P-68.4.3.4 then cite =NH as imino, and the
            // terminal parent-hydride e is elided before the vowel-initial suffix.
            "dithioxan-1-one"
        }
        [DithioxaneMultipleBondKind::Imido, DithioxaneMultipleBondKind::Oxo] => {
            unreachable!("mixed profiles are canonicalized with oxo at locant 1")
        }
    };
    format!("{prefixes}-1λ4,3λ4-{suffix}")
}

fn dithioxane_terminal_profile_from_name(name: &str) -> Option<DithioxaneTerminalProfile> {
    let (head, multiple_bond_kinds) = if let Some(head) =
        name.strip_suffix("-1λ4,3λ4-dithioxane-1,3-dione")
    {
        (head.to_string(), [DithioxaneMultipleBondKind::Oxo; 2])
    } else if let Some(head) = name.strip_suffix("-1λ4,3λ4-dithioxane-1,3-diimine") {
        (
            head.to_string(),
            [DithioxaneMultipleBondKind::Imido; 2],
        )
    } else {
        let head = name.strip_suffix("-1λ4,3λ4-dithioxan-1-one")?;
        let without_imino = if let Some(rest) = head.strip_prefix("3-imino-") {
            rest.to_string()
        } else if let Some(rest) = head.strip_suffix("-3-imino") {
            rest.to_string()
        } else {
            let (before, after) = head.split_once("-3-imino-")?;
            format!("{before}-{after}")
        };
        (
            without_imino,
            [
                DithioxaneMultipleBondKind::Oxo,
                DithioxaneMultipleBondKind::Imido,
            ],
        )
    };
    let terminal_carbons = if let Some(prefix) = head.strip_prefix("1,3-di") {
        let carbons = parse_normal_alkoxy_name(prefix)?;
        [Some(carbons), Some(carbons)]
    } else {
        let parse_terminal = |prefix: &str| -> Option<Option<usize>> {
            if prefix == "hydroxy" {
                Some(None)
            } else {
                parse_normal_alkoxy_name(prefix).map(Some)
            }
        };
        let parts = head.split('-').collect::<Vec<_>>();
        if parts.len() != 4 {
            return None;
        }
        let mut parsed = [None, None];
        let mut assigned = [false, false];
        for pair in parts.chunks_exact(2) {
            let index = match pair[0] {
                "1" => 0,
                "3" => 1,
                _ => return None,
            };
            if assigned[index] {
                return None;
            }
            parsed[index] = parse_terminal(pair[1])?;
            assigned[index] = true;
        }
        if !assigned.into_iter().all(|value| value) {
            return None;
        }
        if parsed.iter().all(Option::is_none) {
            return None;
        }
        parsed
    };
    let profile = DithioxaneTerminalProfile {
        terminal_carbons,
        multiple_bond_kinds,
    };
    if profile
        .multiple_bond_kinds
        .contains(&DithioxaneMultipleBondKind::Imido)
        && profile.terminal_carbons.iter().any(Option::is_none)
    {
        return None;
    }
    (dithioxane_terminal_name(profile) == name).then_some(profile)
}

fn result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-67.3.2".into(),
            source_section: "P-67.3.2".into(),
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

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-67.3.2 disulfurous-acid structural conflict".into(),
    }
}
