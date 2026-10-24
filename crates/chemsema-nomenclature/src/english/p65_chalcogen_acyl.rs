//! P-65.3.2.2-.3 chalcogen-acid-derived acyl groups.

use super::p65_acyl_classes::{AcylLeavingClass, TABLE_6_3_CLASSES};
use super::alkane::{ALKANE_ROOTS, ALKANE_STEM_LIMIT, alkane_root};
use super::fundamentals::parse_basic_numerical_term;
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6532ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DoubleLigand {
    Oxo,
    Thioxo,
    Selenoxo,
    Telluroxo,
    Imido,
    Hydrazono,
}

const P65323_REPLACEMENT_LIGANDS: &[DoubleLigand] = &[
    DoubleLigand::Thioxo,
    DoubleLigand::Selenoxo,
    DoubleLigand::Telluroxo,
    DoubleLigand::Imido,
    DoubleLigand::Hydrazono,
];

#[derive(Debug, Clone, Copy)]
struct AcylPattern {
    preferred: &'static str,
    general: Option<&'static str>,
    parent: Option<&'static str>,
    center: u8,
    doubles: &'static [DoubleLigand],
    free_valences: usize,
    section: &'static str,
}

const PATTERNS: &[AcylPattern] = &[
    // P-65.3.2.2.2, PDF pp. 604-605: direct acid-ending replacement is
    // preferred; concatenation with phenyl/alkyl is a general alternative.
    pattern(
        "benzenesulfonyl",
        Some("phenylsulfonyl"),
        Some("benzene"),
        16,
        &[DoubleLigand::Oxo, DoubleLigand::Oxo],
        1,
        "P-65.3.2.2.1/P-65.3.2.2.2",
    ),
    pattern(
        "methaneseleninyl",
        Some("methylseleninyl"),
        Some("methane"),
        34,
        &[DoubleLigand::Oxo],
        1,
        "P-65.3.2.2.1/P-65.3.2.2.2",
    ),
    pattern(
        "ethanesulfonothioyl",
        Some("ethylsulfonothioyl"),
        Some("ethane"),
        16,
        &[DoubleLigand::Oxo, DoubleLigand::Thioxo],
        1,
        "P-65.3.2.2.1/P-65.3.2.2.2",
    ),
    pattern(
        "benzenesulfinoselenoyl",
        Some("phenylsulfinoselenoyl"),
        Some("benzene"),
        16,
        &[DoubleLigand::Selenoxo],
        1,
        "P-65.3.2.2.1/P-65.3.2.2.2",
    ),
    pattern(
        "ethanesulfinimidoyl",
        Some("ethylsulfinimidoyl"),
        Some("ethane"),
        16,
        &[DoubleLigand::Imido],
        1,
        "P-65.3.2.2.1/P-65.3.2.2.2",
    ),
    // P-65.3.2.3, PDF p. 605: divalent mononuclear acyl groups obtained
    // from inorganic acids by removing all hydroxy groups.
    pattern(
        "sulfonyl",
        Some("sulfuryl"),
        None,
        16,
        &[DoubleLigand::Oxo, DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "sulfinyl",
        Some("thionyl"),
        None,
        16,
        &[DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "selenonyl",
        None,
        None,
        34,
        &[DoubleLigand::Oxo, DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "seleninyl",
        None,
        None,
        34,
        &[DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "telluronyl",
        None,
        None,
        52,
        &[DoubleLigand::Oxo, DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "tellurinyl",
        None,
        None,
        52,
        &[DoubleLigand::Oxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "sulfonothioyl",
        None,
        None,
        16,
        &[DoubleLigand::Oxo, DoubleLigand::Thioxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "sulfonodithioyl",
        None,
        None,
        16,
        &[DoubleLigand::Thioxo, DoubleLigand::Thioxo],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "sulfinimidoyl",
        None,
        None,
        16,
        &[DoubleLigand::Imido],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "selenonohydrazonoyl",
        None,
        None,
        34,
        &[DoubleLigand::Oxo, DoubleLigand::Hydrazono],
        2,
        "P-65.3.2.3",
    ),
    pattern(
        "selenonimidothioyl",
        None,
        None,
        34,
        &[DoubleLigand::Thioxo, DoubleLigand::Imido],
        2,
        "P-65.3.2.3",
    ),
];

#[derive(Debug, Clone, Copy)]
enum ConcatenatedKind {
    MethoxySulfonyl,
    ChloroSulfinyl,
    Sulfamoyl,
    HydroSulfinyl,
    AcetyloxySulfonyl,
    MethoxySulfinimidoyl,
    Sulfooxy,
    HydroSelenonyl,
    SulfonylBisSulfanediyl,
    SulfinoBisOxy,
}

#[derive(Debug, Clone, Copy)]
struct ConcatenatedPattern {
    preferred: &'static str,
    general: Option<&'static str>,
    kind: ConcatenatedKind,
}

// P-65.3.2.3, PDF pp. 605-606: characteristic-group prefixes or hydro
// are attached to divalent mononuclear acyl groups by concatenation.
const CONCATENATED_PATTERNS: &[ConcatenatedPattern] = &[
    concatenated("methoxysulfonyl", None, ConcatenatedKind::MethoxySulfonyl),
    concatenated("chlorosulfinyl", None, ConcatenatedKind::ChloroSulfinyl),
    concatenated(
        "sulfamoyl",
        Some("aminosulfonyl"),
        ConcatenatedKind::Sulfamoyl,
    ),
    concatenated("hydrosulfinyl", None, ConcatenatedKind::HydroSulfinyl),
    concatenated(
        "(acetyloxy)sulfonyl",
        Some("acetoxysulfonyl"),
        ConcatenatedKind::AcetyloxySulfonyl,
    ),
    concatenated(
        "S-methoxysulfinimidoyl",
        None,
        ConcatenatedKind::MethoxySulfinimidoyl,
    ),
    concatenated("sulfooxy", None, ConcatenatedKind::Sulfooxy),
    concatenated("hydroselenonyl", None, ConcatenatedKind::HydroSelenonyl),
    concatenated(
        "sulfonylbis(sulfanediyl)",
        None,
        ConcatenatedKind::SulfonylBisSulfanediyl,
    ),
    concatenated("sulfinobis(oxy)", None, ConcatenatedKind::SulfinoBisOxy),
];

const fn concatenated(
    preferred: &'static str,
    general: Option<&'static str>,
    kind: ConcatenatedKind,
) -> ConcatenatedPattern {
    ConcatenatedPattern {
        preferred,
        general,
        kind,
    }
}

const fn pattern(
    preferred: &'static str,
    general: Option<&'static str>,
    parent: Option<&'static str>,
    center: u8,
    doubles: &'static [DoubleLigand],
    free_valences: usize,
    section: &'static str,
) -> AcylPattern {
    AcylPattern {
        preferred,
        general,
        parent,
        center,
        doubles,
        free_valences,
        section,
    }
}

pub(crate) fn name_p65_3_2_acyl_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_3_2_acyl_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if kind == NameKind::Preferred
        && let Some(name) = name_generated_divalent_acyl(graph)?
    {
        let mut decisions = vec![RuleDecision {
            rule_id: "en.iupac2013.p65.3.2.3.divalent-acyl".into(),
            source_section: "P-65.3.2.3".into(),
            summary: "removed all hydroxy groups from the S, Se, or Te oxoacid and, when present, applied one homogeneous functional-replacement infix profile while retaining two centre free valences".into(),
        }];
        decisions.push(p67_1_4_4_1_decision());
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    for pattern in PATTERNS {
        let selected = match kind {
            NameKind::Preferred => Some(pattern.preferred),
            NameKind::Systematic => pattern.general,
            NameKind::Retained => None,
        };
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&pattern_graph(*pattern)?)
            .map_err(invalid)?
        {
            let mut decisions = vec![RuleDecision {
                rule_id: if pattern.parent.is_some() {
                    "en.iupac2013.p65.3.2.2.acyl-ending-change"
                } else {
                    "en.iupac2013.p65.3.2.3.divalent-acyl"
                }
                .into(),
                source_section: pattern.section.into(),
                summary: if pattern.parent.is_some() {
                    "removed the acid hydroxy group, retained a typed free valence on the chalcogen, and selected direct acid-ending replacement over general concatenation"
                } else {
                    "removed all hydroxy groups from the mononuclear inorganic acid and retained two typed free valences on the chalcogen centre"
                }
                .into(),
            }];
            if is_p67_1_4_4_1_prefix(name) {
                decisions.push(p67_1_4_4_1_decision());
            }
            return Ok(NamingResult {
                name: name.into(),
                language: NamingLanguage::English,
                kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported("graph is not a supported P-65.3.2 acyl group"))
}

pub(crate) fn parse_p65_3_2_acyl(
    name: &str,
    kind: NameKind,
) -> Result<P6532ParseResult, NamingFailure> {
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_divalent_acyl(name)?
    {
        let named = name_p65_3_2_acyl_preferred(&graph)?;
        return Ok(P6532ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    let pattern = PATTERNS
        .iter()
        .copied()
        .find(|pattern| match kind {
            NameKind::Preferred => pattern.preferred == name,
            NameKind::Systematic => pattern.general == Some(name),
            NameKind::Retained => false,
        })
        .ok_or_else(|| unsupported("name is not a P-65.3.2 acyl group of the requested kind"))?;
    let graph = pattern_graph(pattern)?;
    let named = match kind {
        NameKind::Preferred => name_p65_3_2_acyl_preferred(&graph)?,
        NameKind::Systematic => name_p65_3_2_acyl_systematic(&graph)?,
        NameKind::Retained => unreachable!(),
    };
    Ok(P6532ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

// P-65.3.2.3, PDF pp. 605-606, as invoked by P-67.1.4.4.1: generate
// mononuclear divalent acyl bases, including homogeneous and unlike functional-
// replacement infix profiles.
fn generated_divalent_profiles() -> Vec<(u8, Vec<DoubleLigand>, String)> {
    let mut profiles = Vec::new();
    for center in [16, 34, 52] {
        profiles.push((
            center,
            vec![DoubleLigand::Oxo],
            generated_divalent_name(center, &[DoubleLigand::Oxo]),
        ));
        profiles.push((
            center,
            vec![DoubleLigand::Oxo, DoubleLigand::Oxo],
            generated_divalent_name(center, &[DoubleLigand::Oxo, DoubleLigand::Oxo]),
        ));
        for replacement in P65323_REPLACEMENT_LIGANDS {
            profiles.push((
                center,
                vec![*replacement],
                generated_divalent_name(center, &[*replacement]),
            ));
            profiles.push((
                center,
                vec![DoubleLigand::Oxo, *replacement],
                generated_divalent_name(center, &[DoubleLigand::Oxo, *replacement]),
            ));
            profiles.push((
                center,
                vec![*replacement, *replacement],
                generated_divalent_name(center, &[*replacement, *replacement]),
            ));
        }
        for (left_index, left) in P65323_REPLACEMENT_LIGANDS.iter().enumerate() {
            for right in P65323_REPLACEMENT_LIGANDS.iter().skip(left_index + 1) {
                profiles.push((
                    center,
                    vec![*left, *right],
                    generated_divalent_name(center, &[*left, *right]),
                ));
            }
        }
    }
    profiles
}

fn generated_divalent_name(center: u8, ligands: &[DoubleLigand]) -> String {
    let stem = match (center, ligands.len()) {
        (16, 1) => "sulfin",
        (16, 2) => "sulfon",
        (34, 1) => "selenin",
        (34, 2) => "selenon",
        (52, 1) => "tellurin",
        (52, 2) => "telluron",
        _ => unreachable!("generated P-65.3.2.3 profile"),
    };
    let mut replacements = ligands
        .iter()
        .copied()
        .filter(|ligand| *ligand != DoubleLigand::Oxo)
        .collect::<Vec<_>>();
    if replacements.is_empty() {
        return format!("{stem}yl");
    }
    let infix_word = |ligand| match ligand {
        DoubleLigand::Thioxo => "thio",
        DoubleLigand::Selenoxo => "seleno",
        DoubleLigand::Telluroxo => "telluro",
        DoubleLigand::Imido => "imido",
        DoubleLigand::Hydrazono => "hydrazono",
        DoubleLigand::Oxo => unreachable!("replacement profile excludes oxo"),
    };
    replacements.sort_by_key(|ligand| infix_word(*ligand));
    let mut terms = Vec::new();
    for replacement in replacements {
        let word = infix_word(replacement);
        if terms.last().is_some_and(|(previous, _)| *previous == word) {
            terms.last_mut().expect("nonempty terms").1 += 1;
        } else {
            terms.push((word, 1usize));
        }
    }
    let mut rendered = stem.to_string();
    for (index, (word, count)) in terms.into_iter().enumerate() {
        let term = if count == 2 {
            format!("di{word}")
        } else {
            word.into()
        };
        if index == 0 && !(count == 1 && word == "imido") {
            rendered.push('o');
        }
        // P-65.3.1 prints `...hydrazonimidothioic`: the final `o` of
        // hydrazono is elided before the following imido infix.
        if rendered.ends_with('o') && term.starts_with('i') {
            rendered.pop();
        }
        rendered.push_str(&term);
    }
    rendered.push_str("yl");
    rendered
}

fn generated_divalent_graph(
    center: u8,
    ligands: &[DoubleLigand],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = empty_graph();
    let center_index = chalcogen_center(&mut graph, center, ligands);
    set_free_valences(&mut graph, &[(center_index, 2)])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generated_divalent_acyl(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    let topology = graph.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 2
        || topology
            .sites
            .iter()
            .any(|site| site.order != FreeValenceOrderV1::Single)
        || topology.sites[0].atom != topology.sites[1].atom
    {
        return Ok(None);
    }
    let center_id = &topology.sites[0].atom;
    let Some(center) = graph.atoms.iter().find(|atom| atom.id == *center_id) else {
        return Ok(None);
    };
    if !matches!(center.atomic_number, 16 | 34 | 52)
        || center.implicit_hydrogens != 0
        || center.formal_charge != 0
        || center.radical != RadicalState::None
    {
        return Ok(None);
    }
    let center_bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(center_id))
        .collect::<Vec<_>>();
    if !(1..=2).contains(&center_bonds.len())
        || center_bonds.iter().any(|bond| bond.kind != BondKind::Double)
    {
        return Ok(None);
    }
    let mut ligands = Vec::new();
    let mut expected_bonds = center_bonds.len();
    let mut expected_atoms = 1 + center_bonds.len();
    for bond in center_bonds {
        let ligand_id = bond
            .atoms
            .iter()
            .find(|atom_id| *atom_id != center_id)
            .expect("two-atom bond");
        let ligand = graph
            .atoms
            .iter()
            .find(|atom| atom.id == *ligand_id)
            .expect("validated bond atom");
        if ligand.formal_charge != 0 || ligand.radical != RadicalState::None {
            return Ok(None);
        }
        let ligand_bonds = graph
            .bonds
            .iter()
            .filter(|candidate| candidate.atoms.contains(ligand_id))
            .collect::<Vec<_>>();
        let kind = match (ligand.atomic_number, ligand.implicit_hydrogens) {
            (8, 0) if ligand_bonds.len() == 1 => DoubleLigand::Oxo,
            (16, 0) if ligand_bonds.len() == 1 => DoubleLigand::Thioxo,
            (34, 0) if ligand_bonds.len() == 1 => DoubleLigand::Selenoxo,
            (52, 0) if ligand_bonds.len() == 1 => DoubleLigand::Telluroxo,
            (7, 1) if ligand_bonds.len() == 1 => DoubleLigand::Imido,
            (7, 0) if ligand_bonds.len() == 2 => {
                let Some(terminal_bond) = ligand_bonds
                    .iter()
                    .find(|candidate| !candidate.atoms.contains(center_id))
                else {
                    return Ok(None);
                };
                let terminal_id = terminal_bond
                    .atoms
                    .iter()
                    .find(|atom_id| *atom_id != ligand_id)
                    .expect("two-atom bond");
                let Some(terminal) = graph.atoms.iter().find(|atom| atom.id == *terminal_id) else {
                    return Ok(None);
                };
                let terminal_degree = graph
                    .bonds
                    .iter()
                    .filter(|candidate| candidate.atoms.contains(terminal_id))
                    .count();
                if terminal_bond.kind != BondKind::Single
                    || terminal.atomic_number != 7
                    || terminal.implicit_hydrogens != 2
                    || terminal.formal_charge != 0
                    || terminal.radical != RadicalState::None
                    || terminal_degree != 1
                {
                    return Ok(None);
                }
                expected_atoms += 1;
                expected_bonds += 1;
                DoubleLigand::Hydrazono
            }
            _ => return Ok(None),
        };
        ligands.push(kind);
    }
    if graph.atoms.len() != expected_atoms || graph.bonds.len() != expected_bonds {
        return Ok(None);
    }
    Ok(Some(generated_divalent_name(center.atomic_number, &ligands)))
}

fn parse_generated_divalent_acyl(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((center, ligands, _)) = generated_divalent_profiles()
        .into_iter()
        .find(|(_, _, canonical)| canonical == name)
    else {
        return Ok(None);
    };
    Ok(Some(generated_divalent_graph(center, &ligands)?))
}

pub(crate) fn name_p65_3_2_concatenated_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_concatenated_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_3_2_concatenated_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_concatenated_with_kind(graph, NameKind::Systematic)
}

fn name_concatenated_with_kind(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if kind == NameKind::Preferred
        && let Some(name) = name_generated_class_or_hydro_acyl(graph)?
    {
        return Ok(NamingResult {
            name,
            language: NamingLanguage::English,
            kind,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                RuleDecision {
                    rule_id: "en.iupac2013.p65.3.2.3.concatenated-acyl-prefix".into(),
                    source_section: "P-65.3.2.3".into(),
                    summary: "attached a Table 6.3 halo/pseudohalo, hydro, amino or normal N-alkylamino, normal alkoxy, normal acyloxy, or normal alkylchalcogenyl prefix to a generated divalent S, Se, or Te acyl base and retained its other centre free valence".into(),
                },
                p67_1_4_4_1_decision(),
            ],
            warnings: Vec::new(),
        });
    }
    for pattern in CONCATENATED_PATTERNS {
        let selected = match kind {
            NameKind::Preferred => Some(pattern.preferred),
            NameKind::Systematic => pattern.general,
            NameKind::Retained => None,
        };
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&concatenated_graph(pattern.kind)?)
            .map_err(invalid)?
        {
            let mut decisions = vec![RuleDecision {
                rule_id: "en.iupac2013.p65.3.2.3.concatenated-acyl-prefix".into(),
                source_section: "P-65.3.2.3".into(),
                summary: "attached a characteristic-group prefix or hydro to the divalent mononuclear acyl group while preserving the actual terminal free-valence atom(s)".into(),
            }];
            if is_p67_1_4_4_1_prefix(name) {
                decisions.push(p67_1_4_4_1_decision());
            }
            return Ok(NamingResult {
                name: name.into(),
                language: NamingLanguage::English,
                kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a displayed P-65.3.2.3 concatenated prefix",
    ))
}

fn is_p67_1_4_4_1_prefix(name: &str) -> bool {
    matches!(
        name,
        "sulfonyl"
            | "sulfonothioyl"
            | "sulfonodithioyl"
            | "sulfonimidoyl"
            | "sulfonodiimidoyl"
            | "sulfonohydrazonoyl"
            | "sulfonodihydrazonoyl"
            | "chlorosulfonyl"
            | "cyanosulfonyl"
            | "isothiocyanatosulfonyl"
            | "isothiocyanatosulfonothioyl"
            | "methoxysulfonyl"
            | "chlorosulfinyl"
    )
}

fn p67_1_4_4_1_decision() -> RuleDecision {
    RuleDecision {
        rule_id: "en.iupac2013.p-67.1.4.4.1".into(),
        source_section: "P-67.1.4.4.1".into(),
        summary: "used the chalcogen-oxoacid acyl prefix selected by P-67.1.4.4.1 while retaining the P-65 construction mechanics".into(),
    }
}

pub(crate) fn parse_p65_3_2_concatenated(
    name: &str,
    kind: NameKind,
) -> Result<P6532ParseResult, NamingFailure> {
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_class_or_hydro_acyl(name)?
    {
        let named = name_p65_3_2_concatenated_preferred(&graph)?;
        return Ok(P6532ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    let pattern = CONCATENATED_PATTERNS
        .iter()
        .copied()
        .find(|pattern| match kind {
            NameKind::Preferred => pattern.preferred == name,
            NameKind::Systematic => pattern.general == Some(name),
            NameKind::Retained => false,
        })
        .ok_or_else(|| {
            unsupported("name is not a P-65.3.2.3 concatenated prefix of the requested kind")
        })?;
    let graph = concatenated_graph(pattern.kind)?;
    let named = match kind {
        NameKind::Preferred => name_p65_3_2_concatenated_preferred(&graph)?,
        NameKind::Systematic => name_p65_3_2_concatenated_systematic(&graph)?,
        NameKind::Retained => unreachable!(),
    };
    Ok(P6532ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

#[derive(Clone, Copy)]
enum GeneratedSingleAttachment {
    Hydro,
    Class(AcylLeavingClass),
    Amino,
    NormalAlkoxy(usize),
    NormalAcyloxy(usize),
    NormalAlkylchalcogenyl(usize, u8),
    NormalAlkylamino(usize, Option<usize>),
    Phenylamino,
    NormalAlkylPhenylamino(usize),
    Diphenylamino,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ElementLocantDisposition {
    None,
    Amino,
    Alkoxy,
    SubstitutedAmino,
    Phenylamino,
    Unsupported,
}

fn center_element_locant(atomic_number: u8) -> &'static str {
    match atomic_number {
        16 => "S",
        34 => "Se",
        52 => "Te",
        _ => unreachable!("P-65.3.2.3 chalcogen center"),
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

fn normal_acyloxy_name(carbons: usize) -> String {
    match carbons {
        1 => "formyloxy".into(),
        2 => "acetyloxy".into(),
        _ => format!(
            "{}anoyloxy",
            alkane_root(carbons).expect("validated normal acyloxy carbon count")
        ),
    }
}

fn normal_alkylchalcogenyl_name(carbons: usize, chalcogen: u8) -> String {
    let suffix = match chalcogen {
        16 => "sulfanyl",
        34 => "selanyl",
        52 => "tellanyl",
        _ => unreachable!("P-63.2.5 chalcogen"),
    };
    format!(
        "{}yl{suffix}",
        alkane_root(carbons).expect("validated normal alkylchalcogenyl carbon count")
    )
}

fn normal_alkyl_name(carbons: usize) -> String {
    format!(
        "{}yl",
        alkane_root(carbons).expect("validated normal alkyl carbon count")
    )
}

fn parse_normal_alkyl_name(name: &str) -> Option<usize> {
    let root = name.strip_suffix("yl")?;
    if let Some(carbons) = ALKANE_ROOTS.iter().position(|candidate| *candidate == root) {
        return (carbons > 0).then_some(carbons);
    }
    let carbons = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    ((21..=ALKANE_STEM_LIMIT).contains(&carbons)
        && alkane_root(carbons).as_deref() == Some(root))
    .then_some(carbons)
}

fn substituted_amino_word(first: usize, second: Option<usize>) -> String {
    let first = normal_alkyl_name(first);
    let Some(second) = second.map(normal_alkyl_name) else {
        return format!("{first}amino");
    };
    if first == second {
        format!("di{first}amino")
    } else if first < second {
        format!("{first}({second})amino")
    } else {
        format!("{second}({first})amino")
    }
}

fn parse_substituted_amino_word(word: &str) -> Option<(usize, Option<usize>)> {
    let body = word.strip_suffix("amino")?;
    if let Some(group) = body.strip_prefix("di")
        && let Some(carbons) = parse_normal_alkyl_name(group)
    {
        return Some((carbons, Some(carbons)));
    }
    if let Some((first, second)) = body.split_once('(') {
        let second = second.strip_suffix(')')?;
        let first_carbons = parse_normal_alkyl_name(first)?;
        let second_carbons = parse_normal_alkyl_name(second)?;
        return (first < second).then_some((first_carbons, Some(second_carbons)));
    }
    parse_normal_alkyl_name(body).map(|carbons| (carbons, None))
}

fn normal_alkyl_phenylamino_word(carbons: usize) -> String {
    let alkyl = normal_alkyl_name(carbons);
    if alkyl.as_str() < "phenyl" {
        format!("{alkyl}(phenyl)amino")
    } else {
        format!("phenyl({alkyl})amino")
    }
}

fn parse_normal_alkyl_phenylamino_word(word: &str) -> Option<usize> {
    let body = word.strip_suffix("amino")?;
    let (first, second) = body.split_once('(')?;
    let second = second.strip_suffix(')')?;
    if first >= second {
        return None;
    }
    if first == "phenyl" {
        parse_normal_alkyl_name(second)
    } else if second == "phenyl" {
        parse_normal_alkyl_name(first)
    } else {
        None
    }
}

fn generated_single_attachment_graph(
    base_name: &str,
    attachment: GeneratedSingleAttachment,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_generated_divalent_acyl(base_name)?
        .ok_or_else(|| unsupported("concatenated prefix has no generated divalent acyl base"))?;
    let center_id = graph.free_valence_topology().map_err(invalid)?.sites[0]
        .atom
        .clone();
    let center = graph
        .atoms
        .iter()
        .position(|atom| atom.id == center_id)
        .expect("generated acyl free-valence center");
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: center_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    if let GeneratedSingleAttachment::Class(class) = attachment {
        let mut leaving = class.free_valence_graph()?;
        let proximal = leaving.free_valence_topology().map_err(invalid)?.sites[0]
            .atom
            .clone();
        leaving
            .set_free_valence_topology(FreeValenceTopologyV1::default())
            .map_err(invalid)?;
        let tag = format!("p6532-attachment-{}", class.prefix());
        let ids = leaving
            .atoms
            .iter()
            .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for atom in &mut leaving.atoms {
            atom.id = ids[&atom.id].clone();
        }
        for bond in &mut leaving.bonds {
            bond.id = format!("{tag}-{}", bond.id);
            bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
        }
        let proximal = ids[&proximal].clone();
        graph.components[0]
            .atoms
            .extend(leaving.atoms.iter().map(|atom| atom.id.clone()));
        graph.atoms.extend(leaving.atoms);
        graph.bonds.extend(leaving.bonds);
        graph.bonds.push(BondV1 {
            id: format!("{tag}-bond"),
            atoms: [graph.atoms[center].id.clone(), proximal],
            kind: BondKind::Single,
            dative_direction: None,
        });
    } else if let GeneratedSingleAttachment::Amino = attachment {
        let nitrogen = push_atom(&mut graph, 7, 2);
        push_bond(&mut graph, center, nitrogen, BondKind::Single);
    } else if let GeneratedSingleAttachment::NormalAlkoxy(carbons) = attachment {
        let oxygen = push_atom(&mut graph, 8, 0);
        push_bond(&mut graph, center, oxygen, BondKind::Single);
        let mut previous = oxygen;
        for index in 0..carbons {
            let carbon = push_atom(
                &mut graph,
                6,
                if index + 1 == carbons { 3 } else { 2 },
            );
            push_bond(&mut graph, previous, carbon, BondKind::Single);
            previous = carbon;
        }
    } else if let GeneratedSingleAttachment::NormalAcyloxy(carbons) = attachment {
        let oxygen = push_atom(&mut graph, 8, 0);
        let carbonyl = push_atom(&mut graph, 6, u8::from(carbons == 1));
        let oxo = push_atom(&mut graph, 8, 0);
        push_bond(&mut graph, center, oxygen, BondKind::Single);
        push_bond(&mut graph, oxygen, carbonyl, BondKind::Single);
        push_bond(&mut graph, carbonyl, oxo, BondKind::Double);
        let mut previous = carbonyl;
        for index in 1..carbons {
            let carbon = push_atom(
                &mut graph,
                6,
                if index + 1 == carbons { 3 } else { 2 },
            );
            push_bond(&mut graph, previous, carbon, BondKind::Single);
            previous = carbon;
        }
    } else if let GeneratedSingleAttachment::NormalAlkylchalcogenyl(carbons, chalcogen) = attachment
    {
        let bridge = push_atom(&mut graph, chalcogen, 0);
        push_bond(&mut graph, center, bridge, BondKind::Single);
        let mut previous = bridge;
        for index in 0..carbons {
            let carbon = push_atom(
                &mut graph,
                6,
                if index + 1 == carbons { 3 } else { 2 },
            );
            push_bond(&mut graph, previous, carbon, BondKind::Single);
            previous = carbon;
        }
    } else if let GeneratedSingleAttachment::NormalAlkylamino(first, second) = attachment {
        let nitrogen = push_atom(&mut graph, 7, u8::from(second.is_none()));
        push_bond(&mut graph, center, nitrogen, BondKind::Single);
        for carbons in std::iter::once(first).chain(second) {
            let mut previous = nitrogen;
            for index in 0..carbons {
                let carbon = push_atom(
                    &mut graph,
                    6,
                    if index + 1 == carbons { 3 } else { 2 },
                );
                push_bond(&mut graph, previous, carbon, BondKind::Single);
                previous = carbon;
            }
        }
    } else if let GeneratedSingleAttachment::Phenylamino = attachment {
        let nitrogen = push_atom(&mut graph, 7, 1);
        push_bond(&mut graph, center, nitrogen, BondKind::Single);
        let ring = (0..6)
            .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
            .collect::<Vec<_>>();
        push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
        for index in 0..6 {
            push_bond(
                &mut graph,
                ring[index],
                ring[(index + 1) % 6],
                BondKind::Aromatic,
            );
        }
    } else if let GeneratedSingleAttachment::NormalAlkylPhenylamino(carbons) = attachment {
        let nitrogen = push_atom(&mut graph, 7, 0);
        push_bond(&mut graph, center, nitrogen, BondKind::Single);
        let mut previous = nitrogen;
        for index in 0..carbons {
            let carbon = push_atom(
                &mut graph,
                6,
                if index + 1 == carbons { 3 } else { 2 },
            );
            push_bond(&mut graph, previous, carbon, BondKind::Single);
            previous = carbon;
        }
        let ring = (0..6)
            .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
            .collect::<Vec<_>>();
        push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
        for index in 0..6 {
            push_bond(
                &mut graph,
                ring[index],
                ring[(index + 1) % 6],
                BondKind::Aromatic,
            );
        }
    } else if let GeneratedSingleAttachment::Diphenylamino = attachment {
        let nitrogen = push_atom(&mut graph, 7, 0);
        push_bond(&mut graph, center, nitrogen, BondKind::Single);
        for _ in 0..2 {
            let ring = (0..6)
                .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
                .collect::<Vec<_>>();
            push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
            for index in 0..6 {
                push_bond(
                    &mut graph,
                    ring[index],
                    ring[(index + 1) % 6],
                    BondKind::Aromatic,
                );
            }
        }
    } else {
        graph.atoms[center].implicit_hydrogens = 1;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn parse_generated_class_or_hydro_acyl(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if let Some(base_name) = name.strip_prefix("hydro")
        && parse_generated_divalent_acyl(base_name)?.is_some()
    {
        return generated_single_attachment_graph(base_name, GeneratedSingleAttachment::Hydro)
            .map(Some);
    }
    let mut classes = TABLE_6_3_CLASSES.to_vec();
    classes.sort_by_key(|class| std::cmp::Reverse(class.prefix().len()));
    for class in classes {
        let Some(base_name) = name.strip_prefix(class.prefix()) else {
            continue;
        };
        if parse_generated_divalent_acyl(base_name)?.is_some() {
            return generated_single_attachment_graph(
                base_name,
                GeneratedSingleAttachment::Class(class),
            )
            .map(Some);
        }
    }
    if let Some(base_name) = name.strip_prefix("amino")
        && base_name != "sulfonyl"
        && !base_name.contains("imido")
        && !base_name.contains("hydrazono")
        && parse_generated_divalent_acyl(base_name)?.is_some()
    {
        return generated_single_attachment_graph(base_name, GeneratedSingleAttachment::Amino)
            .map(Some);
    }
    for center in [16, 34, 52] {
        let prefix = format!("{}-amino", center_element_locant(center));
        let Some(base_name) = name.strip_prefix(&prefix) else {
            continue;
        };
        if !(base_name.contains("imido") || base_name.contains("hydrazono")) {
            continue;
        }
        let Some(base) = parse_generated_divalent_acyl(base_name)? else {
            continue;
        };
        let base_center_id = &base.free_valence_topology().map_err(invalid)?.sites[0].atom;
        if base
            .atoms
            .iter()
            .any(|atom| atom.id == *base_center_id && atom.atomic_number == center)
        {
            return generated_single_attachment_graph(base_name, GeneratedSingleAttachment::Amino)
                .map(Some);
        }
    }
    for center in [16, 34, 52] {
        for carbons in 1..=ALKANE_STEM_LIMIT {
            let prefix = format!(
                "{}-{}",
                center_element_locant(center),
                normal_alkoxy_name(carbons)
            );
            let Some(base_name) = name.strip_prefix(&prefix) else {
                continue;
            };
            if !(base_name.contains("imido") || base_name.contains("hydrazono")) {
                continue;
            }
            let Some(base) = parse_generated_divalent_acyl(base_name)? else {
                continue;
            };
            let base_center_id = &base.free_valence_topology().map_err(invalid)?.sites[0].atom;
            if base
                .atoms
                .iter()
                .any(|atom| atom.id == *base_center_id && atom.atomic_number == center)
            {
                return generated_single_attachment_graph(
                    base_name,
                    GeneratedSingleAttachment::NormalAlkoxy(carbons),
                )
                .map(Some);
            }
        }
    }
    for carbons in 1..=ALKANE_STEM_LIMIT {
        let prefix = normal_alkoxy_name(carbons);
        let Some(base_name) = name.strip_prefix(&prefix) else {
            continue;
        };
        if !base_name.contains("imido")
            && !base_name.contains("hydrazono")
            && parse_generated_divalent_acyl(base_name)?.is_some()
        {
            return generated_single_attachment_graph(
                base_name,
                GeneratedSingleAttachment::NormalAlkoxy(carbons),
            )
            .map(Some);
        }
    }
    for carbons in 1..=ALKANE_STEM_LIMIT {
        let prefix = format!("({})", normal_acyloxy_name(carbons));
        let Some(base_name) = name.strip_prefix(&prefix) else {
            continue;
        };
        if !base_name.contains("imido")
            && !base_name.contains("hydrazono")
            && parse_generated_divalent_acyl(base_name)?.is_some()
        {
            return generated_single_attachment_graph(
                base_name,
                GeneratedSingleAttachment::NormalAcyloxy(carbons),
            )
            .map(Some);
        }
    }
    for chalcogen in [16, 34, 52] {
        for carbons in 1..=ALKANE_STEM_LIMIT {
            let prefix = format!(
                "({})",
                normal_alkylchalcogenyl_name(carbons, chalcogen)
            );
            let Some(base_name) = name.strip_prefix(&prefix) else {
                continue;
            };
            if !base_name.contains("imido")
                && !base_name.contains("hydrazono")
                && parse_generated_divalent_acyl(base_name)?.is_some()
            {
                return generated_single_attachment_graph(
                    base_name,
                    GeneratedSingleAttachment::NormalAlkylchalcogenyl(carbons, chalcogen),
                )
                .map(Some);
            }
        }
    }
    for base_name in [
        "sulfonyl",
        "sulfinyl",
        "selenonyl",
        "seleninyl",
        "telluronyl",
        "tellurinyl",
    ] {
        let word = if base_name == "sulfonyl" {
            let Some(prefix) = name.strip_suffix("sulfamoyl") else {
                continue;
            };
            format!("{prefix}amino")
        } else {
            let Some(prefix) = name.strip_suffix(base_name) else {
                continue;
            };
            let Some(word) = prefix.strip_prefix('(').and_then(|word| word.strip_suffix(')')) else {
                continue;
            };
            word.to_string()
        };
        if let Some((first, second)) = parse_substituted_amino_word(&word) {
            return generated_single_attachment_graph(
                base_name,
                GeneratedSingleAttachment::NormalAlkylamino(first, second),
            )
            .map(Some);
        }
    }
    for base_name in [
        "sulfonyl",
        "sulfinyl",
        "selenonyl",
        "seleninyl",
        "telluronyl",
        "tellurinyl",
    ] {
        let candidate = if base_name == "sulfonyl" {
            "phenylsulfamoyl".to_string()
        } else {
            format!("(phenylamino){base_name}")
        };
        if name == candidate {
            return generated_single_attachment_graph(base_name, GeneratedSingleAttachment::Phenylamino)
                .map(Some);
        }
    }
    for base_name in [
        "sulfonyl",
        "sulfinyl",
        "selenonyl",
        "seleninyl",
        "telluronyl",
        "tellurinyl",
    ] {
        let word = if base_name == "sulfonyl" {
            let Some(prefix) = name.strip_suffix("sulfamoyl") else {
                continue;
            };
            format!("{prefix}amino")
        } else {
            let Some(prefix) = name.strip_suffix(base_name) else {
                continue;
            };
            let Some(word) = prefix.strip_prefix('(').and_then(|word| word.strip_suffix(')')) else {
                continue;
            };
            word.to_string()
        };
        if let Some(carbons) = parse_normal_alkyl_phenylamino_word(&word) {
            return generated_single_attachment_graph(
                base_name,
                GeneratedSingleAttachment::NormalAlkylPhenylamino(carbons),
            )
            .map(Some);
        }
    }
    for base_name in [
        "sulfonyl",
        "sulfinyl",
        "selenonyl",
        "seleninyl",
        "telluronyl",
        "tellurinyl",
    ] {
        let candidate = if base_name == "sulfonyl" {
            "diphenylsulfamoyl".to_string()
        } else {
            format!("(diphenylamino){base_name}")
        };
        if name == candidate {
            return generated_single_attachment_graph(base_name, GeneratedSingleAttachment::Diphenylamino)
                .map(Some);
        }
    }
    Ok(None)
}

fn normal_alkoxy_branch_carbons(
    graph: &ChemicalGraphV1,
    proximal: &str,
) -> Option<usize> {
    let oxygen = graph.atoms.iter().find(|atom| atom.id == proximal)?;
    if oxygen.atomic_number != 8
        || oxygen.implicit_hydrogens != 0
        || oxygen.formal_charge != 0
        || oxygen.radical != RadicalState::None
    {
        return None;
    }
    let mut neighbors = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(&oxygen.id))
        .filter_map(|bond| {
            (bond.kind == BondKind::Single)
                .then(|| bond.atoms.iter().find(|id| *id != &oxygen.id).cloned())
                .flatten()
        })
        .collect::<Vec<_>>();
    if neighbors.len() != 1 {
        return None;
    }
    let mut previous = oxygen.id.clone();
    let mut current = neighbors.pop()?;
    let mut consumed = std::collections::HashSet::from([oxygen.id.clone()]);
    let mut carbons = 0usize;
    loop {
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !consumed.insert(current.clone())
        {
            return None;
        }
        carbons += 1;
        let next = graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.contains(&current))
            .filter_map(|bond| {
                (bond.kind == BondKind::Single)
                    .then(|| {
                        bond.atoms
                            .iter()
                            .find(|id| *id != &current && *id != &previous)
                            .cloned()
                    })
                    .flatten()
            })
            .collect::<Vec<_>>();
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3
                && consumed.len() == graph.atoms.len()
                && (1..=ALKANE_STEM_LIMIT).contains(&carbons))
            .then_some(carbons);
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next[0].clone();
    }
}

fn normal_acyloxy_branch_carbons(
    graph: &ChemicalGraphV1,
    proximal: &str,
) -> Option<usize> {
    let oxygen = graph.atoms.iter().find(|atom| atom.id == proximal)?;
    if oxygen.atomic_number != 8
        || oxygen.implicit_hydrogens != 0
        || oxygen.formal_charge != 0
        || oxygen.radical != RadicalState::None
    {
        return None;
    }
    let carbonyl_id = graph
        .bonds
        .iter()
        .find(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&oxygen.id))?
        .atoms
        .iter()
        .find(|id| *id != &oxygen.id)?
        .clone();
    let carbonyl = graph.atoms.iter().find(|atom| atom.id == carbonyl_id)?;
    if carbonyl.atomic_number != 6
        || carbonyl.formal_charge != 0
        || carbonyl.radical != RadicalState::None
    {
        return None;
    }
    let oxo_ids = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Double && bond.atoms.contains(&carbonyl.id))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &carbonyl.id).cloned())
        .collect::<Vec<_>>();
    if oxo_ids.len() != 1 {
        return None;
    }
    let oxo = graph.atoms.iter().find(|atom| atom.id == oxo_ids[0])?;
    if oxo.atomic_number != 8
        || oxo.implicit_hydrogens != 0
        || oxo.formal_charge != 0
        || oxo.radical != RadicalState::None
    {
        return None;
    }
    let mut consumed = std::collections::HashSet::from([
        oxygen.id.clone(),
        carbonyl.id.clone(),
        oxo.id.clone(),
    ]);
    let chain = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&carbonyl.id))
        .filter_map(|bond| {
            bond.atoms
                .iter()
                .find(|id| *id != &carbonyl.id && *id != &oxygen.id)
                .cloned()
        })
        .collect::<Vec<_>>();
    if chain.is_empty() {
        return (carbonyl.implicit_hydrogens == 1 && consumed.len() == graph.atoms.len())
            .then_some(1);
    }
    if chain.len() != 1 || carbonyl.implicit_hydrogens != 0 {
        return None;
    }
    let mut previous = carbonyl.id.clone();
    let mut current = chain[0].clone();
    let mut carbons = 1usize;
    loop {
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !consumed.insert(current.clone())
        {
            return None;
        }
        carbons += 1;
        let next = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&current))
            .filter_map(|bond| {
                bond.atoms
                    .iter()
                    .find(|id| *id != &current && *id != &previous)
                    .cloned()
            })
            .collect::<Vec<_>>();
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3
                && consumed.len() == graph.atoms.len()
                && (2..=ALKANE_STEM_LIMIT).contains(&carbons))
            .then_some(carbons);
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next[0].clone();
    }
}

fn is_amino_branch(graph: &ChemicalGraphV1, proximal: &str) -> bool {
    graph.atoms.len() == 1
        && graph.bonds.is_empty()
        && graph.atoms.iter().any(|atom| {
            atom.id == proximal
                && atom.atomic_number == 7
                && atom.implicit_hydrogens == 2
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
        })
}

fn normal_alkylchalcogenyl_branch(
    graph: &ChemicalGraphV1,
    proximal: &str,
) -> Option<(usize, u8)> {
    let bridge = graph.atoms.iter().find(|atom| atom.id == proximal)?;
    if !matches!(bridge.atomic_number, 16 | 34 | 52)
        || bridge.implicit_hydrogens != 0
        || bridge.formal_charge != 0
        || bridge.radical != RadicalState::None
    {
        return None;
    }
    let mut neighbors = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&bridge.id))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &bridge.id).cloned())
        .collect::<Vec<_>>();
    if neighbors.len() != 1 {
        return None;
    }
    let mut previous = bridge.id.clone();
    let mut current = neighbors.pop()?;
    let mut consumed = std::collections::HashSet::from([bridge.id.clone()]);
    let mut carbons = 0usize;
    loop {
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !consumed.insert(current.clone())
        {
            return None;
        }
        carbons += 1;
        let next = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&current))
            .filter_map(|bond| {
                bond.atoms
                    .iter()
                    .find(|id| *id != &current && *id != &previous)
                    .cloned()
            })
            .collect::<Vec<_>>();
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3
                && consumed.len() == graph.atoms.len()
                && (1..=ALKANE_STEM_LIMIT).contains(&carbons))
            .then_some((carbons, bridge.atomic_number));
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next[0].clone();
    }
}

fn consume_normal_carbon_chain(
    graph: &ChemicalGraphV1,
    start: String,
    previous: String,
    consumed: &mut std::collections::HashSet<String>,
) -> Option<usize> {
    let mut current = start;
    let mut previous = previous;
    let mut carbons = 0usize;
    loop {
        let atom = graph.atoms.iter().find(|atom| atom.id == current)?;
        if atom.atomic_number != 6
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || !consumed.insert(current.clone())
        {
            return None;
        }
        carbons += 1;
        let mut next = Vec::new();
        for bond in graph.bonds.iter().filter(|bond| bond.atoms.contains(&current)) {
            if bond.kind != BondKind::Single {
                return None;
            }
            if let Some(neighbor) = bond
                .atoms
                .iter()
                .find(|id| *id != &current && *id != &previous)
            {
                next.push(neighbor.clone());
            }
        }
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3
                && (1..=ALKANE_STEM_LIMIT).contains(&carbons))
                .then_some(carbons);
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next.pop()?;
    }
}

fn normal_alkylamino_branch(
    graph: &ChemicalGraphV1,
    proximal: &str,
) -> Option<(usize, Option<usize>)> {
    let nitrogen = graph.atoms.iter().find(|atom| atom.id == proximal)?;
    if nitrogen.atomic_number != 7
        || !matches!(nitrogen.implicit_hydrogens, 0 | 1)
        || nitrogen.formal_charge != 0
        || nitrogen.radical != RadicalState::None
    {
        return None;
    }
    let alkyl_count = 2 - nitrogen.implicit_hydrogens;
    let neighbors = graph
        .bonds
        .iter()
        .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(&nitrogen.id))
        .filter_map(|bond| bond.atoms.iter().find(|id| *id != &nitrogen.id).cloned())
        .collect::<Vec<_>>();
    if neighbors.len() != alkyl_count as usize {
        return None;
    }
    let mut consumed = std::collections::HashSet::from([nitrogen.id.clone()]);
    let mut chain_lengths = Vec::new();
    for neighbor in neighbors {
        let length = consume_normal_carbon_chain(
            graph,
            neighbor,
            nitrogen.id.clone(),
            &mut consumed,
        )?;
        chain_lengths.push(length);
    }
    if consumed.len() != graph.atoms.len() {
        return None;
    }
    chain_lengths.sort_unstable();
    Some((chain_lengths[0], chain_lengths.get(1).copied()))
}

fn phenylamino_branch_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = empty_graph();
    let nitrogen = push_atom(&mut graph, 7, 1);
    let ring = (0..6)
        .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
        .collect::<Vec<_>>();
    push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
    for index in 0..6 {
        push_bond(
            &mut graph,
            ring[index],
            ring[(index + 1) % 6],
            BondKind::Aromatic,
        );
    }
    set_free_valences(&mut graph, &[(nitrogen, 1)])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn normal_alkyl_phenylamino_branch_graph(
    carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = empty_graph();
    let nitrogen = push_atom(&mut graph, 7, 0);
    let mut previous = nitrogen;
    for index in 0..carbons {
        let carbon = push_atom(
            &mut graph,
            6,
            if index + 1 == carbons { 3 } else { 2 },
        );
        push_bond(&mut graph, previous, carbon, BondKind::Single);
        previous = carbon;
    }
    let ring = (0..6)
        .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
        .collect::<Vec<_>>();
    push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
    for index in 0..6 {
        push_bond(
            &mut graph,
            ring[index],
            ring[(index + 1) % 6],
            BondKind::Aromatic,
        );
    }
    set_free_valences(&mut graph, &[(nitrogen, 1)])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn diphenylamino_branch_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = empty_graph();
    let nitrogen = push_atom(&mut graph, 7, 0);
    for _ in 0..2 {
        let ring = (0..6)
            .map(|index| push_atom(&mut graph, 6, u8::from(index != 0)))
            .collect::<Vec<_>>();
        push_bond(&mut graph, nitrogen, ring[0], BondKind::Single);
        for index in 0..6 {
            push_bond(
                &mut graph,
                ring[index],
                ring[(index + 1) % 6],
                BondKind::Aromatic,
            );
        }
    }
    set_free_valences(&mut graph, &[(nitrogen, 1)])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_generated_class_or_hydro_acyl(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let topology = graph.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Ok(None);
    }
    let center_id = &topology.sites[0].atom;
    let Some(center_index) = graph.atoms.iter().position(|atom| atom.id == *center_id) else {
        return Ok(None);
    };
    let center = &graph.atoms[center_index];
    let center_atomic_number = center.atomic_number;
    let (prefix, remove_atoms, element_locant) = if center.implicit_hydrogens == 1 {
        (
            "hydro".to_string(),
            std::collections::HashSet::new(),
            ElementLocantDisposition::None,
        )
    } else if center.implicit_hydrogens == 0 {
        let center_single_bonds = graph
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Single && bond.atoms.contains(center_id))
            .collect::<Vec<_>>();
        if center_single_bonds.len() != 1 {
            return Ok(None);
        }
        let proximal = center_single_bonds[0]
            .atoms
            .iter()
            .find(|atom_id| *atom_id != center_id)
            .expect("two-atom bond")
            .clone();
        let mut branch_atoms = std::collections::HashSet::from([proximal.clone()]);
        let mut stack = vec![proximal.clone()];
        while let Some(atom_id) = stack.pop() {
            for bond in graph.bonds.iter().filter(|bond| bond.atoms.contains(&atom_id)) {
                for neighbor in &bond.atoms {
                    if neighbor != center_id && branch_atoms.insert(neighbor.clone()) {
                        stack.push(neighbor.clone());
                    }
                }
            }
        }
        let mut branch = graph.clone();
        branch.atoms.retain(|atom| branch_atoms.contains(&atom.id));
        branch
            .bonds
            .retain(|bond| bond.atoms.iter().all(|atom| branch_atoms.contains(atom)));
        branch.components = vec![ComponentV1 {
            id: "p6532-attachment-branch".into(),
            atoms: branch.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }];
        branch.stereo.clear();
        branch.assumptions.clear();
        branch
            .set_free_valence_topology(FreeValenceTopologyV1 {
                sites: vec![FreeValenceSiteV1 {
                    atom: proximal.clone(),
                    order: FreeValenceOrderV1::Single,
                }],
            })
            .map_err(invalid)?;
        let mut matched = None;
        for class in TABLE_6_3_CLASSES {
            if branch
                .is_isomorphic_to(&class.free_valence_graph()?)
                .map_err(invalid)?
            {
                matched = Some(*class);
                break;
            }
        }
        if let Some(class) = matched {
            (
                class.prefix().to_string(),
                branch_atoms,
                ElementLocantDisposition::None,
            )
        } else if is_amino_branch(&branch, &proximal) {
            (
                "amino".to_string(),
                branch_atoms,
                ElementLocantDisposition::Amino,
            )
        } else if let Some((first, second)) =
            normal_alkylamino_branch(&branch, &proximal)
        {
            (
                format!("({})", substituted_amino_word(first, second)),
                branch_atoms,
                ElementLocantDisposition::SubstitutedAmino,
            )
        } else if branch
            .is_isomorphic_to(&phenylamino_branch_graph()?)
            .map_err(invalid)?
        {
            (
                "(phenylamino)".to_string(),
                branch_atoms,
                ElementLocantDisposition::Phenylamino,
            )
        } else if let Some(carbons) = branch
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6)
            .count()
            .checked_sub(6)
            .filter(|carbons| (1..=ALKANE_STEM_LIMIT).contains(carbons))
            .filter(|carbons| {
                normal_alkyl_phenylamino_branch_graph(*carbons).is_ok_and(|candidate| {
                    branch.is_isomorphic_to(&candidate).is_ok_and(|same| same)
                })
            })
        {
            (
                format!("({})", normal_alkyl_phenylamino_word(carbons)),
                branch_atoms,
                ElementLocantDisposition::SubstitutedAmino,
            )
        } else if branch
            .is_isomorphic_to(&diphenylamino_branch_graph()?)
            .map_err(invalid)?
        {
            (
                "(diphenylamino)".to_string(),
                branch_atoms,
                ElementLocantDisposition::SubstitutedAmino,
            )
        } else if let Some((carbons, chalcogen)) =
            normal_alkylchalcogenyl_branch(&branch, &proximal)
        {
            (
                format!(
                    "({})",
                    normal_alkylchalcogenyl_name(carbons, chalcogen)
                ),
                branch_atoms,
                ElementLocantDisposition::Unsupported,
            )
        } else if let Some(carbons) = normal_alkoxy_branch_carbons(&branch, &proximal) {
            (
                normal_alkoxy_name(carbons),
                branch_atoms,
                ElementLocantDisposition::Alkoxy,
            )
        } else if let Some(carbons) = normal_acyloxy_branch_carbons(&branch, &proximal) {
            (
                format!("({})", normal_acyloxy_name(carbons)),
                branch_atoms,
                ElementLocantDisposition::Unsupported,
            )
        } else {
            return Ok(None);
        }
    } else {
        return Ok(None);
    };
    let mut base = graph.clone();
    base.atoms[center_index].implicit_hydrogens = 0;
    if !remove_atoms.is_empty() {
        base.bonds
            .retain(|bond| !bond.atoms.iter().any(|atom| remove_atoms.contains(atom)));
        base.atoms.retain(|atom| !remove_atoms.contains(&atom.id));
        for component in &mut base.components {
            component.atoms.retain(|id| !remove_atoms.contains(id));
        }
    }
    base.set_free_valence_topology(FreeValenceTopologyV1 {
        sites: vec![
            FreeValenceSiteV1 {
                atom: center_id.clone(),
                order: FreeValenceOrderV1::Single,
            },
            FreeValenceSiteV1 {
                atom: center_id.clone(),
                order: FreeValenceOrderV1::Single,
            },
        ],
    })
    .map_err(invalid)?;
    let Some(base_name) = name_generated_divalent_acyl(&base)? else {
        return Ok(None);
    };
    let nitrogenous = base_name.contains("imido") || base_name.contains("hydrazono");
    if nitrogenous {
        match element_locant {
            ElementLocantDisposition::Amino | ElementLocantDisposition::Alkoxy => {
                return Ok(Some(format!(
                    "{}-{prefix}{base_name}",
                    center_element_locant(center_atomic_number)
                )));
            }
            ElementLocantDisposition::Unsupported => return Ok(None),
            ElementLocantDisposition::SubstitutedAmino => return Ok(None),
            ElementLocantDisposition::Phenylamino => return Ok(None),
            ElementLocantDisposition::None => {}
        }
    }
    Ok(Some(if base_name == "sulfonyl" {
        if prefix == "amino" {
            "sulfamoyl".into()
        } else if element_locant == ElementLocantDisposition::SubstitutedAmino {
            format!(
                "{}sulfamoyl",
                prefix
                    .strip_prefix('(')
                    .and_then(|word| word.strip_suffix("amino)"))
                    .expect("substituted amino prefix")
            )
        } else if element_locant == ElementLocantDisposition::Phenylamino {
            "phenylsulfamoyl".into()
        } else {
            format!("{prefix}{base_name}")
        }
    } else if matches!(
        element_locant,
        ElementLocantDisposition::SubstitutedAmino | ElementLocantDisposition::Phenylamino
    )
        && !matches!(
            base_name.as_str(),
            "sulfinyl" | "selenonyl" | "seleninyl" | "telluronyl" | "tellurinyl"
        )
    {
        return Ok(None);
    } else {
        format!("{prefix}{base_name}")
    }))
}

fn concatenated_graph(kind: ConcatenatedKind) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = empty_graph();
    match kind {
        ConcatenatedKind::MethoxySulfonyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            let oxygen = push_atom(&mut graph, 8, 0);
            let methyl = push_atom(&mut graph, 6, 3);
            push_bond(&mut graph, center, oxygen, BondKind::Single);
            push_bond(&mut graph, oxygen, methyl, BondKind::Single);
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::ChloroSulfinyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo]);
            let chlorine = push_atom(&mut graph, 17, 0);
            push_bond(&mut graph, center, chlorine, BondKind::Single);
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::Sulfamoyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            let nitrogen = push_atom(&mut graph, 7, 2);
            push_bond(&mut graph, center, nitrogen, BondKind::Single);
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::HydroSulfinyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo]);
            graph.atoms[center].implicit_hydrogens = 1;
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::AcetyloxySulfonyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            let oxygen = push_atom(&mut graph, 8, 0);
            let carbonyl = push_atom(&mut graph, 6, 0);
            let oxo = push_atom(&mut graph, 8, 0);
            let methyl = push_atom(&mut graph, 6, 3);
            push_bond(&mut graph, center, oxygen, BondKind::Single);
            push_bond(&mut graph, oxygen, carbonyl, BondKind::Single);
            push_bond(&mut graph, carbonyl, oxo, BondKind::Double);
            push_bond(&mut graph, carbonyl, methyl, BondKind::Single);
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::MethoxySulfinimidoyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Imido]);
            let oxygen = push_atom(&mut graph, 8, 0);
            let methyl = push_atom(&mut graph, 6, 3);
            push_bond(&mut graph, center, oxygen, BondKind::Single);
            push_bond(&mut graph, oxygen, methyl, BondKind::Single);
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::Sulfooxy => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            let hydroxy = push_atom(&mut graph, 8, 1);
            let attachment_oxygen = push_atom(&mut graph, 8, 0);
            push_bond(&mut graph, center, hydroxy, BondKind::Single);
            push_bond(&mut graph, center, attachment_oxygen, BondKind::Single);
            set_free_valences(&mut graph, &[(attachment_oxygen, 1)])?;
        }
        ConcatenatedKind::HydroSelenonyl => {
            let center = chalcogen_center(&mut graph, 34, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            graph.atoms[center].implicit_hydrogens = 1;
            set_free_valences(&mut graph, &[(center, 1)])?;
        }
        ConcatenatedKind::SulfonylBisSulfanediyl => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo, DoubleLigand::Oxo]);
            let left = push_atom(&mut graph, 16, 0);
            let right = push_atom(&mut graph, 16, 0);
            push_bond(&mut graph, left, center, BondKind::Single);
            push_bond(&mut graph, center, right, BondKind::Single);
            set_free_valences(&mut graph, &[(left, 1), (right, 1)])?;
        }
        ConcatenatedKind::SulfinoBisOxy => {
            let center = chalcogen_center(&mut graph, 16, &[DoubleLigand::Oxo]);
            let left = push_atom(&mut graph, 8, 0);
            let right = push_atom(&mut graph, 8, 0);
            push_bond(&mut graph, left, center, BondKind::Single);
            push_bond(&mut graph, center, right, BondKind::Single);
            set_free_valences(&mut graph, &[(left, 1), (right, 1)])?;
        }
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn empty_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "p6532".into(),
            atoms: Vec::new(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn chalcogen_center(graph: &mut ChemicalGraphV1, element: u8, doubles: &[DoubleLigand]) -> usize {
    let center = push_atom(graph, element, 0);
    for ligand in doubles {
        let (atomic_number, hydrogens) = match ligand {
            DoubleLigand::Oxo => (8, 0),
            DoubleLigand::Thioxo => (16, 0),
            DoubleLigand::Selenoxo => (34, 0),
            DoubleLigand::Telluroxo => (52, 0),
            DoubleLigand::Imido => (7, 1),
            DoubleLigand::Hydrazono => (7, 0),
        };
        let ligand_atom = push_atom(graph, atomic_number, hydrogens);
        push_bond(graph, center, ligand_atom, BondKind::Double);
        if matches!(ligand, DoubleLigand::Hydrazono) {
            let terminal = push_atom(graph, 7, 2);
            push_bond(graph, ligand_atom, terminal, BondKind::Single);
        }
    }
    center
}

fn set_free_valences(
    graph: &mut ChemicalGraphV1,
    sites: &[(usize, usize)],
) -> Result<(), NamingFailure> {
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .iter()
                .flat_map(|(atom, count)| {
                    (0..*count).map(|_| FreeValenceSiteV1 {
                        atom: graph.atoms[*atom].id.clone(),
                        order: FreeValenceOrderV1::Single,
                    })
                })
                .collect(),
        })
        .map_err(invalid)
}

fn pattern_graph(pattern: AcylPattern) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = if let Some(parent) = pattern.parent {
        super::parse_hydrocarbon_name(parent)?.graph
    } else {
        ChemicalGraphV1 {
            schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
            atoms: Vec::new(),
            bonds: Vec::new(),
            stereo: Vec::new(),
            components: vec![ComponentV1 {
                id: "p6532".into(),
                atoms: Vec::new(),
                count: 1,
            }],
            assumptions: Vec::new(),
        }
    };
    let center = push_atom(&mut graph, pattern.center, 0);
    if pattern.parent.is_some() {
        let attachment = graph
            .atoms
            .iter()
            .enumerate()
            .find_map(|(index, atom)| (index != center && atom.atomic_number == 6).then_some(index))
            .ok_or_else(|| unsupported("acyl pattern parent has no carbon attachment"))?;
        graph.atoms[attachment].implicit_hydrogens =
            graph.atoms[attachment].implicit_hydrogens.saturating_sub(1);
        push_bond(&mut graph, attachment, center, BondKind::Single);
    }
    for ligand in pattern.doubles {
        let (element, hydrogens) = match ligand {
            DoubleLigand::Oxo => (8, 0),
            DoubleLigand::Thioxo => (16, 0),
            DoubleLigand::Selenoxo => (34, 0),
            DoubleLigand::Telluroxo => (52, 0),
            DoubleLigand::Imido => (7, 1),
            DoubleLigand::Hydrazono => (7, 0),
        };
        let ligand_atom = push_atom(&mut graph, element, hydrogens);
        push_bond(&mut graph, center, ligand_atom, BondKind::Double);
        if matches!(ligand, DoubleLigand::Hydrazono) {
            let terminal = push_atom(&mut graph, 7, 2);
            push_bond(&mut graph, ligand_atom, terminal, BondKind::Single);
        }
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: (0..pattern.free_valences)
                .map(|_| FreeValenceSiteV1 {
                    atom: graph.atoms[center].id.clone(),
                    order: FreeValenceOrderV1::Single,
                })
                .collect(),
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn push_atom(graph: &mut ChemicalGraphV1, atomic_number: u8, hydrogens: u8) -> usize {
    let index = graph.atoms.len();
    let id = format!("p6532-a{}", index + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    graph.components[0].atoms.push(id);
    index
}

fn push_bond(graph: &mut ChemicalGraphV1, left: usize, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("p6532-b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[left].id.clone(), graph.atoms[right].id.clone()],
        kind,
        dative_direction: None,
    });
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.3.2 chalcogen acid acyl groups".into(),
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
    fn source_acyl_groups_are_graph_backed_in_both_name_kinds() {
        for pattern in PATTERNS {
            let preferred = parse_p65_3_2_acyl(pattern.preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_3_2_acyl_preferred(&preferred.graph).unwrap().name,
                pattern.preferred
            );
            if let Some(general) = pattern.general {
                let parsed = parse_p65_3_2_acyl(general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_3_2_acyl_systematic(&parsed.graph).unwrap().name,
                    general
                );
            }
        }
    }

    #[test]
    fn displayed_concatenated_groups_preserve_their_free_valence_atoms() {
        for pattern in CONCATENATED_PATTERNS {
            let preferred =
                parse_p65_3_2_concatenated(pattern.preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_3_2_concatenated_preferred(&preferred.graph)
                    .unwrap()
                    .name,
                pattern.preferred
            );
            if let Some(general) = pattern.general {
                let parsed = parse_p65_3_2_concatenated(general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_3_2_concatenated_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
    }
}
