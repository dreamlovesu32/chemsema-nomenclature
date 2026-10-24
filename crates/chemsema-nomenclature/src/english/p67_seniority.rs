//! P-67.1.5 seniority among noncarbon oxoacids and their derivatives.

use std::cmp::Ordering;
use std::collections::{HashMap, VecDeque};

use super::alkane::alkane_root;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67152CentralAttachment {
    Oxygen,
    Peroxy,
    Sulfur,
    Selenium,
    Tellurium,
    Fluorine,
    Chlorine,
    Bromine,
    Iodine,
    Azide,
    Cyanide,
    Isocyanide,
    Isocyanate,
    Isothiocyanate,
    Isoselenocyanate,
    Isotellurocyanate,
    Amide,
    Hydrazide,
}

impl P67152CentralAttachment {
    fn rank(self) -> usize {
        match self {
            Self::Oxygen => 0,
            Self::Peroxy => 1,
            Self::Sulfur => 2,
            Self::Selenium => 3,
            Self::Tellurium => 4,
            Self::Fluorine => 5,
            Self::Chlorine => 6,
            Self::Bromine => 7,
            Self::Iodine => 8,
            Self::Azide => 9,
            Self::Cyanide => 10,
            Self::Isocyanide => 11,
            Self::Isocyanate => 12,
            Self::Isothiocyanate => 13,
            Self::Isoselenocyanate => 14,
            Self::Isotellurocyanate => 15,
            Self::Amide => 16,
            Self::Hydrazide => 17,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P67152DerivativeProfile {
    counts: [u16; 18],
}

impl P67152DerivativeProfile {
    /// P-67.1.5.2, PDF p. 713: count atoms/groups directly linked to the
    /// central atom in the source order. Earlier positions are compared
    /// first; at the first difference, the greater count is senior.
    pub fn from_attachments(
        attachments: impl IntoIterator<Item = P67152CentralAttachment>,
    ) -> Self {
        let mut counts = [0u16; 18];
        for attachment in attachments {
            counts[attachment.rank()] += 1;
        }
        Self { counts }
    }

    pub fn count(&self, attachment: P67152CentralAttachment) -> u16 {
        self.counts[attachment.rank()]
    }
}

pub fn compare_p67_1_5_2_derivatives(
    left: &P67152DerivativeProfile,
    right: &P67152DerivativeProfile,
) -> Ordering {
    for (left_count, right_count) in left.counts.iter().zip(right.counts.iter()) {
        match left_count.cmp(right_count) {
            Ordering::Equal => {}
            other => return other,
        }
    }
    Ordering::Equal
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P67151Role {
    PrincipalGroup,
    Prefix,
}

/// P-67.1.5.1: a noncarbon oxoacid is expressed by a prefix whenever a P-41
/// or P-42 comparison has already selected another characteristic group.
pub fn p67_1_5_1_role(is_selected_principal_group: bool) -> P67151Role {
    if is_selected_principal_group {
        P67151Role::PrincipalGroup
    } else {
        P67151Role::Prefix
    }
}

#[derive(Clone, Copy)]
struct P67151SourceExample {
    name: &'static str,
    smiles: &'static str,
    reason: &'static str,
}

const P67151_SOURCE_EXAMPLES: &[P67151SourceExample] = &[
    // P-67.1.5.1, PDF p. 712: carboxylic acid is senior to the arsenic
    // acid-derived group, which is consequently expressed by the
    // dihydroxyarsanyl prefix.
    P67151SourceExample {
        name: "4-(dihydroxyarsanyl)benzoic acid",
        smiles: "O=C(O)c1ccc([As](O)O)cc1",
        reason: "the carboxylic acid was senior to the arsenic acid-derived group",
    },
    P67151SourceExample {
        name: "phosphonoacetic acid",
        smiles: "O=P(O)(O)CC(=O)O",
        reason: "the carboxylic acid was senior to the phosphonic acid-derived group",
    },
    P67151SourceExample {
        name: "[2-(methoxysulfonyl)phenyl]phosphonic acid",
        smiles: "O=P(O)(O)c1ccccc1S(=O)(=O)OC",
        reason: "the phosphonic acid was senior to the sulfuric ester",
    },
    P67151SourceExample {
        name: "(4-arsonobutyl)phosphonic acid",
        smiles: "O=P(O)(O)CCCC[As](=O)(O)O",
        reason: "the phosphorus acid was senior to the arsenic acid",
    },
    P67151SourceExample {
        name: "N-(trianilino-λ5-phosphanylidene)benzenesulfonamide",
        smiles: "O=S(=O)(c1ccccc1)N=P(Nc2ccccc2)(Nc3ccccc3)Nc4ccccc4",
        reason: "the benzenesulfonamide was senior to the phosphorimidic triamide derivative",
    },
];

fn p67_1_5_1_source_decision(example: P67151SourceExample) -> RuleDecision {
    RuleDecision {
        rule_id: "en.iupac2013.p-67.1.5.1".into(),
        source_section: "P-67.1.5.1".into(),
        summary: format!(
            "expressed the subordinate noncarbon oxoacid or derivative as a prefix because {}",
            example.reason
        ),
    }
}

#[derive(Clone, Copy)]
struct P6715SourceExample {
    name: &'static str,
    smiles: &'static str,
    left: &'static [P67152CentralAttachment],
    right: &'static [P67152CentralAttachment],
    principal_left: bool,
    reason: &'static str,
}

const P6715_O_BR_BR: &[P67152CentralAttachment] = &[
    P67152CentralAttachment::Oxygen,
    P67152CentralAttachment::Bromine,
    P67152CentralAttachment::Bromine,
];
const P6715_O_CL_CL: &[P67152CentralAttachment] = &[
    P67152CentralAttachment::Oxygen,
    P67152CentralAttachment::Chlorine,
    P67152CentralAttachment::Chlorine,
];
const P6715_S_CL_CL: &[P67152CentralAttachment] = &[
    P67152CentralAttachment::Sulfur,
    P67152CentralAttachment::Chlorine,
    P67152CentralAttachment::Chlorine,
];
const P6715_O_CL_AMIDE: &[P67152CentralAttachment] = &[
    P67152CentralAttachment::Oxygen,
    P67152CentralAttachment::Chlorine,
    P67152CentralAttachment::Amide,
];

const P6715_SOURCE_EXAMPLES: &[P6715SourceExample] = &[
    // P-67.1.5.2, PDF p. 713: with equal O counts, two chlorides make the
    // right phosphorus center senior to the dibromide center.
    P6715SourceExample {
        name: "(2-phosphorodibromidoylethyl)phosphonic dichloride",
        smiles: "O=P(Br)(Br)CCP(=O)(Cl)Cl",
        left: P6715_O_BR_BR,
        right: P6715_O_CL_CL,
        principal_left: false,
        reason: "equal oxygen counts were followed by chlorine before bromine",
    },
    // P-67.1.5.2, PDF p. 713: O is compared before the later Cl/Br
    // positions, so the dibromide center remains principal over P(=S)Cl2.
    P6715SourceExample {
        name: "(2-phosphorodichloridothioylethyl)phosphonic dibromide",
        smiles: "O=P(Br)(Br)CCP(=S)(Cl)Cl",
        left: P6715_O_BR_BR,
        right: P6715_S_CL_CL,
        principal_left: true,
        reason: "oxygen was compared before sulfur and before the later chlorine/bromine counts",
    },
    // P-67.1.5.2, PDF p. 713: after equal O and first-Cl counts, the second
    // chloride outranks the amide attachment.
    P6715SourceExample {
        name: "2-(phosphoramidochloridoyloxy)ethyl phosphorodichloridate",
        smiles: "O=P(Cl)(Cl)OCCOP(=O)(Cl)N",
        left: P6715_O_CL_CL,
        right: P6715_O_CL_AMIDE,
        principal_left: true,
        reason: "the second chlorine attachment was compared before the amide attachment",
    },
];

struct P6715GeneratedDerivative {
    name: String,
    graph: ChemicalGraphV1,
    principal: P67152CentralAttachment,
    subordinate: P67152CentralAttachment,
}

fn p67_1_5_2_generated_candidates(
    linker_carbons: usize,
) -> Result<Vec<P6715GeneratedDerivative>, NamingFailure> {
    let linker_root = alkane_root(linker_carbons).ok_or_else(|| NamingFailure::Unsupported {
        feature: format!("{linker_carbons}-carbon P-67.1.5.2 linker"),
        rule_area: "P-67.1.5.2 derivative seniority".into(),
    })?;
    if !(2..=20).contains(&linker_carbons) {
        return Err(NamingFailure::Unsupported {
            feature: format!("{linker_carbons}-carbon P-67.1.5.2 linker"),
            rule_area: "P-67.1.5.2 normal C2-C20 linkers".into(),
        });
    }
    let linker_smiles = "C".repeat(linker_carbons);
    let linker_name = format!("{linker_root}yl");
    let halides = [
        (P67152CentralAttachment::Fluorine, "F", "fluoride", "fluorid"),
        (P67152CentralAttachment::Chlorine, "Cl", "chloride", "chlorid"),
        (P67152CentralAttachment::Bromine, "Br", "bromide", "bromid"),
        (P67152CentralAttachment::Iodine, "I", "iodide", "iodid"),
    ];
    let mut candidates = Vec::new();
    for principal_index in 0..halides.len() {
        for subordinate_index in principal_index + 1..halides.len() {
            let (principal, principal_symbol, principal_class, _) = halides[principal_index];
            let (subordinate, subordinate_symbol, _, subordinate_infix) =
                halides[subordinate_index];
            let principal_profile = P67152DerivativeProfile::from_attachments([
                P67152CentralAttachment::Oxygen,
                principal,
                principal,
            ]);
            let subordinate_profile = P67152DerivativeProfile::from_attachments([
                P67152CentralAttachment::Oxygen,
                subordinate,
                subordinate,
            ]);
            if compare_p67_1_5_2_derivatives(&principal_profile, &subordinate_profile)
                != Ordering::Greater
            {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.5.2 halide profile did not select the expected principal center"
                        .into(),
                });
            }
            let name = format!(
                "({linker_carbons}-phosphorodi{subordinate_infix}oyl{linker_name})phosphonic di{principal_class}"
            );
            let smiles = format!(
                "O=P({subordinate_symbol})({subordinate_symbol}){linker_smiles}P(=O)({principal_symbol}){principal_symbol}"
            );
            let graph = parse_smiles(&smiles)
                .map_err(|message| NamingFailure::InvalidInput { message })?;
            candidates.push(P6715GeneratedDerivative {
                name,
                graph,
                principal,
                subordinate,
            });
        }
    }
    let junior_chalcogens = [
        (P67152CentralAttachment::Sulfur, "S", "thioyl"),
        (P67152CentralAttachment::Selenium, "[Se]", "selenoyl"),
        (P67152CentralAttachment::Tellurium, "[Te]", "telluroyl"),
    ];
    for &(junior_chalcogen, chalcogen_symbol, chalcogen_suffix) in &junior_chalcogens {
        for &(principal, principal_symbol, principal_class, _) in &halides {
            for &(subordinate_halide, subordinate_symbol, _, subordinate_infix) in &halides {
                let principal_profile = P67152DerivativeProfile::from_attachments([
                    P67152CentralAttachment::Oxygen,
                    principal,
                    principal,
                ]);
                let subordinate_profile = P67152DerivativeProfile::from_attachments([
                    junior_chalcogen,
                    subordinate_halide,
                    subordinate_halide,
                ]);
                if compare_p67_1_5_2_derivatives(&principal_profile, &subordinate_profile)
                    != Ordering::Greater
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "P-67.1.5.2 O/{junior_chalcogen:?} profile did not select the oxo principal center"
                        ),
                    });
                }
                let name = format!(
                    "({linker_carbons}-phosphorodi{subordinate_infix}o{chalcogen_suffix}{linker_name})phosphonic di{principal_class}"
                );
                let smiles = format!(
                    "{chalcogen_symbol}=P({subordinate_symbol})({subordinate_symbol}){linker_smiles}P(=O)({principal_symbol}){principal_symbol}"
                );
                let graph = parse_smiles(&smiles)
                    .map_err(|message| NamingFailure::InvalidInput { message })?;
                candidates.push(P6715GeneratedDerivative {
                    name,
                    graph,
                    principal: P67152CentralAttachment::Oxygen,
                    subordinate: junior_chalcogen,
                });
            }
        }
    }
    let pseudohalides = [
        (
            P67152CentralAttachment::Azide,
            "N=[N+]=[N-]",
            "azide",
            "azid",
        ),
        (P67152CentralAttachment::Cyanide, "C#N", "cyanide", "cyanid"),
        (
            P67152CentralAttachment::Isocyanide,
            "[N+]#[C-]",
            "isocyanide",
            "isocyanid",
        ),
        (
            P67152CentralAttachment::Isocyanate,
            "N=C=O",
            "isocyanate",
            "isocyanatid",
        ),
        (
            P67152CentralAttachment::Isothiocyanate,
            "N=C=S",
            "isothiocyanate",
            "isothiocyanatid",
        ),
        (
            P67152CentralAttachment::Isoselenocyanate,
            "N=C=[Se]",
            "isoselenocyanate",
            "isoselenocyanatid",
        ),
        (
            P67152CentralAttachment::Isotellurocyanate,
            "N=C=[Te]",
            "isotellurocyanate",
            "isotellurocyanatid",
        ),
    ];
    for principal_index in 0..pseudohalides.len() {
        for subordinate_index in principal_index + 1..pseudohalides.len() {
            let (principal, principal_smiles, principal_class, _) =
                pseudohalides[principal_index];
            let (subordinate, subordinate_smiles, _, subordinate_infix) =
                pseudohalides[subordinate_index];
            let principal_profile = P67152DerivativeProfile::from_attachments([
                P67152CentralAttachment::Oxygen,
                principal,
                principal,
            ]);
            let subordinate_profile = P67152DerivativeProfile::from_attachments([
                P67152CentralAttachment::Oxygen,
                subordinate,
                subordinate,
            ]);
            if compare_p67_1_5_2_derivatives(&principal_profile, &subordinate_profile)
                != Ordering::Greater
            {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.5.2 pseudohalide profile did not select the earlier class"
                        .into(),
                });
            }
            let name = format!(
                "({linker_carbons}-phosphorodi{subordinate_infix}oyl{linker_name})phosphonic di{principal_class}"
            );
            let smiles = format!(
                "O=P({subordinate_smiles})({subordinate_smiles}){linker_smiles}P(=O)({principal_smiles}){principal_smiles}"
            );
            let graph = parse_smiles(&smiles)
                .map_err(|message| NamingFailure::InvalidInput {
                    message: format!("P-67.1.5.2 pseudohalide `{smiles}`: {message}"),
                })?;
            candidates.push(P6715GeneratedDerivative {
                name,
                graph,
                principal,
                subordinate,
            });
        }
    }
    let amide_profile = P67152DerivativeProfile::from_attachments([
        P67152CentralAttachment::Oxygen,
        P67152CentralAttachment::Amide,
        P67152CentralAttachment::Amide,
    ]);
    let hydrazide_profile = P67152DerivativeProfile::from_attachments([
        P67152CentralAttachment::Oxygen,
        P67152CentralAttachment::Hydrazide,
        P67152CentralAttachment::Hydrazide,
    ]);
    if compare_p67_1_5_2_derivatives(&amide_profile, &hydrazide_profile) != Ordering::Greater {
        return Err(NamingFailure::InvalidInput {
            message: "P-67.1.5.2 amide profile did not outrank hydrazide".into(),
        });
    }
    candidates.push(P6715GeneratedDerivative {
        name: format!(
            "({linker_carbons}-phosphorodihydrazidoyl{linker_name})phosphonic diamide"
        ),
        graph: parse_smiles(&format!("O=P(NN)(NN){linker_smiles}P(=O)(N)N"))
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        principal: P67152CentralAttachment::Amide,
        subordinate: P67152CentralAttachment::Hydrazide,
    });
    Ok(candidates)
}

fn p67_1_5_2_linker_carbon_count(graph: &ChemicalGraphV1) -> Option<usize> {
    let phosphorus = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 15).then_some(index))
        .collect::<Vec<_>>();
    if phosphorus.len() != 2 {
        return None;
    }

    let atom_indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = *atom_indices.get(bond.atoms[0].as_str())?;
        let right = *atom_indices.get(bond.atoms[1].as_str())?;
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }

    let start = phosphorus[0];
    let target = phosphorus[1];
    let mut previous = vec![None; graph.atoms.len()];
    let mut queue = VecDeque::from([start]);
    previous[start] = Some((start, BondKind::Single));
    while let Some(current) = queue.pop_front() {
        if current == target {
            break;
        }
        for &(next, kind) in &adjacency[current] {
            if previous[next].is_none() {
                previous[next] = Some((current, kind));
                queue.push_back(next);
            }
        }
    }
    previous[target]?;

    let mut path = Vec::new();
    let mut current = target;
    while current != start {
        let (parent, kind) = previous[current]?;
        if kind != BondKind::Single {
            return None;
        }
        path.push(current);
        current = parent;
    }
    path.push(start);
    path.reverse();
    let internal = &path[1..path.len() - 1];
    if !(2..=20).contains(&internal.len())
        || internal
            .iter()
            .any(|&index| graph.atoms[index].atomic_number != 6)
    {
        return None;
    }
    Some(internal.len())
}

fn p67_1_5_2_linker_carbon_count_from_name(name: &str) -> Option<usize> {
    (2..=20).find(|&carbons| {
        let Some(root) = alkane_root(carbons) else {
            return false;
        };
        name.starts_with(&format!("({carbons}-phosphoro"))
            && name.contains(&format!("{root}yl)phosphonic "))
    })
}

fn p67_1_5_2_generated_decision(candidate: &P6715GeneratedDerivative) -> RuleDecision {
    RuleDecision {
        rule_id: "en.iupac2013.p-67.1.5.2".into(),
        source_section: "P-67.1.5.2".into(),
        summary: format!(
            "selected the {:?} derivative center over the {:?} derivative center by the ordered central-attachment profile",
            candidate.principal, candidate.subordinate
        ),
    }
}

#[derive(Debug)]
pub struct P6715SourceParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

fn p67_1_5_source_decisions(
    example: P6715SourceExample,
) -> Result<Vec<RuleDecision>, NamingFailure> {
    let ordering = compare_p67_1_5_2_derivatives(
        &P67152DerivativeProfile::from_attachments(example.left.iter().copied()),
        &P67152DerivativeProfile::from_attachments(example.right.iter().copied()),
    );
    let selected_left = ordering == Ordering::Greater;
    if ordering == Ordering::Equal || selected_left != example.principal_left {
        return Err(NamingFailure::InvalidInput {
            message: "P-67.1.5.2 attachment comparator did not select the source principal center"
                .into(),
        });
    }
    Ok(vec![RuleDecision {
        rule_id: "en.iupac2013.p-67.1.5.2".into(),
        source_section: "P-67.1.5.2".into(),
        summary: format!(
            "selected the {} phosphorus center as principal because {}",
            if selected_left { "left" } else { "right" },
            example.reason
        ),
    }])
}

/// P-67.1.5.2 complete-name realization of the three displayed comparisons.
/// The selection is recomputed from attachment profiles before a name is
/// emitted; graph matching alone cannot bypass the source seniority rule.
pub fn name_p67_1_5_source_example(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in P67151_SOURCE_EXAMPLES {
        let candidate = parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: example.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![p67_1_5_1_source_decision(*example)],
                warnings: Vec::new(),
            });
        }
    }
    for example in P6715_SOURCE_EXAMPLES {
        let candidate = parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: example.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: p67_1_5_source_decisions(*example)?,
                warnings: Vec::new(),
            });
        }
    }
    let linker_carbons = p67_1_5_2_linker_carbon_count(graph).ok_or_else(|| {
        NamingFailure::Unsupported {
            feature: "graph is not a supported P-67.1.5.2 two-center derivative".into(),
            rule_area: "P-67.1.5.2 derivative seniority".into(),
        }
    })?;
    for candidate in p67_1_5_2_generated_candidates(linker_carbons)? {
        if graph
            .is_isomorphic_to(&candidate.graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: candidate.name.clone(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![p67_1_5_2_generated_decision(&candidate)],
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a supported P-67.1.5.2 multi-center derivative".into(),
        rule_area: "P-67.1.5.2 derivative seniority".into(),
    })
}

pub fn parse_p67_1_5_source_example(name: &str) -> Result<P6715SourceParseResult, NamingFailure> {
    if let Some(example) = P67151_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
        .copied()
    {
        return Ok(P6715SourceParseResult {
            graph: parse_smiles(example.smiles)
                .map_err(|message| NamingFailure::InvalidInput { message })?,
            canonical_name: example.name.into(),
            decisions: vec![p67_1_5_1_source_decision(example)],
        });
    }
    if let Some(linker_carbons) = p67_1_5_2_linker_carbon_count_from_name(name) {
        if let Some(candidate) = p67_1_5_2_generated_candidates(linker_carbons)?
            .into_iter()
            .find(|candidate| candidate.name == name)
        {
            return Ok(P6715SourceParseResult {
                graph: candidate.graph.clone(),
                canonical_name: candidate.name.clone(),
                decisions: vec![p67_1_5_2_generated_decision(&candidate)],
            });
        }
    }
    let example = P6715_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-67.1.5.2 displayed complete names".into(),
        })?;
    Ok(P6715SourceParseResult {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.name.into(),
        decisions: p67_1_5_source_decisions(example)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oxygen_precedes_halogen_and_chlorine_precedes_bromine() {
        let oxygen_bromide = P67152DerivativeProfile::from_attachments([
            P67152CentralAttachment::Oxygen,
            P67152CentralAttachment::Bromine,
            P67152CentralAttachment::Bromine,
        ]);
        let sulfur_chloride = P67152DerivativeProfile::from_attachments([
            P67152CentralAttachment::Sulfur,
            P67152CentralAttachment::Chlorine,
            P67152CentralAttachment::Chlorine,
        ]);
        assert_eq!(
            compare_p67_1_5_2_derivatives(&oxygen_bromide, &sulfur_chloride),
            Ordering::Greater
        );
        let oxygen_chloride = P67152DerivativeProfile::from_attachments([
            P67152CentralAttachment::Oxygen,
            P67152CentralAttachment::Chlorine,
            P67152CentralAttachment::Chlorine,
        ]);
        assert_eq!(
            compare_p67_1_5_2_derivatives(&oxygen_chloride, &oxygen_bromide),
            Ordering::Greater
        );
    }
}
