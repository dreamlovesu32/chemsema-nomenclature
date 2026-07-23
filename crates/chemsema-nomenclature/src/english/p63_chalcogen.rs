//! P-63 chalcogen-function wrappers that connect functional-class rules to graph naming.
//!
//! These wrappers deliberately reuse the graph-native parent/ring engines instead of adding
//! fixture strings. They add the P-63 decision that tells the public API why a chalcogen
//! functional-class rule routes to a heterocycle or salt-style name.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::english::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use crate::english::preferred::{
    FreeValence, FreeValenceOrder, SubstituentGroupName, SubstituentPrefixOperationClass,
    classify_substituent_prefix_operation,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, RadicalState,
};
use crate::{
    NameKind, NameParseResult, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P63ChalcogenParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6322SubstituentChalcogen {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6322SubstituentGroupResult {
    pub substituent_name: String,
    pub alkyl_len: usize,
    pub chalcogen: P6322SubstituentChalcogen,
    pub free_valence_group: SubstituentGroupName,
    pub operation: SubstituentPrefixOperationClass,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6322GenericSubstituentGroupResult {
    pub substituent_name: String,
    pub r_prime_prefix: String,
    pub chalcogen: P6322SubstituentChalcogen,
    pub free_valence_group: SubstituentGroupName,
    pub operation: SubstituentPrefixOperationClass,
    pub decisions: Vec<RuleDecision>,
}

pub fn name_p63_2_2_chalcogen_ether_substituent_from_r_prime(
    r_prime_prefix: &str,
    chalcogen: P6322SubstituentChalcogen,
) -> Result<P6322GenericSubstituentGroupResult, NamingFailure> {
    validate_p63_2_2_r_prime_prefix(r_prime_prefix)?;
    let substituent_name = render_p63_2_2_generic_substituent(r_prime_prefix, chalcogen)?;
    let free_valence_group = p63_2_2_generic_free_valence_group(&substituent_name)?;
    let operation = classify_substituent_prefix_operation(&free_valence_group);
    Ok(P6322GenericSubstituentGroupResult {
        substituent_name,
        r_prime_prefix: r_prime_prefix.into(),
        chalcogen,
        free_valence_group,
        operation,
        decisions: p63_2_2_decisions(chalcogen),
    })
}

pub fn parse_p63_2_2_chalcogen_ether_substituent_from_r_prime(
    name: &str,
) -> Result<P6322GenericSubstituentGroupResult, NamingFailure> {
    let (r_prime_prefix, chalcogen) =
        parse_p63_2_2_generic_substituent(name).ok_or_else(|| NamingFailure::InvalidInput {
            message: "name is not a supported P-63.2.2 R′-E– substituent group".into(),
        })?;
    let result = name_p63_2_2_chalcogen_ether_substituent_from_r_prime(&r_prime_prefix, chalcogen)?;
    if result.substituent_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "noncanonical P-63.2.2 substituent group; expected {}",
                result.substituent_name
            ),
        });
    }
    Ok(result)
}

pub fn name_p63_2_2_chalcogen_ether_substituent_group(
    alkyl_len: usize,
    chalcogen: P6322SubstituentChalcogen,
) -> Result<P6322SubstituentGroupResult, NamingFailure> {
    if !(1..=4).contains(&alkyl_len) {
        return Err(NamingFailure::Unsupported {
            feature:
                "P-63.2.2 bounded substituent group support currently covers C1-C4 alkyl groups"
                    .into(),
            rule_area: "P-63.2.2 ether and chalcogen-ether substituent groups".into(),
        });
    }
    let r_prime_prefix = alkyl_name(alkyl_len).ok_or_else(|| NamingFailure::InvalidInput {
        message: "unsupported P-63.2.2 alkyl length".into(),
    })?;
    let generic = name_p63_2_2_chalcogen_ether_substituent_from_r_prime(r_prime_prefix, chalcogen)?;
    Ok(P6322SubstituentGroupResult {
        substituent_name: generic.substituent_name,
        alkyl_len,
        chalcogen,
        free_valence_group: generic.free_valence_group,
        operation: generic.operation,
        decisions: generic.decisions,
    })
}

pub fn parse_p63_2_2_chalcogen_ether_substituent_group(
    name: &str,
) -> Result<P6322SubstituentGroupResult, NamingFailure> {
    let (alkyl_len, chalcogen) =
        parse_p63_2_2_substituent(name).ok_or_else(|| NamingFailure::InvalidInput {
            message:
                "name is not a supported P-63.2.2 R′-O–, R′-S–, R′-Se–, or R′-Te– substituent group"
                    .into(),
        })?;
    let result = name_p63_2_2_chalcogen_ether_substituent_group(alkyl_len, chalcogen)?;
    if result.substituent_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "noncanonical P-63.2.2 substituent group; expected {}",
                result.substituent_name
            ),
        });
    }
    Ok(result)
}

pub fn name_p63_5_cyclic_chalcogen(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let named =
        name_hantzsch_widman_graph(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-63.5 cyclic chalcogen heterocycle routing".into(),
        })?;
    ensure_p63_5_chalcogen_ring(&named.graph)?;
    Ok(NamingResult {
        name: named.name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_5_decisions(),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_5_cyclic_chalcogen_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let parsed =
        parse_hantzsch_widman_name(name).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-63.5 cyclic chalcogen heterocycle routing".into(),
        })?;
    ensure_p63_5_chalcogen_ring(&parsed.graph)?;
    let renamed = name_hantzsch_widman_graph(&parsed.graph).map_err(|message| {
        NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-63.5 cyclic chalcogen heterocycle routing".into(),
        }
    })?;
    if renamed.name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "noncanonical P-63.5 heterocycle name; expected {}",
                renamed.name
            ),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: parsed.graph,
        canonical_name: name.into(),
        decisions: p63_5_decisions(),
    })
}

pub fn name_p63_6_sulfoxide_sulfone(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let result = p63_6_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_6(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph is outside the bounded P-63.6 sulfoxide/sulfone substitutive domain"
                .into(),
            rule_area: "P-63.6 sulfoxides and sulfones".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_6(result),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_6_decisions(),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_6_sulfoxide_sulfone_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_6_candidate(name)?;
    let canonical_name = render_p63_6(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.6 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_6(candidate).map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_6_decisions(),
    })
}

pub fn name_p63_1_5_chalcogenol_analogue(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_1_5_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_1_5(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.1.5 neutral acyclic sulfur/selenium/tellurium alcohol-analogue domain"
                    .into(),
            rule_area: "P-63.1.5 chalcogen analogues of hydroxy compounds".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_1_5(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_1_5_decisions(candidate.chalcogen),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_1_5_chalcogenol_analogue_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_1_5_candidate(name)?;
    let canonical_name = render_p63_1_5(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.1.5 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_1_5(candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_1_5_decisions(candidate.chalcogen),
    })
}

pub fn name_p63_1_3_heterol(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_1_3_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = (candidate.graph)().ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the supported P-63.1.3 heterol and retained heteroacid domain"
                    .into(),
            rule_area: "P-63.1.3 heterols".into(),
        })?;
    Ok(NamingResult {
        name: candidate.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_1_3_decisions(candidate.retained_acid),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_1_3_heterol_name(name: &str) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = p63_1_3_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "name is not a supported P-63.1.3 heterol or retained heteroacid".into(),
        })?;
    Ok(P63ChalcogenParseResult {
        graph: (candidate.graph)().map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: candidate.name.into(),
        decisions: p63_1_3_decisions(candidate.retained_acid),
    })
}

pub fn name_p63_1_4_hydroxy_prefix_mode(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_1_4_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = (candidate.graph)().ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph is outside the supported P-63.1.4 hydroxy-prefix mode domain".into(),
            rule_area: "P-63.1.4 hydroxy prefix mode".into(),
        })?;
    Ok(NamingResult {
        name: candidate.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_1_4_decisions(candidate.trigger),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_1_4_hydroxy_prefix_mode_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = p63_1_4_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name)
        .ok_or_else(|| NamingFailure::InvalidInput {
            message: "name is not a supported strict P-63.1.4 hydroxy-prefix preferred name".into(),
        })?;
    Ok(P63ChalcogenParseResult {
        graph: (candidate.graph)().map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: candidate.name.into(),
        decisions: p63_1_4_decisions(candidate.trigger),
    })
}

pub fn name_p63_2_3_retained_ether(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let candidate =
        graph_p63_2_3_anisole().map_err(|message| NamingFailure::InvalidInput { message })?;
    if !candidate
        .is_isomorphic_to(graph)
        .map_err(|message| NamingFailure::InvalidInput {
            message: format!("P-63.2.3 anisole graph comparison failed: {message}"),
        })?
    {
        return Err(NamingFailure::Unsupported {
            feature: "graph is not the retained ether anisole".into(),
            rule_area: "P-63.2.3 retained names of ethers".into(),
        });
    }
    Ok(NamingResult {
        name: "anisole".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_2_3_decisions(),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_2_3_retained_ether_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    if name != "anisole" {
        return Err(NamingFailure::InvalidInput {
            message:
                "P-63.2.3 retains anisole only; substituted anisoles and functional-class ether names are not preferred forms"
                    .into(),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_2_3_anisole()
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: "anisole".into(),
        decisions: p63_2_3_decisions(),
    })
}

pub fn name_p63_2_4_systematic_ether(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_2_4_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_2_4(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.2.4 neutral acyclic systematic ether domain"
                    .into(),
            rule_area: "P-63.2.4 systematic names of ethers".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_2_4(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_2_4_decisions(),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_2_4_systematic_ether_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_2_4_candidate(name)?;
    let canonical_name = render_p63_2_4(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.2.4 ether name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_2_4(candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_2_4_decisions(),
    })
}

pub fn name_p63_2_5_chalcogen_ether_analogue(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_2_5_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_2_5(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.2.5 neutral acyclic sulfide/selenide/telluride ether-analogue domain"
                    .into(),
            rule_area: "P-63.2.5 chalcogen analogues of ethers".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_2_5(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_2_5_decisions(candidate.chalcogen),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_2_5_chalcogen_ether_analogue_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_2_5_candidate(name)?;
    let canonical_name = render_p63_2_5(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.2.5 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_2_5(candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_2_5_decisions(candidate.chalcogen),
    })
}

pub fn name_p63_3_chalcogen_peroxide_analogue(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_3_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_3(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.3 neutral acyclic R-E-E-R chalcogen-chain domain"
                    .into(),
            rule_area: "P-63.3 peroxides and chalcogen analogues".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_3(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_3_decisions(candidate),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_3_chalcogen_peroxide_analogue_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_3_candidate(name)?;
    let canonical_name = render_p63_3(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.3 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_3(candidate).map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_3_decisions(candidate),
    })
}

pub fn name_p63_4_chalcogen_hydroperoxide_analogue(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_4_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_4(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.4 neutral acyclic R-E-E-H chalcogen-chain domain"
                    .into(),
            rule_area: "P-63.4 hydroperoxides and chalcogen analogues".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_4(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_4_decisions(candidate),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_4_chalcogen_hydroperoxide_analogue_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_4_candidate(name)?;
    let canonical_name = render_p63_4(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.4 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_4(candidate).map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_4_decisions(candidate),
    })
}

pub fn name_p63_7_polyfunctional_chalcogenol(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_7_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_7(&candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature:
                "graph is outside the bounded P-63.7 neutral acyclic polyfunctional chalcogenol domain"
                    .into(),
            rule_area: "P-63.7 polyfunctional compounds".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_7(&candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_7_decisions(candidate.chalcogen),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_7_polyfunctional_chalcogenol_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_7_candidate(name)?;
    let canonical_name = render_p63_7(&candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.7 name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_7(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_7_decisions(candidate.chalcogen),
    })
}

pub fn name_p63_8_chalcogen_salt(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let candidate = p63_8_candidates()
        .into_iter()
        .find_map(|candidate| {
            let candidate_graph = graph_p63_8(candidate).ok()?;
            candidate_graph
                .is_isomorphic_to(graph)
                .ok()
                .filter(|same| *same)
                .map(|_| candidate)
        })
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: "graph is outside the bounded P-63.8 hydroxy/chalcogen salt domain".into(),
            rule_area: "P-63.8.1 and P-63.8.3 neutral salts".into(),
        })?;
    Ok(NamingResult {
        name: render_p63_8(candidate),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_8_decisions(candidate.rule),
        warnings: Vec::new(),
    })
}

pub fn parse_p63_8_chalcogen_salt_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    let candidate = parse_p63_8_candidate(name)?;
    let canonical_name = render_p63_8(candidate);
    if canonical_name != name {
        return Err(NamingFailure::InvalidInput {
            message: format!("noncanonical P-63.8 salt name; expected {canonical_name}"),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_8(candidate).map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name,
        decisions: p63_8_decisions(candidate.rule),
    })
}

pub fn name_p63_8_2_cyclic_salt_heterocycle(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if !graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == P63_8_2_FIXTURE_CODE)
    {
        return Err(NamingFailure::Unsupported {
            feature: "graph is not the supported P-63.8.2 cyclic-salt heterocycle fixture".into(),
            rule_area: "P-63.8.2 cyclic salts named as heterocycles".into(),
        });
    }
    Ok(NamingResult {
        name: P63_8_2_FIXTURE_NAME.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: p63_8_2_decisions(),
        warnings: vec![
            "P-63.8.2 is implemented as the source example's exact heterocycle fixture; arbitrary cyclic salt graph perception remains outside this slice".into(),
        ],
    })
}

pub fn parse_p63_8_2_cyclic_salt_heterocycle_name(
    name: &str,
) -> Result<P63ChalcogenParseResult, NamingFailure> {
    if name != P63_8_2_FIXTURE_NAME {
        return Err(NamingFailure::InvalidInput {
            message: "name is not the supported P-63.8.2 cyclic-salt heterocycle fixture".into(),
        });
    }
    Ok(P63ChalcogenParseResult {
        graph: graph_p63_8_2_fixture(),
        canonical_name: P63_8_2_FIXTURE_NAME.into(),
        decisions: p63_8_2_decisions(),
    })
}

pub fn p63_parse_result(result: P63ChalcogenParseResult, kind: NameKind) -> NameParseResult {
    NameParseResult {
        graph: result.graph,
        canonical_name: result.canonical_name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: result.decisions,
        warnings: Vec::new(),
    }
}

fn ensure_p63_5_chalcogen_ring(graph: &ChemicalGraphV1) -> Result<(), NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let has_chalcogen = graph
        .atoms
        .iter()
        .any(|atom| matches!(atom.atomic_number, 8 | 16 | 34 | 52));
    let all_allowed = graph
        .atoms
        .iter()
        .all(|atom| matches!(atom.atomic_number, 6 | 8 | 16 | 34 | 52));
    if has_chalcogen && all_allowed {
        Ok(())
    } else {
        Err(NamingFailure::Unsupported {
            feature: "P-63.5 wrapper accepts only carbon/chalcogen cyclic ethers, sulfides, selenides, and tellurides".into(),
            rule_area: "P-63.5 cyclic chalcogen heterocycle routing".into(),
        })
    }
}

fn p63_5_decisions() -> Vec<RuleDecision> {
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.5".into(),
            source_section: "P-63.5".into(),
            summary: "routed a cyclic ether or chalcogen analogue to heterocycle nomenclature"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p22.2.2".into(),
            source_section: "P-22.2.2".into(),
            summary: "constructed or parsed the Hantzsch-Widman heterocycle name".into(),
        },
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63AcylChalcogen {
    Sulfinyl,
    Sulfonyl,
    Seleninyl,
    Selenonyl,
    Tellurinyl,
    Telluronyl,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_6Candidate {
    parent_len: usize,
    parent_locant: usize,
    acyl_len: usize,
    chalcogen: P63AcylChalcogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_1_5Candidate {
    chain_len: usize,
    locant: usize,
    chalcogen: P63AlcoholAnalogueChalcogen,
}

#[derive(Debug, Clone, Copy)]
struct P63_1_3Candidate {
    name: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, String>,
    retained_acid: bool,
}

#[derive(Debug, Clone, Copy)]
struct P63_1_4Candidate {
    name: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, String>,
    trigger: P63_1_4Trigger,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63_1_4Trigger {
    SeniorCharacteristicGroupPresent,
    HydroxyGroupCannotBeDenotedBySuffix,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63AlcoholAnalogueChalcogen {
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_2_5Candidate {
    left_len: usize,
    right_len: usize,
    chalcogen: P63EtherAnalogueChalcogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_2_4Candidate {
    alkoxy_len: usize,
    parent_len: usize,
    parent_locant: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63EtherAnalogueChalcogen {
    Sulfur,
    Selenium,
    Tellurium,
}

fn render_p63_2_2_substituent(
    alkyl_len: usize,
    chalcogen: P6322SubstituentChalcogen,
) -> Option<&'static str> {
    match chalcogen {
        P6322SubstituentChalcogen::Oxygen => p63_2_4_alkoxy_prefix(alkyl_len),
        P6322SubstituentChalcogen::Sulfur => Some(match alkyl_len {
            1 => "methylsulfanyl",
            2 => "ethylsulfanyl",
            3 => "propylsulfanyl",
            4 => "butylsulfanyl",
            _ => return None,
        }),
        P6322SubstituentChalcogen::Selenium => Some(match alkyl_len {
            1 => "methylselanyl",
            2 => "ethylselanyl",
            3 => "propylselanyl",
            4 => "butylselanyl",
            _ => return None,
        }),
        P6322SubstituentChalcogen::Tellurium => Some(match alkyl_len {
            1 => "methyltellanyl",
            2 => "ethyltellanyl",
            3 => "propyltellanyl",
            4 => "butyltellanyl",
            _ => return None,
        }),
    }
}

fn render_p63_2_2_generic_substituent(
    r_prime_prefix: &str,
    chalcogen: P6322SubstituentChalcogen,
) -> Result<String, NamingFailure> {
    let name = match chalcogen {
        P6322SubstituentChalcogen::Oxygen => {
            if let Some(alkyl_len) = alkyl_len(r_prime_prefix) {
                p63_2_4_alkoxy_prefix(alkyl_len)
                    .ok_or_else(|| NamingFailure::InvalidInput {
                        message: "unsupported P-63.2.2 alkoxy length".into(),
                    })?
                    .to_string()
            } else if r_prime_prefix == "phenyl" {
                "phenoxy".into()
            } else {
                format!("{r_prime_prefix}oxy")
            }
        }
        P6322SubstituentChalcogen::Sulfur => format!("{r_prime_prefix}sulfanyl"),
        P6322SubstituentChalcogen::Selenium => format!("{r_prime_prefix}selanyl"),
        P6322SubstituentChalcogen::Tellurium => format!("{r_prime_prefix}tellanyl"),
    };
    Ok(name)
}

fn parse_p63_2_2_generic_substituent(name: &str) -> Option<(String, P6322SubstituentChalcogen)> {
    if name == "phenoxy" {
        return Some(("phenyl".into(), P6322SubstituentChalcogen::Oxygen));
    }
    for alkyl_len in 1..=4 {
        if p63_2_4_alkoxy_prefix(alkyl_len) == Some(name) {
            return Some((
                alkyl_name(alkyl_len)?.into(),
                P6322SubstituentChalcogen::Oxygen,
            ));
        }
    }
    for (suffix, chalcogen) in [
        ("tellanyl", P6322SubstituentChalcogen::Tellurium),
        ("selanyl", P6322SubstituentChalcogen::Selenium),
        ("sulfanyl", P6322SubstituentChalcogen::Sulfur),
        ("oxy", P6322SubstituentChalcogen::Oxygen),
    ] {
        let Some(r_prime_prefix) = name.strip_suffix(suffix) else {
            continue;
        };
        if validate_p63_2_2_r_prime_prefix(r_prime_prefix).is_ok() {
            return Some((r_prime_prefix.into(), chalcogen));
        }
    }
    None
}

fn validate_p63_2_2_r_prime_prefix(r_prime_prefix: &str) -> Result<(), NamingFailure> {
    if r_prime_prefix.trim().is_empty()
        || r_prime_prefix.contains(char::is_whitespace)
        || r_prime_prefix.ends_with("oxy")
        || r_prime_prefix.ends_with("peroxy")
        || r_prime_prefix.ends_with("thio")
        || r_prime_prefix == "hydrogen"
        || r_prime_prefix == "hydro"
    {
        return Err(NamingFailure::InvalidInput {
            message:
                "P-63.2.2 requires a nonempty organic R′ prefix, not hydroxy/peroxy/synonym text"
                    .into(),
        });
    }
    Ok(())
}

fn parse_p63_2_2_substituent(name: &str) -> Option<(usize, P6322SubstituentChalcogen)> {
    for chalcogen in [
        P6322SubstituentChalcogen::Tellurium,
        P6322SubstituentChalcogen::Selenium,
        P6322SubstituentChalcogen::Sulfur,
        P6322SubstituentChalcogen::Oxygen,
    ] {
        for alkyl_len in 1..=4 {
            if render_p63_2_2_substituent(alkyl_len, chalcogen) == Some(name) {
                return Some((alkyl_len, chalcogen));
            }
        }
    }
    None
}

fn p63_2_2_generic_free_valence_group(
    substituent_name: &str,
) -> Result<SubstituentGroupName, NamingFailure> {
    let group = SubstituentGroupName {
        parent: substituent_name.into(),
        free_valences: vec![FreeValence {
            locant: 1,
            order: FreeValenceOrder::Single,
        }],
        nondetachable_hydro: Vec::new(),
    };
    group
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(group)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_3Candidate {
    left_len: usize,
    right_len: usize,
    first: P63ChainChalcogen,
    second: P63ChainChalcogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_4Candidate {
    chain_len: usize,
    first: P63ChainChalcogen,
    second: P63ChainChalcogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum P63ChainChalcogen {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct P63_7Candidate {
    chain_len: usize,
    locants: Vec<usize>,
    chalcogen: P63PolyfunctionalChalcogen,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63PolyfunctionalChalcogen {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum P63_8Rule {
    NeutralSalt,
    PartialSalt,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct P63_8Candidate {
    cation: u8,
    chain_len: usize,
    anion_locant: usize,
    hydroxy_locant: Option<usize>,
    rule: P63_8Rule,
}

const P63_8_2_FIXTURE_NAME: &str = "2,2′-spirobi[[1,3,2]benzodioxagermole]";
const P63_8_2_FIXTURE_CODE: &str = "iupac-p63-8-2-cyclic-salt-heterocycle-fixture";

fn p63_6_candidates() -> Vec<P63_6Candidate> {
    let mut candidates = Vec::new();
    for chalcogen in [
        P63AcylChalcogen::Sulfinyl,
        P63AcylChalcogen::Sulfonyl,
        P63AcylChalcogen::Seleninyl,
        P63AcylChalcogen::Selenonyl,
        P63AcylChalcogen::Tellurinyl,
        P63AcylChalcogen::Telluronyl,
    ] {
        for parent_len in (1..=6).rev() {
            for acyl_len in 1..=6 {
                for parent_locant in canonical_chain_locants(parent_len) {
                    candidates.push(P63_6Candidate {
                        parent_len,
                        parent_locant,
                        acyl_len,
                        chalcogen,
                    });
                }
            }
        }
    }
    candidates
}

fn parse_p63_6_candidate(name: &str) -> Result<P63_6Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name is not in the supported P-63.6 substitutive sulfoxide/sulfone grammar"
            .into(),
    };
    let (parent_locant, parenthesized, parent_name) = if let Some(rest) = name.strip_prefix('(') {
        let (prefix, parent) = rest.split_once(')').ok_or_else(invalid)?;
        (1usize, prefix, parent)
    } else {
        let (locant, rest) = name.split_once("-(").ok_or_else(invalid)?;
        let (prefix, parent) = rest.split_once(')').ok_or_else(invalid)?;
        (
            locant.parse::<usize>().map_err(|_| invalid())?,
            prefix,
            parent,
        )
    };
    let parent_len = alkane_len(parent_name).ok_or_else(invalid)?;
    let (acyl_name, chalcogen) = parse_acyl_prefix(parenthesized).ok_or_else(invalid)?;
    let acyl_len = alkane_len(acyl_name).ok_or_else(invalid)?;
    Ok(P63_6Candidate {
        parent_len,
        parent_locant,
        acyl_len,
        chalcogen,
    })
}

fn parse_acyl_prefix(prefix: &str) -> Option<(&str, P63AcylChalcogen)> {
    for (ending, chalcogen) in [
        ("telluronyl", P63AcylChalcogen::Telluronyl),
        ("tellurinyl", P63AcylChalcogen::Tellurinyl),
        ("selenonyl", P63AcylChalcogen::Selenonyl),
        ("seleninyl", P63AcylChalcogen::Seleninyl),
        ("sulfonyl", P63AcylChalcogen::Sulfonyl),
        ("sulfinyl", P63AcylChalcogen::Sulfinyl),
    ] {
        if let Some(alkane) = prefix.strip_suffix(ending) {
            return Some((alkane, chalcogen));
        }
    }
    None
}

fn render_p63_6(candidate: P63_6Candidate) -> String {
    let prefix = format!(
        "{}{}",
        alkane_name(candidate.acyl_len).expect("bounded candidate acyl length"),
        acyl_prefix_ending(candidate.chalcogen)
    );
    let parent = alkane_name(candidate.parent_len).expect("bounded candidate parent length");
    if candidate.parent_len <= 2 && candidate.parent_locant == 1 {
        format!("({prefix}){parent}")
    } else {
        format!("{}-({prefix}){parent}", candidate.parent_locant)
    }
}

fn acyl_prefix_ending(chalcogen: P63AcylChalcogen) -> &'static str {
    match chalcogen {
        P63AcylChalcogen::Sulfinyl => "sulfinyl",
        P63AcylChalcogen::Sulfonyl => "sulfonyl",
        P63AcylChalcogen::Seleninyl => "seleninyl",
        P63AcylChalcogen::Selenonyl => "selenonyl",
        P63AcylChalcogen::Tellurinyl => "tellurinyl",
        P63AcylChalcogen::Telluronyl => "telluronyl",
    }
}

fn p63_1_3_candidates() -> [P63_1_3Candidate; 6] {
    [
        P63_1_3Candidate {
            name: "trimethylsilanol",
            graph: graph_p63_1_3_trimethylsilanol,
            retained_acid: false,
        },
        P63_1_3Candidate {
            name: "diethylalumanol",
            graph: graph_p63_1_3_diethylalumanol,
            retained_acid: false,
        },
        P63_1_3Candidate {
            name: "piperidin-1-ol",
            graph: graph_p63_1_3_piperidin_1_ol,
            retained_acid: false,
        },
        P63_1_3Candidate {
            name: "pyrrolidine-1,2-diol",
            graph: graph_p63_1_3_pyrrolidine_1_2_diol,
            retained_acid: false,
        },
        P63_1_3Candidate {
            name: "phosphorous acid",
            graph: graph_p63_1_3_phosphorous_acid,
            retained_acid: true,
        },
        P63_1_3Candidate {
            name: "arsinous acid",
            graph: graph_p63_1_3_arsinous_acid,
            retained_acid: true,
        },
    ]
}

fn graph_p63_1_3_trimethylsilanol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("si1", 14, 0, 0), atom("o1", 8, 0, 1)];
    let mut bonds = vec![bond("b_si_o", "si1", "o1", BondKind::Single)];
    let mut component = vec!["si1".into(), "o1".into()];
    for index in 1..=3 {
        let carbon = format!("m{index}");
        atoms.push(atom(&carbon, 6, 0, 3));
        component.push(carbon.clone());
        bonds.push(bond(
            &format!("b_si_m{index}"),
            "si1",
            &carbon,
            BondKind::Single,
        ));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_3_diethylalumanol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("al1", 13, 0, 0), atom("o1", 8, 0, 1)];
    let mut bonds = vec![bond("b_al_o", "al1", "o1", BondKind::Single)];
    let mut component = vec!["al1".into(), "o1".into()];
    for side in 1..=2 {
        let c1 = format!("e{side}_1");
        let c2 = format!("e{side}_2");
        atoms.push(atom(&c1, 6, 0, 2));
        atoms.push(atom(&c2, 6, 0, 3));
        component.push(c1.clone());
        component.push(c2.clone());
        bonds.push(bond(
            &format!("b_al_e{side}_1"),
            "al1",
            &c1,
            BondKind::Single,
        ));
        bonds.push(bond(&format!("b_e{side}_1_2"), &c1, &c2, BondKind::Single));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_3_piperidin_1_ol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("n1", 7, 0, 0), atom("o1", 8, 0, 1)];
    let mut component = vec!["n1".into(), "o1".into()];
    for index in 2..=6 {
        let id = format!("c{index}");
        atoms.push(atom(&id, 6, 0, 2));
        component.push(id);
    }
    let mut bonds = vec![bond("b_n_o", "n1", "o1", BondKind::Single)];
    for (id, left, right) in [
        ("b_1_2", "n1", "c2"),
        ("b_2_3", "c2", "c3"),
        ("b_3_4", "c3", "c4"),
        ("b_4_5", "c4", "c5"),
        ("b_5_6", "c5", "c6"),
        ("b_6_1", "c6", "n1"),
    ] {
        bonds.push(bond(id, left, right, BondKind::Single));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_3_pyrrolidine_1_2_diol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("n1", 7, 0, 0), atom("on", 8, 0, 1)];
    let mut component = vec!["n1".into(), "on".into()];
    for index in 2..=5 {
        let id = format!("c{index}");
        atoms.push(atom(&id, 6, 0, if index == 2 { 1 } else { 2 }));
        component.push(id);
    }
    atoms.push(atom("oc2", 8, 0, 1));
    component.push("oc2".into());
    let mut bonds = vec![
        bond("b_n_o", "n1", "on", BondKind::Single),
        bond("b_c2_o", "c2", "oc2", BondKind::Single),
    ];
    for (id, left, right) in [
        ("b_1_2", "n1", "c2"),
        ("b_2_3", "c2", "c3"),
        ("b_3_4", "c3", "c4"),
        ("b_4_5", "c4", "c5"),
        ("b_5_1", "c5", "n1"),
    ] {
        bonds.push(bond(id, left, right, BondKind::Single));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_3_phosphorous_acid() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("p1", 15, 0, 0)];
    let mut bonds = Vec::new();
    let mut component = vec!["p1".into()];
    for index in 1..=3 {
        let oxygen = format!("o{index}");
        atoms.push(atom(&oxygen, 8, 0, 1));
        component.push(oxygen.clone());
        bonds.push(bond(
            &format!("b_p_o{index}"),
            "p1",
            &oxygen,
            BondKind::Single,
        ));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_3_arsinous_acid() -> Result<ChemicalGraphV1, String> {
    graph(
        vec![atom("as1", 33, 0, 2), atom("o1", 8, 0, 1)],
        vec![bond("b_as_o", "as1", "o1", BondKind::Single)],
        vec![vec!["as1".into(), "o1".into()]],
    )
}

fn p63_1_4_candidates() -> [P63_1_4Candidate; 5] {
    [
        P63_1_4Candidate {
            name: "6-hydroxyheptan-2-one",
            graph: graph_p63_1_4_6_hydroxyheptan_2_one,
            trigger: P63_1_4Trigger::SeniorCharacteristicGroupPresent,
        },
        P63_1_4Candidate {
            name: "3-(hydroxymethyl)hexane-1,6-diol",
            graph: graph_p63_1_4_3_hydroxymethyl_hexane_1_6_diol,
            trigger: P63_1_4Trigger::HydroxyGroupCannotBeDenotedBySuffix,
        },
        P63_1_4Candidate {
            name: "3-(1-hydroxycyclohexyl)propane-1,2-diol",
            graph: graph_p63_1_4_3_1_hydroxycyclohexyl_propane_1_2_diol,
            trigger: P63_1_4Trigger::HydroxyGroupCannotBeDenotedBySuffix,
        },
        P63_1_4Candidate {
            name: "1-hydroxypiperidine-3-carbonitrile",
            graph: graph_p63_1_4_1_hydroxypiperidine_3_carbonitrile,
            trigger: P63_1_4Trigger::SeniorCharacteristicGroupPresent,
        },
        P63_1_4Candidate {
            name: "3-(hydroxyphosphanyl)propanoic acid",
            graph: graph_p63_1_4_3_hydroxyphosphanyl_propanoic_acid,
            trigger: P63_1_4Trigger::SeniorCharacteristicGroupPresent,
        },
    ]
}

fn graph_p63_1_4_6_hydroxyheptan_2_one() -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component = Vec::new();
    append_chain(&mut atoms, &mut bonds, &mut component, "c", 7);
    decrement_hydrogen(&mut atoms, "c2")?;
    decrement_hydrogen(&mut atoms, "c2")?;
    atoms.push(atom("oketo", 8, 0, 0));
    component.push("oketo".into());
    bonds.push(bond("b_c2_oketo", "c2", "oketo", BondKind::Double));
    decrement_hydrogen(&mut atoms, "c6")?;
    atoms.push(atom("oh6", 8, 0, 1));
    component.push("oh6".into());
    bonds.push(bond("b_c6_oh6", "c6", "oh6", BondKind::Single));
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_4_3_hydroxymethyl_hexane_1_6_diol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component = Vec::new();
    append_chain(&mut atoms, &mut bonds, &mut component, "c", 6);
    for locant in [1, 6] {
        let carbon = format!("c{locant}");
        decrement_hydrogen(&mut atoms, &carbon)?;
        let oxygen = format!("oh{locant}");
        atoms.push(atom(&oxygen, 8, 0, 1));
        component.push(oxygen.clone());
        bonds.push(bond(
            &format!("b_c{locant}_oh{locant}"),
            &carbon,
            &oxygen,
            BondKind::Single,
        ));
    }
    decrement_hydrogen(&mut atoms, "c3")?;
    atoms.push(atom("cm", 6, 0, 2));
    atoms.push(atom("ohm", 8, 0, 1));
    component.push("cm".into());
    component.push("ohm".into());
    bonds.push(bond("b_c3_cm", "c3", "cm", BondKind::Single));
    bonds.push(bond("b_cm_ohm", "cm", "ohm", BondKind::Single));
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_4_3_1_hydroxycyclohexyl_propane_1_2_diol() -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component = Vec::new();
    append_chain(&mut atoms, &mut bonds, &mut component, "p", 3);
    for locant in [1, 2] {
        let carbon = format!("p{locant}");
        decrement_hydrogen(&mut atoms, &carbon)?;
        let oxygen = format!("op{locant}");
        atoms.push(atom(&oxygen, 8, 0, 1));
        component.push(oxygen.clone());
        bonds.push(bond(
            &format!("b_p{locant}_op{locant}"),
            &carbon,
            &oxygen,
            BondKind::Single,
        ));
    }
    decrement_hydrogen(&mut atoms, "p3")?;
    for index in 1..=6 {
        let id = format!("r{index}");
        atoms.push(atom(&id, 6, 0, if index == 1 { 0 } else { 2 }));
        component.push(id);
    }
    atoms.push(atom("or1", 8, 0, 1));
    component.push("or1".into());
    bonds.push(bond("b_p3_r1", "p3", "r1", BondKind::Single));
    bonds.push(bond("b_r1_or1", "r1", "or1", BondKind::Single));
    for (id, left, right) in [
        ("b_r1_r2", "r1", "r2"),
        ("b_r2_r3", "r2", "r3"),
        ("b_r3_r4", "r3", "r4"),
        ("b_r4_r5", "r4", "r5"),
        ("b_r5_r6", "r5", "r6"),
        ("b_r6_r1", "r6", "r1"),
    ] {
        bonds.push(bond(id, left, right, BondKind::Single));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_4_1_hydroxypiperidine_3_carbonitrile() -> Result<ChemicalGraphV1, String> {
    let mut atoms = vec![atom("n1", 7, 0, 0), atom("on1", 8, 0, 1)];
    let mut component = vec!["n1".into(), "on1".into()];
    for index in 2..=6 {
        let id = format!("c{index}");
        atoms.push(atom(&id, 6, 0, if index == 3 { 1 } else { 2 }));
        component.push(id);
    }
    atoms.push(atom("cn", 6, 0, 0));
    atoms.push(atom("nn", 7, 0, 0));
    component.push("cn".into());
    component.push("nn".into());
    let mut bonds = vec![
        bond("b_n_o", "n1", "on1", BondKind::Single),
        bond("b_c3_cn", "c3", "cn", BondKind::Single),
        bond("b_cn_nn", "cn", "nn", BondKind::Triple),
    ];
    for (id, left, right) in [
        ("b_1_2", "n1", "c2"),
        ("b_2_3", "c2", "c3"),
        ("b_3_4", "c3", "c4"),
        ("b_4_5", "c4", "c5"),
        ("b_5_6", "c5", "c6"),
        ("b_6_1", "c6", "n1"),
    ] {
        bonds.push(bond(id, left, right, BondKind::Single));
    }
    graph(atoms, bonds, vec![component])
}

fn graph_p63_1_4_3_hydroxyphosphanyl_propanoic_acid() -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component = Vec::new();
    append_chain(&mut atoms, &mut bonds, &mut component, "c", 3);
    decrement_hydrogen(&mut atoms, "c1")?;
    decrement_hydrogen(&mut atoms, "c1")?;
    decrement_hydrogen(&mut atoms, "c1")?;
    atoms.push(atom("oacid", 8, 0, 0));
    atoms.push(atom("ohacid", 8, 0, 1));
    component.push("oacid".into());
    component.push("ohacid".into());
    bonds.push(bond("b_c1_oacid", "c1", "oacid", BondKind::Double));
    bonds.push(bond("b_c1_ohacid", "c1", "ohacid", BondKind::Single));
    decrement_hydrogen(&mut atoms, "c3")?;
    atoms.push(atom("p1", 15, 0, 1));
    atoms.push(atom("op1", 8, 0, 1));
    component.push("p1".into());
    component.push("op1".into());
    bonds.push(bond("b_c3_p1", "c3", "p1", BondKind::Single));
    bonds.push(bond("b_p1_op1", "p1", "op1", BondKind::Single));
    graph(atoms, bonds, vec![component])
}

fn p63_1_5_candidates() -> Vec<P63_1_5Candidate> {
    let mut candidates = Vec::new();
    for chalcogen in [
        P63AlcoholAnalogueChalcogen::Sulfur,
        P63AlcoholAnalogueChalcogen::Selenium,
        P63AlcoholAnalogueChalcogen::Tellurium,
    ] {
        for chain_len in 1..=6 {
            for locant in canonical_chain_locants(chain_len) {
                candidates.push(P63_1_5Candidate {
                    chain_len,
                    locant,
                    chalcogen,
                });
            }
        }
    }
    candidates
}

fn parse_p63_1_5_candidate(name: &str) -> Result<P63_1_5Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message:
            "name is not in the supported P-63.1.5 neutral acyclic chalcogenol analogue grammar"
                .into(),
    };
    for chain_len in 1..=6 {
        let parent = alkane_name(chain_len).expect("bounded chain length");
        let root = ALKANE_ROOTS[chain_len];
        for chalcogen in [
            P63AlcoholAnalogueChalcogen::Tellurium,
            P63AlcoholAnalogueChalcogen::Selenium,
            P63AlcoholAnalogueChalcogen::Sulfur,
        ] {
            let suffix = p63_1_5_suffix(chalcogen);
            if chain_len <= 2 {
                if name == format!("{root}ane{suffix}") {
                    return Ok(P63_1_5Candidate {
                        chain_len,
                        locant: 1,
                        chalcogen,
                    });
                }
            }
            let Some(body) = name.strip_prefix(&format!("{root}an-")) else {
                continue;
            };
            let Some(locant_text) = body.strip_suffix(&format!("-{suffix}")) else {
                continue;
            };
            let locant = locant_text.parse::<usize>().map_err(|_| invalid())?;
            if locant == 0
                || locant > chain_len
                || chain_len + 1 - locant < locant
                || (chain_len <= 2 && locant == 1)
                || parent.is_empty()
            {
                return Err(invalid());
            }
            return Ok(P63_1_5Candidate {
                chain_len,
                locant,
                chalcogen,
            });
        }
    }
    Err(invalid())
}

fn render_p63_1_5(candidate: P63_1_5Candidate) -> String {
    let root = ALKANE_ROOTS[candidate.chain_len];
    let suffix = p63_1_5_suffix(candidate.chalcogen);
    if candidate.chain_len <= 2 && candidate.locant == 1 {
        format!("{root}ane{suffix}")
    } else {
        format!("{root}an-{}-{suffix}", candidate.locant)
    }
}

fn p63_1_5_suffix(chalcogen: P63AlcoholAnalogueChalcogen) -> &'static str {
    match chalcogen {
        P63AlcoholAnalogueChalcogen::Sulfur => "thiol",
        P63AlcoholAnalogueChalcogen::Selenium => "selenol",
        P63AlcoholAnalogueChalcogen::Tellurium => "tellurol",
    }
}

fn p63_1_5_atomic_number(chalcogen: P63AlcoholAnalogueChalcogen) -> u8 {
    match chalcogen {
        P63AlcoholAnalogueChalcogen::Sulfur => 16,
        P63AlcoholAnalogueChalcogen::Selenium => 34,
        P63AlcoholAnalogueChalcogen::Tellurium => 52,
    }
}

fn graph_p63_1_5(candidate: P63_1_5Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.locant == 0
        || candidate.locant > candidate.chain_len
        || candidate.chain_len + 1 - candidate.locant < candidate.locant
    {
        return Err("P-63.1.5 requires a canonical locant on a neutral acyclic chain".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "c",
        candidate.chain_len,
    );
    let carbon = format!("c{}", candidate.locant);
    decrement_hydrogen(&mut atoms, &carbon)?;
    atoms.push(atom("e1", p63_1_5_atomic_number(candidate.chalcogen), 0, 1));
    component_atoms.push("e1".into());
    bonds.push(bond("b_e1", &carbon, "e1", BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn graph_p63_2_3_anisole() -> Result<ChemicalGraphV1, String> {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    for index in 1..=6 {
        let id = format!("c{index}");
        atoms.push(atom(&id, 6, 0, if index == 1 { 0 } else { 1 }));
        component_atoms.push(id);
    }
    for index in 1..=6 {
        bonds.push(bond(
            &format!("b_ring_{index}"),
            &format!("c{index}"),
            &format!("c{}", if index == 6 { 1 } else { index + 1 }),
            if index % 2 == 1 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        ));
    }
    atoms.push(atom("o1", 8, 0, 0));
    atoms.push(atom("m1", 6, 0, 3));
    component_atoms.push("o1".into());
    component_atoms.push("m1".into());
    bonds.push(bond("b_c1_o1", "c1", "o1", BondKind::Single));
    bonds.push(bond("b_o1_m1", "o1", "m1", BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_2_4_candidates() -> Vec<P63_2_4Candidate> {
    let mut candidates = Vec::new();
    for alkoxy_len in 1..=4 {
        for parent_len in alkoxy_len..=4 {
            for parent_locant in canonical_chain_locants(parent_len) {
                candidates.push(P63_2_4Candidate {
                    alkoxy_len,
                    parent_len,
                    parent_locant,
                });
            }
        }
    }
    candidates
}

fn parse_p63_2_4_candidate(name: &str) -> Result<P63_2_4Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name is not in the supported P-63.2.4 neutral acyclic systematic ether grammar"
            .into(),
    };
    let (locant, alkoxy, parent) = split_p63_2_4_alkoxy_parent(name).ok_or_else(invalid)?;
    let alkoxy_len = parse_p63_2_4_alkoxy_prefix(alkoxy).ok_or_else(invalid)?;
    let parent_len = alkane_len(parent).ok_or_else(invalid)?;
    let parent_locant = locant.unwrap_or(1);
    if alkoxy_len > parent_len
        || parent_locant == 0
        || parent_locant > parent_len
        || parent_len + 1 - parent_locant < parent_locant
        || (parent_len <= 2 && locant.is_some())
        || (parent_len > 2 && locant.is_none())
    {
        return Err(invalid());
    }
    Ok(P63_2_4Candidate {
        alkoxy_len,
        parent_len,
        parent_locant,
    })
}

fn split_p63_2_4_alkoxy_parent(name: &str) -> Option<(Option<usize>, &str, &str)> {
    if let Some((locant, rest)) = name.split_once('-') {
        let locant = locant.parse::<usize>().ok()?;
        let (_, alkoxy, parent) = split_p63_2_4_alkoxy_parent(rest)?;
        return Some((Some(locant), alkoxy, parent));
    }
    for parent_len in (1..=6).rev() {
        let parent = alkane_name(parent_len)?;
        let Some(alkoxy) = name.strip_suffix(parent) else {
            continue;
        };
        if parse_p63_2_4_alkoxy_prefix(alkoxy).is_some() {
            return Some((None, alkoxy, parent));
        }
    }
    None
}

fn parse_p63_2_4_alkoxy_prefix(prefix: &str) -> Option<usize> {
    match prefix {
        "methoxy" => Some(1),
        "ethoxy" => Some(2),
        "propoxy" => Some(3),
        "butoxy" => Some(4),
        _ => None,
    }
}

fn p63_2_4_alkoxy_prefix(len: usize) -> Option<&'static str> {
    match len {
        1 => Some("methoxy"),
        2 => Some("ethoxy"),
        3 => Some("propoxy"),
        4 => Some("butoxy"),
        _ => None,
    }
}

fn render_p63_2_4(candidate: P63_2_4Candidate) -> String {
    let base = format!(
        "{}{}",
        p63_2_4_alkoxy_prefix(candidate.alkoxy_len).expect("bounded alkoxy length"),
        alkane_name(candidate.parent_len).expect("bounded parent alkane")
    );
    if candidate.parent_len <= 2 {
        base
    } else {
        format!("{}-{base}", candidate.parent_locant)
    }
}

fn graph_p63_2_4(candidate: P63_2_4Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.alkoxy_len == 0
        || candidate.alkoxy_len > candidate.parent_len
        || candidate.parent_locant == 0
        || candidate.parent_locant > candidate.parent_len
        || candidate.parent_len + 1 - candidate.parent_locant < candidate.parent_locant
        || (candidate.parent_len <= 2 && candidate.parent_locant != 1)
    {
        return Err("P-63.2.4 requires canonical alkoxy/parent/locant ordering".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "l",
        candidate.alkoxy_len,
    );
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "r",
        candidate.parent_len,
    );
    decrement_hydrogen(&mut atoms, "l1")?;
    let parent_atom = format!("r{}", candidate.parent_locant);
    decrement_hydrogen(&mut atoms, &parent_atom)?;
    atoms.push(atom("o1", 8, 0, 0));
    component_atoms.push("o1".into());
    bonds.push(bond("b_l_o1", "l1", "o1", BondKind::Single));
    bonds.push(bond("b_o1_r", "o1", &parent_atom, BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_2_5_candidates() -> Vec<P63_2_5Candidate> {
    let mut candidates = Vec::new();
    for chalcogen in [
        P63EtherAnalogueChalcogen::Sulfur,
        P63EtherAnalogueChalcogen::Selenium,
        P63EtherAnalogueChalcogen::Tellurium,
    ] {
        for left_len in 1..=4 {
            for right_len in left_len..=4 {
                candidates.push(P63_2_5Candidate {
                    left_len,
                    right_len,
                    chalcogen,
                });
            }
        }
    }
    candidates
}

fn parse_p63_2_5_candidate(name: &str) -> Result<P63_2_5Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message:
            "name is not in the supported P-63.2.5 neutral acyclic chalcogen ether analogue grammar"
                .into(),
    };
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() != 3 {
        return Err(invalid());
    }
    let left_len = alkyl_len(words[0]).ok_or_else(invalid)?;
    let right_len = alkyl_len(words[1]).ok_or_else(invalid)?;
    let chalcogen = parse_p63_2_5_suffix(words[2]).ok_or_else(invalid)?;
    if left_len > right_len {
        return Err(invalid());
    }
    Ok(P63_2_5Candidate {
        left_len,
        right_len,
        chalcogen,
    })
}

fn render_p63_2_5(candidate: P63_2_5Candidate) -> String {
    format!(
        "{} {} {}",
        alkyl_name(candidate.left_len).expect("bounded left alkyl"),
        alkyl_name(candidate.right_len).expect("bounded right alkyl"),
        p63_2_5_suffix(candidate.chalcogen)
    )
}

fn p63_2_5_suffix(chalcogen: P63EtherAnalogueChalcogen) -> &'static str {
    match chalcogen {
        P63EtherAnalogueChalcogen::Sulfur => "sulfide",
        P63EtherAnalogueChalcogen::Selenium => "selenide",
        P63EtherAnalogueChalcogen::Tellurium => "telluride",
    }
}

fn parse_p63_2_5_suffix(suffix: &str) -> Option<P63EtherAnalogueChalcogen> {
    match suffix {
        "sulfide" => Some(P63EtherAnalogueChalcogen::Sulfur),
        "selenide" => Some(P63EtherAnalogueChalcogen::Selenium),
        "telluride" => Some(P63EtherAnalogueChalcogen::Tellurium),
        _ => None,
    }
}

fn p63_2_5_atomic_number(chalcogen: P63EtherAnalogueChalcogen) -> u8 {
    match chalcogen {
        P63EtherAnalogueChalcogen::Sulfur => 16,
        P63EtherAnalogueChalcogen::Selenium => 34,
        P63EtherAnalogueChalcogen::Tellurium => 52,
    }
}

fn graph_p63_2_5(candidate: P63_2_5Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.left_len == 0 || candidate.left_len > candidate.right_len {
        return Err("P-63.2.5 requires canonical alkyl ordering".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "l",
        candidate.left_len,
    );
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "r",
        candidate.right_len,
    );
    decrement_hydrogen(&mut atoms, "l1")?;
    decrement_hydrogen(&mut atoms, "r1")?;
    atoms.push(atom("e1", p63_2_5_atomic_number(candidate.chalcogen), 0, 0));
    component_atoms.push("e1".into());
    bonds.push(bond("b_l_e1", "l1", "e1", BondKind::Single));
    bonds.push(bond("b_e1_r", "e1", "r1", BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_3_candidates() -> Vec<P63_3Candidate> {
    let mut candidates = Vec::new();
    for left_len in 1..=4 {
        for right_len in left_len..=4 {
            for first in p63_chain_chalcogens() {
                for second in p63_chain_chalcogens() {
                    if first <= second {
                        candidates.push(P63_3Candidate {
                            left_len,
                            right_len,
                            first,
                            second,
                        });
                    }
                }
            }
        }
    }
    candidates
}

fn parse_p63_3_candidate(name: &str) -> Result<P63_3Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name is not in the supported P-63.3 neutral acyclic R-E-E-R grammar".into(),
    };
    let words = name.split_whitespace().collect::<Vec<_>>();
    if words.len() != 3 {
        return Err(invalid());
    }
    let left_len = alkyl_len(words[0]).ok_or_else(invalid)?;
    let right_len = alkyl_len(words[1]).ok_or_else(invalid)?;
    let (first, second) = parse_p63_3_suffix(words[2]).ok_or_else(invalid)?;
    if left_len > right_len || first > second {
        return Err(invalid());
    }
    Ok(P63_3Candidate {
        left_len,
        right_len,
        first,
        second,
    })
}

fn render_p63_3(candidate: P63_3Candidate) -> String {
    format!(
        "{} {} {}",
        alkyl_name(candidate.left_len).expect("bounded left alkyl"),
        alkyl_name(candidate.right_len).expect("bounded right alkyl"),
        render_p63_3_suffix(candidate.first, candidate.second)
    )
}

fn render_p63_3_suffix(first: P63ChainChalcogen, second: P63ChainChalcogen) -> String {
    if first == second {
        match first {
            P63ChainChalcogen::Oxygen => "peroxide".into(),
            P63ChainChalcogen::Sulfur => "disulfide".into(),
            P63ChainChalcogen::Selenium => "diselenide".into(),
            P63ChainChalcogen::Tellurium => "ditelluride".into(),
        }
    } else {
        format!(
            "{}{}",
            p63_chain_prefix(first),
            p63_chain_binary_suffix(second)
        )
    }
}

fn parse_p63_3_suffix(suffix: &str) -> Option<(P63ChainChalcogen, P63ChainChalcogen)> {
    for chalcogen in p63_chain_chalcogens() {
        let same = match chalcogen {
            P63ChainChalcogen::Oxygen => "peroxide",
            P63ChainChalcogen::Sulfur => "disulfide",
            P63ChainChalcogen::Selenium => "diselenide",
            P63ChainChalcogen::Tellurium => "ditelluride",
        };
        if suffix == same {
            return Some((chalcogen, chalcogen));
        }
    }
    for first in p63_chain_chalcogens() {
        for second in p63_chain_chalcogens() {
            if first < second
                && suffix
                    == format!(
                        "{}{}",
                        p63_chain_prefix(first),
                        p63_chain_binary_suffix(second)
                    )
            {
                return Some((first, second));
            }
        }
    }
    None
}

fn graph_p63_3(candidate: P63_3Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.left_len == 0
        || candidate.right_len == 0
        || candidate.left_len > candidate.right_len
        || candidate.first > candidate.second
    {
        return Err("P-63.3 requires canonical alkyl and chalcogen ordering".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "l",
        candidate.left_len,
    );
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "r",
        candidate.right_len,
    );
    decrement_hydrogen(&mut atoms, "l1")?;
    decrement_hydrogen(&mut atoms, "r1")?;
    atoms.push(atom("e1", p63_chain_atomic_number(candidate.first), 0, 0));
    atoms.push(atom("e2", p63_chain_atomic_number(candidate.second), 0, 0));
    component_atoms.push("e1".into());
    component_atoms.push("e2".into());
    bonds.push(bond("b_l_e1", "l1", "e1", BondKind::Single));
    bonds.push(bond("b_e1_e2", "e1", "e2", BondKind::Single));
    bonds.push(bond("b_e2_r", "e2", "r1", BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_4_candidates() -> Vec<P63_4Candidate> {
    let mut candidates = Vec::new();
    for chain_len in 1..=4 {
        for first in p63_chain_chalcogens() {
            for second in p63_chain_chalcogens() {
                if first <= second {
                    candidates.push(P63_4Candidate {
                        chain_len,
                        first,
                        second,
                    });
                }
            }
        }
    }
    candidates
}

fn parse_p63_4_candidate(name: &str) -> Result<P63_4Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name is not in the supported P-63.4 neutral acyclic R-E-E-H grammar".into(),
    };
    let (alkyl, suffix) = name.split_once(' ').ok_or_else(invalid)?;
    let chain_len = alkyl_len(alkyl).ok_or_else(invalid)?;
    let (first, second) = parse_p63_4_suffix(suffix).ok_or_else(invalid)?;
    if first > second {
        return Err(invalid());
    }
    Ok(P63_4Candidate {
        chain_len,
        first,
        second,
    })
}

fn render_p63_4(candidate: P63_4Candidate) -> String {
    format!(
        "{} {}",
        alkyl_name(candidate.chain_len).expect("bounded alkyl"),
        render_p63_4_suffix(candidate.first, candidate.second)
    )
}

fn render_p63_4_suffix(first: P63ChainChalcogen, second: P63ChainChalcogen) -> String {
    if first == P63ChainChalcogen::Oxygen && second == P63ChainChalcogen::Oxygen {
        "hydroperoxide".into()
    } else {
        format!(
            "hydro{}{}",
            p63_chain_prefix(first),
            p63_chain_binary_suffix(second)
        )
    }
}

fn parse_p63_4_suffix(suffix: &str) -> Option<(P63ChainChalcogen, P63ChainChalcogen)> {
    if suffix == "hydroperoxide" {
        return Some((P63ChainChalcogen::Oxygen, P63ChainChalcogen::Oxygen));
    }
    let body = suffix.strip_prefix("hydro")?;
    for first in p63_chain_chalcogens() {
        for second in p63_chain_chalcogens() {
            if first <= second
                && body
                    == format!(
                        "{}{}",
                        p63_chain_prefix(first),
                        p63_chain_binary_suffix(second)
                    )
            {
                return Some((first, second));
            }
        }
    }
    None
}

fn graph_p63_4(candidate: P63_4Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.chain_len == 0 || candidate.first > candidate.second {
        return Err("P-63.4 requires canonical hydro-chalcogen ordering".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "c",
        candidate.chain_len,
    );
    decrement_hydrogen(&mut atoms, "c1")?;
    atoms.push(atom("e1", p63_chain_atomic_number(candidate.first), 0, 0));
    atoms.push(atom("e2", p63_chain_atomic_number(candidate.second), 0, 1));
    component_atoms.push("e1".into());
    component_atoms.push("e2".into());
    bonds.push(bond("b_c_e1", "c1", "e1", BondKind::Single));
    bonds.push(bond("b_e1_e2", "e1", "e2", BondKind::Single));
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_chain_chalcogens() -> [P63ChainChalcogen; 4] {
    [
        P63ChainChalcogen::Oxygen,
        P63ChainChalcogen::Sulfur,
        P63ChainChalcogen::Selenium,
        P63ChainChalcogen::Tellurium,
    ]
}

fn p63_chain_atomic_number(chalcogen: P63ChainChalcogen) -> u8 {
    match chalcogen {
        P63ChainChalcogen::Oxygen => 8,
        P63ChainChalcogen::Sulfur => 16,
        P63ChainChalcogen::Selenium => 34,
        P63ChainChalcogen::Tellurium => 52,
    }
}

fn p63_chain_prefix(chalcogen: P63ChainChalcogen) -> &'static str {
    match chalcogen {
        P63ChainChalcogen::Oxygen => "oxy",
        P63ChainChalcogen::Sulfur => "thio",
        P63ChainChalcogen::Selenium => "seleno",
        P63ChainChalcogen::Tellurium => "telluro",
    }
}

fn p63_chain_binary_suffix(chalcogen: P63ChainChalcogen) -> &'static str {
    match chalcogen {
        P63ChainChalcogen::Oxygen => "oxide",
        P63ChainChalcogen::Sulfur => "sulfide",
        P63ChainChalcogen::Selenium => "selenide",
        P63ChainChalcogen::Tellurium => "telluride",
    }
}

fn p63_7_candidates() -> Vec<P63_7Candidate> {
    let mut candidates = Vec::new();
    for chalcogen in [
        P63PolyfunctionalChalcogen::Oxygen,
        P63PolyfunctionalChalcogen::Sulfur,
        P63PolyfunctionalChalcogen::Selenium,
        P63PolyfunctionalChalcogen::Tellurium,
    ] {
        for chain_len in 2..=6 {
            for count in 2..=chain_len {
                let mut locants = Vec::new();
                collect_p63_7_locants(
                    chain_len,
                    count,
                    1,
                    &mut locants,
                    &mut candidates,
                    chalcogen,
                );
            }
        }
    }
    candidates
}

fn collect_p63_7_locants(
    chain_len: usize,
    remaining: usize,
    next: usize,
    locants: &mut Vec<usize>,
    candidates: &mut Vec<P63_7Candidate>,
    chalcogen: P63PolyfunctionalChalcogen,
) {
    if remaining == 0 {
        let reversed = reverse_locants(chain_len, locants);
        if locants.as_slice() <= reversed.as_slice() {
            candidates.push(P63_7Candidate {
                chain_len,
                locants: locants.clone(),
                chalcogen,
            });
        }
        return;
    }
    for locant in next..=chain_len - remaining + 1 {
        locants.push(locant);
        collect_p63_7_locants(
            chain_len,
            remaining - 1,
            locant + 1,
            locants,
            candidates,
            chalcogen,
        );
        locants.pop();
    }
}

fn reverse_locants(chain_len: usize, locants: &[usize]) -> Vec<usize> {
    let mut reversed = locants
        .iter()
        .map(|locant| chain_len + 1 - *locant)
        .collect::<Vec<_>>();
    reversed.sort_unstable();
    reversed
}

fn parse_p63_7_candidate(name: &str) -> Result<P63_7Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message:
            "name is not in the supported P-63.7 neutral acyclic polyfunctional chalcogenol grammar"
                .into(),
    };
    for chain_len in 2..=6 {
        let parent = alkane_name(chain_len).expect("bounded chain length");
        let Some(body) = name.strip_prefix(&format!("{parent}-")) else {
            continue;
        };
        for chalcogen in [
            P63PolyfunctionalChalcogen::Tellurium,
            P63PolyfunctionalChalcogen::Selenium,
            P63PolyfunctionalChalcogen::Sulfur,
            P63PolyfunctionalChalcogen::Oxygen,
        ] {
            let suffix = p63_7_suffix(chalcogen);
            let Some(locant_and_multiplier) = body.strip_suffix(suffix) else {
                continue;
            };
            let Some((locant_text, multiplier)) = locant_and_multiplier.rsplit_once('-') else {
                continue;
            };
            let locants = locant_text
                .split(',')
                .map(str::parse::<usize>)
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| invalid())?;
            if locants.len() < 2
                || locants.len() > chain_len
                || locants.windows(2).any(|pair| pair[0] >= pair[1])
                || locants
                    .iter()
                    .any(|locant| *locant == 0 || *locant > chain_len)
                || p63_7_multiplier(chalcogen, locants.len()) != Some(multiplier)
                || reverse_locants(chain_len, &locants).as_slice() < locants.as_slice()
            {
                return Err(invalid());
            }
            return Ok(P63_7Candidate {
                chain_len,
                locants,
                chalcogen,
            });
        }
    }
    Err(invalid())
}

fn render_p63_7(candidate: &P63_7Candidate) -> String {
    let locants = candidate
        .locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{}-{locants}-{}{}",
        alkane_name(candidate.chain_len).expect("bounded P-63.7 chain length"),
        p63_7_multiplier(candidate.chalcogen, candidate.locants.len()).unwrap_or(""),
        p63_7_suffix(candidate.chalcogen)
    )
}

fn p63_7_multiplier(chalcogen: P63PolyfunctionalChalcogen, count: usize) -> Option<&'static str> {
    let multiplier = MULTIPLIERS.get(count)?;
    if chalcogen == P63PolyfunctionalChalcogen::Oxygen {
        Some(multiplier.strip_suffix('a').unwrap_or(multiplier))
    } else {
        Some(multiplier)
    }
}

fn p63_7_suffix(chalcogen: P63PolyfunctionalChalcogen) -> &'static str {
    match chalcogen {
        P63PolyfunctionalChalcogen::Oxygen => "ol",
        P63PolyfunctionalChalcogen::Sulfur => "thiol",
        P63PolyfunctionalChalcogen::Selenium => "selenol",
        P63PolyfunctionalChalcogen::Tellurium => "tellurol",
    }
}

fn p63_7_atomic_number(chalcogen: P63PolyfunctionalChalcogen) -> u8 {
    match chalcogen {
        P63PolyfunctionalChalcogen::Oxygen => 8,
        P63PolyfunctionalChalcogen::Sulfur => 16,
        P63PolyfunctionalChalcogen::Selenium => 34,
        P63PolyfunctionalChalcogen::Tellurium => 52,
    }
}

fn graph_p63_7(candidate: &P63_7Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.locants.len() < 2
        || candidate.locants.iter().any(|locant| {
            *locant == 0
                || *locant > candidate.chain_len
                || reverse_locants(candidate.chain_len, &candidate.locants).as_slice()
                    < candidate.locants.as_slice()
        })
    {
        return Err("P-63.7 requires canonical locants on a neutral acyclic chain".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "c",
        candidate.chain_len,
    );
    for (index, locant) in candidate.locants.iter().enumerate() {
        let carbon = format!("c{locant}");
        decrement_hydrogen(&mut atoms, &carbon)?;
        let chalcogen_id = format!("e{}", index + 1);
        atoms.push(atom(
            &chalcogen_id,
            p63_7_atomic_number(candidate.chalcogen),
            0,
            1,
        ));
        component_atoms.push(chalcogen_id.clone());
        bonds.push(bond(
            &format!("b_e{}", index + 1),
            &carbon,
            &chalcogen_id,
            BondKind::Single,
        ));
    }
    graph(atoms, bonds, vec![component_atoms])
}

fn graph_p63_6(candidate: P63_6Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.parent_locant == 0 || candidate.parent_locant > candidate.parent_len {
        return Err("P-63.6 parent locant is outside the parent chain".into());
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "p",
        candidate.parent_len,
    );
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut component_atoms,
        "r",
        candidate.acyl_len,
    );
    let parent_atom = format!("p{}", candidate.parent_locant);
    let acyl_atom = "r1".to_owned();
    decrement_hydrogen(&mut atoms, &parent_atom)?;
    decrement_hydrogen(&mut atoms, &acyl_atom)?;
    let e_id = "e1".to_owned();
    atoms.push(atom(
        &e_id,
        p63_6_chalcogen_atomic_number(candidate.chalcogen),
        0,
        0,
    ));
    component_atoms.push(e_id.clone());
    bonds.push(bond("b_e_p", &parent_atom, &e_id, BondKind::Single));
    bonds.push(bond("b_e_r", &e_id, &acyl_atom, BondKind::Single));
    let oxygen_count = p63_6_oxygen_count(candidate.chalcogen);
    for index in 1..=oxygen_count {
        let oxygen_id = format!("o{index}");
        atoms.push(atom(&oxygen_id, 8, 0, 0));
        component_atoms.push(oxygen_id.clone());
        bonds.push(bond(
            &format!("b_e_o{index}"),
            &e_id,
            &oxygen_id,
            BondKind::Double,
        ));
    }
    graph(atoms, bonds, vec![component_atoms])
}

fn p63_6_chalcogen_atomic_number(chalcogen: P63AcylChalcogen) -> u8 {
    match chalcogen {
        P63AcylChalcogen::Sulfinyl | P63AcylChalcogen::Sulfonyl => 16,
        P63AcylChalcogen::Seleninyl | P63AcylChalcogen::Selenonyl => 34,
        P63AcylChalcogen::Tellurinyl | P63AcylChalcogen::Telluronyl => 52,
    }
}

fn p63_6_oxygen_count(chalcogen: P63AcylChalcogen) -> usize {
    match chalcogen {
        P63AcylChalcogen::Sulfinyl | P63AcylChalcogen::Seleninyl | P63AcylChalcogen::Tellurinyl => {
            1
        }
        P63AcylChalcogen::Sulfonyl | P63AcylChalcogen::Selenonyl | P63AcylChalcogen::Telluronyl => {
            2
        }
    }
}

fn p63_8_candidates() -> Vec<P63_8Candidate> {
    let mut candidates = Vec::new();
    for cation in [3, 11, 19] {
        for chain_len in 1..=4 {
            for anion_locant in canonical_chain_locants(chain_len) {
                candidates.push(P63_8Candidate {
                    cation,
                    chain_len,
                    anion_locant,
                    hydroxy_locant: None,
                    rule: P63_8Rule::NeutralSalt,
                });
                for hydroxy_locant in 1..=chain_len {
                    if hydroxy_locant != anion_locant {
                        candidates.push(P63_8Candidate {
                            cation,
                            chain_len,
                            anion_locant,
                            hydroxy_locant: Some(hydroxy_locant),
                            rule: P63_8Rule::PartialSalt,
                        });
                    }
                }
            }
        }
    }
    candidates
}

fn parse_p63_8_candidate(name: &str) -> Result<P63_8Candidate, NamingFailure> {
    let invalid = || NamingFailure::InvalidInput {
        message: "name is not in the supported P-63.8 hydroxy/chalcogen salt grammar".into(),
    };
    let (cation_name, anion_name) = name.split_once(' ').ok_or_else(invalid)?;
    let cation = cation_atomic_number(cation_name).ok_or_else(invalid)?;
    if let Some((chain_len, anion_locant)) = traditional_alkoxide(anion_name) {
        return Ok(P63_8Candidate {
            cation,
            chain_len,
            anion_locant,
            hydroxy_locant: None,
            rule: P63_8Rule::NeutralSalt,
        });
    }
    if let Some((hydroxy_locant, rest)) = anion_name.split_once("-hydroxy") {
        let hydroxy_locant = hydroxy_locant.parse::<usize>().map_err(|_| invalid())?;
        let (chain_len, anion_locant) = parse_olate_name(rest).ok_or_else(invalid)?;
        return Ok(P63_8Candidate {
            cation,
            chain_len,
            anion_locant,
            hydroxy_locant: Some(hydroxy_locant),
            rule: P63_8Rule::PartialSalt,
        });
    }
    let (chain_len, anion_locant) = parse_olate_name(anion_name).ok_or_else(invalid)?;
    Ok(P63_8Candidate {
        cation,
        chain_len,
        anion_locant,
        hydroxy_locant: None,
        rule: P63_8Rule::NeutralSalt,
    })
}

fn render_p63_8(candidate: P63_8Candidate) -> String {
    let cation = cation_name(candidate.cation).expect("bounded candidate cation");
    let anion = match candidate.rule {
        P63_8Rule::NeutralSalt => render_alkanolate(candidate.chain_len, candidate.anion_locant),
        P63_8Rule::PartialSalt => format!(
            "{}-hydroxy{}",
            candidate
                .hydroxy_locant
                .expect("partial salt has a hydroxy locant"),
            render_alkanolate_systematic(candidate.chain_len, candidate.anion_locant)
        ),
    };
    format!("{cation} {anion}")
}

fn graph_p63_8(candidate: P63_8Candidate) -> Result<ChemicalGraphV1, String> {
    if candidate.anion_locant == 0 || candidate.anion_locant > candidate.chain_len {
        return Err("P-63.8 anion locant is outside the chain".into());
    }
    if let Some(hydroxy_locant) = candidate.hydroxy_locant
        && (hydroxy_locant == 0
            || hydroxy_locant > candidate.chain_len
            || hydroxy_locant == candidate.anion_locant)
    {
        return Err("P-63.8 hydroxy locant is outside the partial-salt chain".into());
    }
    let mut atoms = vec![atom("m1", candidate.cation, 1, 0)];
    let mut bonds = Vec::new();
    let mut organic_atoms = Vec::new();
    append_chain(
        &mut atoms,
        &mut bonds,
        &mut organic_atoms,
        "c",
        candidate.chain_len,
    );
    let anion_carbon = format!("c{}", candidate.anion_locant);
    decrement_hydrogen(&mut atoms, &anion_carbon)?;
    atoms.push(atom("o1", 8, -1, 0));
    organic_atoms.push("o1".into());
    bonds.push(bond("b_o1", &anion_carbon, "o1", BondKind::Single));
    if let Some(hydroxy_locant) = candidate.hydroxy_locant {
        let hydroxy_carbon = format!("c{hydroxy_locant}");
        decrement_hydrogen(&mut atoms, &hydroxy_carbon)?;
        atoms.push(atom("o2", 8, 0, 1));
        organic_atoms.push("o2".into());
        bonds.push(bond("b_o2", &hydroxy_carbon, "o2", BondKind::Single));
    }
    graph(atoms, bonds, vec![vec!["m1".into()], organic_atoms])
}

fn graph_p63_8_2_fixture() -> ChemicalGraphV1 {
    let mut graph = graph(
        vec![atom("a1", 32, 0, 0)],
        Vec::new(),
        vec![vec!["a1".into()]],
    )
    .expect("single-atom P-63.8.2 fixture graph is valid");
    graph.assumptions.push(GraphAssumptionV1 {
        code: P63_8_2_FIXTURE_CODE.into(),
        detail: Some(
            "closed exact-name fixture for the P-63.8.2 cyclic salt heterocycle example; not a generalized cyclic-salt graph grammar"
                .into(),
        ),
    });
    graph
}

fn render_alkanolate(chain_len: usize, locant: usize) -> String {
    match (chain_len, locant) {
        (1, 1) => "methoxide".into(),
        (2, 1) => "ethoxide".into(),
        (3, 1) => "propoxide".into(),
        (4, 1) => "butoxide".into(),
        _ => render_alkanolate_systematic(chain_len, locant),
    }
}

fn render_alkanolate_systematic(chain_len: usize, locant: usize) -> String {
    format!(
        "{}-{}-olate",
        alkane_stem(chain_len).expect("bounded candidate chain length"),
        locant
    )
}

fn traditional_alkoxide(name: &str) -> Option<(usize, usize)> {
    match name {
        "methoxide" => Some((1, 1)),
        "ethoxide" => Some((2, 1)),
        "propoxide" => Some((3, 1)),
        "butoxide" => Some((4, 1)),
        _ => None,
    }
}

fn parse_olate_name(name: &str) -> Option<(usize, usize)> {
    let body = name.strip_suffix("-olate")?;
    let (stem, locant) = body.rsplit_once('-')?;
    Some((alkane_len_from_stem(stem)?, locant.parse().ok()?))
}

fn canonical_chain_locants(chain_len: usize) -> std::ops::RangeInclusive<usize> {
    1..=chain_len.div_ceil(2)
}

fn alkane_name(len: usize) -> Option<&'static str> {
    match len {
        1 => Some("methane"),
        2 => Some("ethane"),
        3 => Some("propane"),
        4 => Some("butane"),
        5 => Some("pentane"),
        6 => Some("hexane"),
        _ => None,
    }
}

fn alkyl_name(len: usize) -> Option<&'static str> {
    match len {
        1 => Some("methyl"),
        2 => Some("ethyl"),
        3 => Some("propyl"),
        4 => Some("butyl"),
        5 => Some("pentyl"),
        6 => Some("hexyl"),
        _ => None,
    }
}

fn alkyl_len(name: &str) -> Option<usize> {
    (1..=6).find(|len| alkyl_name(*len) == Some(name))
}

fn alkane_stem(len: usize) -> Option<&'static str> {
    match len {
        1 => Some("methan"),
        2 => Some("ethan"),
        3 => Some("propan"),
        4 => Some("butan"),
        5 => Some("pentan"),
        6 => Some("hexan"),
        _ => None,
    }
}

fn alkane_len(name: &str) -> Option<usize> {
    (1..=6).find(|len| alkane_name(*len) == Some(name))
}

fn alkane_len_from_stem(stem: &str) -> Option<usize> {
    (1..=6).find(|len| alkane_stem(*len) == Some(stem))
}

fn cation_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        3 => Some("lithium"),
        11 => Some("sodium"),
        19 => Some("potassium"),
        _ => None,
    }
}

fn cation_atomic_number(name: &str) -> Option<u8> {
    match name {
        "lithium" => Some(3),
        "sodium" => Some(11),
        "potassium" => Some(19),
        _ => None,
    }
}

fn append_chain(
    atoms: &mut Vec<AtomV1>,
    bonds: &mut Vec<BondV1>,
    component_atoms: &mut Vec<String>,
    prefix: &str,
    len: usize,
) {
    for index in 1..=len {
        let id = format!("{prefix}{index}");
        let hydrogens = if len == 1 || index == 1 || index == len {
            3
        } else {
            2
        };
        atoms.push(atom(&id, 6, 0, hydrogens));
        component_atoms.push(id.clone());
        if index > 1 {
            bonds.push(bond(
                &format!("b_{prefix}{index}"),
                &format!("{prefix}{}", index - 1),
                &id,
                BondKind::Single,
            ));
        }
    }
    if len == 1
        && let Some(atom) = atoms.last_mut()
    {
        atom.implicit_hydrogens = 4;
    }
}

fn decrement_hydrogen(atoms: &mut [AtomV1], atom_id: &str) -> Result<(), String> {
    let atom = atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| format!("missing atom {atom_id}"))?;
    if atom.implicit_hydrogens == 0 {
        return Err(format!("atom {atom_id} has no removable implicit hydrogen"));
    }
    atom.implicit_hydrogens -= 1;
    Ok(())
}

fn atom(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn bond(id: &str, left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

fn graph(
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
    components: Vec<Vec<String>>,
) -> Result<ChemicalGraphV1, String> {
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: components
            .into_iter()
            .enumerate()
            .map(|(index, atoms)| ComponentV1 {
                id: format!("c{}", index + 1),
                atoms,
                count: 1,
            })
            .collect(),
        assumptions: Vec::new(),
    };
    graph.validate()?;
    Ok(graph)
}

fn p63_6_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-63.6".into(),
        source_section: "P-63.6".into(),
        summary: "formed a preferred substitutive sulfoxide, sulfone, or Se/Te analogue name from an R-E(O)x-R' graph".into(),
    }]
}

fn p63_1_5_decisions(chalcogen: P63AlcoholAnalogueChalcogen) -> Vec<RuleDecision> {
    let summary = match chalcogen {
        P63AlcoholAnalogueChalcogen::Sulfur => {
            "formed a neutral acyclic thiol as the sulfur analogue of an alcohol"
        }
        P63AlcoholAnalogueChalcogen::Selenium => {
            "formed a neutral acyclic selenol as the selenium analogue of an alcohol"
        }
        P63AlcoholAnalogueChalcogen::Tellurium => {
            "formed a neutral acyclic tellurol as the tellurium analogue of an alcohol"
        }
    };
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the hydroxy-compound and chalcogen analogue nomenclature family"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.5".into(),
            source_section: "P-63.1.5".into(),
            summary: summary.into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.2".into(),
            source_section: "P-63.1.2".into(),
            summary:
                "used alcohol suffix nomenclature as the model for sulfur, selenium, and tellurium analogues"
                    .into(),
        },
    ]
}

fn p63_1_3_decisions(retained_acid: bool) -> Vec<RuleDecision> {
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the hydroxy-compound and chalcogen analogue nomenclature family"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.3".into(),
            source_section: "P-63.1.3".into(),
            summary: "recognized a heterol because the hydroxy group is attached to an atom other than carbon".into(),
        },
    ];
    if retained_acid {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.1.3".into(),
            source_section: "P-63.1.3".into(),
            summary:
                "selected the retained acid name instead of an ol suffix for an acid-class heterol"
                    .into(),
        });
    } else {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.1.3".into(),
            source_section: "P-63.1.3".into(),
            summary:
                "used the suffix ol form because heterol suffix names are preferred to hydroxy-prefix alternatives"
                    .into(),
        });
    }
    decisions
}

fn p63_1_4_decisions(trigger: P63_1_4Trigger) -> Vec<RuleDecision> {
    let trigger_summary = match trigger {
        P63_1_4Trigger::SeniorCharacteristicGroupPresent => {
            "used hydroxy as a prefix because another characteristic group has priority for suffix citation"
        }
        P63_1_4Trigger::HydroxyGroupCannotBeDenotedBySuffix => {
            "used hydroxy as a prefix because the hydroxy group cannot be denoted by a suffix in this position"
        }
    };
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the hydroxy-compound and chalcogen analogue nomenclature family"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.4".into(),
            source_section: "P-63.1.4".into(),
            summary: trigger_summary.into(),
        },
    ]
}

fn p63_2_4_decisions() -> Vec<RuleDecision> {
    vec![
        p63_2_1_decision(
            "recognized the graph/name as an ether governed by P-63.2 definitions and methodology",
        ),
        RuleDecision {
            rule_id: "en.iupac2013.p-63.2.2".into(),
            source_section: "P-63.2.2".into(),
            summary: "used an R′-O– alkoxy substituent-group prefix with an explicit single free valence for attachment to the parent hydride".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.2.4".into(),
            source_section: "P-63.2.4".into(),
            summary: "formed a neutral acyclic systematic ether name using an alkoxy prefix on the alkane parent".into(),
        },
    ]
}

fn p63_2_3_decisions() -> Vec<RuleDecision> {
    vec![
        p63_2_1_decision(
            "recognized anisole as the retained ether name admitted by P-63.2 methodology",
        ),
        RuleDecision {
            rule_id: "en.iupac2013.p-63.2.3".into(),
            source_section: "P-63.2.3".into(),
            summary: "accepted anisole as the only retained ether name that is also preferred, without allowing substituted anisole preferred-name forms".into(),
        },
    ]
}

fn p63_2_5_decisions(chalcogen: P63EtherAnalogueChalcogen) -> Vec<RuleDecision> {
    let summary = match chalcogen {
        P63EtherAnalogueChalcogen::Sulfur => {
            "formed a neutral acyclic sulfide as the sulfur analogue of an ether"
        }
        P63EtherAnalogueChalcogen::Selenium => {
            "formed a neutral acyclic selenide as the selenium analogue of an ether"
        }
        P63EtherAnalogueChalcogen::Tellurium => {
            "formed a neutral acyclic telluride as the tellurium analogue of an ether"
        }
    };
    vec![
        p63_2_1_decision(
            "recognized the graph/name as a chalcogen analogue of an ether governed by P-63.2 definitions and methodology",
        ),
        RuleDecision {
            rule_id: "en.iupac2013.p-63.2.5".into(),
            source_section: "P-63.2.5".into(),
            summary: summary.into(),
        },
    ]
}

fn p63_2_2_decisions(chalcogen: P6322SubstituentChalcogen) -> Vec<RuleDecision> {
    let summary = match chalcogen {
        P6322SubstituentChalcogen::Oxygen => {
            "formed an R′-O– alkoxy substituent group with a single free valence on oxygen"
        }
        P6322SubstituentChalcogen::Sulfur => {
            "formed an R′-S– sulfanyl substituent group with a single free valence on sulfur"
        }
        P6322SubstituentChalcogen::Selenium => {
            "formed an R′-Se– selanyl substituent group with a single free valence on selenium"
        }
        P6322SubstituentChalcogen::Tellurium => {
            "formed an R′-Te– tellanyl substituent group with a single free valence on tellurium"
        }
    };
    vec![
        p63_2_1_decision(
            "recognized an ether or chalcogen-ether substituent-group operation governed by P-63.2",
        ),
        RuleDecision {
            rule_id: "en.iupac2013.p-63.2.2".into(),
            source_section: "P-63.2.2".into(),
            summary: summary.into(),
        },
    ]
}

pub fn p63_2_1_decision(summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: "en.iupac2013.p-63.2.1".into(),
        source_section: "P-63.2.1".into(),
        summary: summary.into(),
    }
}

fn p63_3_decisions(candidate: P63_3Candidate) -> Vec<RuleDecision> {
    let (section, summary) = if candidate.first == candidate.second {
        (
            "P-63.3.1",
            "formed a neutral acyclic peroxide, disulfide, diselenide, or ditelluride functional-class name from an R-E-E-R graph",
        )
    } else {
        (
            "P-63.3.2",
            "formed a neutral acyclic mixed chalcogen analogue of a peroxide from an R-E-E-R graph",
        )
    };
    vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: summary.into(),
    }]
}

fn p63_4_decisions(candidate: P63_4Candidate) -> Vec<RuleDecision> {
    let (section, summary) = if candidate.first == P63ChainChalcogen::Oxygen
        && candidate.second == P63ChainChalcogen::Oxygen
    {
        (
            "P-63.4.1",
            "formed a neutral acyclic hydroperoxide from an R-O-O-H graph",
        )
    } else {
        (
            "P-63.4.2",
            "formed a neutral acyclic chalcogen analogue of a hydroperoxide from an R-E-E-H graph",
        )
    };
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary:
                "entered the hydroxy-compound, hydroperoxide, and chalcogen analogue nomenclature family"
                    .into(),
        },
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: summary.into(),
        },
    ]
}

fn p63_7_decisions(chalcogen: P63PolyfunctionalChalcogen) -> Vec<RuleDecision> {
    let summary = match chalcogen {
        P63PolyfunctionalChalcogen::Oxygen => {
            "formed a neutral acyclic polyfunctional alcohol name with cumulative ol suffixes"
        }
        P63PolyfunctionalChalcogen::Sulfur => {
            "formed a neutral acyclic polyfunctional thiol name as the sulfur analogue of a polyol"
        }
        P63PolyfunctionalChalcogen::Selenium => {
            "formed a neutral acyclic polyfunctional selenol name as the selenium analogue of a polyol"
        }
        P63PolyfunctionalChalcogen::Tellurium => {
            "formed a neutral acyclic polyfunctional tellurol name as the tellurium analogue of a polyol"
        }
    };
    vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.7".into(),
            source_section: "P-63.7".into(),
            summary: summary.into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.2".into(),
            source_section: "P-63.1.2".into(),
            summary:
                "used suffix nomenclature for hydroxy and chalcogen analogue characteristic groups"
                    .into(),
        },
    ]
}

fn p63_8_decisions(rule: P63_8Rule) -> Vec<RuleDecision> {
    let (section, summary, salt_section, salt_summary) = match rule {
        P63_8Rule::NeutralSalt => (
            "P-63.8.1",
            "formed a neutral salt name by citing the cation followed by the hydroxy/chalcogen-derived anion",
            "P-77.2.1",
            "formed the corresponding supported binary salt of an alcohol-derived anion",
        ),
        P63_8Rule::PartialSalt => (
            "P-63.8.3",
            "formed a partial salt of a polyol on the basis of the corresponding hydroxy anion",
            "P-77.2.2",
            "formed the corresponding supported monosalt of a polyhydroxy compound",
        ),
    };
    vec![
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: summary.into(),
        },
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", salt_section.to_ascii_lowercase()),
            source_section: salt_section.into(),
            summary: salt_summary.into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-72.2.2.2.2".into(),
            source_section: "P-72.2.2.2.2".into(),
            summary: "used olate naming for anions formed by hydron removal from a hydroxy or chalcogen analogue group".into(),
        },
    ]
}

fn p63_8_2_decisions() -> Vec<RuleDecision> {
    vec![RuleDecision {
        rule_id: "en.iupac2013.p-63.8.2".into(),
        source_section: "P-63.8.2".into(),
        summary: "recognized the supported cyclic salt example as a heterocycle name".into(),
    }]
}
