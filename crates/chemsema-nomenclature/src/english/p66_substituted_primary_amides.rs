//! P-66.1.1.3.1-.2 N-substitution and hydroxamic acids.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P66113ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    SingleAmideNLocant,
    MultipleAmideSuperscript,
    GeminalOrdering,
    HydroxyAmide,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.1.3.1.1: N identifies substitution on one amide nitrogen.
    source("dimethylformamide", "CN(C=O)C", Method::SingleAmideNLocant),
    source(
        "N-(propan-2-yl)acetamide",
        "CC(C)NC(=O)C",
        Method::SingleAmideNLocant,
    ),
    source(
        "N,N-dimethylpropanamide",
        "CCC(=O)N(C)C",
        Method::SingleAmideNLocant,
    ),
    source(
        "N-methylbenzamide",
        "c1ccccc1C(=O)NC",
        Method::SingleAmideNLocant,
    ),
    source(
        "N,N-diethylfuran-2-carboxamide",
        "c1ccoc1C(=O)N(CC)CC",
        Method::SingleAmideNLocant,
    ),
    // Numbered superscript N locants replace the former prime convention.
    source(
        "N¹-methylbutanediamide",
        "CNC(=O)CCC(=O)N",
        Method::MultipleAmideSuperscript,
    ),
    source(
        "N¹,N⁵-dimethylpentanediamide",
        "CNC(=O)CCCC(=O)NC",
        Method::MultipleAmideSuperscript,
    ),
    source(
        "N³-ethyl-N¹-methylnaphthalene-1,3-disulfonamide",
        "CCNS(=O)(=O)c1cc(S(=O)(=O)NC)c2ccccc2c1",
        Method::MultipleAmideSuperscript,
    ),
    // P-66.1.1.3.1.2: geminal groups use N, N′ etc. tied to the
    // numerical parent locant; the more substituted group receives the lower
    // priming level and ties are broken by first-cited N substituent.
    source(
        "N¹-ethyl-N¹,N¹′,N³-trimethylpropane-1,1,3-tricarboxamide",
        "CCNC(=O)C(CCC(=O)NC)C(=O)N(C)C",
        Method::GeminalOrdering,
    ),
    source(
        "N¹-ethyl-N¹′,N³-dimethylpropane-1,1,3-tricarboxamide",
        "CCN(C)C(=O)C(CCC(=O)NC)C(=O)N",
        Method::GeminalOrdering,
    ),
    // P-66.1.1.3.2: hydroxamic acids are general names; N-hydroxy amides
    // are the preferred construction.
    source("N-hydroxypropanamide", "CCC(=O)NO", Method::HydroxyAmide),
    source(
        "N-hydroxycyclohexanecarboxamide",
        "C1CCCCC1C(=O)NO",
        Method::HydroxyAmide,
    ),
];

const REJECTED: &[&str] = &[
    "N,N-dimethylpropionamide",
    "N,N-diethyl-2-furamide",
    "propanhydroxamic acid",
    "cyclohexanecarbohydroxamic acid",
];

const fn source(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        smiles,
        method,
    }
}

pub(crate) fn p66_1_1_3_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_1_3_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // Inverse source parsing returns the exact reviewed graph. Preserve
    // special retained spellings (notably dimethylformamide) without first
    // invoking graph isomorphism against every source example.
    for source in SOURCE_NAMES {
        if graph == &source_graph(source)? {
            return Ok(result(source));
        }
    }
    if let Some(name) = generated_linear_n_alkyl_amide_name(graph)? {
        return Ok(generated_result(
            &name,
            "P-66.1.1.3.1.1",
            "linear-n-alkyl-amide",
            "cited one or two linear alkyl substituents on the sole amide nitrogen with N locants",
        ));
    }
    if let Some(name) = generated_n_hydroxy_amide_name(graph)? {
        return Ok(generated_result(
            &name,
            "P-66.1.1.3.2/P-68.3.1.1.1.1",
            "n-hydroxy-amide",
            "retained the amide parent and cited hydroxy substitution at nitrogen instead of using a hydroxamic-acid class name",
        ));
    }
    for source in SOURCE_NAMES {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-66.1.1.3 substituted primary amide",
    ))
}

pub(crate) fn parse_p66_1_1_3(name: &str) -> Result<P66113ParseResult, NamingFailure> {
    if p66_1_1_3_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.1.3"),
        });
    }
    if let Some(graph) = parse_generated_linear_n_alkyl_amide_name(name)?
        .or(parse_generated_n_hydroxy_amide_name(name)?)
    {
        let named = name_p66_1_1_3_preferred(&graph)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-66.1.1.3 name is not canonical; graph selects `{}`",
                    named.name
                ),
            });
        }
        return Ok(P66113ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a reviewed P-66.1.1.3 example"))?;
    let graph = source_graph(source)?;
    let named = name_p66_1_1_3_preferred(&graph)?;
    Ok(P66113ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

fn linear_parent_amide_name(parent_carbons: usize) -> String {
    super::p66_primary_amides::linear_primary_monoamide_name(parent_carbons)
}

fn alkyl_name(carbons: usize) -> String {
    format!("{}yl", ALKANE_ROOTS[carbons])
}

fn linear_n_alkyl_amide_name(
    parent_carbons: usize,
    first_alkyl: usize,
    second_alkyl: Option<usize>,
) -> String {
    let parent = linear_parent_amide_name(parent_carbons);
    match second_alkyl {
        None => format!("N-{}{parent}", alkyl_name(first_alkyl)),
        Some(second) if second == first_alkyl => {
            // The source-retained dimethylformamide record is considered
            // before this generic spelling and therefore keeps its PIN.
            format!("N,N-di{}{parent}", alkyl_name(first_alkyl))
        }
        Some(second) => {
            let mut prefixes = [alkyl_name(first_alkyl), alkyl_name(second)];
            prefixes.sort();
            format!("N-{}-N-{}{parent}", prefixes[0], prefixes[1])
        }
    }
}

fn linear_n_alkyl_amide_graph(
    parent_carbons: usize,
    first_alkyl: usize,
    second_alkyl: Option<usize>,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let parent = "C".repeat(parent_carbons);
    let first = "C".repeat(first_alkyl);
    let smiles = match second_alkyl {
        None => format!("{parent}(=O)N{first}"),
        Some(second) => format!("{parent}(=O)N({first}){}", "C".repeat(second)),
    };
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_linear_n_alkyl_amide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let heavy_atoms = graph.atoms.len();
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        for first in 1..ALKANE_ROOTS.len() {
            if parent_carbons + first + 2 == heavy_atoms
                && graph
                    .is_isomorphic_to(&linear_n_alkyl_amide_graph(parent_carbons, first, None)?)
                    .map_err(invalid)?
            {
                return Ok(Some(linear_n_alkyl_amide_name(parent_carbons, first, None)));
            }
            for second in first..ALKANE_ROOTS.len() {
                if parent_carbons + first + second + 2 != heavy_atoms {
                    continue;
                }
                if graph
                    .is_isomorphic_to(&linear_n_alkyl_amide_graph(
                        parent_carbons,
                        first,
                        Some(second),
                    )?)
                    .map_err(invalid)?
                {
                    return Ok(Some(linear_n_alkyl_amide_name(
                        parent_carbons,
                        first,
                        Some(second),
                    )));
                }
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_n_alkyl_amide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        for first in 1..ALKANE_ROOTS.len() {
            if name == linear_n_alkyl_amide_name(parent_carbons, first, None) {
                return linear_n_alkyl_amide_graph(parent_carbons, first, None).map(Some);
            }
            for second in first..ALKANE_ROOTS.len() {
                if name == linear_n_alkyl_amide_name(parent_carbons, first, Some(second)) {
                    return linear_n_alkyl_amide_graph(parent_carbons, first, Some(second))
                        .map(Some);
                }
            }
        }
    }
    Ok(None)
}

fn linear_n_hydroxy_amide_name(parent_carbons: usize) -> String {
    format!("N-hydroxy{}", linear_parent_amide_name(parent_carbons))
}

fn linear_n_hydroxy_amide_graph(parent_carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=O)NO", "C".repeat(parent_carbons))).map_err(invalid)
}

fn ring_n_hydroxy_amide_name(ring_size: usize) -> String {
    format!("N-hydroxycyclo{}anecarboxamide", ALKANE_ROOTS[ring_size])
}

fn ring_n_hydroxy_amide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "C1{}1C(=O)NO",
        "C".repeat(ring_size.saturating_sub(1))
    ))
    .map_err(invalid)
}

fn generated_n_hydroxy_amide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_n_hydroxy_amide_graph(parent_carbons)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_n_hydroxy_amide_name(parent_carbons)));
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&ring_n_hydroxy_amide_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(ring_n_hydroxy_amide_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_n_hydroxy_amide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        if name == linear_n_hydroxy_amide_name(parent_carbons) {
            return linear_n_hydroxy_amide_graph(parent_carbons).map(Some);
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        if name == ring_n_hydroxy_amide_name(ring_size) {
            return ring_n_hydroxy_amide_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn generated_result(name: &str, section: &str, method: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.1.3.{method}.generated"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::SingleAmideNLocant => (
            "P-66.1.1.3.1.1",
            "single-amide-n-locant",
            "cited substituents on the sole amide nitrogen with N locants and kept the systematic or permitted retained amide parent",
        ),
        Method::MultipleAmideSuperscript => (
            "P-66.1.1.3.1.1",
            "multiple-amide-superscript",
            "used superscript parent locants on N to distinguish nitrogen atoms of different amide groups",
        ),
        Method::GeminalOrdering => (
            "P-66.1.1.3.1.2",
            "geminal-ordering",
            "associated N/N-prime locants with the numerical position, assigned the unprimed locant to the more substituted geminal amide, and applied the first-cited-substituent tie break",
        ),
        Method::HydroxyAmide => (
            "P-66.1.1.3.2",
            "hydroxy-amide",
            "used an N-hydroxy amide preferred name instead of the hydroxamic-acid class name",
        ),
    };
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.p66.1.1.3.{method}"),
        source_section: section.into(),
        summary: summary.into(),
    }];
    if matches!(source.method, Method::HydroxyAmide) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p68.3.1.1.1.1".into(),
            source_section: "P-68.3.1.1.1.1".into(),
            summary: "applied the cross-chapter rule that a senior amide parent displaces hydroxylamine-parent nomenclature".into(),
        });
    }
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.1.3 substituted primary amides".into(),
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
    fn every_source_name_has_a_graph_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_1_3(source.name)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_p66_1_1_3_preferred(&parsed.graph).unwrap().name,
                source.name
            );
        }
    }
}
