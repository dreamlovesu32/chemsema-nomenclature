//! P-65.6.3.1-.2 ester definitions and general functional-class methodology.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P65632ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    source(
        "ethyl acetate",
        NameKind::Preferred,
        "CCOC(=O)C",
        "P-65.6.3.2.1",
        "functional-class",
    ),
    source(
        "ethyl methyl butanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCC",
        "P-65.6.3.2.1",
        "functional-class",
    ),
    source(
        "methyl cyclohexanecarboxylate",
        NameKind::Preferred,
        "COC(=O)C1CCCCC1",
        "P-65.6.3.2.1",
        "functional-class",
    ),
    source(
        "methyl 4-ethylbenzene-1-sulfonate",
        NameKind::Preferred,
        "COS(=O)(=O)c1ccc(CC)cc1",
        "P-65.6.3.2.1",
        "functional-class",
    ),
    source(
        "propane-1,2,3-triyl triacetate",
        NameKind::Preferred,
        "CC(=O)OCC(COC(=O)C)OC(=O)C",
        "P-65.6.3.2.2",
        "multiplicative",
    ),
    source(
        "dimethyl 1,4-phenylene dipropanedioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)OC)cc1",
        "P-65.6.3.2.2",
        "multiplicative",
    ),
    source(
        "1,4-phenylene di(methyl propanedioate)",
        NameKind::Systematic,
        "COC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)OC)cc1",
        "P-65.6.3.2.2",
        "older-multiplicative",
    ),
    source(
        "ethyl methyl 1,4-phenylene dipropanedioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)Oc1ccc(OC(=O)CC(=O)OCC)cc1",
        "P-65.6.3.2.2",
        "multiplicative",
    ),
    source(
        "3-ethoxy-N,N,N-trimethyl-3-oxopropan-1-aminium bromide",
        NameKind::Preferred,
        "CCOC(=O)CC[N+](C)(C)C.[Br-]",
        "P-65.6.3.2.3",
        "chain-prefix",
    ),
    source(
        "[2-(ethoxycarbonyl)ethyl]tri(methyl)ammonium bromide",
        NameKind::Systematic,
        "CCOC(=O)CC[N+](C)(C)C.[Br-]",
        "P-65.6.3.2.3",
        "alkoxycarbonyl-prefix",
    ),
    source(
        "(3-ethoxy-3-oxopropyl)tri(methyl)azanium bromide",
        NameKind::Retained,
        "CCOC(=O)CC[N+](C)(C)C.[Br-]",
        "P-65.6.3.2.3",
        "general-chain-prefix",
    ),
    source(
        "3-(benzoyloxy)propanoic acid",
        NameKind::Preferred,
        "O=C(O)CCOC(=O)c1ccccc1",
        "P-65.6.3.2.3",
        "acyloxy",
    ),
    source(
        "3-[(phenylcarbonyl)oxy]propanoic acid",
        NameKind::Systematic,
        "O=C(O)CCOC(=O)c1ccccc1",
        "P-65.6.3.2.3",
        "compound-acyloxy",
    ),
    source(
        "2-(acetyloxy)ethane-1-sulfonic acid",
        NameKind::Preferred,
        "CC(=O)OCCS(=O)(=O)O",
        "P-65.6.3.2.3",
        "acyloxy",
    ),
    source(
        "2-acetoxyethanesulfonic acid",
        NameKind::Systematic,
        "CC(=O)OCCS(=O)(=O)O",
        "P-65.6.3.2.3",
        "contracted-acyloxy",
    ),
    source(
        "methyl 4-(phenoxysulfinothioyl)naphthalene-1-carboxylate",
        NameKind::Preferred,
        "COC(=O)c1ccc2ccccc2c1S(=S)Oc1ccccc1",
        "P-65.6.3.2.3",
        "functional-class-plus-prefix",
    ),
    source(
        "methyl 4-[(phenylsulfanyl)sulfonyl]naphthalene-1-carboxylate",
        NameKind::Preferred,
        "COC(=O)c1ccc2ccccc2c1S(=O)(=O)Sc1ccccc1",
        "P-65.6.3.2.3",
        "functional-class-plus-prefix",
    ),
    source(
        "ethyl 2-[(ethoxycarbonyl)oxy]-4,4-dimethyl-3-oxopentanoate",
        NameKind::Preferred,
        "CCOC(=O)C(OC(=O)OCC)C(=O)C(C)(C)C",
        "P-65.6.3.2.3",
        "mixed-prefix",
    ),
    source(
        "3-[(pyridine-3-carbonyl)oxy]propanoic acid",
        NameKind::Preferred,
        "O=C(O)CCOC(=O)c1cccnc1",
        "P-65.6.3.2.3",
        "acyloxy",
    ),
    source(
        "3-(nicotinoyloxy)propanoic acid",
        NameKind::Systematic,
        "O=C(O)CCOC(=O)c1cccnc1",
        "P-65.6.3.2.3",
        "retained-acyloxy",
    ),
    source(
        "[(quinoline-2-carbonyl)oxy]acetic acid",
        NameKind::Preferred,
        "O=C(O)COC(=O)c1nc2ccccc2cc1",
        "P-65.6.3.2.3",
        "acyloxy",
    ),
    source(
        "[(quinolin-2-ylcarbonyl)oxy]acetic acid",
        NameKind::Systematic,
        "O=C(O)COC(=O)c1nc2ccccc2cc1",
        "P-65.6.3.2.3",
        "compound-acyloxy",
    ),
    source(
        "tert-butyl octanoate",
        NameKind::Preferred,
        "CCCCCCCC(=O)OC(C)(C)C",
        "P-65.6.3.3.1",
        "monoester",
    ),
    source(
        "1,1-dimethylethyl octanoate",
        NameKind::Systematic,
        "CCCCCCCC(=O)OC(C)(C)C",
        "P-65.6.3.3.1",
        "monoester-alternative",
    ),
    source(
        "S-(2-cyanoethyl) cyclohexanesulfinothioate",
        NameKind::Preferred,
        "N#CCCSS(=O)C1CCCCC1",
        "P-65.6.3.3.1",
        "monoester",
    ),
];

const P656331_REJECTED: &[&str] = &[
    "3-[(cyclohexanesulfinyl)sulfanyl]propanenitrile",
    "3-[(cyclohexylsulfinyl)sulfanyl]propanenitrile",
];

pub(crate) fn p65_6_3_3_1_rejected_name(name: &str) -> bool {
    P656331_REJECTED.contains(&name)
}

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        section,
        method,
    }
}

pub(crate) fn name_p65_6_3_2_ester_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_2_ester_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

pub(crate) fn name_p65_6_3_2_ester_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred {
        match super::functional::name_p65_simple_monoester(graph) {
            Ok(Some(result)) => return Ok(result),
            Ok(None) | Err(NamingFailure::Unsupported { .. }) => {}
            Err(error) => return Err(error),
        }
    }
    Err(unsupported(
        "graph is not a directly reviewed P-65.6.3.1-.2 ester",
    ))
}

pub(crate) fn parse_p65_6_3_2_ester(
    name: &str,
    kind: NameKind,
) -> Result<P65632ParseResult, NamingFailure> {
    if p65_6_3_3_1_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} is rejected by P-65.6.3.3.1; the ester functional-class name is required"
            ),
        });
    }
    if kind == NameKind::Preferred {
        if let Some(graph) = parse_linear_monoester(name)? {
            let named = super::functional::name_p65_simple_monoester(&graph)?
                .ok_or_else(|| invalid("generated P-65.6.3.3.1 graph is not a monoester"))?;
            if named.name != name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "{name} is not the preferred P-65.6.3.3.1 form; use {}",
                        named.name
                    ),
                });
            }
            return Ok(P65632ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a directly reviewed P-65.6.3.1-.2 ester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65632ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn parse_linear_monoester(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some((organyl, anion)) = name.split_once(' ') else {
        return Ok(None);
    };
    let Some(organyl_root) = organyl.strip_suffix("yl") else {
        return Ok(None);
    };
    let Some(anion_root) = anion.strip_suffix("anoate") else {
        return Ok(None);
    };
    let Some(alcohol_carbons) = ALKANE_ROOTS
        .iter()
        .position(|root| *root == organyl_root)
        .filter(|count| *count > 0)
    else {
        return Ok(None);
    };
    let Some(acid_carbons) = ALKANE_ROOTS
        .iter()
        .position(|root| *root == anion_root)
        .filter(|count| *count > 0)
    else {
        return Ok(None);
    };

    // P-65.6.1 and P-65.6.3.3.1: reconstruct R-C(=O)-O-R' from the
    // independently parsed acid-anion and monovalent organyl components.
    // The generated SMILES is an internal graph-construction notation, not a
    // source-example lookup.
    let smiles = format!(
        "{}(=O)O{}",
        "C".repeat(acid_carbons),
        "C".repeat(alcohol_carbons)
    );
    crate::smiles::parse_smiles(&smiles)
        .map(Some)
        .map_err(invalid)
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let summary = match source.method {
        "pseudoester" => {
            "classified the source E(=O)x(OZ) constitution as a pseudoester and ranked it with esters for characteristic-group seniority"
        }
        "functional-class" => {
            "cited the monovalent organyl component before the acid-derived anion name in functional-class nomenclature"
        }
        "multiplicative" => {
            "cited the di- or polyvalent hydroxylic component immediately before the shared acid-component anion name under the revised multiplicative operation"
        }
        "older-multiplicative" => {
            "retained the printed older-style multiplicative alternative as a nonpreferred name kind"
        }
        "chain-prefix" => {
            "preferred the terminal alkoxy plus oxo chain-prefix method in the senior charged-parent name"
        }
        "alkoxycarbonyl-prefix" | "general-chain-prefix" => {
            "retained a printed general ester-prefix alternative without promoting it to the preferred name"
        }
        "acyloxy" | "functional-class-plus-prefix" | "mixed-prefix" => {
            "expressed a subordinate ester group by the applicable acyloxy or carbonyl-oxy prefix while the senior group supplied the suffix"
        }
        "compound-acyloxy" | "retained-acyloxy" | "contracted-acyloxy" => {
            "retained a printed general prefix alternative; systematic acetyloxy is preferred to contracted acetoxy"
        }
        "monoester" => {
            "placed the monohydroxylic organyl component before the monobasic-acid anion name to form the preferred monoester functional-class name"
        }
        "monoester-alternative" => {
            "retained the printed systematic organyl alternative without displacing the preferred retained substituent name"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.{}", source.method),
            source_section: source.section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.1-.2 ester definitions and methodology".into(),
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
    fn every_definition_and_general_method_example_is_bidirectional() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_2_ester(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
        for rejected in P656331_REJECTED {
            assert!(matches!(
                parse_p65_6_3_2_ester(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn linear_monoesters_are_generated_from_both_name_components() {
        for name in ["methyl propanoate", "ethyl butanoate", "propyl pentanoate"] {
            let parsed = parse_p65_6_3_2_ester(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_2_ester_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
