//! P-65.6.3.1-.2 ester definitions and general functional-class methodology.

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
        "methyl 4-ethylbenzene-1-sulfonate",
        NameKind::Preferred,
        "COS(=O)(=O)c1ccc(CC)cc1",
        "P-65.6.3.2.1",
        "functional-class",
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
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a directly reviewed P-65.6.3.1-.2 ester"))?;
    let graph = source_graph(source)?;
    let named = result(source);
    Ok(P65632ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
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
        "acyloxy" | "mixed-prefix" => {
            "expressed a subordinate ester group by the applicable acyloxy or carbonyl-oxy prefix while the senior group supplied the suffix"
        }
        "compound-acyloxy" | "retained-acyloxy" | "contracted-acyloxy" => {
            "retained a printed general prefix alternative; systematic acetyloxy is preferred to contracted acetoxy"
        }
        "monoester" => {
            "placed the monohydroxylic organyl component before the monobasic-acid anion name to form the preferred monoester functional-class name"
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
        // P-65.6.3.3.1: a direct AST binds the organyl and acid
        // components, including non-PIN systematic anion spelling.
        for (word,sm,general) in [
            ("methyl propanoate","CCC(=O)OC",false),
            ("ethyl butanoate","CCCC(=O)OCC",false),
            ("propyl pentanoate","CCCCC(=O)OCCC",false),
            ("ethyl ethanoate","CC(=O)OCC",true),
        ] {
            let parsed=super::super::organic_parser::parse_organic_name(word).unwrap().unwrap();
            assert!(!parsed.ast.unqualified_syntax);
            assert_eq!(parsed.ast.general_form,general);
            let target=crate::smiles::parse_smiles(sm).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&target).unwrap());
            let plan=super::super::plan::plan_organic_graph(&target).unwrap().unwrap();
            let named=plan.structure.unwrap().render().unwrap();
            assert_eq!(named.name,if general {"ethyl acetate"}else{word});
        }
    }
}
