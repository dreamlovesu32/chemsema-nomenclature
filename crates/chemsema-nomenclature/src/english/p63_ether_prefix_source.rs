//! P-63.2.2 directly displayed ether and chalcogen-ether substituent prefixes.

use crate::graph::RadicalState;
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourcePrefix {
    name: &'static str,
    smiles: &'static str,
    free_atoms: &'static [usize],
    kind: NameKind,
    rule: &'static str,
}

const SOURCE_PREFIXES: &[SourcePrefix] = &[
    pin("pentyloxy", "CCCCCO", &[5], "P-63.2.2.1.1"),
    pin("(butan-2-yl)oxy", "CCC(C)O", &[4], "P-63.2.2.1.1"),
    general("1-methylpropoxy", "CCC(C)O", &[4], "P-63.2.2.1.1"),
    pin("(pyridin-2-yl)oxy", "n1c(O)cccc1", &[2], "P-63.2.2.1.1"),
    general("2-pyridyloxy", "n1c(O)cccc1", &[2], "P-63.2.2.1.1"),
    pin("(piperidin-1-yl)oxy", "N1(O)CCCCC1", &[1], "P-63.2.2.1.1"),
    general("piperidinooxy", "N1(O)CCCCC1", &[1], "P-63.2.2.1.1"),
    pin(
        "2-[(butan-2-yl)oxy]ethyl",
        "CCC(C)OCC",
        &[6],
        "P-63.2.2.1.1",
    ),
    pin("silyloxy", "[SiH3]O", &[1], "P-63.2.2.1.1"),
    pin("methylsulfanyl", "CS", &[1], "P-63.2.2.1.2"),
    general("methylthio", "CS", &[1], "P-63.2.2.1.2"),
    pin("phenylselanyl", "c1ccccc1[SeH]", &[6], "P-63.2.2.1.2"),
    general("phenylseleno", "c1ccccc1[SeH]", &[6], "P-63.2.2.1.2"),
    pin("methylenebis(oxy)", "OCO", &[0, 2], "P-63.2.2.1.3"),
    pin("methylenebis(sulfanediyl)", "SCS", &[0, 2], "P-63.2.2.1.3"),
    pin("sulfanediylbis(methylene)", "CSC", &[0, 2], "P-63.2.2.1.3"),
    pin("methoxy", "CO", &[1], "P-63.2.2.2"),
    pin("ethoxy", "CCO", &[2], "P-63.2.2.2"),
    pin("propoxy", "CCCO", &[3], "P-63.2.2.2"),
    pin("butoxy", "CCCCO", &[4], "P-63.2.2.2"),
    pin("phenoxy", "c1ccccc1O", &[6], "P-63.2.2.2"),
    pin("tert-butoxy", "CC(C)(C)O", &[4], "P-63.2.2.2"),
    general("isopropoxy", "CC(C)O", &[3], "P-63.2.2.2"),
    general("1-methylethoxy", "CC(C)O", &[3], "P-63.2.2.2"),
    pin("(propan-2-yl)oxy", "CC(C)O", &[3], "P-63.2.2.2"),
    pin("2-methylpropoxy", "CC(C)CO", &[4], "P-63.2.2.2"),
];

pub(crate) fn name_p63_2_2_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_2_2_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_2_2_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_2_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.2.2 excludes the obsolete prefix `{name}`"),
        });
    }
    let source = SOURCE_PREFIXES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.2.2 prefix"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_2_2_rejected_name(name: &str) -> bool {
    matches!(
        name,
        "siloxy" | "methylenedioxy" | "sulfanediyldimethylene" | "sec-butoxy" | "isobutoxy"
    )
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_PREFIXES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "fragment is outside the directly displayed P-63.2.2 {kind:?} prefix set"
    )))
}

fn source_graph(source: &SourcePrefix) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.2.2 source graph for `{}` is invalid: {message}",
            source.name
        ))
    })?;
    for &index in source.free_atoms {
        let atom = graph.atoms.get_mut(index).ok_or_else(|| {
            invalid(format!(
                "P-63.2.2 free-valence atom {index} for `{}` is absent",
                source.name
            ))
        })?;
        if atom.implicit_hydrogens > 0 {
            atom.implicit_hydrogens -= 1;
        }
        atom.radical = RadicalState::Doublet;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &SourcePrefix) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", source.rule.to_ascii_lowercase()),
            source_section: source.rule.into(),
            summary: format!(
                "constructed the directly reviewed `{}` prefix with {} explicit single free valence(s)",
                source.name,
                source.free_atoms.len()
            ),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(
    name: &'static str,
    smiles: &'static str,
    free_atoms: &'static [usize],
    rule: &'static str,
) -> SourcePrefix {
    SourcePrefix {
        name,
        smiles,
        free_atoms,
        kind: NameKind::Preferred,
        rule,
    }
}

const fn general(
    name: &'static str,
    smiles: &'static str,
    free_atoms: &'static [usize],
    rule: &'static str,
) -> SourcePrefix {
    SourcePrefix {
        name,
        smiles,
        free_atoms,
        kind: NameKind::Systematic,
        rule,
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-63.2.2 ether/chalcogen-ether substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_prefix_is_a_public_free_valence_graph() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_PREFIXES {
            let graph = source_graph(source).unwrap();
            assert_eq!(
                graph
                    .atoms
                    .iter()
                    .filter(|atom| atom.radical == RadicalState::Doublet)
                    .count(),
                source.free_atoms.len(),
                "{}",
                source.name
            );
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(SOURCE_PREFIXES.iter().any(|candidate| {
                candidate.kind == source.kind
                    && candidate.name == named.name
                    && source_graph(candidate)
                        .unwrap()
                        .is_isomorphic_to(&graph)
                        .unwrap()
            }));
        }
    }

    #[test]
    fn printed_not_and_no_longer_recommended_prefixes_are_hard_boundaries() {
        let engine = EnglishIupac2013Engine;
        for name in [
            "siloxy",
            "methylenedioxy",
            "sulfanediyldimethylene",
            "sec-butoxy",
            "isobutoxy",
        ] {
            assert!(p63_2_2_rejected_name(name));
            assert!(matches!(
                engine.parse_name(&NameInput {
                    name: name.into(),
                    language: NamingLanguage::English,
                    kind: None,
                }),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
