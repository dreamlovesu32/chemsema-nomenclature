//! Direct-source P-65.1.4 peroxycarboxylic-acid names.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6514SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-65.1.4.1, PDF pp. 580-581: the suffix is modified by an infix.
    #[cfg(test)]
    pin("methaneperoxoic acid", "C(=O)OO", "peroxoic-suffix"),
    #[cfg(test)]
    general("peroxyformic acid", "C(=O)OO", "retained-peroxy-prefix"),
    #[cfg(test)]
    general("performic acid", "C(=O)OO", "contracted-retained-name"),
    #[cfg(test)]
    pin("ethaneperoxoic acid", "CC(=O)OO", "peroxoic-suffix"),
    #[cfg(test)]
    general("peroxyacetic acid", "CC(=O)OO", "retained-peroxy-prefix"),
    #[cfg(test)]
    general("peracetic acid", "CC(=O)OO", "contracted-retained-name"),
    #[cfg(test)]
    pin("hexaneperoxoic acid", "CCCCCC(=O)OO", "peroxoic-suffix"),
    #[cfg(test)]
    pin(
        "benzenecarboperoxoic acid",
        "c1ccccc1C(=O)OO",
        "carboperoxoic-suffix",
    ),
    #[cfg(test)]
    general(
        "peroxybenzoic acid",
        "c1ccccc1C(=O)OO",
        "retained-peroxy-prefix",
    ),
    #[cfg(test)]
    general(
        "perbenzoic acid",
        "c1ccccc1C(=O)OO",
        "contracted-retained-name",
    ),
    #[cfg(test)]
    pin(
        "amino(oxo)ethaneperoxoic acid",
        "NC(=O)C(=O)OO",
        "systematic-substituent-prefixes",
    ),
    #[cfg(test)]
    general(
        "peroxyoxamic acid",
        "NC(=O)C(=O)OO",
        "retained-peroxy-prefix",
    ),
    #[cfg(test)]
    pin(
        "cyclohexanecarboperoxoic acid",
        "C1CCCCC1C(=O)OO",
        "carboperoxoic-suffix",
    ),
    #[cfg(test)]
    pin(
        "ethanediperoxoic acid",
        "OOC(=O)C(=O)OO",
        "diperoxoic-suffix",
    ),
    #[cfg(test)]
    general(
        "diperoxyoxalic acid",
        "OOC(=O)C(=O)OO",
        "retained-peroxy-prefix",
    ),
    // P-65.1.4.2, PDF pp. 581-582: use separate hydroperoxy + oxo at
    // an acyclic terminus; use carbonoperoxoyl elsewhere.
    #[cfg(test)]
    pin_section(
        "6-hydroperoxy-6-oxohexanoic acid",
        "O=C(O)CCCCC(=O)OO",
        "P-65.1.4.2",
        "terminal-hydroperoxy-and-oxo-prefixes",
    ),
    #[cfg(test)]
    general_section(
        "5-carbonoperoxoylpentanoic acid",
        "O=C(O)CCCCC(=O)OO",
        "P-65.1.4.2",
        "nonpreferred-terminal-carbonoperoxoyl",
    ),
    #[cfg(test)]
    general_section(
        "5-(hydroperoxycarbonyl)pentanoic acid",
        "O=C(O)CCCCC(=O)OO",
        "P-65.1.4.2",
        "general-compound-prefix",
    ),
    #[cfg(test)]
    pin_section(
        "2-carbonoperoxoylbenzoic acid",
        "O=C(O)c1ccccc1C(=O)OO",
        "P-65.1.4.2",
        "preferred-carbonoperoxoyl-prefix",
    ),
    #[cfg(test)]
    general_section(
        "2-(hydroperoxycarbonyl)benzoic acid",
        "O=C(O)c1ccccc1C(=O)OO",
        "P-65.1.4.2",
        "general-compound-prefix",
    ),
    #[cfg(test)]
    general_section(
        "monoperoxyphthalic acid",
        "O=C(O)c1ccccc1C(=O)OO",
        "P-65.1.4.2/P-65.1.4.1",
        "retained-peroxy-prefix",
    ),
    pin_section(
        "3-carbonoperoxoylpyridin-1-ium chloride",
        "[nH+]1cc(C(=O)OO)ccc1.[Cl-]",
        "P-65.1.4.2",
        "preferred-carbonoperoxoyl-prefix",
    ),
    general_section(
        "3-(hydroperoxycarbonyl)pyridin-1-ium chloride",
        "[nH+]1cc(C(=O)OO)ccc1.[Cl-]",
        "P-65.1.4.2",
        "general-compound-prefix",
    ),
];

#[cfg(test)]
const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    pin_section(name, smiles, "P-65.1.4.1", method)
}

#[cfg(test)]
const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    general_section(name, smiles, "P-65.1.4.1", method)
}

const fn pin_section(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        section,
        method,
    }
}

const fn general_section(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        section,
        method,
    }
}

pub(crate) fn name_p65_1_4_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_1_4_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Systematic)
}

fn name_source(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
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
        "graph is outside the directly reviewed P-65.1.4 source set",
    ))
}

pub(crate) fn parse_p65_1_4_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6514SourceParse, NamingFailure> {
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the directly reviewed P-65.1.4 source set"))?;
    if let Some(kind) = requested_kind
        && kind != source.kind
    {
        return Err(invalid(format!(
            "{} is {:?}, not {kind:?}",
            source.name, source.kind
        )));
    }
    let graph = source_graph(source)?;
    // Multiple general peroxy names may denote the same graph. Normalize to
    // the first directly reviewed name of that public category.
    let named = name_source(&graph, source.kind)?;
    Ok(P6514SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.1.4.{}", source.method),
            source_section: source.section.into(),
            summary:
                "selected the directly reviewed peroxycarboxylic-acid suffix or prefix construction"
                    .into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-65.1.4 peroxycarboxylic acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn all_displayed_peroxy_names_have_public_graph_routes() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(source_graph(source).unwrap().is_isomorphic_to(&parsed.graph).unwrap(),"{}",source.name);
            if source.kind==NameKind::Preferred {assert_eq!(parsed.canonical_name,source.name);}
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert_eq!(named.name, parsed.canonical_name, "{}", source.name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.1.4")),
                "{}",
                source.name
            );
        }
    }
}
