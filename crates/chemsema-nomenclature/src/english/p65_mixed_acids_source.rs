//! Direct-source P-65.1.6 amic, anilic, and aldehydic acids.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6516SourceParse {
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
    // P-65.1.6.1, PDF p. 586.
    pin(
        "3-bromo-2-carbamoylbenzoic acid",
        "O=C(O)c1c(C(=O)N)c(Br)ccc1",
        "P-65.1.6.1",
        "preferred-carbamoyl-prefix",
    ),
    general(
        "2-(aminocarbonyl)-3-bromobenzoic acid",
        "O=C(O)c1c(C(=O)N)c(Br)ccc1",
        "P-65.1.6.1",
        "general-aminocarbonyl-prefix",
    ),
    pin(
        "4-(dimethylcarbamoyl)benzoic acid",
        "O=C(O)c1ccc(C(=O)N(C)C)cc1",
        "P-65.1.6.1",
        "preferred-substituted-carbamoyl-prefix",
    ),
    general(
        "4-[(dimethylamino)carbonyl]benzoic acid",
        "O=C(O)c1ccc(C(=O)N(C)C)cc1",
        "P-65.1.6.1",
        "general-concatenated-prefix",
    ),
    general(
        "N,N-dimethylterephthalamic acid",
        "O=C(O)c1ccc(C(=O)N(C)C)cc1",
        "P-65.1.6.1",
        "general-amic-acid-name",
    ),
    pin(
        "4-amino-4-oxobutanoic acid",
        "O=C(O)CCC(=O)N",
        "P-65.1.6.1",
        "preferred-terminal-amino-and-oxo-prefixes",
    ),
    general(
        "3-carbamoylpropanoic acid",
        "O=C(O)CCC(=O)N",
        "P-65.1.6.1",
        "general-carbamoyl-prefix",
    ),
    general(
        "3-(aminocarbonyl)propanoic acid",
        "O=C(O)CCC(=O)N",
        "P-65.1.6.1",
        "general-aminocarbonyl-prefix",
    ),
    general(
        "succinamic acid",
        "O=C(O)CCC(=O)N",
        "P-65.1.6.1",
        "general-amic-acid-name",
    ),
    pin(
        "oxamic acid",
        "NC(=O)C(=O)O",
        "P-65.1.6.1",
        "retained-preferred-exception",
    ),
    // P-65.1.6.2, PDF pp. 586-587.
    pin(
        "5-anilino-5-oxopentanoic acid",
        "O=C(O)CCCC(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "preferred-terminal-anilino-and-oxo-prefixes",
    ),
    general(
        "5-oxo-5-(phenylamino)pentanoic acid",
        "O=C(O)CCCC(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "general-phenylamino-prefix",
    ),
    general(
        "4-(phenylcarbamoyl)butanoic acid",
        "O=C(O)CCCC(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "general-phenylcarbamoyl-prefix",
    ),
    general(
        "N-phenylglutaramic acid",
        "O=C(O)CCCC(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "general-n-substituted-amic-name",
    ),
    general(
        "glutaranilic acid",
        "O=C(O)CCCC(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "general-anilic-acid-name",
    ),
    pin(
        "anilino(oxo)acetic acid",
        "O=C(O)C(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "preferred-terminal-anilino-and-oxo-prefixes",
    ),
    general(
        "oxalanilic acid",
        "O=C(O)C(=O)Nc1ccccc1",
        "P-65.1.6.2",
        "general-anilic-acid-name",
    ),
    pin(
        "2-[(4-nitrophenyl)carbamoyl]benzoic acid",
        "O=C(O)c1ccccc1C(=O)Nc2ccc([N+](=O)[O-])cc2",
        "P-65.1.6.2",
        "preferred-substituted-phenylcarbamoyl-prefix",
    ),
    general(
        "N-(4-nitrophenyl)phthalamic acid",
        "O=C(O)c1ccccc1C(=O)Nc2ccc([N+](=O)[O-])cc2",
        "P-65.1.6.2",
        "general-n-substituted-amic-name",
    ),
    general(
        "4'-nitrophthalanilic acid",
        "O=C(O)c1ccccc1C(=O)Nc2ccc([N+](=O)[O-])cc2",
        "P-65.1.6.2",
        "general-anilic-acid-name",
    ),
    // P-65.1.6.3, PDF p. 587.
    pin(
        "4-formylbenzoic acid",
        "O=C(O)c1ccc(C=O)cc1",
        "P-65.1.6.3",
        "preferred-formyl-prefix",
    ),
    general(
        "terephthalaldehydic acid",
        "O=C(O)c1ccc(C=O)cc1",
        "P-65.1.6.3",
        "general-aldehydic-acid-name",
    ),
    pin(
        "4-oxobutanoic acid",
        "O=C(O)CCC=O",
        // P-65.1.6.3 supplies the mixed-acid example; P-66.6.1.3 supplies
        // the aldehyde-specific oxo/formyl choice at a terminal chain site.
        "P-65.1.6.3/P-66.6.1.3",
        "preferred-terminal-oxo-prefix",
    ),
    general(
        "3-formylpropanoic acid",
        "O=C(O)CCC=O",
        "P-65.1.6.3/P-66.6.1.3",
        "general-formyl-prefix",
    ),
    general(
        "succinaldehydic acid",
        "O=C(O)CCC=O",
        "P-65.1.6.3",
        "general-aldehydic-acid-name",
    ),
    pin(
        "oxoacetic acid",
        "O=C(O)C=O",
        "P-65.1.6.3",
        "preferred-terminal-oxo-prefix",
    ),
];

const REJECTED_NAMES: &[&str] = &["oxalamic acid", "glyoxylic acid"];

const fn pin(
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

const fn general(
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

pub(crate) fn p65_1_6_rejected_source_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p65_1_6_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_1_6_source_systematic(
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
        "graph is outside the directly reviewed P-65.1.6 source set",
    ))
}

pub(crate) fn parse_p65_1_6_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6516SourceParse, NamingFailure> {
    if p65_1_6_rejected_source_name(name) {
        return Err(invalid(format!(
            "{name} is explicitly displaced by P-65.1.6"
        )));
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the directly reviewed P-65.1.6 source set"))?;
    if let Some(kind) = requested_kind
        && kind != source.kind
    {
        return Err(invalid(format!(
            "{} is {:?}, not {kind:?}",
            source.name, source.kind
        )));
    }
    let graph = source_graph(source)?;
    let named = name_source(&graph, source.kind)?;
    Ok(P6516SourceParse {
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
            rule_id: format!("en.iupac2013.p65.1.6.{}", source.method),
            source_section: source.section.into(),
            summary:
                "selected the systematic acid-plus-prefix route or its permitted general amic/anilic/aldehydic alternative"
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
        rule_area: "P-65.1.6 amic, anilic, and aldehydic acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p65_1_6_name_has_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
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
                    .any(|decision| decision.source_section.starts_with("P-65.1.6")),
                "{}",
                source.name
            );
        }
    }

    #[test]
    fn displaced_retained_names_are_rejected() {
        for name in REJECTED_NAMES {
            assert!(matches!(
                parse_p65_1_6_source(name, None),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
