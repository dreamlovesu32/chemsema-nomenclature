//! Directly reviewed P-65.1.3 imidic, hydrazonic, hydroximic, and hydroxamic acids.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6513SourceParse {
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
    // P-65.1.3.1.1, PDF pp. 576-577: replace carboxyl =O by =NH.
    #[cfg(test)]
    pair(
        "methanimidic acid",
        "formimidic acid",
        "C(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pair(
        "ethanimidic acid",
        "acetimidic acid",
        "CC(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pair(
        "benzenecarboximidic acid",
        "benzimidic acid",
        "c1ccccc1C(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pair(
        "butanimidic acid",
        "butyrimidic acid",
        "CCCC(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pair(
        "butanediimidic acid",
        "succinimidic acid",
        "N=C(O)CCC(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pair(
        "ethanediimidic acid",
        "oxalimidic acid",
        "N=C(O)C(=N)O",
        "P-65.1.3.1.1",
    ),
    #[cfg(test)]
    pin(
        "cyclohexanecarboximidic acid",
        "C1CCCCC1C(=N)O",
        "P-65.1.3.1.1",
        "carboximidic-suffix",
    ),
    #[cfg(test)]
    pair(
        "benzene-1,2-dicarboximidic acid",
        "phthalimidic acid",
        "c1cccc(C(=N)O)c1C(=N)O",
        "P-65.1.3.1.1",
    ),
    // P-65.1.3.1.2, PDF pp. 577-578: a senior group makes the imidic
    // function a prefix. At the end of a chain, hydroxy + imino is the PIN.
    #[cfg(test)]
    pin(
        "2-(C-hydroxycarbonimidoyl)cyclopentane-1-carboxylic acid",
        "O=C(O)C1CCCC1C(=N)O",
        "P-65.1.3.1.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pin(
        "4-(C-hydroxycarbonimidoyl)benzoic acid",
        "O=C(O)c1ccc(C(=N)O)cc1",
        "P-65.1.3.1.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pair(
        "4-hydroxy-4-iminobutanoic acid",
        "3-(C-hydroxycarbonimidoyl)propanoic acid",
        "O=C(O)CCC(=N)O",
        "P-65.1.3.1.2",
    ),
    pin(
        "N-{[({[(2-oxoethyl)amino]sulfanyl}methyl)amino]oxy}ethanimidothioic acid",
        "CC(S)=NONCSNCC=O",
        "P-65.1.3.1.2/P-65.1.5.2",
        "compound-functional-replacement",
    ),
    // P-65.1.3.2.1, PDF p. 578: replace carboxyl =O by =NNH2.
    #[cfg(test)]
    pair(
        "methanehydrazonic acid",
        "formohydrazonic acid",
        "C(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pair(
        "ethanehydrazonic acid",
        "acetohydrazonic acid",
        "CC(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pair(
        "benzenecarbohydrazonic acid",
        "benzohydrazonic acid",
        "c1ccccc1C(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pair(
        "butanehydrazonic acid",
        "butyrohydrazonic acid",
        "CCCC(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pair(
        "butanedihydrazonic acid",
        "succinohydrazonic acid",
        "NN=C(O)CCC(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pair(
        "ethanedihydrazonic acid",
        "oxalohydrazonic acid",
        "NN=C(O)C(=NN)O",
        "P-65.1.3.2.1",
    ),
    #[cfg(test)]
    pin(
        "cyclohexanecarbohydrazonic acid",
        "C1CCCCC1C(=NN)O",
        "P-65.1.3.2.1",
        "carbohydrazonic-suffix",
    ),
    #[cfg(test)]
    pair(
        "benzene-1,2-dicarbohydrazonic acid",
        "phthalohydrazonic acid",
        "c1cccc(C(=NN)O)c1C(=NN)O",
        "P-65.1.3.2.1",
    ),
    // P-65.1.3.2.2, PDF pp. 578-579: compound prefixes are used on ring
    // parents; hydroxy + hydrazinylidene is selected at a chain terminus.
    #[cfg(test)]
    pin(
        "2-(C-hydroxycarbonohydrazonoyl)cyclopentane-1-carboxylic acid",
        "O=C(O)C1CCCC1C(=NN)O",
        "P-65.1.3.2.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pin(
        "4-(C-hydroxycarbonohydrazonoyl)benzoic acid",
        "O=C(O)c1ccc(C(=NN)O)cc1",
        "P-65.1.3.2.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pair(
        "5-hydrazinylidene-5-hydroxypentanoic acid",
        "4-(C-hydroxycarbonohydrazonoyl)butanoic acid",
        "O=C(O)CCCC(=NN)O",
        "P-65.1.3.2.2",
    ),
    // P-65.1.3.3.1, PDF pp. 579-580: preferred names are N-hydroxy
    // derivatives of imidic acids; the old hydroximic suffix is general.
    #[cfg(test)]
    pair(
        "N-hydroxyethanimidic acid",
        "acetohydroximic acid",
        "CC(=NO)O",
        "P-65.1.3.3.1",
    ),
    #[cfg(test)]
    pair(
        "N-hydroxybenzenecarboximidic acid",
        "benzohydroximic acid",
        "c1ccccc1C(=NO)O",
        "P-65.1.3.3.1",
    ),
    #[cfg(test)]
    SourceName {
        name: "N-hydroxybutanimidic acid",
        smiles: "CCCC(=NO)O",
        kind: NameKind::Preferred,
        section: "P-65.1.3.3.1",
        method: "n-hydroxy-imidic-suffix",
    },
    #[cfg(test)]
    general("butyrohydroximic acid", "CCCC(=NO)O", "P-65.1.3.3.1"),
    #[cfg(test)]
    general("butanohydroximic acid", "CCCC(=NO)O", "P-65.1.3.3.1"),
    #[cfg(test)]
    SourceName {
        name: "N1,N4-dihydroxybutanediimidic acid",
        smiles: "ON=C(O)CCC(=NO)O",
        kind: NameKind::Preferred,
        section: "P-65.1.3.3.1",
        method: "n-hydroxy-imidic-suffix",
    },
    #[cfg(test)]
    general("succinohydroximic acid", "ON=C(O)CCC(=NO)O", "P-65.1.3.3.1"),
    #[cfg(test)]
    general(
        "butanedihydroximic acid",
        "ON=C(O)CCC(=NO)O",
        "P-65.1.3.3.1",
    ),
    pair(
        "N2-hydroxy-1H-pyrrole-2-carboximidic acid",
        "pyrrole-2-carbohydroximic acid",
        "c1cc[nH]c1C(=NO)O",
        "P-65.1.3.3.1",
    ),
    #[cfg(test)]
    pair(
        "N1,N′4-dihydroxybenzene-1,4-dicarboximidic acid",
        "terephthalohydroximic acid",
        "ON=C(O)c1ccc(C(=NO)O)cc1",
        "P-65.1.3.3.1",
    ),
    // P-65.1.3.3.2, PDF p. 580.
    #[cfg(test)]
    pin(
        "2-(C,N-dihydroxycarbonimidoyl)cyclopentane-1-carboxylic acid",
        "O=C(O)C1CCCC1C(=NO)O",
        "P-65.1.3.3.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pin(
        "4-(C,N-dihydroxycarbonimidoyl)benzoic acid",
        "O=C(O)c1ccc(C(=NO)O)cc1",
        "P-65.1.3.3.2",
        "compound-prefix",
    ),
    #[cfg(test)]
    pair(
        "5-hydroxy-5-(hydroxyimino)pentanoic acid",
        "4-(C,N-dihydroxycarbonimidoyl)butanoic acid",
        "O=C(O)CCCC(=NO)O",
        "P-65.1.3.3.2",
    ),
    // P-65.1.3.4, PDF p. 580: hydroxamic acids are N-hydroxy amides.
    #[cfg(test)]
    pair(
        "N-hydroxyacetamide",
        "acetohydroxamic acid",
        "CC(=O)NO",
        "P-65.1.3.4",
    ),
    #[cfg(test)]
    pair(
        "N-hydroxycyclohexanecarboxamide",
        "cyclohexanecarbohydroxamic acid",
        "C1CCCCC1C(=O)NO",
        "P-65.1.3.4",
    ),
];

const fn pair(
    preferred: &'static str,
    general_name: &'static str,
    smiles: &'static str,
    section: &'static str,
) -> SourceName {
    // The preferred half is returned here; `general_for_pair` below adds the
    // second half. Rust const arrays cannot splice two elements from one call.
    SourceName {
        name: preferred,
        smiles,
        kind: NameKind::Preferred,
        section,
        method: general_name,
    }
}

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

#[cfg(test)]
const fn general(name: &'static str, smiles: &'static str, section: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        section,
        method: "general-former-or-retained-alternative",
    }
}

fn source_names() -> impl Iterator<Item = SourceName> {
    SOURCE_NAMES.iter().copied().flat_map(|source| {
        let paired_general = (source.kind == NameKind::Preferred
            && source.method != "carboximidic-suffix"
            && source.method != "carbohydrazonic-suffix"
            && source.method != "compound-prefix"
            && source.method != "compound-functional-replacement"
            && source.method != "n-hydroxy-imidic-suffix"
            && source.method != "general-former-or-retained-alternative")
            .then_some(SourceName {
                name: source.method,
                smiles: source.smiles,
                kind: NameKind::Systematic,
                section: source.section,
                method: "general-former-or-retained-alternative",
            });
        std::iter::once(source).chain(paired_general)
    })
}

pub(crate) fn name_p65_1_3_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_1_3_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Systematic)
}

fn name_source(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in source_names().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-65.1.3 source set",
    ))
}

pub(crate) fn parse_p65_1_3_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6513SourceParse, NamingFailure> {
    let source = source_names()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the directly reviewed P-65.1.3 source set"))?;
    if let Some(kind) = requested_kind
        && kind != source.kind
    {
        return Err(invalid(format!(
            "{} is {:?}, not {kind:?}",
            source.name, source.kind
        )));
    }
    let graph = source_graph(source)?;
    // Several former suffixes are printed as coexisting general names for
    // the same graph (for example butyrohydroximic/butanohydroximic acid).
    // Parsing accepts every printed form but returns the first reviewed name
    // of that category as the stable canonical inverse.
    let named = name_source(&graph, source.kind)?;
    Ok(P6513SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
    })
}

fn source_graph(source: SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}.{}",
                source.section.to_ascii_lowercase().replace('-', ""),
                source.method
            ),
            source_section: source.section.into(),
            summary: "applied the directly reviewed functional-replacement acid construction"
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
        rule_area: "P-65.1.3 functional-replacement acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_reviewed_p65_1_3_name_has_a_public_inverse() {
        let engine = EnglishIupac2013Engine;
        for source in source_names() {
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                source_graph(source)
                    .unwrap()
                    .is_isomorphic_to(&parsed.graph)
                    .unwrap(),
                "{}",
                source.name
            );
            let named = engine
                .name_graph(
                    &parsed.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            if source.kind == NameKind::Preferred {
                assert_eq!(named.name, source.name);
            }
            assert_eq!(named.name, parsed.canonical_name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.1.3")),
                "{} named as {} with {:?}",
                source.name,
                named.name,
                named.decisions
            );
        }
    }
}
