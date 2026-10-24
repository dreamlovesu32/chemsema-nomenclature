//! P-63.3.1 directly displayed peroxides and their same-chalcogen analogues.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    graph: SourceGraph,
    kind: NameKind,
    method: &'static str,
}

#[derive(Clone, Copy)]
enum SourceGraph {
    Smiles(&'static str),
    TetrathiaPhane,
}

// P-63.3.1, PDF pp. 539-540: method (1) supplies the ordinary
// substitutive PINs; methods (3)-(5) supply PINs when their own conditions
// apply. Functional-class names and the printed dithio/diseleno/ditelluro
// alternatives are general names rather than preferred outputs.
const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "(methylperoxy)ethane",
        "COOCC",
        "method (1), substitutive peroxy prefix",
    ),
    general(
        "ethyl methyl peroxide",
        "COOCC",
        "method (2), functional class",
    ),
    pin(
        "2-(methylperoxy)propane",
        "COOC(C)C",
        "method (1), substitutive peroxy prefix",
    ),
    general(
        "isopropyl methyl peroxide",
        "COOC(C)C",
        "method (2), retained substituent-group names",
    ),
    general(
        "methyl 1-methylethyl peroxide",
        "COOC(C)C",
        "method (2), systematic substituent-group names",
    ),
    pin(
        "(methyldisulfanyl)methane",
        "CSSC",
        "method (1), substitutive disulfanyl prefix",
    ),
    general("dimethyl disulfide", "CSSC", "method (2), functional class"),
    pin(
        "1-[(propan-2-yl)diselanyl]propane",
        "CC(C)[Se][Se]CCC",
        "method (1), substitutive diselanyl prefix",
    ),
    general(
        "isopropyl propyl diselenide",
        "CC(C)[Se][Se]CCC",
        "method (2), retained substituent-group names",
    ),
    general(
        "1-methylethyl propyl diselenide",
        "CC(C)[Se][Se]CCC",
        "method (2), systematic substituent-group names",
    ),
    pin(
        "(ethylperoxy)benzene",
        "CCOOC1=CC=CC=C1",
        "method (1), substitutive peroxy prefix",
    ),
    general(
        "ethyl phenyl peroxide",
        "CCOOC1=CC=CC=C1",
        "method (2), functional class",
    ),
    pin(
        "1-(methyldiselanyl)-2-(methyldisulfanyl)ethane",
        "C[Se][Se]CCSSC",
        "method (1), two substitutive prefixes",
    ),
    general(
        "1-(methyldiseleno)-2-(methyldithio)ethane",
        "C[Se][Se]CCSSC",
        "method (1), general diseleno/dithio prefixes",
    ),
    pin(
        "1-(methyldiselanyl)-2-(methylditellanyl)disilane",
        "C[Se][Se][SiH2][SiH2][Te][Te]C",
        "method (1), substitutive prefixes on the P-12.2 preselected parent",
    ),
    general(
        "1-(methyldiseleno)-2-(methylditelluro)disilane",
        "C[Se][Se][SiH2][SiH2][Te][Te]C",
        "method (1), general diseleno/ditelluro prefixes",
    ),
    pin(
        "4,4′-peroxydibenzoic acid",
        "O=C(O)C1=CC=C(OOC2=CC=C(C(=O)O)C=C2)C=C1",
        "method (3), multiplicative peroxy construction",
    ),
    general(
        "4-[(4-carboxyphenyl)peroxy]benzoic acid",
        "O=C(O)C1=CC=C(OOC2=CC=C(C(=O)O)C=C2)C=C1",
        "method (1), substitutive alternative",
    ),
    pin(
        "4,4′-disulfanediyldiphenol",
        "OC1=CC=C(SSC2=CC=C(O)C=C2)C=C1",
        "method (3), multiplicative disulfanediyl construction",
    ),
    general(
        "4,4′-dithiodiphenol",
        "OC1=CC=C(SSC2=CC=C(O)C=C2)C=C1",
        "method (3), general dithio alternative",
    ),
    pin(
        "2,4,5,8,11-pentathiododecane",
        "CSCSSCCSCCSC",
        "method (4), skeletal replacement",
    ),
    special_pin(
        "2,4,5,7-tetrathia-1,8(1),3,6(1,3)-tetrabenzenaoctaphane",
        SourceGraph::TetrathiaPhane,
        "method (5), phane nomenclature",
    ),
];

pub(crate) fn name_p63_3_1_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_3_1_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_3_1_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p63_3_1_nonrecommended_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.3.1 does not recommend `{name}`"),
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.3.1 form"))?;
    Ok((source_graph(source)?, result(source)))
}

/// P-63.3.1, PDF p. 539: class names such as `dithioperoxide` and
/// substituent names based on dioxidane/disulfane/diselane/ditellane are
/// explicitly not recommended.
pub(crate) fn p63_3_1_nonrecommended_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    let obsolete_class = [
        "dithioperoxide",
        "diselenoperoxide",
        "ditelluroperoxide",
        "ditellurium peroxide",
    ]
    .iter()
    .any(|term| lower.contains(term));
    let substituted_parent_hydride = ["dioxidane", "disulfane", "diselane", "ditellane"]
        .iter()
        .any(|parent| {
            lower.ends_with(parent)
                && (lower.contains('-') || lower.contains('(') || lower.contains(')'))
        });
    obsolete_class || substituted_parent_hydride
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.3.1 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.graph {
        SourceGraph::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "P-63.3.1 source graph for `{}` is invalid: {message}",
                source.name
            ))
        }),
        SourceGraph::TetrathiaPhane => super::p26_phanes::parse_p26_phane_parent(
            "2,4,5,7-tetrathia-1,8(1),3,6(1,3)-tetrabenzenaoctaphane",
        )
        .map(|parsed| parsed.graph),
    }
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-63.3.1".into(),
            source_section: "P-63.3.1".into(),
            summary: format!("applied the directly reviewed P-63.3.1 {}", source.method),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Preferred,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Systematic,
        method,
    }
}

const fn special_pin(name: &'static str, graph: SourceGraph, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph,
        kind: NameKind::Preferred,
        method,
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
        rule_area: "P-63.3.1 peroxides and same-chalcogen analogues".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p63_3_1_name_uses_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source)
                .unwrap_or_else(|error| panic!("{} graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(SOURCE_NAMES.iter().any(|candidate| {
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
    fn nonrecommended_families_are_boundaries_not_preferred_fallbacks() {
        for name in [
            "ethyl methyl dithioperoxide",
            "1-ethyl-2-methyldioxidane",
            "1-ethyl-2-methyldisulfane",
            "1-ethyl-2-methyldiselane",
            "1-ethyl-2-methylditellane",
        ] {
            assert!(p63_3_1_nonrecommended_name(name), "{name}");
        }
        assert!(!p63_3_1_nonrecommended_name("dioxidane"));
        assert!(!p63_3_1_nonrecommended_name("dimethyl disulfide"));
    }
}
