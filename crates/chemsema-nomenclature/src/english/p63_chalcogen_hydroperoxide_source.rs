//! P-63.4.2 chalcogen analogues of hydroperoxides.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Chalcogen {
    Oxygen,
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Clone, Copy)]
struct ReplacementSuffix {
    parent_bonded: Chalcogen,
    terminal_hydrogen_bonded: Chalcogen,
    locant: &'static str,
    suffix: &'static str,
}

// P-63.4.2.1, Table 6.1, PDF p. 542. Orientation is semantic: the first
// element is bonded to the parent and the second bears hydrogen. The OO
// baseline is `peroxol` in P-63.4.1 and is therefore not repeated here.
const REPLACEMENT_SUFFIXES: &[ReplacementSuffix] = &[
    replacement(Chalcogen::Sulfur, Chalcogen::Oxygen, "SO", "thioperoxol"),
    replacement(
        Chalcogen::Selenium,
        Chalcogen::Oxygen,
        "SeO",
        "selenoperoxol",
    ),
    replacement(
        Chalcogen::Tellurium,
        Chalcogen::Oxygen,
        "TeO",
        "telluroperoxol",
    ),
    replacement(Chalcogen::Oxygen, Chalcogen::Sulfur, "OS", "thioperoxol"),
    replacement(
        Chalcogen::Oxygen,
        Chalcogen::Selenium,
        "OSe",
        "selenoperoxol",
    ),
    replacement(
        Chalcogen::Oxygen,
        Chalcogen::Tellurium,
        "OTe",
        "telluroperoxol",
    ),
    replacement(Chalcogen::Sulfur, Chalcogen::Sulfur, "", "dithioperoxol"),
    replacement(
        Chalcogen::Selenium,
        Chalcogen::Sulfur,
        "SeS",
        "selenothioperoxol",
    ),
    replacement(
        Chalcogen::Tellurium,
        Chalcogen::Sulfur,
        "TeS",
        "tellurothioperoxol",
    ),
    replacement(
        Chalcogen::Sulfur,
        Chalcogen::Selenium,
        "SSe",
        "selenothioperoxol",
    ),
    replacement(
        Chalcogen::Sulfur,
        Chalcogen::Tellurium,
        "STe",
        "tellurothioperoxol",
    ),
    replacement(
        Chalcogen::Selenium,
        Chalcogen::Selenium,
        "",
        "diselenoperoxol",
    ),
    replacement(
        Chalcogen::Tellurium,
        Chalcogen::Selenium,
        "TeSe",
        "selenotelluroperoxol",
    ),
    replacement(
        Chalcogen::Selenium,
        Chalcogen::Tellurium,
        "SeTe",
        "selenotelluroperoxol",
    ),
    replacement(
        Chalcogen::Tellurium,
        Chalcogen::Tellurium,
        "",
        "ditelluroperoxol",
    ),
];

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-63.4.2.1, PDF p. 542.
    pin(
        "methane-SO-thioperoxol",
        "CSO",
        "P-63.4.2.1",
        "method (1), Table 6.1 SO suffix",
    ),
    general(
        "S-methyl thiohydroperoxide",
        "CSO",
        "P-63.4.2.1",
        "method (2), functional class",
    ),
    pin(
        "propane-1-OS-thioperoxol",
        "CCCOS",
        "P-63.4.2.1",
        "method (1), Table 6.1 OS suffix",
    ),
    general(
        "O-propyl thiohydroperoxide",
        "CCCOS",
        "P-63.4.2.1",
        "method (2), functional class",
    ),
    pin(
        "ethanedithioperoxol",
        "CCSS",
        "P-63.4.2.1",
        "method (1), Table 6.1 dithioperoxol suffix",
    ),
    general(
        "ethyl hydrodisulfide",
        "CCSS",
        "P-63.4.2.1",
        "method (2), functional class",
    ),
    general(
        "ethyl dithiohydroperoxide",
        "CCSS",
        "P-63.4.2.1",
        "method (2), replacement class name",
    ),
    pin(
        "methane-SSe-selenothioperoxol",
        "CS[Se]",
        "P-63.4.2.1",
        "method (1), Table 6.1 SSe suffix",
    ),
    general(
        "S-methyl selenothiohydroperoxide",
        "CS[Se]",
        "P-63.4.2.1",
        "method (2), functional class",
    ),
    // P-63.4.2.2, PDF p. 543.
    pin(
        "2-hydroperoxyethan-1-ol",
        "OOCCO",
        "P-63.4.2.2",
        "method (1), hydroperoxy prefix before alcohol suffix",
    ),
    pin(
        "disulfanylacetic acid",
        "SSCC(=O)O",
        "P-63.4.2.2",
        "method (1), disulfanyl prefix",
    ),
    general(
        "(dithiohydroperoxy)acetic acid",
        "SSCC(=O)O",
        "P-63.4.2.2",
        "method (2), replacement hydroperoxy prefix",
    ),
    pin(
        "3,4-bis(disulfanyl)benzamide",
        "NC(=O)C1=CC(SS)=C(SS)C=C1",
        "P-63.4.2.2",
        "method (1), multiplicative disulfanyl prefixes",
    ),
    general(
        "3,4-bis(dithiohydroperoxy)benzamide",
        "NC(=O)C1=CC(SS)=C(SS)C=C1",
        "P-63.4.2.2",
        "method (2), multiplicative replacement prefixes",
    ),
    pin(
        "3-(sulfanyloxy)propanenitrile",
        "SOCCC#N",
        "P-63.4.2.2",
        "method (1), combined simple prefixes",
    ),
    general(
        "3-(SO-thiohydroperoxy)propanenitrile",
        "SOCCC#N",
        "P-63.4.2.2",
        "method (2), element-locanted replacement prefix",
    ),
    pin(
        "4-[(hydroxyselanyl)methyl]benzoic acid",
        "O[Se]CC1=CC=C(C(=O)O)C=C1",
        "P-63.4.2.2",
        "method (1), combined simple prefixes",
    ),
    general(
        "4-[(OSe-selenohydroperoxy)methyl]benzoic acid",
        "O[Se]CC1=CC=C(C(=O)O)C=C1",
        "P-63.4.2.2",
        "method (2), element-locanted replacement prefix",
    ),
];

pub(crate) fn name_p63_4_2_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_4_2_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_4_2_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    ensure_replacement_table()?;
    if p63_4_2_obsolete_acid_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.4.2.1 replaces the former acid name `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.4.2 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_4_2_obsolete_acid_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    ["sulfenic acid", "selenenic acid", "tellurenic acid"]
        .iter()
        .any(|ending| lower.ends_with(ending))
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    ensure_replacement_table()?;
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.4.2 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    // The printed structures on pp. 542-543 are authoritative. In
    // particular, some external parsers interpret replacement-class words
    // as longer O-O chains; those interpretations are not used here.
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.4.2 source graph for `{}` is invalid: {message}",
            source.name
        ))
    })
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", source.section.to_ascii_lowercase()),
            source_section: source.section.into(),
            summary: format!("applied the directly reviewed {}", source.method),
        }],
        warnings: Vec::new(),
    }
}

fn ensure_replacement_table() -> Result<(), NamingFailure> {
    if REPLACEMENT_SUFFIXES.len() != 15
        || REPLACEMENT_SUFFIXES.iter().any(|entry| {
            entry.suffix.is_empty()
                || (entry.parent_bonded != entry.terminal_hydrogen_bonded
                    && entry.locant.is_empty())
        })
    {
        return Err(invalid("P-63.4.2 Table 6.1 is incomplete"));
    }
    Ok(())
}

const fn replacement(
    parent_bonded: Chalcogen,
    terminal_hydrogen_bonded: Chalcogen,
    locant: &'static str,
    suffix: &'static str,
) -> ReplacementSuffix {
    ReplacementSuffix {
        parent_bonded,
        terminal_hydrogen_bonded,
        locant,
        suffix,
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

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-63.4.2 chalcogen analogues of hydroperoxides".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};
    use std::collections::HashSet;

    #[test]
    fn table_6_1_has_all_fifteen_oriented_replacement_suffixes() {
        assert_eq!(REPLACEMENT_SUFFIXES.len(), 15);
        let pairs = REPLACEMENT_SUFFIXES
            .iter()
            .map(|entry| (entry.parent_bonded, entry.terminal_hydrogen_bonded))
            .collect::<HashSet<_>>();
        assert_eq!(pairs.len(), 15);
        assert!(REPLACEMENT_SUFFIXES.iter().all(|entry| {
            !entry.suffix.is_empty()
                && (entry.parent_bonded == entry.terminal_hydrogen_bonded
                    || !entry.locant.is_empty())
        }));
    }

    #[test]
    fn every_displayed_p63_4_2_name_uses_a_public_graph_route() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let graph = source_graph(source).unwrap();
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
    fn former_acid_names_are_a_generalized_boundary() {
        for name in [
            "methanesulfenic acid",
            "ethaneselenenic acid",
            "benzenetellurenic acid",
        ] {
            assert!(p63_4_2_obsolete_acid_name(name), "{name}");
        }
        assert!(!p63_4_2_obsolete_acid_name("methanesulfonic acid"));
    }
}
