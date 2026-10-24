//! P-63.7 directly displayed polyfunctional examples and class seniority.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

// P-63.7, PDF p. 545. Equal-composition oriented hydroperoxide analogues
// share one rank because seniority is based on the numbers of O/S/Se/Te
// atoms, not which end is attached to the parent.
const SENIORITY_CLASSES: &[&str] = &[
    "hydroxy:OH",
    "hydroxy-analogue:SH",
    "hydroxy-analogue:SeH",
    "hydroxy-analogue:TeH",
    "hydroperoxide:OOH",
    "hydroperoxide-analogue:OSH/SOH",
    "hydroperoxide-analogue:OSeH/SeOH",
    "hydroperoxide-analogue:OTeH/TeOH",
    "hydroperoxide-analogue:SSH",
    "hydroperoxide-analogue:SSeH/SeSH",
    "hydroperoxide-analogue:STeH/TeSH",
    "hydroperoxide-analogue:SeSeH",
    "hydroperoxide-analogue:SeTeH/TeSeH",
    "hydroperoxide-analogue:TeTeH",
    "amine",
    "imine",
    "ether:O",
    "ether-analogue:S",
    "ether-analogue:Se",
    "ether-analogue:Te",
    "peroxide:OO",
    "peroxide-analogue:OS",
    "peroxide-analogue:OSe",
    "peroxide-analogue:OTe",
    "peroxide-analogue:SS",
    "peroxide-analogue:SSe",
    "peroxide-analogue:STe",
    "peroxide-analogue:SeSe",
    "peroxide-analogue:SeTe",
    "peroxide-analogue:TeTe",
];

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    rule: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "2-methyl-2-(sulfanyloxy)propane-1-thiol",
        "CC(CS)(C)OS",
        "thiol outranks the OSH analogue for suffix citation",
    ),
    pin(
        "2-(2-hydroxyethyl)phenol",
        "OCCC1=C(O)C=CC=C1",
        "phenol/chain tie is resolved by choosing the ring parent",
    ),
    general(
        "2-(2-hydroxyphenyl)ethan-1-ol",
        "OCCC1=C(O)C=CC=C1",
        "chain-parent alternative to the preferred phenol name",
    ),
    pin(
        "1-(2-hydroxyphenyl)ethane-1,2-diol",
        "OC1=C(C(O)CO)C=CC=C1",
        "two chain hydroxy suffixes outrank one phenol suffix",
    ),
    pin(
        "2-(selanyloxy)ethane-1-peroxol",
        "[SeH]OCCOO",
        "peroxol outranks its chalcogen-analogue prefix",
    ),
    pin(
        "1-amino-2-methylpropan-2-peroxol",
        "NCC(C)(C)OO",
        "peroxol outranks amine",
    ),
    pin(
        "2-(methanesulfonyl)ethan-1-ol",
        "CS(=O)(=O)CCO",
        "alcohol suffix with the P-63.6 acid-derived prefix",
    ),
    general(
        "2-(methylsulfonyl)ethan-1-ol",
        "CS(=O)(=O)CCO",
        "general alkylsulfonyl prefix alternative",
    ),
    pin(
        "2-[(2-hydroperoxy-1-hydroxycyclohexyl)peroxy]cyclohexan-1-one",
        "OOC1C(O)(CCCCC1)OOC2CCCCC2=O",
        "ketone outranks alcohol and peroxol",
    ),
    pin("2-aminoethan-1-ol", "NCCO", "alcohol outranks amine"),
    pin(
        "1-(ethylperoxy)-2-methoxyethane",
        "CCOOCCOC",
        "parent orientation maximizes substituent count",
    ),
    pin(
        "1-methoxy-3-(methylsulfanyl)propane",
        "COCCCSC",
        "ether oxygen outranks sulfur analogue",
    ),
    general(
        "1-methoxy-3-(methylthio)propane",
        "COCCCSC",
        "general thio-prefix alternative",
    ),
    pin(
        "1-(methyldisulfanyl)-1-(methylsulfanyl)pent-1-ene",
        "CSSC(=CCCC)SC",
        "substitutive prefixes outrank functional-class disulfide constructions",
    ),
    pin(
        "3-(trimethoxysilyl)propane-1-thiol",
        "CO[Si](OC)(OC)CCCS",
        "thiol suffix outranks silane parent selection",
    ),
    pin(
        "1-{[2-(ethylsulfanyl)-1-(propylsulfanyl)ethen-1-yl]sulfanyl}propane",
        "CCSC=C(SCCC)SCCC",
        "substitutive name because acyclic-hydrocarbon multiplication is forbidden",
    ),
    pin(
        "2-[di(butan-2-yl)amino]butan-2-ol",
        "CCC(C)N(C(C)(O)CC)C(C)CC",
        "preferred substituent-prefix construction",
    ),
    general(
        "2-[bis(1-methylpropyl)amino]butan-2-ol",
        "CCC(C)N(C(C)(O)CC)C(C)CC",
        "general systematic substituent-group alternative",
    ),
    pin(
        "3-[amino(methyl)silyl]-3-[(aminomethyl)silyl]cyclopentan-1-ol",
        "N[SiH](C)C1([SiH2]CN)CC(O)CC1",
        "alphabetical comparison continues to the fourth character",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "2-(1,2-dihydroxyethyl)phenol",
    "ethanolamine",
    "[(2-methoxyethyl)peroxy]ethane",
    "methyl 1-(methylsulfanyl)pent-1-en-1-yl disulfide",
    "methyl[1-(methylsulfanyl)pent-1-en-1-yl]disulfane",
    "trimethoxy(3-sulfanylpropyl)silane",
    "2-(di-sec-butylamino)butan-2-ol",
    "3-[(aminomethyl)silyl]-3-[amino(methyl)silyl]cyclopentan-1-ol",
];

pub(crate) fn name_p63_7_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_7_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_7_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    ensure_seniority_table()?;
    if p63_7_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.7 explicitly excludes `{name}`"),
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
        .ok_or_else(|| unsupported("name is not a directly displayed P-63.7 form"))?;
    Ok((source_graph(source)?, result(source)))
}

pub(crate) fn p63_7_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

fn seniority_rank(class: &str) -> Option<usize> {
    SENIORITY_CLASSES
        .iter()
        .position(|candidate| *candidate == class)
}

fn ensure_seniority_table() -> Result<(), NamingFailure> {
    if SENIORITY_CLASSES.len() != 30
        || seniority_rank("hydroxy:OH") >= seniority_rank("amine")
        || seniority_rank("amine") >= seniority_rank("ether:O")
        || seniority_rank("ether:O") >= seniority_rank("peroxide:OO")
        || seniority_rank("peroxide:OO") >= seniority_rank("peroxide-analogue:OS")
        || seniority_rank("peroxide-analogue:OS") >= seniority_rank("peroxide-analogue:OSe")
        || seniority_rank("peroxide-analogue:OSe") >= seniority_rank("peroxide-analogue:OTe")
        || seniority_rank("peroxide-analogue:OTe") >= seniority_rank("peroxide-analogue:SS")
        || seniority_rank("peroxide-analogue:SS") >= seniority_rank("peroxide-analogue:SSe")
        || seniority_rank("peroxide-analogue:SSe") >= seniority_rank("peroxide-analogue:STe")
        || seniority_rank("peroxide-analogue:STe") >= seniority_rank("peroxide-analogue:SeSe")
        || seniority_rank("peroxide-analogue:SeSe") >= seniority_rank("peroxide-analogue:SeTe")
        || seniority_rank("peroxide-analogue:SeTe") >= seniority_rank("peroxide-analogue:TeTe")
    {
        return Err(invalid("P-63.7 seniority table is incomplete or unordered"));
    }
    Ok(())
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    ensure_seniority_table()?;
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly displayed P-63.7 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-63.7 source graph for `{}` is invalid: {message}",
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
            rule_id: "en.iupac2013.p-63.7".into(),
            source_section: "P-63.7".into(),
            summary: format!("applied P-63.7 priority: {}", source.rule),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, rule: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        rule,
    }
}

const fn general(name: &'static str, smiles: &'static str, rule: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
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
        rule_area: "P-63.7 polyfunctional compounds".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn full_p63_7_seniority_sequence_is_executable() {
        ensure_seniority_table().unwrap();
        assert_eq!(SENIORITY_CLASSES.len(), 30);
        assert!(seniority_rank("hydroxy:OH") < seniority_rank("hydroxy-analogue:SH"));
        assert!(seniority_rank("hydroxy-analogue:SH") < seniority_rank("hydroxy-analogue:SeH"));
        assert!(seniority_rank("hydroxy-analogue:SeH") < seniority_rank("hydroxy-analogue:TeH"));
    }

    #[test]
    fn every_displayed_p63_7_name_uses_a_public_graph_route() {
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
    fn every_printed_not_name_is_a_hard_boundary() {
        let engine = EnglishIupac2013Engine;
        for name in REJECTED_NAMES {
            assert!(p63_7_rejected_name(name));
            assert!(matches!(
                engine.parse_name(&NameInput {
                    name: (*name).into(),
                    language: NamingLanguage::English,
                    kind: None,
                }),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
