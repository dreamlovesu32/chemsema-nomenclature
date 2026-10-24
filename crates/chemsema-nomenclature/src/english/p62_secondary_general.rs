//! P-62.2.2 printed general alternatives for secondary and tertiary amines.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct GeneralName {
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
}

const GENERAL_NAMES: &[GeneralName] = &[
    // P-62.2.2.1, printed PDF p. 512.
    general("diphenylazane", "N-phenylaniline", "substituted-azane"),
    general("(diphenyl)amine", "N-phenylaniline", "pseudo-parent-amine"),
    general(
        "triethylazane",
        "N,N-diethylethanamine",
        "substituted-azane",
    ),
    general(
        "(triethyl)amine",
        "N,N-diethylethanamine",
        "pseudo-parent-amine",
    ),
    general(
        "bis(2-chloroethyl)azane",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "substituted-azane",
    ),
    general(
        "bis(2-chloroethyl)amine",
        "2-chloro-N-(2-chloroethyl)ethan-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(2-chloroethyl)(propyl)azane",
        "N-(2-chloroethyl)propan-1-amine",
        "substituted-azane",
    ),
    general(
        "(2-chloroethyl)(propyl)amine",
        "N-(2-chloroethyl)propan-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "butyl(ethyl)(propyl)azane",
        "N-ethyl-N-propylbutan-1-amine",
        "substituted-azane",
    ),
    general(
        "butyl(ethyl)(propyl)amine",
        "N-ethyl-N-propylbutan-1-amine",
        "pseudo-parent-amine",
    ),
    general("disilylazane", "N-silylsilanamine", "substituted-azane"),
    general("(disilyl)amine", "N-silylsilanamine", "pseudo-parent-amine"),
    general(
        "phenyl(pyridin-3-yl)azane",
        "N-phenylpyridin-3-amine",
        "substituted-azane",
    ),
    general(
        "phenyl(pyridin-3-yl)amine",
        "N-phenylpyridin-3-amine",
        "pseudo-parent-amine",
    ),
    // P-62.2.2.2, printed PDF pp. 512-513: parent selection and
    // alphanumerical ordering precede the general azane/amine construction.
    general(
        "(4-methylpent-4-en-2-yn-1-yl)di(propyl)azane",
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
        "substituted-azane",
    ),
    general(
        "(4-methylpent-4-en-2-yn-1-yl)di(propyl)amine",
        "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "dimethyl[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]azane",
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        "substituted-azane",
    ),
    general(
        "dimethyl[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]amine",
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        "pseudo-parent-amine",
    ),
    general(
        "dimethyl(pent-1-yn-3-yl)azane",
        "N,N-dimethylpent-1-yn-3-amine",
        "substituted-azane",
    ),
    general(
        "dimethyl(pent-1-yn-3-yl)amine",
        "N,N-dimethylpent-1-yn-3-amine",
        "pseudo-parent-amine",
    ),
    general(
        "butyl(ethenyl)azane",
        "N-ethenylbutan-1-amine",
        "substituted-azane",
    ),
    general(
        "butyl(ethenyl)amine",
        "N-ethenylbutan-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)azane",
        "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
        "substituted-azane",
    ),
    general(
        "(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)amine",
        "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
        "pseudo-parent-amine",
    ),
    general(
        "cyclohexyl(phenyl)azane",
        "N-cyclohexylaniline",
        "substituted-azane",
    ),
    general(
        "cyclohexyl(phenyl)amine",
        "N-cyclohexylaniline",
        "pseudo-parent-amine",
    ),
    general(
        "(furan-2-yl)(1H-pyrrol-2-yl)azane",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "substituted-azane",
    ),
    general(
        "2-furyl(1H-pyrrol-2-yl)azane",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "retained-substituent-azane",
    ),
    general(
        "(furan-2-yl)(1H-pyrrol-2-yl)amine",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "pseudo-parent-amine",
    ),
    general(
        "2-furyl(1H-pyrrol-2-yl)amine",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        "retained-substituent-amine",
    ),
    general(
        "butyl(cyclopropyl)azane",
        "N-butylcyclopropanamine",
        "substituted-azane",
    ),
    general(
        "butyl(cyclopropyl)amine",
        "N-butylcyclopropanamine",
        "pseudo-parent-amine",
    ),
    general(
        "2-naphthyl(5,6,7,8-tetrahydro-2-naphthyl)azane",
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
        "retained-substituent-azane",
    ),
    general(
        "2-naphthyl(5,6,7,8-tetrahydro-2-naphthyl)amine",
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
        "retained-substituent-amine",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "azanediyldibenzene",
    "2,2′-dichlorodiethylamine",
    "N-(2-chloroethyl)propylamine",
    "N-ethyl-N-propylbutylamine",
    "disilazane",
    "N-(pyridin-3-yl)aniline",
    "N-cyclopropylbutan-1-amine",
    "5,6,7,8-tetrahydrodi(2-naphthyl)amine",
];

const fn general(
    name: &'static str,
    preferred_name: &'static str,
    method: &'static str,
) -> GeneralName {
    GeneralName {
        name,
        preferred_name,
        method,
    }
}

pub(crate) fn p62_2_2_rejected_general_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p62_2_2_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in GENERAL_NAMES {
        let expected = preferred_graph(source.preferred_name)?;
        if graph.is_isomorphic_to(&expected).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the directly reviewed P-62.2.2 general alternatives",
    ))
}

pub(crate) fn parse_p62_2_2_general(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p62_2_2_rejected_general_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-62.2.2 explicitly rejects `{name}`"),
        });
    }
    let source = GENERAL_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a printed P-62.2.2 general alternative"))?;
    let graph = preferred_graph(source.preferred_name)?;
    let canonical = name_p62_2_2_general(&graph)?;
    Ok((graph, canonical))
}

fn preferred_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::parse_p62_amine(name).map(|parsed| parsed.graph)
}

fn result(source: &GeneralName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.2".into(),
            source_section: "P-62.2.2".into(),
            summary: format!(
                "used the printed general secondary/tertiary-amine construction `{}` instead of the method-(1) name `{}`",
                source.method, source.preferred_name
            ),
        }],
        warnings: Vec::new(),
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
        rule_area: "P-62.2.2 secondary/tertiary-amine general nomenclature".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_printed_general_name_uses_the_public_systematic_route() {
        let engine = EnglishIupac2013Engine;
        for source in GENERAL_NAMES {
            let expected = preferred_graph(source.preferred_name)
                .unwrap_or_else(|error| panic!("{} preferred graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                })
                .unwrap_or_else(|error| panic!("{} public parse: {error:?}", source.name));
            assert!(expected.is_isomorphic_to(&parsed.graph).unwrap());
            // P-12.4/P-62.2.2: parsed.kind describes the returned canonical
            // name; supplied spelling qualification is a separate public value.
            let analyzed = crate::analyze_name(
                &NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Systematic),
                },
                &crate::NameAnalysisOptions::default(),
            )
            .unwrap();
            assert!(analyzed.input_requirement.is_ok());
            assert_eq!(
                analyzed.supplied.designation,
                Some(super::super::general::NameDesignation::GeneralSystematic)
            );
            validate_decision_trace(&parsed.decisions)
                .unwrap_or_else(|error| panic!("{} decisions: {error}", source.name));

            let named = engine
                .name_graph(
                    &expected,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap_or_else(|error| panic!("{} systematic name: {error:?}", source.name));
            // P-62.2.2.1/P-12: the printed method-(1) PIN is also
            // valid in general use; requesting Systematic need not replace it.
            assert!(
                named.name == source.preferred_name
                    || GENERAL_NAMES.iter().any(|candidate| {
                        candidate.preferred_name == source.preferred_name
                            && candidate.name == named.name
                    }),
                "{} canonicalized outside printed general alternatives and the listed PIN {}",
                source.name,
                named.name
            );
            validate_decision_trace(&named.decisions)
                .unwrap_or_else(|error| panic!("{} name decisions: {error}", source.name));
        }
    }

    #[test]
    fn every_printed_not_name_is_a_hard_boundary() {
        for name in REJECTED_NAMES {
            assert!(p62_2_2_rejected_general_name(name));
            assert!(parse_p62_2_2_general(name).is_err());
        }
    }
}
