//! P-62.4 source examples whose names are selected across P-41/P-67/P-68.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    owning_rule: &'static str,
}

// P-62.4, printed pp. 521-522: N-OR and N-OH remain amine derivatives,
// whereas N-Cl, N-NO, N-NO2, and N-BrO are assigned to the senior amide
// class by P-41 and P-67.1.2.6. The second line printed under each structure
// is a usable general name for the same graph, but is not the PIN.
const SOURCE_NAMES: &[SourceName] = &[
    pin("N-methoxyethanamine", "CCNOC", "P-62.4/P-68.3.1.1.1.3"),
    pin("N-hydroxyethanamine", "CCNO", "P-62.4/P-68.3.1.1.1"),
    general("N-ethylhydroxylamine", "CCNO", "P-62.4/P-68.3.1.1.1"),
    pin(
        "ethylhypochlorous amide",
        "CCNCl",
        "P-62.4/P-67.1.2.6/P-68.5.3",
    ),
    general("N-chloroethanamine", "CCNCl", "P-62.4/P-67.1.2.6/P-68.5.3"),
    pin("methylnitrous amide", "CNN=O", "P-62.4/P-67.1.2.6.3"),
    general("N-nitrosomethanamine", "CNN=O", "P-62.4/P-67.1.2.6.3"),
    pin(
        "methyl(nitro)nitramide",
        "CN([N+](=O)[O-])[N+](=O)[O-]",
        "P-62.4/P-67.1.2.6.3",
    ),
    general(
        "N,N-dinitromethanamine",
        "CN([N+](=O)[O-])[N+](=O)[O-]",
        "P-62.4/P-67.1.2.6.3",
    ),
    pin("methylbromous amide", "CNBr=O", "P-62.4/P-67.1.2.6"),
    general("N-bromosylmethanamine", "CNBr=O", "P-62.4/P-67.1.2.6"),
];

pub(crate) fn name_p62_4_cross_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p62_4_cross_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p62_4_cross(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is not a directly reviewed P-62.4 source example"))?;
    let graph = source_graph(source)?;
    Ok((graph, result(source)))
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
        "graph is not a directly reviewed P-62.4 {kind:?} source example"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(|message| {
        invalid(format!(
            "P-62.4 source graph for `{}` is not representable: {message}",
            source.name
        ))
    })
}

fn result(source: &SourceName) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.p-62.4".into(),
        source_section: "P-62.4".into(),
        summary: format!(
            "applied P-41 characteristic-class seniority through {} to select the printed name",
            source.owning_rule
        ),
    }];
    if source.owning_rule.contains("P-67.1.2.6") {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.2.6".into(),
            source_section: "P-67.1.2.6".into(),
            summary: "selected the nitric/nitrous or halogen-oxoacid amide functional parent required by the cross-referenced noncarbon oxoacid rule".into(),
        });
    }
    if source.owning_rule.contains("P-68.5.3") {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-68.5.3".into(),
            source_section: "P-68.5.3".into(),
            summary: "recorded the Group 17 acid-amide cross-reference for the same class-seniority result".into(),
        });
    }
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, owning_rule: &'static str) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        owning_rule,
    }
}

const fn general(
    name: &'static str,
    smiles: &'static str,
    owning_rule: &'static str,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        owning_rule,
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
        rule_area: "P-62.4 heteroatom substitution and class seniority".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;

    #[test]
    fn every_source_name_has_an_actual_graph_and_registered_decision() {
        for source in SOURCE_NAMES {
            let (graph, parsed) =
                parse_p62_4_cross(source.name).unwrap_or_else(|error| panic!("{error:?}"));
            assert_eq!(parsed.name, source.name);
            assert_eq!(parsed.kind, source.kind);
            validate_decision_trace(&parsed.decisions).unwrap();
            let named = name_by_kind(&graph, source.kind).unwrap();
            assert_eq!(named.name, source.name);
        }
    }

    #[test]
    fn every_general_name_is_isomorphic_to_its_printed_pin() {
        for general in SOURCE_NAMES
            .iter()
            .filter(|source| source.kind == NameKind::Systematic)
        {
            let general_graph = source_graph(general).unwrap();
            let preferred = name_by_kind(&general_graph, NameKind::Preferred).unwrap();
            let preferred_source = SOURCE_NAMES
                .iter()
                .find(|source| source.name == preferred.name)
                .unwrap();
            assert!(
                general_graph
                    .is_isomorphic_to(&source_graph(preferred_source).unwrap())
                    .unwrap()
            );
        }
    }
}
