//! P-65.6.3.3.2 polyesters derived from one acid component.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656332ParseResult {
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
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    source(
        "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate",
        NameKind::Preferred,
        "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]",
        "fully-esterified",
    ),
];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
    }
}

pub(crate) fn name_p65_6_3_3_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

pub(crate) fn name_p65_6_3_3_2_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.6.3.3.2.1: the ordinary single-acid domain has one mapped
    // owner; source rows below belong only to still-unmigrated families.
    if let Some(plan)=super::ester_owner::plan_carboxylic_polyester(graph)? {return plan.render(kind);}
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.2 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_2(
    name: &str,
    kind: NameKind,
) -> Result<P656332ParseResult, NamingFailure> {
    // P-65.6.3.3.2.1/P-12.4: direct source interpretation and its
    // own designation replace the old generate-and-string-compare gate.
    if super::ester_owner::analyze_source(name)?.is_some_and(|s|s.family==super::ester_owner::EsterOwnerFamily::CarboxylicPolyester) {
        let input=crate::NameInput {name:name.into(),kind:Some(kind),language:NamingLanguage::English};
        if let Some(parsed)=super::ester_owner::parse_public(&input,&mut None)? {
            return Ok(P656332ParseResult {graph:parsed.graph,canonical_name:parsed.canonical_name,decisions:parsed.decisions,kind:parsed.kind});
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.2 polyester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656332ParseResult {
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
        "fully-esterified" => {
            "cited all hydroxylic organyl components before the one acid-component anion; identical organyl groups take multiplicative prefixes and different groups use alphanumerical order"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.3.2.{}", source.method),
            source_section: "P-65.6.3.3.2/P-13.6.2/P-14.5".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.2 polyesters from one acid component".into(),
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
    fn independent_diester_components_cannot_overlap_or_drop_other_atoms() {
        // P-65.6.3.3.2.1: migrated OH/unsaturation now compose; shared
        // alcohols, anhydrides and unrepresented isotopes still cannot vanish.
        for s in ["O=C1OC(=O)C(O)C1", "O=C1OCCOC1=O", "COC(=O)[13CH2]CC(=O)OC"] {
            assert!(super::super::ester_owner::plan_carboxylic_polyester(&crate::smiles::parse_smiles(s).unwrap()).unwrap().is_none());
        }
        for (s,n) in [("COC(=O)CCC(=O)OC","dimethyl butanedioate"),
            ("CCOC(=O)CC(=O)OC","ethyl methyl propanedioate"),
            ("COC(=O)C(O)CC(=O)OC","dimethyl 2-hydroxybutanedioate"),
            ("COC(=O)C=CC(=O)OC","dimethyl but-2-enedioate")] {
            let graph=crate::smiles::parse_smiles(s).unwrap();
            assert_eq!(super::super::ester_owner::plan_carboxylic_polyester(&graph).unwrap().unwrap().render(NameKind::Preferred).unwrap().name,n);
        }
    }

    #[test]
    fn all_displayed_names_and_rejections_are_executable() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }

    }

    #[test]
    fn linear_diesters_are_generated_and_ordered() {
        for name in [
            "diethyl pentanedioate",
            "ethyl propyl hexanedioate",
            "butyl methyl heptanedioate",
        ] {
            let parsed = parse_p65_6_3_3_2(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_2_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
