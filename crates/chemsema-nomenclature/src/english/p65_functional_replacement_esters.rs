//! P-65.6.3.3.7 esters of acids modified by functional replacement.

use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656337ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    AttachmentSymbol,
    #[cfg(test)]
    RetainedAlternative,
    SeniorSuffixPrefix,
    CarbonicCyanicException,
    CarbonicCyanicPrefix,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    #[cfg(test)]
    source("methyl ethanimidate", "CC(=N)OC"),
    #[cfg(test)]
    alternative("methyl acetimidate", "CC(=N)OC"),
    #[cfg(test)]
    source("ethyl propanehydrazonate", "CCC(=NN)OCC"),
    #[cfg(test)]
    alternative("ethyl propionohydrazonate", "CCC(=NN)OCC"),
    source("methyl benzenecarboximidothioate", "CSC(=N)c1ccccc1"),
    source(
        "ethyl N-sulfanylbenzenecarboximidothioate",
        "CCSC(=NS)c1ccccc1",
    ),
    source("SO-methyl benzene(carbothioperoxoate)", "COSC(=O)c1ccccc1"),
    // P-65.6.3.3.7.1, PDF p. 622: `thioperoxoate` is parenthesized after
    // `ethanesulfono`; the earlier extracted spelling dropped the parentheses.
    source("OS-ethyl ethanesulfono(thioperoxoate)", "CCS(=O)(=O)OSCC"),
    source("S,S-dimethyl ethanebis(thioate)", "CSC(=O)C(=O)SC"),
    senior(
        "4-(methylsulfanyl)-4-sulfanylidenebutanethioic S-acid",
        "CSC(=S)CCC(=O)S",
    ),
    senior(
        "2-(propanimidoylselanyl)benzene-1-carboximidic acid",
        "CCC(=N)[Se]c1ccccc1C(=N)O",
    ),
    senior(
        "2-[(methylsulfanyl)carbonothioyl]benzene-1-carboximidic acid",
        "CSC(=S)c1ccccc1C(=N)O",
    ),
    senior(
        "O-methyl (ethylsulfanyl)(imino)ethanethioate",
        "COC(=S)C(=N)SCC",
    ),
    senior(
        "S-methyl (ethylsulfanyl)(sulfanylidene)ethanethioate",
        "CSC(=O)C(=S)SCC",
    ),
    senior(
        "4-{[methoxy(oxo)ethanethioyl]oxy}phenyl methoxy(sulfanylidene)acetate",
        "COC(=O)C(=S)Oc1ccc(OC(=O)C(=S)OC)cc1",
    ),
    exception("3-ethyl 1-S-methyl 1-thiodicarbonate", "CSC(=O)OC(=O)OCC"),
    exception("propan-2-yl thiocyanate", "CC(C)SC#N"),
    exception_prefix(
        "{[(methylsulfanyl)(sulfanylidene)acetyl]oxy}ethane(dithioic acid)",
        "CSC(=S)C(=O)OCC(=S)S",
    ),
    exception_prefix("S-ethyl 3-(thiocyanato)propanethioate", "N#CSCCC(=O)SCC"),
    exception_prefix(
        "3-({[(sulfanylcarbonyl)oxy]carbonothioyl}oxy)propanoic acid",
        "SC(=O)OC(=S)OCCC(=O)O",
    ),
];

const REJECTED: &[&str] = &[
    "O-methyl (4-{[methoxy(oxo)ethanethioyl]oxy}phenoxy)(oxo)ethanethioate",
    "methyl (4-{[methoxy(sulfanylidene)acetyl]oxy}phenoxy)(sulfanylidene)acetate",
];

const fn source(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method: Method::AttachmentSymbol,
    }
}

#[cfg(test)]
const fn alternative(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method: Method::RetainedAlternative,
    }
}

const fn senior(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method: Method::SeniorSuffixPrefix,
    }
}

const fn exception(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method: Method::CarbonicCyanicException,
    }
}

const fn exception_prefix(name: &'static str, smiles: &'static str) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method: Method::CarbonicCyanicPrefix,
    }
}

pub(crate) fn p65_6_3_3_7_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_3_7_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_7_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.2.1.2/P-65.6.3.3.7.2.1: actual three-chalcogen carbonic
    // owner, not membership in a whole-name source table.
    if let Some(plan)=super::ester_owner::plan_imidate(graph)? {return plan.render(kind);}
    if let Some(plan)=super::ester_owner::plan_carbonic(graph)? {return plan.render(kind);}
    // P-65.6.3.3.7.1: migrated real sites use the common mapped plan.
    // No enumeration of complete linear candidate graphs remains here.
    if let Some(plan)=super::plan::plan_organic_graph(graph)?.and_then(|p|p.structure)
        && plan.groups().iter().any(|g|g.role==super::plan::GroupRole::PrincipalEster
            && matches!(g.occurrence,crate::chemistry::FunctionalOccurrence::ChalcogenEster {..})) {
        let named=plan.render()?;
        if !crate::engine::public_name_kind_matches(&named.name,named.kind,kind) {
            return Err(unsupported("mapped functional ester lacks requested name designation"));
        }
        return Ok(named);
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.7 functional-replacement ester",
    ))
}

pub(crate) fn parse_p65_6_3_3_7(
    name: &str,
    kind: NameKind,
) -> Result<P656337ParseResult, NamingFailure> {
    if let Some(source)=super::ester_owner::analyze_source(name)?
        && matches!(source.family,super::ester_owner::EsterOwnerFamily::Carbonic|super::ester_owner::EsterOwnerFamily::Imidate) {
        if !source.designation.is_some_and(|d|d.satisfies(kind)) {return Err(unsupported("ester owner source does not satisfy the requested qualification"));}
        let selected=source.selected?;
        return Ok(P656337ParseResult {graph:source.graph,canonical_name:selected.name,decisions:selected.decisions,
            kind:if source.designation==Some(super::general::NameDesignation::GeneralSystematic) {NameKind::Systematic}else{NameKind::Preferred}});
    }
    if p65_6_3_3_7_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} is rejected by P-65.6.3.3.7.1 acid seniority or alphanumerical order"
            ),
        });
    }
    // P-12/P-65.6.3.3.7.1: compatibility admission consumes direct
    // AST source qualification; canonical naming alone cannot authorize it.
    if let Some(a)=super::organic_parser::analyze_organic_name(name)?
        && matches!(a.parsed.ast.principal,super::organic_parser::OrganicPrincipalAst::Ester {double_chalcogen,carrier,..} if double_chalcogen!=8||carrier!=8) {
        let syntax=!a.parsed.ast.unqualified_syntax;
        let preferred=a.input_is_preferred==Some(true)&&!a.parsed.ast.general_form;
        if !syntax || !(kind==NameKind::Preferred&&preferred || kind==NameKind::Systematic&&(preferred||a.parsed.ast.general_form)) {
            return Err(unsupported("functional ester source lacks requested qualification"));
        }
        let selected=a.preferred.ok();
        return Ok(P656337ParseResult {graph:a.parsed.graph,
            canonical_name:selected.as_ref().map_or_else(||name.into(),|n|n.name.clone()),
            decisions:selected.map_or_else(Vec::new,|n|n.decisions),kind});
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.7 ester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656337ParseResult {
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
    let (rule_id, section, summary) = match source.method {
        Method::AttachmentSymbol => (
            "en.iupac2013.p65.6.3.3.7.1.attachment-symbol",
            "P-65.6.3.3.7.1/P-65.1.3-.7",
            "derived the ester from a systematically named functional-replacement acid and used the italic attachment element symbol required by its bonding atom",
        ),
        #[cfg(test)]
        Method::RetainedAlternative => (
            "en.iupac2013.p65.6.3.3.7.1.retained-alternative",
            "P-65.6.3.3.7.1",
            "recognized the displayed retained-acid-derived general alternative without assigning preferred-name status",
        ),
        Method::SeniorSuffixPrefix => (
            "en.iupac2013.p65.6.3.3.7.1.senior-suffix-prefix",
            "P-65.6.3.3.7.1/P-41",
            "kept the senior characteristic group as suffix and expressed the subordinate functional-replacement ester group by the attachment-specific preferred prefix",
        ),
        Method::CarbonicCyanicException => (
            "en.iupac2013.p65.6.3.3.7.2.1",
            "P-65.6.3.3.7.2.1/P-65.2",
            "applied the carbonic, cyanic, or polycarbonic functional-replacement exception and used locants plus attachment element symbols for the organyl groups",
        ),
        Method::CarbonicCyanicPrefix => (
            "en.iupac2013.p65.6.3.3.7.2.2",
            "P-65.6.3.3.7.2.2/P-65.4",
            "retained the senior suffix group and cited the subordinate carbonic or cyanic functional-replacement ester by its attachment-specific prefix",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.7 functional-replacement esters".into(),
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
    fn all_source_names_have_valid_graphs_and_routes() {
        let mut failures = Vec::new();
        for source in SOURCE_NAMES {
            let check = || -> Result<(), NamingFailure> {
                let parsed = parse_p65_6_3_3_7(source.name, source.kind)?;
                let named = name_with_kind(&parsed.graph, source.kind)?;
                assert!(crate::engine::public_name_kind_matches(&named.name, named.kind, source.kind), "{}",source.name);
                assert!(parsed.graph.is_isomorphic_to(&source_graph(source)?).unwrap(), "{}",source.name);
                Ok(())
            };
            if let Err(e) = check() {
                failures.push(format!("{}: {e:?}", source.name));
            }
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_3_7(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    #[test]
    fn linear_chalcogen_replacement_esters_are_generated_from_attachment() {
        for name in [
            "O-propyl pentanethioate",
            "S-butyl heptanethioate",
            "O-ethyl butaneselenoate",
            "Se-propyl pentaneselenoate",
            "Te-methyl ethanetelluroate",
            "O-hexyl propanetelluroate",
        ] {
            let parsed = parse_p65_6_3_3_7(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_7_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn attachment_symbol_must_match_the_graph_path() {
        assert!(parse_p65_6_3_3_7("Se-ethyl butanethioate", NameKind::Preferred).is_err());
    }

    #[test]
    fn migrated_owner_consumes_source_qualification_and_complete_children() {
        let general="O-isopropyl ethanethioate";
        assert!(parse_p65_6_3_3_7(general,NameKind::Preferred).is_err());
        let parsed=parse_p65_6_3_3_7(general,NameKind::Systematic).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&crate::smiles::parse_smiles("CC(=S)OC(C)C").unwrap()).unwrap());
        assert!(parse_p65_6_3_3_7("O-(2-(dimethylamino)ethyl) ethanethioate",NameKind::Preferred).is_err());
        let named=parse_p65_6_3_3_7("O-[2-(dimethylamino)ethyl] ethanethioate",NameKind::Preferred).unwrap();
        assert!(named.graph.is_isomorphic_to(&crate::smiles::parse_smiles("CC(=S)OCCN(C)C").unwrap()).unwrap());
    }
}
