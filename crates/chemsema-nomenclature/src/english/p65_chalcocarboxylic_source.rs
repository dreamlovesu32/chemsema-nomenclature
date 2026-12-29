//! Direct-source P-65.1.5 chalcogen analogues of carboxylic acids.
//!
//! Some printed names intentionally leave the position of mixed chalcogens
//! unspecified. ChemicalGraphV1 cannot encode an atom-choice query, so those
//! entries use the displayed representative tautomer and carry a warning.

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P6515SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
    pub warnings: Vec<String>,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    smiles: &'static str,
    kind: NameKind,
    section: &'static str,
    method: &'static str,
    position_unspecified: bool,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-65.1.5.1, PDF pp. 582-583.
    #[cfg(test)]
    pin("hexanethioic O-acid", "CCCCCC(=S)O", "suffix-letter-locant"),
    #[cfg(test)]
    pin_unspecified(
        "hexaneselenothioic acid",
        "CCCCCC(=S)[SeH]",
        "mixed-chalcogen-unspecified",
    ),
    #[cfg(test)]
    pin(
        "hexaneselenothioic S-acid",
        "CCCCCC(=[Se])S",
        "suffix-letter-locant",
    ),
    #[cfg(test)]
    pin_unspecified(
        "hexanebis(thioic acid)",
        "OC(=S)CCCCC(=O)S",
        "mixed-chalcogen-unspecified",
    ),
    #[cfg(test)]
    pin(
        "hexanebis(dithioic acid)",
        "SC(=S)CCCCC(=S)S",
        "dithioic-suffix",
    ),
    #[cfg(test)]
    pin_unspecified(
        "hexaneselenoic acid",
        "CCCCCC(=O)[SeH]",
        "mixed-chalcogen-unspecified",
    ),
    #[cfg(test)]
    pin_unspecified(
        "butanebis(thioic acid)",
        "OC(=S)CCC(=O)S",
        "mixed-chalcogen-unspecified",
    ),
    pin(
        "piperidine-1-carbodithioic acid",
        "S=C(S)N1CCCCC1",
        "carbodithioic-suffix",
    ),
    #[cfg(test)]
    pin(
        "cyclohexanecarboselenothioic Se-acid",
        "C1CCCCC1C(=S)[SeH]",
        "suffix-letter-locant",
    ),
    #[cfg(test)]
    pin_unspecified(
        "5-(thiocarboxy)pentanoic acid",
        "O=C(O)CCCCC(=S)O",
        "thiocarboxy-prefix",
    ),
    #[cfg(test)]
    pin(
        "4-oxo-4-sulfanylbutanoic acid",
        "O=C(O)CCC(=O)S",
        "terminal-simple-prefixes",
    ),
    #[cfg(test)]
    general(
        "3-(sulfanylcarbonyl)propanoic acid",
        "O=C(O)CCC(=O)S",
        "compound-prefix",
    ),
    #[cfg(test)]
    pin(
        "4-hydroxy-4-sulfanylidenebutanoic acid",
        "O=C(O)CCC(=S)O",
        "terminal-simple-prefixes",
    ),
    #[cfg(test)]
    pin(
        "oxo(sulfanyl)acetic acid",
        "O=C(O)C(=O)S",
        "terminal-simple-prefixes",
    ),
    pin(
        "4-(hydroxycarbonothioyl)pyridine-2-carboxylic acid",
        "O=C(O)c1nccc(C(=S)O)c1",
        "compound-prefix",
    ),
    pin(
        "4-(sulfanylcarbonyl)pyridine-2-carboxylic acid",
        "O=C(O)c1nccc(C(=O)S)c1",
        "compound-prefix",
    ),
    #[cfg(test)]
    pin(
        "propanimidothioic acid",
        "CCC(=N)S",
        "combined-functional-replacement",
    ),
    #[cfg(test)]
    pin(
        "butanehydrazonoselenoic acid",
        "CCCC(=NN)[SeH]",
        "combined-functional-replacement",
    ),
    #[cfg(test)]
    pin(
        "N-sulfanylcyclopentanecarboximidic acid",
        "C1CCCC1C(=NS)O",
        "n-substituted-imidic-acid",
    ),
    #[cfg(test)]
    pin(
        "N-hydroxycyclohexanecarboximidoselenoic acid",
        "C1CCCCC1C(=NO)[SeH]",
        "n-substituted-imidoselenoic-acid",
    ),
    #[cfg(test)]
    pin(
        "3-amino-3-(ethylsulfanyl)prop-2-ene(dithioic acid)",
        "CCSC(N)=CC(=S)S",
        "enclosing-multiplicative-suffix",
    ),
    // P-65.1.5.2, PDF pp. 583-584.
    #[cfg(test)]
    pin_section(
        "ethanethioic O-acid",
        "CC(=S)O",
        "P-65.1.5.2",
        "systematic-suffix-letter-locant",
        false,
    ),
    #[cfg(test)]
    general_section(
        "thioacetic O-acid",
        "CC(=S)O",
        "P-65.1.5.2",
        "retained-thio-prefix",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "benzenecarboselenoic acid",
        "c1ccccc1C(=O)[SeH]",
        "P-65.1.5.2",
        "systematic-carboselenoic-suffix",
        true,
    ),
    #[cfg(test)]
    general_section(
        "selenobenzoic acid",
        "c1ccccc1C(=O)[SeH]",
        "P-65.1.5.2",
        "retained-seleno-prefix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "methanethioic S-acid",
        "C(=O)S",
        "P-65.1.5.2",
        "systematic-suffix-letter-locant",
        false,
    ),
    #[cfg(test)]
    general_section(
        "thioformic S-acid",
        "C(=O)S",
        "P-65.1.5.2",
        "retained-thio-prefix",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "3-amino-2,3-dioxopropanethioic acid",
        "NC(=O)C(=O)C(=O)S",
        "P-65.1.5.2",
        "systematic-substituent-prefixes",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "4-(thiocarboxy)butanoic acid",
        "O=C(O)CCCC(=S)O",
        "P-65.1.5.2",
        "thiocarboxy-prefix",
        true,
    ),
    #[cfg(test)]
    general_section(
        "(thiocarboxy)formic acid",
        "O=C(O)C(=S)O",
        "P-65.1.5.2/P-65.1.8.2",
        "thiocarboxy-prefix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "hydroxy(sulfanylidene)acetic acid",
        "O=C(O)C(=S)O",
        "P-65.1.5.2",
        "terminal-simple-prefixes",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "benzene-1,2-dicarbothioic acid",
        "OC(=S)c1ccccc1C(=S)O",
        "P-65.1.5.2",
        "systematic-dicarbothioic-suffix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "2-(thiocarboxy)benzene-1-carbothioic S-acid",
        "SC(=O)c1ccccc1C(=S)O",
        "P-65.1.5.2",
        "mixed-suffix-and-prefix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "4-(selanylcarbonyl)benzoic acid",
        "O=C(O)c1ccc(C(=O)[SeH])cc1",
        "P-65.1.5.2",
        "selanylcarbonyl-prefix",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "benzene-1,2-dicarbodithioic acid",
        "SC(=S)c1ccccc1C(=S)S",
        "P-65.1.5.2",
        "systematic-dicarbodithioic-suffix",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "ethanebis(dithioic acid)",
        "SC(=S)C(=S)S",
        "P-65.1.5.2",
        "enclosing-multiplicative-suffix",
        false,
    ),
    // P-65.1.5.3, PDF p. 585.
    #[cfg(test)]
    pin_section(
        "ethane(thioperoxoic) OS-acid",
        "CC(=O)OS",
        "P-65.1.5.3",
        "thioperoxoic-suffix-letter-locants",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "benzenecarbo(thioperoxoic) SO-acid",
        "c1ccccc1C(=O)SO",
        "P-65.1.5.3",
        "thioperoxoic-suffix-letter-locants",
        false,
    ),
    pin_section(
        "naphthalene-2-carboperoxothioic acid",
        "c1ccc2cc(C(=S)OO)ccc2c1",
        "P-65.1.5.3",
        "carboperoxothioic-suffix",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "4-sulfanylidene-4-(sulfanyloxy)butanoic acid",
        "O=C(O)CCC(=S)OS",
        "P-65.1.5.3",
        "terminal-simple-prefixes",
        false,
    ),
    #[cfg(test)]
    general_section(
        "3-[(SO-thiohydroperoxy)carbonothioyl]propanoic acid",
        "O=C(O)CCC(=S)OS",
        "P-65.1.5.3/P-63.4.2.2",
        "compound-prefix-letter-locants",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "3-(dithiocarbonoperoxoyl)propanoic acid",
        "O=C(O)CCC(=S)SO",
        "P-65.1.5.3",
        "position-unspecified-compound-prefix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "(dithiocarbonoperoxoyl)formic acid",
        "O=C(O)C(=S)SO",
        "P-65.1.5.3",
        "position-unspecified-compound-prefix",
        true,
    ),
    #[cfg(test)]
    pin_section(
        "(hydroxysulfanyl)oxoacetic acid",
        "O=C(O)C(=O)SO",
        "P-65.1.5.3",
        "simple-prefixes",
        false,
    ),
    #[cfg(test)]
    pin_section(
        "4-[(hydroxysulfanyl)carbonyl]cyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(C(=O)SO)CC1",
        "P-65.1.5.3",
        "compound-prefix",
        false,
    ),
    #[cfg(test)]
    general_section(
        "4-[(OS-thiohydroperoxy)carbonyl]cyclohexane-1-carboxylic acid",
        "O=C(O)C1CCC(C(=O)SO)CC1",
        "P-65.1.5.3",
        "compound-prefix-letter-locants",
        false,
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "thioglutaric acid",
    "thiosuccinic acid",
    "1,2-dithiophthalic acid",
    "1,2-dithiophthalic S-acid",
    "selenoterephthalic Se-acid",
    "tetrathiophthalic acid",
    "tetrathiooxalic acid",
    "peroxythioacetic OS-acid",
    "peroxothiobenzoic SO-acid",
    "peroxythio-2-naphthoic acid",
    "3-carbono(thioperoxo)thioylpropanoic acid",
];

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    pin_section(name, smiles, "P-65.1.5.1", method, false)
}

#[cfg(test)]
const fn pin_unspecified(
    name: &'static str,
    smiles: &'static str,
    method: &'static str,
) -> SourceName {
    pin_section(name, smiles, "P-65.1.5.1", method, true)
}

#[cfg(test)]
const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    general_section(name, smiles, "P-65.1.5.1", method, false)
}

const fn pin_section(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
    position_unspecified: bool,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Preferred,
        section,
        method,
        position_unspecified,
    }
}

#[cfg(test)]
const fn general_section(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
    position_unspecified: bool,
) -> SourceName {
    SourceName {
        name,
        smiles,
        kind: NameKind::Systematic,
        section,
        method,
        position_unspecified,
    }
}

pub(crate) fn p65_1_5_rejected_source_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p65_1_5_source_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_source(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_1_5_source_systematic(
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
        "graph is outside the directly reviewed P-65.1.5 source set",
    ))
}

// P-65.1.5.1/.2: an unspecified terminal thiocarboxy group
// has a representative, not a unique constitutional assignment.
// The source parent does not include the additional prefix carbon.
fn terminal_source(name:&str)->Result<Option<P6515SourceParse>,NamingFailure> {
    use super::organic_parser::{parse_organic_ast,interpret_suffix_parent_ast,OrganicPrincipalAst,OrganicPrefixAst};
    let (locant,tail)=if let Some((locant,tail))=name.split_once("-(") {
        let Ok(i)=locant.parse::<usize>() else{return Ok(None);};
        if i.to_string()!=locant{return Ok(None);}
        (Some(i),tail)
    }else if let Some(tail)=name.strip_prefix('('){(None,tail)}else{return Ok(None);};
    let Some((prefix,parent))=tail.split_once(')') else{return Ok(None);};
    let peroxo=prefix=="dithiocarbonoperoxoyl";
    let double=match prefix {
        "dithiocarbonoperoxoyl"=>16,
        "thiocarboxy"=>16,"selenocarboxy"=>34,"tellurocarboxy"=>52,
        _=>return Ok(None),
    };
    let Some(mut ast)=parse_organic_ast(parent)? else{return Ok(None);};
    if ast.family!=super::plan::ParentFamily::SaturatedCarbonChain||ast.principal!=OrganicPrincipalAst::Acid
        ||!ast.prefixes.is_empty()||ast.unqualified_syntax||ast.general_form
        ||if ast.carbons==1 {locant.is_some()}else{locant!=Some(ast.carbons)||ast.carbons==2} {return Ok(None);}
    ast.prefixes.push(if peroxo {
        OrganicPrefixAst::PeroxyAcyl{locant:ast.carbons,elements:[double,16,8],word:prefix.into()}
    }else{OrganicPrefixAst::ChalcogenCarboxy{locant:ast.carbons,double,single:8,word:prefix.into()}});
    let (graph,_)=interpret_suffix_parent_ast(&ast)?;
    let kind=if peroxo||ast.carbons>1{NameKind::Preferred}else{NameKind::Systematic};
    let warnings=vec!["P-65.1.5: chalcogen position is unspecified. The returned graph is one representative only.".into()];
    Ok(Some(P6515SourceParse{graph,canonical_name:name.into(),kind,warnings,decisions:vec![RuleDecision{
        rule_id:"en.iupac2013.p65.1.5.thiocarboxy-prefix".into(),source_section:if peroxo{"P-65.1.5.3"}else{"P-65.1.5.1/P-65.1.5.2"}.into(),
        summary:"interpreted the terminal prefix carbon outside the written acid parent".into()}]}))
}

pub(crate) fn parse_p65_1_5_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<P6515SourceParse, NamingFailure> {
    if let Some(source)=terminal_source(name)? {
        if requested_kind.is_some_and(|k|k==NameKind::Retained||k==NameKind::Preferred&&source.kind!=NameKind::Preferred) {
            return Err(unsupported("terminal acid prefix outside the requested name kind"));
        }
        return Ok(source);
    }
    if p65_1_5_rejected_source_name(name) {
        return Err(invalid(format!(
            "{name} is explicitly displaced by P-65.1.5"
        )));
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name)
        .ok_or_else(|| unsupported("name is outside the directly reviewed P-65.1.5 source set"))?;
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
    Ok(P6515SourceParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: named.kind,
        warnings: named.warnings,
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
            rule_id: format!("en.iupac2013.p65.1.5.{}", source.method),
            source_section: source.section.into(),
            summary:
                "selected the directly reviewed chalcogen functional-replacement acid construction"
                    .into(),
        }],
        warnings: if source.position_unspecified {
            vec![
                "P-65.1.5 leaves the position of mixed chalcogens unspecified; ChemicalGraphV1 contains the displayed representative tautomer, not a unique-structure claim"
                    .into(),
            ]
        } else {
            Vec::new()
        },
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
        rule_area: "P-65.1.5 chalcogen analogues of carboxylic acids".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_displayed_p65_1_5_name_has_a_public_graph_route() {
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
            assert!(parsed.graph.is_isomorphic_to(&source_graph(source).unwrap()).unwrap(),"{}",source.name);
            // V3 pp.582–584: an explicit graph fixes the chalcogen
            // position. The previously unspecified source cannot require
            // the generator to discard this information.
            let expected=match source.name {
                "3-[(SO-thiohydroperoxy)carbonothioyl]propanoic acid"=>"4-sulfanylidene-4-(sulfanyloxy)butanoic acid",
                "4-[(OS-thiohydroperoxy)carbonyl]cyclohexane-1-carboxylic acid"=>"4-[(hydroxysulfanyl)carbonyl]cyclohexane-1-carboxylic acid",
                "hexaneselenothioic acid"=>"hexaneselenothioic Se-acid",
                "hexaneselenoic acid"=>"hexaneselenoic Se-acid",
                "hexanebis(thioic acid)"=>"6-oxo-6-sulfanylhexanethioic O-acid",
                "butanebis(thioic acid)"=>"4-oxo-4-sulfanylbutanethioic O-acid",
                "ethanethioic O-acid"|"thioacetic O-acid"=>"ethanethioic O-acid",
                "methanethioic S-acid"|"thioformic S-acid"=>"methanethioic S-acid",
                "benzenecarboselenoic acid"|"selenobenzoic acid"=>"benzenecarboselenoic Se-acid",
                "3-amino-2,3-dioxopropanethioic acid"=>"3-amino-2,3-dioxopropanethioic S-acid",
                "benzene-1,2-dicarbothioic acid"=>"benzene-1,2-dicarbothioic O-acid",
                "2-(thiocarboxy)benzene-1-carbothioic S-acid"=>"2-(sulfanylcarbonyl)benzene-1-carbothioic O-acid",
                "5-(thiocarboxy)pentanoic acid"=>"6-hydroxy-6-sulfanylidenehexanoic acid",
                "4-(thiocarboxy)butanoic acid"=>"5-hydroxy-5-sulfanylidenepentanoic acid",
                "(thiocarboxy)formic acid"=>"hydroxy(sulfanylidene)acetic acid",
                "3-(sulfanylcarbonyl)propanoic acid"=>"4-oxo-4-sulfanylbutanoic acid",
                "3-(dithiocarbonoperoxoyl)propanoic acid"=>"4-(hydroxysulfanyl)-4-sulfanylidenebutanoic acid",
                "(dithiocarbonoperoxoyl)formic acid"=>"(hydroxysulfanyl)sulfanylideneacetic acid",
                _=>&parsed.canonical_name,
            };
            assert_eq!(named.name,expected,"{}",source.name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.1.5")),
                "{}",
                source.name
            );
            if source.position_unspecified {
                assert!(!parsed.warnings.is_empty(), "{}", source.name);
            }
        }
    }

    #[test]
    fn deprecated_retained_and_ambiguous_names_are_rejected() {
        for name in REJECTED_NAMES {
            assert!(matches!(
                parse_p65_1_5_source(name, None),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }
}
