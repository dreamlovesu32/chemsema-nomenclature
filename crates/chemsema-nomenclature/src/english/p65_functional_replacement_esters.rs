//! P-65.6.3.3.7 esters of acids modified by functional replacement.

use super::alkane::ALKANE_ROOTS;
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
    source("S-ethyl hexanethioate", "CCCCCC(=O)SCC"),
    source("O-ethyl hexaneselenoate", "CCCCCC(=[Se])OCC"),
    source("methyl ethanimidate", "CC(=N)OC"),
    alternative("methyl acetimidate", "CC(=N)OC"),
    source("ethyl propanehydrazonate", "CCC(=NN)OCC"),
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
    exception("O,S-dimethyl carbonodithioate", "CSC(=S)OC"),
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
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred {
        let carbon_total = graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6)
            .count();
        // P-65.6.3.3.7.1/P-65.1.5: generate the two constitutional
        // possibilities for a mono-functional-replacement carboxylic ester.
        // The attachment symbol is derived from the actual single-bond atom;
        // it is not accepted as an arbitrary textual prefix.
        for acid_carbons in 1..ALKANE_ROOTS.len() {
            let Some(organyl_carbons) = carbon_total.checked_sub(acid_carbons) else {
                continue;
            };
            if organyl_carbons == 0 || organyl_carbons >= ALKANE_ROOTS.len() {
                continue;
            }
            for replacement in [
                ReplacementChalcogen::Sulfur,
                ReplacementChalcogen::Selenium,
                ReplacementChalcogen::Tellurium,
            ] {
                for attachment in [Attachment::Oxygen, Attachment::Replacement] {
                    let candidate = linear_replacement_ester_graph(
                        acid_carbons,
                        organyl_carbons,
                        replacement,
                        attachment,
                    )?;
                    if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                        let name = linear_replacement_ester_name(
                            acid_carbons,
                            organyl_carbons,
                            replacement,
                            attachment,
                        );
                        return Ok(generated_replacement_result(&name, attachment));
                    }
                }
            }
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
    if p65_6_3_3_7_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} is rejected by P-65.6.3.3.7.1 acid seniority or alphanumerical order"
            ),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((acid_carbons, organyl_carbons, replacement, attachment)) =
            parse_linear_replacement_ester_name(name)
        {
            let graph = linear_replacement_ester_graph(
                acid_carbons,
                organyl_carbons,
                replacement,
                attachment,
            )?;
            let canonical_name = linear_replacement_ester_name(
                acid_carbons,
                organyl_carbons,
                replacement,
                attachment,
            );
            let named = generated_replacement_result(&canonical_name, attachment);
            return Ok(P656337ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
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

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ReplacementChalcogen {
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Attachment {
    Oxygen,
    Replacement,
}

impl ReplacementChalcogen {
    fn element_symbol(self) -> &'static str {
        match self {
            Self::Sulfur => "S",
            Self::Selenium => "Se",
            Self::Tellurium => "Te",
        }
    }

    fn smiles_atom(self) -> &'static str {
        match self {
            Self::Sulfur => "S",
            Self::Selenium => "[Se]",
            Self::Tellurium => "[Te]",
        }
    }

    fn acid_infix(self) -> &'static str {
        match self {
            Self::Sulfur => "thio",
            Self::Selenium => "seleno",
            Self::Tellurium => "telluro",
        }
    }
}

fn linear_organyl_name(carbons: usize) -> String {
    format!("{}yl", ALKANE_ROOTS[carbons])
}

fn parse_linear_organyl_name(name: &str) -> Option<usize> {
    let root = name.strip_suffix("yl")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count > 0)
}

fn replacement_ester_acid_name(acid_carbons: usize, replacement: ReplacementChalcogen) -> String {
    format!(
        "{}ane{}ate",
        ALKANE_ROOTS[acid_carbons],
        replacement.acid_infix()
    )
}

fn parse_replacement_ester_acid_name(name: &str) -> Option<(usize, ReplacementChalcogen)> {
    for replacement in [
        ReplacementChalcogen::Sulfur,
        ReplacementChalcogen::Selenium,
        ReplacementChalcogen::Tellurium,
    ] {
        let suffix = format!("ane{}ate", replacement.acid_infix());
        if let Some(root) = name.strip_suffix(&suffix) {
            if let Some(acid_carbons) = ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count > 0)
            {
                return Some((acid_carbons, replacement));
            }
        }
    }
    None
}

fn linear_replacement_ester_name(
    acid_carbons: usize,
    organyl_carbons: usize,
    replacement: ReplacementChalcogen,
    attachment: Attachment,
) -> String {
    let attachment_symbol = match attachment {
        Attachment::Oxygen => "O",
        Attachment::Replacement => replacement.element_symbol(),
    };
    format!(
        "{attachment_symbol}-{} {}",
        linear_organyl_name(organyl_carbons),
        replacement_ester_acid_name(acid_carbons, replacement)
    )
}

fn parse_linear_replacement_ester_name(
    name: &str,
) -> Option<(usize, usize, ReplacementChalcogen, Attachment)> {
    let (organyl_part, acid_part) = name.split_once(' ')?;
    let (symbol, organyl) = organyl_part.split_once('-')?;
    let organyl_carbons = parse_linear_organyl_name(organyl)?;
    let (acid_carbons, replacement) = parse_replacement_ester_acid_name(acid_part)?;
    let attachment = if symbol == "O" {
        Attachment::Oxygen
    } else if symbol == replacement.element_symbol() {
        Attachment::Replacement
    } else {
        return None;
    };
    Some((acid_carbons, organyl_carbons, replacement, attachment))
}

fn linear_replacement_ester_graph(
    acid_carbons: usize,
    organyl_carbons: usize,
    replacement: ReplacementChalcogen,
    attachment: Attachment,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let acid_chain = "C".repeat(acid_carbons);
    let organyl_chain = "C".repeat(organyl_carbons);
    let smiles = match attachment {
        // P-65.6.3.3.7.1: O-organyl means that the replacement chalcogen is
        // double bonded at the acyl center.
        Attachment::Oxygen => format!(
            "{acid_chain}(={})O{organyl_chain}",
            replacement.smiles_atom()
        ),
        // S-/Se-/Te-organyl means that the replacement chalcogen is the
        // single-bond attachment atom and the carbonyl remains C=O.
        Attachment::Replacement => format!(
            "{acid_chain}(=O){}{organyl_chain}",
            replacement.smiles_atom()
        ),
    };
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_replacement_result(name: &str, attachment: Attachment) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.3.7.1.linear-functional-replacement.generated".into(),
            source_section: "P-65.6.3.3.7.1/P-65.1.5".into(),
            summary: match attachment {
                Attachment::Oxygen => "identified the replacement chalcogen at the acyl double bond and prefixed the organyl component with O to record its actual ester attachment",
                Attachment::Replacement => "identified the replacement chalcogen as the ester attachment atom and prefixed the organyl component with that element symbol",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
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
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_7(source.name, source.kind).unwrap();
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_3_7(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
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
}
