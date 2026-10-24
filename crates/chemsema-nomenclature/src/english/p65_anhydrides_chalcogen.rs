//! P-65.7.3-.5 chalcogen, peroxy, and multiatomic-junction anhydrides.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P657345ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    ChalcogenClass,
    ChalcogenRetained,
    UnsymmetricalAttachment,
    UnsymmetricalRetained,
    PeroxyClass,
    PeroxyAttachment,
    TrioxidanePseudoketone,
    SkeletalReplacement,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "benzoic thioanhydride",
        "O=C(c1ccccc1)SC(=O)c1ccccc1",
        Method::ChalcogenClass,
    ),
    pin(
        "benzenecarbothioic ethanesulfonic thioanhydride",
        "CCS(=O)(=O)SC(=S)c1ccccc1",
        Method::ChalcogenClass,
    ),
    general(
        "ethanesulfonic thiobenzoic thioanhydride",
        "CCS(=O)(=O)SC(=S)c1ccccc1",
        Method::ChalcogenRetained,
    ),
    pin(
        "4-chlorocyclohexane-1-carbothioic thioanhydride",
        "S=C(C1CCC(Cl)CC1)SC(=S)C1CCC(Cl)CC1",
        Method::ChalcogenClass,
    ),
    pin(
        "acetic selenoanhydride",
        "CC(=O)[Se]C(=O)C",
        Method::ChalcogenClass,
    ),
    pin(
        "acetic propanethioic anhydride",
        "CC(=O)OC(=S)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "acetic thiopropionic anhydride",
        "CC(=O)OC(=S)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "acetic propanoic thioanhydride",
        "CC(=O)SC(=O)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "acetic propionic thioanhydride",
        "CC(=O)SC(=O)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "ethanethioic propanoic anhydride",
        "CC(=S)OC(=O)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "propionic thioacetic anhydride",
        "CC(=S)OC(=O)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "ethanethioic propanethioic anhydride",
        "CC(=S)OC(=S)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "thioacetic thiopropionic anhydride",
        "CC(=S)OC(=S)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "ethanethioic propanethioic thioanhydride",
        "CC(=S)SC(=S)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "thioacetic thiopropionic thioanhydride",
        "CC(=S)SC(=S)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "acetic propanethioic selenoanhydride",
        "CC(=O)[Se]C(=S)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "acetic thiopropionic selenoanhydride",
        "CC(=O)[Se]C(=S)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "ethanethioic propanoic thioanhydride",
        "CC(=S)SC(=O)CC",
        Method::UnsymmetricalAttachment,
    ),
    general(
        "propionic thioacetic thioanhydride",
        "CC(=S)SC(=O)CC",
        Method::UnsymmetricalRetained,
    ),
    pin(
        "acetic peroxyanhydride",
        "CC(=O)OOC(=O)C",
        Method::PeroxyClass,
    ),
    pin(
        "acetic thioperoxyanhydride",
        "CC(=O)SOC(=O)C",
        Method::PeroxyClass,
    ),
    pin(
        "S-acetic O-propanoic thioperoxyanhydride",
        "CC(=O)SOC(=O)CC",
        Method::PeroxyAttachment,
    ),
    pin(
        "acetic dithioperoxyanhydride",
        "CC(=O)SSC(=O)C",
        Method::PeroxyClass,
    ),
    pin(
        "1,1′-trioxidanediyldi(ethan-1-one)",
        "CC(=O)OOOC(=O)C",
        Method::TrioxidanePseudoketone,
    ),
    pin(
        "1-(acetyltetrasulfanyl)propan-1-one",
        "CCC(=O)SSSSC(=O)C",
        Method::TrioxidanePseudoketone,
    ),
    pin(
        "1,1′-dithioxanediyldi(ethan-1-one)",
        "CC(=O)SOSC(=O)C",
        Method::TrioxidanePseudoketone,
    ),
    pin(
        "1-[(acetylperoxy)sulfanyl]ethan-1-one",
        "CC(=O)OOSC(=O)C",
        Method::TrioxidanePseudoketone,
    ),
    pin(
        "3-oxa-6-thia-5-selena-4-telluraoctane-2,7-dione",
        "CC(=O)O[Te][Se]SC(=O)C",
        Method::SkeletalReplacement,
    ),
];

const REJECTED: &[&str] = &["1-[(acetylsulfanyl)peroxy]ethan-1-one"];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn p65_7_3_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_7_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_3_5_systematic(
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
        for class in [
            "peroxyanhydride",
            "thioperoxyanhydride",
            "dithioperoxyanhydride",
        ] {
            for acid in 1..ALKANE_ROOTS.len() {
                let candidate = linear_peroxy_anhydride_graph(acid, class)?;
                if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                    return Ok(generated_peroxy_result(&format!(
                        "{} {class}",
                        acid_component(acid)
                    )));
                }
            }
        }
        for bridge in ["thio", "seleno", "telluro"] {
            for left in 1..ALKANE_ROOTS.len() {
                for right in left..ALKANE_ROOTS.len() {
                    let candidate = linear_chalcogen_anhydride_graph(left, right, bridge)?;
                    if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                        return Ok(generated_chalcogen_result(
                            &linear_chalcogen_anhydride_name(left, right, bridge),
                        ));
                    }
                }
            }
        }
    }
    Err(unsupported("graph is not a reviewed P-65.7.3-.5 anhydride"))
}

pub(crate) fn parse_p65_7_3_5(
    name: &str,
    kind: NameKind,
) -> Result<P657345ParseResult, NamingFailure> {
    if p65_7_3_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} is rejected by P-65.7.5.1 lower-alphanumerical-order selection"
            ),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((acid, class)) = parse_linear_peroxy_anhydride_name(name) {
            let graph = linear_peroxy_anhydride_graph(acid, class)?;
            let named = generated_peroxy_result(name);
            return Ok(P657345ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
        if let Some((left, right, bridge)) = parse_linear_chalcogen_anhydride_name(name) {
            let canonical_name = linear_chalcogen_anhydride_name(left, right, bridge);
            if canonical_name != name {
                return Err(invalid(format!(
                    "{name} is not in P-65.7.3 alphabetical order; use {canonical_name}"
                )));
            }
            let graph = linear_chalcogen_anhydride_graph(left, right, bridge)?;
            let named = generated_chalcogen_result(&canonical_name);
            return Ok(P657345ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.3-.5 anhydride"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P657345ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn parse_linear_peroxy_anhydride_name(name: &str) -> Option<(usize, &'static str)> {
    [
        "dithioperoxyanhydride",
        "thioperoxyanhydride",
        "peroxyanhydride",
    ]
    .into_iter()
    .find_map(|class| {
        let acid = name.strip_suffix(&format!(" {class}"))?;
        Some((parse_acid_component(acid)?, class))
    })
}

fn linear_peroxy_anhydride_graph(
    acid: usize,
    class: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let junction = match class {
        "peroxyanhydride" => "OO",
        "thioperoxyanhydride" => "SO",
        "dithioperoxyanhydride" => "SS",
        _ => return Err(invalid("unknown P-65.7.4 peroxyanhydride class")),
    };
    // P-65.7.4: a two-atom O/S junction is classified independently of the
    // two identical acid-derived acyl components.
    let smiles = format!(
        "{}(=O){junction}C(=O){}",
        "C".repeat(acid),
        "C".repeat(acid - 1)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_peroxy_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.7.peroxy-class".into(),
            source_section: "P-65.7.4".into(),
            summary: "detected a two-atom O-O, S-O, or S-S junction between identical acid-derived acyl groups and selected the peroxyanhydride class name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn acid_component(carbons: usize) -> String {
    match carbons {
        1 => "formic".into(),
        2 => "acetic".into(),
        count => format!("{}anoic", ALKANE_ROOTS[count]),
    }
}

fn parse_acid_component(name: &str) -> Option<usize> {
    match name {
        "formic" => Some(1),
        "acetic" => Some(2),
        _ => ALKANE_ROOTS
            .iter()
            .position(|root| name == format!("{root}anoic"))
            .filter(|count| *count > 0),
    }
}

fn linear_chalcogen_anhydride_name(left: usize, right: usize, bridge: &str) -> String {
    let mut acids = [acid_component(left), acid_component(right)];
    acids.sort();
    if left == right {
        format!("{} {bridge}anhydride", acids[0])
    } else {
        format!("{} {} {bridge}anhydride", acids[0], acids[1])
    }
}

fn parse_linear_chalcogen_anhydride_name(name: &str) -> Option<(usize, usize, &'static str)> {
    let (body, bridge) = ["thio", "seleno", "telluro"]
        .into_iter()
        .find_map(|bridge| {
            name.strip_suffix(&format!(" {bridge}anhydride"))
                .map(|body| (body, bridge))
        })?;
    let acids = body.split_whitespace().collect::<Vec<_>>();
    match acids.as_slice() {
        [one] => {
            let acid = parse_acid_component(one)?;
            Some((acid, acid, bridge))
        }
        [left, right] => Some((
            parse_acid_component(left)?,
            parse_acid_component(right)?,
            bridge,
        )),
        _ => None,
    }
}

fn linear_chalcogen_anhydride_graph(
    left: usize,
    right: usize,
    bridge: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let atom = match bridge {
        "thio" => "S",
        "seleno" => "[Se]",
        "telluro" => "[Te]",
        _ => return Err(invalid("unknown P-65.7.3 bridge class")),
    };
    let smiles = format!(
        "{}(=O){atom}C(=O){}",
        "C".repeat(left),
        "C".repeat(right - 1)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_chalcogen_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.7.chalcogen-class".into(),
            source_section: "P-65.7.3/P-65.7.1/P-65.7.2".into(),
            summary: "detected the S, Se, or Te junction independently of the two carbonyl groups and ordered unlike linear acid components alphabetically".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::ChalcogenClass => (
            "P-65.7.3",
            "chalcogen-class",
            "selected thioanhydride, selenoanhydride, or telluroanhydride from the junction chalcogen while retaining the actual oxo or thioxo acyl residues",
        ),
        Method::ChalcogenRetained => (
            "P-65.7.3",
            "chalcogen-retained",
            "recognized the retained thioacid component wording as a general alternative",
        ),
        Method::UnsymmetricalAttachment => (
            "P-65.7.3",
            "unsymmetrical-attachment",
            "distinguished junction replacement from carbonyl replacement and ordered the systematic acid components of the unsymmetrical chalcogen anhydride",
        ),
        Method::UnsymmetricalRetained => (
            "P-65.7.3",
            "unsymmetrical-retained",
            "recognized the displayed retained thioacid component wording without preferred status",
        ),
        Method::PeroxyClass => (
            "P-65.7.4",
            "peroxy-class",
            "selected peroxyanhydride or its chalcogen class name from the multiatom junction between the two acyl groups",
        ),
        Method::PeroxyAttachment => (
            "P-65.7.4",
            "peroxy-attachment",
            "used italic attachment element symbols to distinguish the two ends of an unsymmetrical thioperoxy junction",
        ),
        Method::TrioxidanePseudoketone => (
            "P-65.7.5.1/P-64.3/P-15.3",
            "trioxidane-pseudoketone",
            "named the diacyl derivative of trioxidane or its chalcogen analogue substitutively as a pseudoketone and used multiplicative nomenclature when applicable",
        ),
        Method::SkeletalReplacement => (
            "P-65.7.5.2/P-15.4/P-51.3.1",
            "skeletal-replacement",
            "named the multiatomic mixed-chalcogen chain by skeletal replacement nomenclature",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.3-.5 chalcogen/peroxy anhydrides".into(),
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
    fn all_source_names_have_valid_graph_routes() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_7_3_5(source.name, source.kind).unwrap();
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }

    #[test]
    fn linear_chalcogen_anhydrides_are_generated() {
        for name in [
            "pentanoic thioanhydride",
            "butanoic hexanoic selenoanhydride",
            "acetic heptanoic telluroanhydride",
        ] {
            let parsed = parse_p65_7_3_5(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_3_5_preferred(&parsed.graph).unwrap().name, name);
        }
    }

    #[test]
    fn linear_symmetric_peroxyanhydrides_are_generated() {
        for name in [
            "pentanoic peroxyanhydride",
            "butanoic thioperoxyanhydride",
            "hexanoic dithioperoxyanhydride",
        ] {
            let parsed = parse_p65_7_3_5(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_3_5_preferred(&parsed.graph).unwrap().name, name);
        }
    }
}
