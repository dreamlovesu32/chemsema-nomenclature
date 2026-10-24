//! P-65.7.7 cyclic anhydrides, dianhydrides, and chalcogen analogues.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6577ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    CyclicPseudoketone,
    AcidClass,
    CyclicDiPseudoketone,
    TetracidClass,
    ChalcogenPseudoketone,
    ChalcogenClass,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
    canonical: bool,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-65.7.7.1: method (1), heterocyclic pseudoketones, supplies PINs.
    pin(
        "oxolane-2,5-dione",
        "O=C1CCC(=O)O1",
        Method::CyclicPseudoketone,
    ),
    general(
        "3,4-dihydrofuran-2,5-dione",
        "O=C1CCC(=O)O1",
        Method::CyclicPseudoketone,
    ),
    general("butanedioic anhydride", "O=C1CCC(=O)O1", Method::AcidClass),
    general("succinic anhydride", "O=C1CCC(=O)O1", Method::AcidClass),
    pin(
        "3-methyloxolane-2,5-dione",
        "CC1CC(=O)OC1=O",
        Method::CyclicPseudoketone,
    ),
    general(
        "3-methyl-3,4-dihydrofuran-2,5-dione",
        "CC1CC(=O)OC1=O",
        Method::CyclicPseudoketone,
    ),
    general(
        "2-methylbutanedioic anhydride",
        "CC1CC(=O)OC1=O",
        Method::AcidClass,
    ),
    general(
        "methylsuccinic anhydride",
        "CC1CC(=O)OC1=O",
        Method::AcidClass,
    ),
    pin(
        "furan-2,5-dione",
        "O=C1C=CC(=O)O1",
        Method::CyclicPseudoketone,
    ),
    general("maleic anhydride", "O=C1C=CC(=O)O1", Method::AcidClass),
    pin(
        "3-bromofuran-2,5-dione",
        "O=C1C(Br)=CC(=O)O1",
        Method::CyclicPseudoketone,
    ),
    general(
        "bromomaleic anhydride",
        "O=C1C(Br)=CC(=O)O1",
        Method::AcidClass,
    ),
    pin(
        "2-benzofuran-1,3-dione",
        "O=C1OC(=O)c2ccccc12",
        Method::CyclicPseudoketone,
    ),
    general(
        "isobenzofuran-1,3-dione",
        "O=C1OC(=O)c2ccccc12",
        Method::CyclicPseudoketone,
    ),
    general(
        "phthalic anhydride",
        "O=C1OC(=O)c2ccccc12",
        Method::AcidClass,
    ),
    pin(
        "5-nitro-2-benzofuran-1,3-dione",
        "O=C1OC(=O)c2cc([N+](=O)[O-])ccc12",
        Method::CyclicPseudoketone,
    ),
    general(
        "5-nitroisobenzofuran-1,3-dione",
        "O=C1OC(=O)c2cc([N+](=O)[O-])ccc12",
        Method::CyclicPseudoketone,
    ),
    general(
        "4-nitrophthalic anhydride",
        "O=C1OC(=O)c2cc([N+](=O)[O-])ccc12",
        Method::AcidClass,
    ),
    pin(
        "1H,3H-benzo[de][2]benzopyran-1,3-dione",
        "O=C1OC(=O)c2cccc3cccc1c23",
        Method::CyclicPseudoketone,
    ),
    general(
        "1H,3H-benzo[de]isochromene-1,3-dione",
        "O=C1OC(=O)c2cccc3cccc1c23",
        Method::CyclicPseudoketone,
    ),
    general(
        "naphthalene-1,8-dicarboxylic anhydride",
        "O=C1OC(=O)c2cccc3cccc1c23",
        Method::AcidClass,
    ),
    pin(
        "1,8,8-trimethyl-3-oxabicyclo[3.2.1]octane-2,4-dione",
        "CC12C(OC(=O)C(C2(C)C)CC1)=O",
        Method::CyclicPseudoketone,
    ),
    general(
        "camphoric anhydride",
        "CC12C(OC(=O)C(C2(C)C)CC1)=O",
        Method::AcidClass,
    ),
    pin(
        "1,3-dioxooctahydro-2-benzofuran-4,5-dicarboxylic acid",
        "O=C1OC(=O)C2C1CCC(C2C(=O)O)C(=O)O",
        Method::CyclicPseudoketone,
    ),
    general(
        "1,3-dioxooctahydroisobenzofuran-4,5-dicarboxylic acid",
        "O=C1OC(=O)C2C1CCC(C2C(=O)O)C(=O)O",
        Method::CyclicPseudoketone,
    ),
    general(
        "cyclohexane-1,2,3,4-tetracarboxylic acid 3,4-anhydride",
        "O=C1OC(=O)C2C1CCC(C2C(=O)O)C(=O)O",
        Method::AcidClass,
    ),
    // P-65.7.7.2, PDF p. 635: a colon separates the two acid-group locant
    // pairs. Earlier extracted material incorrectly recorded a semicolon.
    pin(
        "tetrahydrocyclobuta[1,2-c:3,4-c′]difuran-1,3,4,6-tetrone",
        "O=C1OC(=O)C2C1C1C2C(=O)OC1=O",
        Method::CyclicDiPseudoketone,
    ),
    general(
        "cyclobutane-1,2,3,4-tetracarboxylic 1,2:3,4-dianhydride",
        "O=C1OC(=O)C2C1C1C2C(=O)OC1=O",
        Method::TetracidClass,
    ),
    pin(
        "hexahydrobenzo[1,2-c:3,4-c′]difuran-1,3,6,8-tetrone",
        "O=C1OC(=O)C2C1C1C(CC2)C(=O)OC1=O",
        Method::CyclicDiPseudoketone,
    ),
    general(
        "cyclohexane-1,2,3,4-tetracarboxylic 1,2:3,4-dianhydride",
        "O=C1OC(=O)C2C1C1C(CC2)C(=O)OC1=O",
        Method::TetracidClass,
    ),
    pin(
        "tetrahydro-4,8-ethanopyrano[4,3-c]pyran-1,3,5,7-tetrone",
        "C1(OC(C2C3C1C(C(OC3=O)=O)CC2)=O)=O",
        Method::CyclicDiPseudoketone,
    ),
    general(
        "cyclohexane-1,2,3,4-tetracarboxylic 1,3:2,4-dianhydride",
        "C1(OC(C2C3C1C(C(OC3=O)=O)CC2)=O)=O",
        Method::TetracidClass,
    ),
    // P-65.7.7.3: junction and carbonyl chalcogen replacements remain distinct.
    pin(
        "hexahydro-2-benzothiophene-1,3-dione",
        "O=C1SC(=O)C2C1CCCC2",
        Method::ChalcogenPseudoketone,
    ),
    preferred_alias(
        "hexahydrobenzo[c]thiophene-1,3-dione",
        "O=C1SC(=O)C2C1CCCC2",
        Method::ChalcogenPseudoketone,
    ),
    general(
        "cyclohexane-1,2-dicarboxylic thioanhydride",
        "O=C1SC(=O)C2C1CCCC2",
        Method::ChalcogenClass,
    ),
    general(
        "hexahydrophthalic thioanhydride",
        "O=C1SC(=O)C2C1CCCC2",
        Method::ChalcogenClass,
    ),
    pin(
        "hexahydro-1H-2-benzopyran-1,3(4H)-dithione",
        "S=C1OC(=S)CC2C1CCCC2",
        Method::ChalcogenPseudoketone,
    ),
    pin(
        "3-sulfanylidene-2-benzothiophen-1-one",
        "O=C1SC(=S)c2ccccc12",
        Method::ChalcogenPseudoketone,
    ),
    general(
        "3-sulfanylidenebenzo[c]thiophen-1-one",
        "O=C1SC(=S)c2ccccc12",
        Method::ChalcogenPseudoketone,
    ),
    pin(
        "5,7-bis(sulfanylidene)-5,7-dihydro-1H,3H-thieno[3,4-f][2]benzofuran-1,3-dione",
        "O=C1OC(=O)c2cc3c(cc12)C(=S)SC3=S",
        Method::ChalcogenPseudoketone,
    ),
    general(
        "5,7-dithioxo-5,7-dihydro-1H,3H-thieno[3,4-f]isobenzofuran-1,3-dione",
        "O=C1OC(=O)c2cc3c(cc12)C(=S)SC3=S",
        Method::ChalcogenPseudoketone,
    ),
    general(
        "1,3-bis(sulfanylidene)-1,3-dihydro-2-benzothiophene-5,6-dicarboxylic anhydride",
        "O=C1OC(=O)c2cc3c(cc12)C(=S)SC3=S",
        Method::ChalcogenClass,
    ),
    general(
        "1,3-dithioxo-1,3-dihydroisobenzothiophene-5,6-dicarboxylic anhydride",
        "O=C1OC(=O)c2cc3c(cc12)C(=S)SC3=S",
        Method::ChalcogenClass,
    ),
    pin(
        "tetrahydro-1H-cyclopenta[1,2-c:3,4-c′]dithiophene-1,3,4,6(3aH)-tetrone",
        "C1(C2C(C(S1)=O)C1C(C(SC1=O)=O)C2)=O",
        Method::ChalcogenPseudoketone,
    ),
    general(
        "cyclopentane-1,2,3,4-tetracarboxylic 1,2:3,4-bis(thioanhydride)",
        "C1(C2C(C(S1)=O)C1C(C(SC1=O)=O)C2)=O",
        Method::ChalcogenClass,
    ),
];

const REJECTED: &[&str] = &["4,9-dioxatricyclo[4.4.2.0²,⁷]dodecane-3,5,8,10-tetrone"];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
    canonical: bool,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
        canonical,
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    source(name, NameKind::Preferred, smiles, method, true)
}

const fn preferred_alias(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    source(name, NameKind::Preferred, smiles, method, false)
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    source(name, NameKind::Systematic, smiles, method, true)
}

pub(crate) fn p65_7_7_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_7_7_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_7_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES
        .iter()
        .filter(|source| source.kind == kind && source.canonical)
    {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    // P-65.7.7.1/P-64.3: the preferred method is generative for saturated
    // monocyclic anhydrides of unbranched dicarboxylic acids.  Ring size
    // selects the heterocycle; the two carbonyl atoms occupy positions 2 and
    // the last ring locant.
    for acid_carbons in 3..(ALKANE_ROOTS.len() - 1) {
        let candidate = saturated_cyclic_anhydride_graph(acid_carbons)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            let name = match kind {
                NameKind::Preferred => preferred_saturated_cyclic_name(acid_carbons),
                NameKind::Systematic => acid_class_cyclic_name(acid_carbons),
                NameKind::Retained => continue,
            };
            return Ok(generated_cyclic_result(&name, kind));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.7.7 cyclic anhydride",
    ))
}

pub(crate) fn parse_p65_7_7(name: &str, kind: NameKind) -> Result<P6577ParseResult, NamingFailure> {
    if p65_7_7_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!(
                "{name} is explicitly rejected by the P-65.7.7.2 preferred pseudoketone choice"
            ),
        });
    }
    let generated_acid_carbons = match kind {
        NameKind::Preferred => parse_preferred_saturated_cyclic_name(name),
        NameKind::Systematic => parse_acid_class_cyclic_name(name),
        NameKind::Retained => None,
    };
    if let Some(acid_carbons) = generated_acid_carbons {
        let graph = saturated_cyclic_anhydride_graph(acid_carbons)?;
        let canonical_name = match kind {
            NameKind::Preferred => preferred_saturated_cyclic_name(acid_carbons),
            NameKind::Systematic => acid_class_cyclic_name(acid_carbons),
            NameKind::Retained => unreachable!(),
        };
        let named = generated_cyclic_result(&canonical_name, kind);
        return Ok(P6577ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.7 cyclic anhydride"))?;
    let graph = source_graph(source)?;
    let canonical = name_with_kind(&graph, kind)?;
    Ok(P6577ParseResult {
        graph,
        canonical_name: canonical.name,
        decisions: result(source).decisions,
        kind,
    })
}

fn saturated_oxa_stem(ring_size: usize) -> String {
    match ring_size {
        4 => "oxetane".into(),
        5 => "oxolane".into(),
        6 => "oxane".into(),
        7 => "oxepane".into(),
        8 => "oxocane".into(),
        9 => "oxonane".into(),
        10 => "oxecane".into(),
        size => format!("1-oxacyclo{}ane", ALKANE_ROOTS[size]),
    }
}

fn preferred_saturated_cyclic_name(acid_carbons: usize) -> String {
    let ring_size = acid_carbons + 1;
    format!("{}-2,{}-dione", saturated_oxa_stem(ring_size), ring_size)
}

fn parse_preferred_saturated_cyclic_name(name: &str) -> Option<usize> {
    (3..(ALKANE_ROOTS.len() - 1))
        .find(|acid_carbons| preferred_saturated_cyclic_name(*acid_carbons) == name)
}

fn acid_class_cyclic_name(acid_carbons: usize) -> String {
    format!("{}anedioic anhydride", ALKANE_ROOTS[acid_carbons])
}

fn parse_acid_class_cyclic_name(name: &str) -> Option<usize> {
    (3..(ALKANE_ROOTS.len() - 1)).find(|acid_carbons| acid_class_cyclic_name(*acid_carbons) == name)
}

fn saturated_cyclic_anhydride_graph(acid_carbons: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.7.7.1: intramolecular loss of water joins both terminal acid
    // carbonyl centers through one oxygen.  Both carbonyl carbons remain in the
    // ring, so a Cn dicarboxylic acid gives an (n+1)-membered oxa ring.
    let smiles = format!("O=C1{}C(=O)O1", "C".repeat(acid_carbons - 2));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_cyclic_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.p65.7.7.1.{}",
                if kind == NameKind::Preferred {
                    "cyclic-pseudoketone.generated"
                } else {
                    "acid-class.generated"
                }
            ),
            source_section: if kind == NameKind::Preferred {
                "P-65.7.7.1/P-64.3/P-22"
            } else {
                "P-65.7.7.1"
            }
            .into(),
            summary: if kind == NameKind::Preferred {
                "recognized a saturated monocyclic anhydride and generated the preferred heterocyclic pseudoketone from ring size with carbonyl locants 2 and the last ring position"
            } else {
                "formed the general cyclic-anhydride class name by replacing acid in the corresponding unbranched dicarboxylic-acid name"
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
    let (section, method, summary) = match source.method {
        Method::CyclicPseudoketone => (
            "P-65.7.7.1",
            "cyclic-pseudoketone",
            "selected heterocyclic pseudoketone nomenclature for a cyclic anhydride; this is the preferred method",
        ),
        Method::AcidClass => (
            "P-65.7.7.1",
            "acid-class",
            "changed acid to anhydride in the systematic or retained dibasic-acid name as a general alternative",
        ),
        Method::CyclicDiPseudoketone => (
            "P-65.7.7.2",
            "cyclic-di-pseudoketone",
            "selected the fused or bridged heterocyclic pseudoketone for a cyclic dianhydride; this is the preferred method",
        ),
        Method::TetracidClass => (
            "P-65.7.7.2",
            "tetracid-class",
            "changed tetracarboxylic acid to dianhydride and separated the two acid-pair locants by the source-prescribed colon",
        ),
        Method::ChalcogenPseudoketone => (
            "P-65.7.7.3",
            "chalcogen-pseudoketone",
            "selected heterocyclic pseudoketone nomenclature after junction or carbonyl chalcogen replacement; this is the preferred method",
        ),
        Method::ChalcogenClass => (
            "P-65.7.7.3/P-65.7.3",
            "chalcogen-class",
            "formed the general thioanhydride or bis(thioanhydride) class name from the systematic or retained acid parent",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.7.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.7 cyclic anhydrides".into(),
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
    fn every_reviewed_name_has_a_valid_graph_and_canonical_route() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_7_7(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
    }

    #[test]
    fn saturated_unbranched_cyclic_anhydrides_are_generated_by_ring_size() {
        for (preferred, general) in [
            ("oxetane-2,4-dione", "propanedioic anhydride"),
            ("oxane-2,6-dione", "pentanedioic anhydride"),
            ("oxepane-2,7-dione", "hexanedioic anhydride"),
            ("1-oxacycloundecane-2,11-dione", "decanedioic anhydride"),
        ] {
            let pin = parse_p65_7_7(preferred, NameKind::Preferred).unwrap();
            let alternative = parse_p65_7_7(general, NameKind::Systematic).unwrap();
            assert!(pin.graph.is_isomorphic_to(&alternative.graph).unwrap());
            assert_eq!(name_p65_7_7_preferred(&pin.graph).unwrap().name, preferred);
            assert_eq!(name_p65_7_7_systematic(&pin.graph).unwrap().name, general);
        }
    }
}
