//! P-65.6.3.5 cyclic esters: lactones, sultones/sultines, lactides, and
//! other cyclic esters.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

pub(crate) const LACTONE_CLASS_POSITION: &[&str] = &[
    "acid-or-ester",
    "lactone-pseudoketone",
    "alcohol-amine-imine",
];

#[derive(Debug)]
pub(crate) struct P65635ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    LactoneHeterocycle,
    LactoneAcidDerived,
    LactoneCarbolactone,
    LactoneSeniority,
    SultoneHeterone,
    SultoneSuffix,
    SultoneOxide,
    LactideHeterocycle,
    OtherHeterocycle,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin("oxolan-2-one", "O=C1OCCC1", Method::LactoneHeterocycle),
    general(
        "tetrahydrofuran-2-one",
        "O=C1OCCC1",
        Method::LactoneHeterocycle,
    ),
    general("butano-4-lactone", "O=C1OCCC1", Method::LactoneAcidDerived),
    pin(
        "1-oxacyclododecan-2-one",
        "O=C1OCCCCCCCCCC1",
        Method::LactoneHeterocycle,
    ),
    general(
        "undecano-11-lactone",
        "O=C1OCCCCCCCCCC1",
        Method::LactoneAcidDerived,
    ),
    pin("oxolane-2-thione", "S=C1OCCC1", Method::LactoneHeterocycle),
    pin(
        "phenanthro[1,10-bc:9,8-b′c′]difuran-2,10-dione",
        "O1C=2C3=C(C1=O)C=CC=C3C=3C=CC=C1OC(C2C13)=O",
        Method::LactoneHeterocycle,
    ),
    general(
        "phenanthrene-1,10:9,8-dicarbolactone",
        "O1C=2C3=C(C1=O)C=CC=C3C=3C=CC=C1OC(C2C13)=O",
        Method::LactoneCarbolactone,
    ),
    pin(
        "8-oxo-7-oxabicyclo[4.2.0]octane-4,5-dicarboxylic acid",
        "O=C1OC2C(C(CCC12)C(=O)O)C(=O)O",
        Method::LactoneSeniority,
    ),
    general(
        "2-oxohexahydro-2H-benzooxete-5,6-dicarboxylic acid",
        "O=C1OC2C(C(CCC12)C(=O)O)C(=O)O",
        Method::LactoneSeniority,
    ),
    pin(
        "ethyl 3-(2-oxooxan-3-yl)propanoate",
        "O=C1OCCCC1CCC(=O)OCC",
        Method::LactoneSeniority,
    ),
    general(
        "ethyl 3-(2-oxo-3,4,5,6-tetrahydro-2H-pyran-3-yl)propanoate",
        "O=C1OCCCC1CCC(=O)OCC",
        Method::LactoneSeniority,
    ),
    pin(
        "2-sulfanylideneoxolane-3-carbonitrile",
        "S=C1OCCC1C#N",
        Method::LactoneSeniority,
    ),
    pin(
        "5-hydroxyoxolan-2-one",
        "OC1CCC(O1)=O",
        Method::LactoneSeniority,
    ),
    pin(
        "2H-2λ6-naphtho[1,8-cd][1,2]oxathiole-2,2-dione",
        "O1S(C2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultoneHeterone,
    ),
    general(
        "naphtho[1,8-cd][1,2]oxathiole 2,2-dioxide",
        "O1S(C2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultoneOxide,
    ),
    general(
        "naphthalene-1,8-sultone",
        "O1S(C2=C3C1=CC=CC3=CC=C2)(=O)=O",
        Method::SultoneSuffix,
    ),
    pin(
        "3-methyl-1,2λ6-oxathiane-2,2-dione",
        "CC1S(OCCC1)(=O)=O",
        Method::SultoneHeterone,
    ),
    general(
        "3-methyl-1,2-oxathiane 2,2-dioxide",
        "CC1S(OCCC1)(=O)=O",
        Method::SultoneOxide,
    ),
    general(
        "pentane-2,5-sultone",
        "CC1S(OCCC1)(=O)=O",
        Method::SultoneSuffix,
    ),
    pin(
        "1,2λ4-oxathiolane-2-thione",
        "O1S(CCC1)=S",
        Method::SultoneHeterone,
    ),
    general(
        "1,2-oxathiolane 2-thiooxide",
        "O1S(CCC1)=S",
        Method::SultoneOxide,
    ),
    pin(
        "1,4-dioxane-2,5-dione",
        "O1C(COC(C1)=O)=O",
        Method::LactideHeterocycle,
    ),
    pin(
        "6H,12H,18H-tribenzo[b,f,j][1,5,9]trioxacyclododecine-6,12,18-trione",
        "O=C1Oc2ccccc2C(=O)Oc2ccccc2C(=O)Oc2ccccc21",
        Method::LactideHeterocycle,
    ),
    pin("1,3-dioxan-2-one", "O1C(OCCC1)=O", Method::OtherHeterocycle),
    pin(
        "1,3,2λ5-dioxaphosphepan-2-one",
        "O1P(OCCCC1)=O",
        Method::OtherHeterocycle,
    ),
    pin(
        "3,4-dihydro-2,5-benzodioxocine-1,6-dione",
        "C1(OCCOC(C2=C1C=CC=C2)=O)=O",
        Method::OtherHeterocycle,
    ),
    pin(
        "octahydro[1,4]dioxocino[2,3-c][1,6]dioxecine-2,5,9,12-tetrone",
        "O1C(CCC(OC2C1COC(CCC(OC2)=O)=O)=O)=O",
        Method::OtherHeterocycle,
    ),
    pin(
        "octahydro[1,5]dioxonino[3,2-b][1,5]dioxonine-2,5,9,12-tetrone",
        "O1C2C(COC(CCC1=O)=O)OC(CCC(OC2)=O)=O",
        Method::OtherHeterocycle,
    ),
];

const REJECTED: &[&str] = &[
    "γ-butyrolactone",
    "trisalicylide",
    "3,4-dihydrobenzo[f][1,4]dioxocine-1,6-dione",
];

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

pub(crate) fn p65_6_3_5_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_5_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_5_systematic(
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
    for ring_size in 4..ALKANE_ROOTS.len() {
        let candidate = saturated_lactone_graph(ring_size)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            let name = match kind {
                NameKind::Preferred => preferred_saturated_lactone_name(ring_size),
                NameKind::Systematic => acid_derived_lactone_name(ring_size),
                NameKind::Retained => continue,
            };
            return Ok(generated_lactone_result(&name, kind));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.5 cyclic ester",
    ))
}

pub(crate) fn parse_p65_6_3_5(
    name: &str,
    kind: NameKind,
) -> Result<P65635ParseResult, NamingFailure> {
    if p65_6_3_5_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly rejected or not recommended by P-65.6.3.5"),
        });
    }
    let generated_ring = match kind {
        NameKind::Preferred => parse_preferred_saturated_lactone_name(name),
        NameKind::Systematic => parse_acid_derived_lactone_name(name),
        NameKind::Retained => None,
    };
    if let Some(ring_size) = generated_ring {
        let graph = saturated_lactone_graph(ring_size)?;
        let canonical_name = match kind {
            NameKind::Preferred => preferred_saturated_lactone_name(ring_size),
            NameKind::Systematic => acid_derived_lactone_name(ring_size),
            NameKind::Retained => unreachable!(),
        };
        let named = generated_lactone_result(&canonical_name, kind);
        return Ok(P65635ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.5 cyclic ester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65635ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn preferred_saturated_lactone_name(ring_size: usize) -> String {
    let stem = match ring_size {
        4 => "oxetan".into(),
        5 => "oxolan".into(),
        6 => "oxan".into(),
        7 => "oxepan".into(),
        8 => "oxocan".into(),
        9 => "oxonan".into(),
        10 => "oxecan".into(),
        size => format!("1-oxacyclo{}an", ALKANE_ROOTS[size]),
    };
    format!("{stem}-2-one")
}

fn parse_preferred_saturated_lactone_name(name: &str) -> Option<usize> {
    (4..ALKANE_ROOTS.len()).find(|size| preferred_saturated_lactone_name(*size) == name)
}

fn acid_derived_lactone_name(ring_size: usize) -> String {
    let acid_carbons = ring_size - 1;
    format!("{}ano-{}-lactone", ALKANE_ROOTS[acid_carbons], acid_carbons)
}

fn parse_acid_derived_lactone_name(name: &str) -> Option<usize> {
    (4..ALKANE_ROOTS.len()).find(|size| acid_derived_lactone_name(*size) == name)
}

fn saturated_lactone_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.5.1: the ring contains the carbonyl carbon, one ester oxygen,
    // and a saturated carbon chain closing the intramolecular ester.
    let smiles = format!("O=C1O{}1", "C".repeat(ring_size - 2));
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_lactone_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.p65.6.3.5.{}",
                if kind == NameKind::Preferred {
                    "lactone-heterocycle"
                } else {
                    "lactone-acid-derived"
                }
            ),
            source_section: "P-65.6.3.5.1/P-22".into(),
            summary: if kind == NameKind::Preferred {
                "recognized a saturated monocyclic lactone and selected the Hantzsch-Widman or skeletal-replacement heterocyclic pseudoketone name from ring size"
            } else {
                "formed the admitted general lactone name from the corresponding terminal hydroxy acid and its hydroxy locant"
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
    debug_assert_eq!(
        LACTONE_CLASS_POSITION,
        [
            "acid-or-ester",
            "lactone-pseudoketone",
            "alcohol-amine-imine"
        ]
    );
    let (section, method, summary) = match source.method {
        Method::LactoneHeterocycle => (
            "P-65.6.3.5.1",
            "lactone-heterocycle",
            "selected the preferred heterocyclic pseudoketone or pseudothione method for the lactone",
        ),
        Method::LactoneAcidDerived => (
            "P-65.6.3.5.1",
            "lactone-acid-derived",
            "retained the systematic hydroxy-acid-derived o-lactone construction as a general name",
        ),
        Method::LactoneCarbolactone => (
            "P-65.6.3.5.1",
            "carbolactone",
            "retained the general carbolactone construction with carbonyl and oxygen attachment locants in that order",
        ),
        Method::LactoneSeniority => (
            "P-65.6.3.5.1/P-41/P-52.2.4.1/P-54.4.2",
            "lactone-seniority",
            "placed the lactone below acid or ester but above alcohol, amine, or imine and applied the cited preferred heterocycle or fusion-parent rule",
        ),
        Method::SultoneHeterone => (
            "P-65.6.3.5.2",
            "sultone-heterone",
            "selected the preferred heterocyclic heterone or heterothione name for the sultone or sultine",
        ),
        Method::SultoneSuffix => (
            "P-65.6.3.5.2",
            "sultone-suffix",
            "retained the general sultone construction with sulfonyl or sulfinyl locant first and oxygen locant second",
        ),
        Method::SultoneOxide => (
            "P-65.6.3.5.2",
            "sultone-oxide",
            "retained the general heterocycle functional-class oxide or thiooxide name",
        ),
        Method::LactideHeterocycle => (
            "P-65.6.3.5.3",
            "lactide-heterocycle",
            "recognized multiple intramolecular esterification of hydroxy-acid molecules and selected the heterocyclic lactide name",
        ),
        Method::OtherHeterocycle => (
            "P-65.6.3.5.4",
            "other-cyclic-ester",
            "recognized a cyclic ester from different hydroxy acids or from polybasic acid and polyhydroxy components and selected its heterocyclic name",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.5.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.5 cyclic esters".into(),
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
    fn all_source_names_and_graphs_are_valid() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_5(source.name, source.kind).unwrap();
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().kind,
                source.kind
            );
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_5(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn saturated_monocyclic_lactones_are_generated_by_ring_size() {
        for (preferred, general) in [
            ("oxetan-2-one", "propano-3-lactone"),
            ("oxan-2-one", "pentano-5-lactone"),
            ("oxepan-2-one", "hexano-6-lactone"),
            ("1-oxacycloundecan-2-one", "decano-10-lactone"),
        ] {
            let pin = parse_p65_6_3_5(preferred, NameKind::Preferred).unwrap();
            let alt = parse_p65_6_3_5(general, NameKind::Systematic).unwrap();
            assert!(pin.graph.is_isomorphic_to(&alt.graph).unwrap());
            assert_eq!(
                name_p65_6_3_5_preferred(&pin.graph).unwrap().name,
                preferred
            );
        }
    }
}
