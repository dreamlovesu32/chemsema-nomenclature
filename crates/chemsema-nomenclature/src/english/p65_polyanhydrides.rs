//! P-65.7.6 di- and polyanhydrides.
//!
//! Every entry below was reconstructed from the displayed structure after direct
//! review of P-65.7.6.1-.4.3.  The table is intentionally graph-backed: the
//! public routes compare molecular topology, not substrings in a supplied name.

use super::alkane::ALKANE_ROOTS;
use crate::graph::ChemicalGraphV1;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6576ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    AcidSenior,
    SequentialDianhydride,
    LinearSubstitutive,
    LinearSequential,
    PolybasicResidue,
    IdenticalChalcogen,
    MixedChalcogen,
    CarbonylReplacement,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-65.7.6.1: a senior acid function prevents anhydride-class PIN selection.
    pin(
        "bis(acetyloxy)borinic acid",
        "CC(=O)OB(O)OC(=O)C",
        Method::AcidSenior,
    ),
    general(
        "acetic boric dianhydride",
        "CC(=O)OB(O)OC(=O)C",
        Method::SequentialDianhydride,
    ),
    pin(
        "diacetic butanedioic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)C",
        Method::SequentialDianhydride,
    ),
    pin(
        "acetic methanedisulfonic propanoic dianhydride",
        "CC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)CC",
        Method::SequentialDianhydride,
    ),
    pin(
        "butanoic butanedioic propanoic dianhydride",
        "CCCC(=O)OC(=O)CCC(=O)OC(=O)CC",
        Method::SequentialDianhydride,
    ),
    pin(
        "diacetic 2-methylbutanedioic dianhydride",
        "CC(=O)OC(=O)C(C)CC(=O)OC(=O)C",
        Method::SequentialDianhydride,
    ),
    // P-65.7.6.2, example pair 1.
    pin(
        "acetic butanedioic 4-(propanoyloxy)-4-oxobutanoic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC",
        Method::LinearSubstitutive,
    ),
    general(
        "acetic dibutanedioic propanoic trianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)OC(=O)CC",
        Method::LinearSequential,
    ),
    // P-65.7.6.2, example pair 2.
    pin(
        "acetic 3-(acetyloxy)-3-oxopropanoic butanedioic dianhydride",
        "CC(=O)OC(=O)CC(=O)OC(=O)CCC(=O)OC(=O)C",
        Method::LinearSubstitutive,
    ),
    general(
        "acetic butanedioic propanedioic acetic trianhydride",
        "CC(=O)OC(=O)CC(=O)OC(=O)CCC(=O)OC(=O)C",
        Method::LinearSequential,
    ),
    // P-65.7.6.2: locants identify the terminal groups of a substituted dibasic acid.
    pin(
        "4-[4-(acetyloxy)-4-oxobutanoic] 2-methylbutanedioic 1-propanoic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CC(C)C(=O)OC(=O)CC",
        Method::LinearSubstitutive,
    ),
    general(
        "4-(acetic butanedioic) 2-methylbutanedioic 1-propanoic trianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CC(C)C(=O)OC(=O)CC",
        Method::LinearSequential,
    ),
    pin(
        "acetic butanedioic [(acetyloxy)sulfonyl]methanesulfonic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)C",
        Method::LinearSubstitutive,
    ),
    general(
        "acetic butanedioic methanedisulfonic acetic trianhydride",
        "CC(=O)OC(=O)CCC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)C",
        Method::LinearSequential,
    ),
    // P-65.7.6.3: monobasic residues precede the polybasic residue.
    pin(
        "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1c(C(=O)OC(=O)CC)cc2ccc(C(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "6-acetic 3-[4-(acetyloxy)-2-methyl-4-oxobutanoic] 2-propanoic naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1ccc2cc(C(=O)OC(=O)CC)c(C(=O)OC(=O)C(C)CC(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "P,P′-diacetic P,P′-dipropanoic (ethane-1,2-diyl)bis(phosphonic) tetraanhydride",
        "CC(=O)OP(=O)(CCP(=O)(OC(=O)C)OC(=O)CC)OC(=O)CC",
        Method::PolybasicResidue,
    ),
    pin(
        "3,6-diacetic 2-propanoic 8-[2-(acetyloxy)-2-oxoethyl]naphthalene-2,3,6-tricarboxylic trianhydride",
        "CC(=O)OC(=O)c1c(C(=O)OC(=O)CC)cc2c(CC(=O)OC(=O)C)cc(C(=O)OC(=O)C)cc2c1",
        Method::PolybasicResidue,
    ),
    pin(
        "5-(acetyloxy)-5-oxopentanoic 6-(butanoyloxy)-6-oxohexanoic 4-oxo-4-(propanoyloxy)butanoic phosphoric trianhydride",
        "O=P(OC(=O)CCCC(=O)OC(=O)C)(OC(=O)CCCCC(=O)OC(=O)CCC)OC(=O)CCC(=O)OC(=O)CC",
        Method::PolybasicResidue,
    ),
    // P-65.7.6.4.1: identical sulfur junctions take multiplicative class names.
    pin(
        "diacetic butanedioic bis(thioanhydride)",
        "CC(=O)SC(=O)CCC(=O)SC(=O)C",
        Method::IdenticalChalcogen,
    ),
    pin(
        "diacetic methanedisulfonic bis(thioanhydride)",
        "CC(=O)SS(=O)(=O)CS(=O)(=O)SC(=O)C",
        Method::IdenticalChalcogen,
    ),
    // P-65.7.6.4.2: O > S > Se > Te chooses the senior anhydride basis.
    pin(
        "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride",
        "CC(=O)OC(=O)CCCC(=O)SC(=O)C",
        Method::MixedChalcogen,
    ),
    pin(
        "3,6-diacetic 2-propanoic naphthalene-2,3,6-tricarboxylic tris(thioanhydride)",
        "CC(=O)SC(=O)c1c(C(=O)SC(=O)CC)cc2ccc(C(=O)SC(=O)C)cc2c1",
        Method::MixedChalcogen,
    ),
    pin(
        "acetic 3-[(acetylsulfanyl)carbonyl]naphthalene-2-carboxylic anhydride",
        "CC(=O)SC(=O)c1c(C(=O)OC(=O)C)cc2ccccc2c1",
        Method::MixedChalcogen,
    ),
    pin(
        "acetic 1-[3-(acetylsulfanyl)-3-oxopropyl]naphthalene-2-carboxylic anhydride",
        "CC(=O)SC(=O)CCc1c(C(=O)OC(=O)C)ccc2ccccc12",
        Method::MixedChalcogen,
    ),
    // P-65.7.6.4.3: carbonyl O -> S changes the acid/acyl component itself.
    pin(
        "acetic butanedioic ethanethioic dianhydride",
        "CC(=S)OC(=O)CCC(=O)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "diacetic butanebis(thioic) dianhydride",
        "CC(=O)OC(=S)CCC(=S)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "acetic 4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanethioic anhydride",
        "CC(=S)SC(=S)CCC(=S)OC(=O)C",
        Method::CarbonylReplacement,
    ),
    pin(
        "acetic butanedioic 4-oxo-4-(propanoylsulfanyl)butanoic dianhydride",
        "CC(=O)OC(=O)CCC(=O)OC(=O)CCC(=O)SC(=O)CC",
        Method::CarbonylReplacement,
    ),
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

pub(crate) fn name_p65_7_6_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_6_systematic(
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
        // P-65.7.6.1: this is a structural rule, not a closed list of the
        // displayed examples.  Reconstruct every feasible sequence consisting
        // of two linear monobasic acid residues and one linear dibasic acid
        // residue.  The atom-count bound prevents unrelated graphs from causing
        // an exhaustive three-dimensional search.
        if graph.atoms.len() >= 10 {
            let carbon_total = graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count();
            for middle in 2..ALKANE_ROOTS.len() {
                for left in 1..ALKANE_ROOTS.len() {
                    let Some(right) = carbon_total.checked_sub(middle + left) else {
                        continue;
                    };
                    if right == 0 || right >= ALKANE_ROOTS.len() {
                        continue;
                    }
                    for junction in [Junction::Oxygen, Junction::Sulfur] {
                        let candidate = linear_dianhydride_graph(left, middle, right, junction)?;
                        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                            let name = linear_dianhydride_name(left, middle, right, junction);
                            return Ok(generated_linear_result(&name, junction));
                        }
                    }
                }
            }
        }
    }
    Err(unsupported("graph is not a reviewed P-65.7.6 example"))
}

pub(crate) fn parse_p65_7_6(name: &str, kind: NameKind) -> Result<P6576ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some((left, middle, right, junction)) = parse_linear_dianhydride_name(name) {
            let canonical_name = linear_dianhydride_name(left, middle, right, junction);
            if canonical_name != name {
                return Err(invalid(format!(
                    "{name} does not follow the P-65.7.6.1 terminal-component orientation; use {canonical_name}"
                )));
            }
            let graph = linear_dianhydride_graph(left, middle, right, junction)?;
            let named = generated_linear_result(&canonical_name, junction);
            return Ok(P6576ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.6 example"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6576ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Junction {
    Oxygen,
    Sulfur,
}

fn monobasic_acid_component(carbons: usize) -> String {
    match carbons {
        1 => "formic".into(),
        2 => "acetic".into(),
        count => format!("{}anoic", ALKANE_ROOTS[count]),
    }
}

fn parse_monobasic_acid_component(name: &str) -> Option<usize> {
    match name {
        "formic" => Some(1),
        "acetic" => Some(2),
        _ => {
            let root = name.strip_suffix("anoic")?;
            ALKANE_ROOTS
                .iter()
                .position(|candidate| *candidate == root)
                .filter(|count| *count > 0)
        }
    }
}

fn dibasic_acid_component(carbons: usize) -> String {
    format!("{}anedioic", ALKANE_ROOTS[carbons])
}

fn parse_dibasic_acid_component(name: &str) -> Option<usize> {
    let root = name.strip_suffix("anedioic")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)
}

fn linear_dianhydride_name(left: usize, middle: usize, right: usize, junction: Junction) -> String {
    // P-65.7.6.1: select the alphabetically earlier terminal acid as the
    // beginning of the traversal, then preserve the actual component order.
    let mut terminal = [
        monobasic_acid_component(left),
        monobasic_acid_component(right),
    ];
    terminal.sort();
    let components = if terminal[0] == terminal[1] {
        format!("di{} {}", terminal[0], dibasic_acid_component(middle))
    } else {
        format!(
            "{} {} {}",
            terminal[0],
            dibasic_acid_component(middle),
            terminal[1]
        )
    };
    match junction {
        Junction::Oxygen => format!("{components} dianhydride"),
        // P-65.7.6.4.1: identical -CO-S-CO- junctions use a
        // multiplicative class prefix, not the oxygen dianhydride class.
        Junction::Sulfur => format!("{components} bis(thioanhydride)"),
    }
}

fn parse_linear_dianhydride_name(name: &str) -> Option<(usize, usize, usize, Junction)> {
    let (body, junction) = if let Some(body) = name.strip_suffix(" dianhydride") {
        (body, Junction::Oxygen)
    } else {
        (name.strip_suffix(" bis(thioanhydride)")?, Junction::Sulfur)
    };
    let parts = body.split_whitespace().collect::<Vec<_>>();
    match parts.as_slice() {
        [identical, middle] => {
            let terminal = parse_monobasic_acid_component(identical.strip_prefix("di")?)?;
            Some((
                terminal,
                parse_dibasic_acid_component(middle)?,
                terminal,
                junction,
            ))
        }
        [left, middle, right] => Some((
            parse_monobasic_acid_component(left)?,
            parse_dibasic_acid_component(middle)?,
            parse_monobasic_acid_component(right)?,
            junction,
        )),
        _ => None,
    }
}

fn linear_dianhydride_graph(
    left: usize,
    middle: usize,
    right: usize,
    junction: Junction,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let bridge = match junction {
        Junction::Oxygen => "O",
        Junction::Sulfur => "S",
    };
    // P-65.7.6.0/P-65.7.6.1: the class count is obtained from the two
    // independently present acyl-chalcogen-acyl junctions.  The middle residue
    // retains both carbonyl carbons of the selected dibasic acid.
    let smiles = format!(
        "{}(=O){bridge}C(=O){}C(=O){bridge}C(=O){}",
        "C".repeat(left),
        "C".repeat(middle - 2),
        "C".repeat(right - 1),
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_linear_result(name: &str, junction: Junction) -> NamingResult {
    let (section, rule_id, summary) = match junction {
        Junction::Oxygen => (
            "P-65.7.6.0/P-65.7.6.1",
            "en.iupac2013.p65.7.6.sequential-dianhydride.generated",
            "counted two oxygen anhydride junctions, oriented the linear acid-component sequence from the alphabetically earlier terminal acid, preserved structural order, and retained the preferred di prefix",
        ),
        Junction::Sulfur => (
            "P-65.7.6.0/P-65.7.6.1/P-65.7.6.4.1",
            "en.iupac2013.p65.7.6.identical-chalcogen.generated",
            "counted two identical sulfur anhydride junctions, oriented the acid-component sequence from the alphabetically earlier terminal acid, and selected the multiplicative class bis(thioanhydride)",
        ),
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: rule_id.into(),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::AcidSenior => (
            "P-65.7.6.1/P-41",
            "acid-senior",
            "kept the senior borinic acid parent and expressed both anhydride links as acetyloxy substituents",
        ),
        Method::SequentialDianhydride => (
            "P-65.7.6.1",
            "sequential-dianhydride",
            "read acid groups in structural order from the alphabetically lower terminal acid and retained the di multiplicative prefix required for a preferred name",
        ),
        Method::LinearSubstitutive => (
            "P-65.7.6.2",
            "linear-substitutive",
            "selected the preferred dicarboxylic acid and named the adjoining acid residue substitutively; this method supplies the preferred name",
        ),
        Method::LinearSequential => (
            "P-65.7.6.2",
            "linear-sequential",
            "read every acid group in structural order from the alphabetically lower end and applied the appropriate polyanhydride class term as a general alternative",
        ),
        Method::PolybasicResidue => (
            "P-65.7.6.3",
            "polybasic-residue",
            "ordered monobasic acid residues alphabetically before the located polybasic acid residue and selected the numerical anhydride class",
        ),
        Method::IdenticalChalcogen => (
            "P-65.7.6.4.1",
            "identical-chalcogen",
            "used a multiplicative bis(thioanhydride) class because all anhydride junction chalcogens are sulfur",
        ),
        Method::MixedChalcogen => (
            "P-65.7.6.4.2",
            "mixed-chalcogen",
            "selected the senior junction chalcogen by O > S > Se > Te and named lower-priority junctions substitutively",
        ),
        Method::CarbonylReplacement => (
            "P-65.7.6.4.3/P-65.3",
            "carbonyl-replacement",
            "distinguished carbonyl oxygen replacement from junction replacement and used thiocarboxylic-acid or thioacyl component terminology",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.6.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.6 di- and polyanhydrides".into(),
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
    fn every_reviewed_name_has_a_valid_round_trip_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_7_6(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
    }

    #[test]
    fn linear_dianhydrides_are_generated_beyond_the_source_examples() {
        for name in [
            "acetic pentanedioic hexanoic dianhydride",
            "dipropanoic hexanedioic dianhydride",
            "butanoic heptanedioic pentanoic bis(thioanhydride)",
            "dihexanoic octanedioic bis(thioanhydride)",
        ] {
            let parsed = parse_p65_7_6(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_6_preferred(&parsed.graph).unwrap().name, name);
        }
    }

    #[test]
    fn terminal_acid_orientation_is_canonicalized() {
        let error = parse_p65_7_6(
            "hexanoic pentanedioic acetic dianhydride",
            NameKind::Preferred,
        )
        .unwrap_err();
        assert!(matches!(error, NamingFailure::InvalidInput { .. }));
    }
}
