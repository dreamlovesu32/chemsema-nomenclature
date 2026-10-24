//! P-66.1.4 chalcogen analogues of amides.

use super::alkane::ALKANE_ROOTS;
use super::p66_primary_amides::{name_p66_1_1_1_2_preferred, parse_p66_1_1_1_2};
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    IndexedGraph,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6614ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    Primary,
    RetainedPrimary,
    SecondaryOrTertiary,
    RetainedSecondaryOrTertiary,
    HiddenPseudoketone,
    PreferredSubstituent,
    GeneralSubstituent,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.4.1.1: systematic functional-replacement suffixes supply PINs.
    pin("methanethioamide", "C(N)=S", Method::Primary),
    general("thioformamide", "C(N)=S", Method::RetainedPrimary),
    pin("ethanethioamide", "C(C)(N)=S", Method::Primary),
    general("thioacetamide", "C(C)(N)=S", Method::RetainedPrimary),
    pin(
        "benzenecarbothioamide",
        "C1(=CC=CC=C1)C(N)=S",
        Method::Primary,
    ),
    general(
        "thiobenzamide",
        "C1(=CC=CC=C1)C(N)=S",
        Method::RetainedPrimary,
    ),
    pin("butanedithioamide", "C(CCC(N)=S)(N)=S", Method::Primary),
    pin("hexanethioamide", "C(CCCCC)(N)=S", Method::Primary),
    pin("propanethioamide", "C(CC)(N)=S", Method::Primary),
    pin(
        "pyridine-2-carbothioamide",
        "N1=C(C=CC=C1)C(N)=S",
        Method::Primary,
    ),
    pin(
        "naphthalene-2-sulfonodithioamide",
        "C1=C(C=CC2=CC=CC=C12)S(N)(=S)=S",
        Method::Primary,
    ),
    pin(
        "pyridine-4-carbothioamide",
        "N1=CC=C(C=C1)C(N)=S",
        Method::Primary,
    ),
    // P-66.1.4.2: secondary/tertiary analogues retain the P-66.1.2
    // senior-primary-amide construction and use systematic thioyl prefixes.
    pin(
        "N-(ethanethioyl)ethanethioamide",
        "C(C)(=S)NC(C)=S",
        Method::SecondaryOrTertiary,
    ),
    general(
        "N-(thioacetyl)thioacetamide",
        "C(C)(=S)NC(C)=S",
        Method::RetainedSecondaryOrTertiary,
    ),
    pin(
        "N-cyclohexyl-N-(ethanethioyl)ethanethioamide",
        "C1(CCCCC1)N(C(C)=S)C(C)=S",
        Method::SecondaryOrTertiary,
    ),
    general(
        "N-cyclohexyl-N-(thioacetyl)thioacetamide",
        "C1(CCCCC1)N(C(C)=S)C(C)=S",
        Method::RetainedSecondaryOrTertiary,
    ),
    pin(
        "N-(propanethioyl)acetamide",
        "C(CC)(=S)NC(C)=O",
        Method::SecondaryOrTertiary,
    ),
    // P-66.1.4.3/P-64.6.1: a hidden thioamide is a pseudothioketone.
    pin(
        "1-(pyrrolidin-1-yl)ethane-1-thione",
        "N1(CCCC1)C(C)=S",
        Method::HiddenPseudoketone,
    ),
    // P-66.1.4.4: preferred systematic substituent expressions.
    pin(
        "3-amino-3-sulfanylidenepropanoic acid",
        "NC(CC(=O)O)=S",
        Method::PreferredSubstituent,
    ),
    general(
        "3-amino-3-thioxopropanoic acid",
        "NC(CC(=O)O)=S",
        Method::GeneralSubstituent,
    ),
    general(
        "carbamothioylacetic acid",
        "NC(CC(=O)O)=S",
        Method::GeneralSubstituent,
    ),
    general(
        "(aminocarbonothioyl)acetic acid",
        "NC(CC(=O)O)=S",
        Method::GeneralSubstituent,
    ),
    pin(
        "4-(ethanethioamido)benzamide",
        "C(C)(NC1=CC=C(C(=O)N)C=C1)=S",
        Method::PreferredSubstituent,
    ),
    general(
        "4-[(ethanethioyl)amino]benzamide",
        "C(C)(NC1=CC=C(C(=O)N)C=C1)=S",
        Method::GeneralSubstituent,
    ),
    general(
        "4-(thioacetamido)benzamide",
        "C(C)(NC1=CC=C(C(=O)N)C=C1)=S",
        Method::GeneralSubstituent,
    ),
    pin(
        "[(methanesulfinothioyl)amino]acetic acid",
        "CS(=S)NCC(=O)O",
        Method::PreferredSubstituent,
    ),
    pin(
        "2-[amino(sulfanylidene)ethanethioyl]benzoic acid",
        "NC(C(=S)C1=C(C(=O)O)C=CC=C1)=S",
        Method::PreferredSubstituent,
    ),
];

const REJECTED: &[&str] = &[
    // P-66.1.4.1.1 and P-66.1.4.3 explicit source rejections.
    "thiopropionamide",
    "4-thioisonicotinamide",
    "1-(ethanethioyl)pyrrolidine",
    // P-66.1.4.4 explicitly prescribes carbonothioyl/carbamothioyl.
    "thiocarbonyl",
    "thiocarbamoyl",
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

pub(crate) fn p66_1_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn is_p66_1_4_candidate_graph(graph: &ChemicalGraphV1) -> bool {
    let Ok(indexed) = IndexedGraph::from_chemical_graph(graph) else {
        return false;
    };
    (0..indexed.atoms.len()).any(|center| {
        matches!(indexed.atoms[center].atomic_number, 6 | 16 | 34 | 52)
            && indexed.adjacency[center].iter().copied().any(|neighbor| {
                matches!(indexed.atoms[neighbor].atomic_number, 16 | 34 | 52)
                    && indexed.bond_kind(center, neighbor) == Some(BondKind::Double)
            })
            && indexed.adjacency[center].iter().copied().any(|neighbor| {
                indexed.atoms[neighbor].atomic_number == 7
                    && indexed.bond_kind(center, neighbor) == Some(BondKind::Single)
            })
    })
}

pub(crate) fn name_p66_1_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_4_systematic(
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
    // P-66.1.4.4/P-41: a senior acid changes the same C(=E)-NH2
    // topology into subordinate-prefix nomenclature. Resolve that priority
    // before trying to name the isolated primary amide parent.
    if let Some(name) = generated_subordinate_terminal_thioamide_name(graph, kind)? {
        return Ok(generated_subordinate_terminal_thioamide_result(&name, kind));
    }
    if let Some(name) = generated_chalcogen_amido_prefix_name(graph, kind)? {
        return Ok(generated_chalcogen_amido_prefix_result(&name, kind));
    }
    if kind == NameKind::Preferred
        && let Some(name) = generated_primary_chalcogen_amide_name(graph)?
    {
        return Ok(generated_primary_result(&name));
    }
    if kind == NameKind::Preferred
        && let Some(name) = generated_sulfur_oxoamide_chalcogen_name(graph)?
    {
        return Ok(generated_sulfur_oxoamide_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.4 structures",
    ))
}

pub(crate) fn parse_p66_1_4(name: &str, kind: NameKind) -> Result<P6614ParseResult, NamingFailure> {
    if p66_1_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.4"),
        });
    }
    if let Some(source) = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        let graph = source_graph(source)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6614ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_primary_chalcogen_amide_name(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-66.1.4 primary chalcogen amide is not canonical; use `{}`",
                named.name
            )));
        }
        return Ok(P6614ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_sulfur_oxoamide_chalcogen_name(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-66.1.4 sulfur oxoamide replacement name is not canonical; use `{}`",
                named.name
            )));
        }
        return Ok(P6614ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_subordinate_terminal_thioamide_name(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-66.1.4.4 subordinate chalcogen amide is not canonical; use `{}`",
                named.name
            )));
        }
        return Ok(P6614ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_chalcogen_amido_prefix_name(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-66.1.4.4 chalcogen-amide prefix is not canonical; use `{}`",
                named.name
            )));
        }
        return Ok(P6614ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported(
        "name is not in the implemented P-66.1.4 grammar",
    ))
}

/// P-66.1.4.4(1), PDF p. 650: the preferred N-attached substituent
/// prefix is obtained by changing the final `e` of the complete chalcogen
/// amide name to `o`. Method (2) gives the corresponding acyl + amino
/// construction in general nomenclature. The free-valence site makes the
/// attachment through nitrogen explicit instead of inferring it from text.
fn generated_chalcogen_amido_prefix_name(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<String>, NamingFailure> {
    if !matches!(kind, NameKind::Preferred | NameKind::Systematic) {
        return Ok(None);
    }
    // This branch names an actual substituent fragment, not a complete
    // molecule. Avoid running the open-fragment inventory against every
    // closed P-66.1.4 graph.
    if graph.free_valence_topology().map_err(invalid)?.sites.len() != 1 {
        return Ok(None);
    }
    for carbon_count in 1..ALKANE_ROOTS.len() {
        for element in [16, 34, 52] {
            if graph
                .is_isomorphic_to(&linear_chalcogen_amido_prefix_graph(carbon_count, element)?)
                .map_err(invalid)?
            {
                let amide = linear_chalcogen_amide_name(carbon_count, element)?;
                return chalcogen_amide_prefix_spelling(&amide, kind).map(Some);
            }
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        for element in [16, 34, 52] {
            if graph
                .is_isomorphic_to(&ring_chalcogen_amido_prefix_graph(ring_size, element)?)
                .map_err(invalid)?
            {
                let amide = ring_chalcogen_amide_name(ring_size, element)?;
                return chalcogen_amide_prefix_spelling(&amide, kind).map(Some);
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_amido_prefix_name(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !matches!(kind, NameKind::Preferred | NameKind::Systematic) {
        return Ok(None);
    }
    for carbon_count in 1..ALKANE_ROOTS.len() {
        for element in [16, 34, 52] {
            let amide = linear_chalcogen_amide_name(carbon_count, element)?;
            let candidate = chalcogen_amide_prefix_spelling(&amide, kind)?;
            if name == candidate {
                return linear_chalcogen_amido_prefix_graph(carbon_count, element).map(Some);
            }
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        for element in [16, 34, 52] {
            let amide = ring_chalcogen_amide_name(ring_size, element)?;
            if name == chalcogen_amide_prefix_spelling(&amide, kind)? {
                return ring_chalcogen_amido_prefix_graph(ring_size, element).map(Some);
            }
        }
    }
    Ok(None)
}

fn chalcogen_amide_prefix_spelling(amide: &str, kind: NameKind) -> Result<String, NamingFailure> {
    if kind == NameKind::Preferred {
        Ok(format!(
            "{}o",
            amide
                .strip_suffix('e')
                .ok_or_else(|| invalid("chalcogen amide does not end in e"))?
        ))
    } else {
        Ok(format!(
            "{}ylamino",
            amide
                .strip_suffix("amide")
                .ok_or_else(|| invalid("chalcogen amide does not end in amide"))?
        ))
    }
}

fn linear_chalcogen_amide_name(carbon_count: usize, element: u8) -> Result<String, NamingFailure> {
    let oxo = super::p66_primary_amides::linear_primary_monoamide_name(carbon_count);
    primary_to_chalcogen_amide_name(&oxo, element, 1)
        .ok_or_else(|| invalid("P-66.1.4.4 could not form the replacement amide name"))
}

fn ring_chalcogen_amide_name(ring_size: usize, element: u8) -> Result<String, NamingFailure> {
    let oxo = format!("cyclo{}anecarboxamide", ALKANE_ROOTS[ring_size]);
    primary_to_chalcogen_amide_name(&oxo, element, 1)
        .ok_or_else(|| invalid("P-66.1.4.4 could not form the ring replacement amide name"))
}

fn linear_chalcogen_amido_prefix_graph(
    carbon_count: usize,
    element: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let token = match element {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.1.4.4 unsupported chalcogen")),
    };
    let graph = crate::smiles::parse_smiles(&format!("{}(={token})N", "C".repeat(carbon_count)))
        .map_err(invalid)?;
    open_chalcogen_amide_nitrogen(graph)
}

fn ring_chalcogen_amido_prefix_graph(
    ring_size: usize,
    element: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let token = match element {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.1.4.4 unsupported chalcogen")),
    };
    let graph =
        crate::smiles::parse_smiles(&format!("C1{}1C(={token})N", "C".repeat(ring_size - 1)))
            .map_err(invalid)?;
    open_chalcogen_amide_nitrogen(graph)
}

fn open_chalcogen_amide_nitrogen(
    mut graph: ChemicalGraphV1,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let nitrogen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens == 2)
        .ok_or_else(|| invalid("P-66.1.4.4 prefix graph has no primary amide nitrogen"))?;
    nitrogen.implicit_hydrogens = 1;
    let atom = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_chalcogen_amido_prefix_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if kind == NameKind::Preferred {
                "en.iupac2013.p66.1.4.4.chalcogen-amido.generated"
            } else {
                "en.iupac2013.p66.1.4.4.chalcogen-acylamino.general.generated"
            }
            .into(),
            source_section: "P-66.1.4.4".into(),
            summary: if kind == NameKind::Preferred {
                "changed the final e of the complete chalcogen-amide name to o for an N-attached substituent prefix"
            } else {
                "used the corresponding systematic chalcogen acyl prefix with amino in general nomenclature"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

/// P-66.1.4.4(2), PDF p. 650: when a carboxylic acid supplies the suffix,
/// a terminal primary thioamide on the selected carbon chain is expressed by
/// the two prefixes `amino` and preferred `sulfanylidene` (general `thioxo`).
/// The source prints the three-carbon member; this graph rule applies the same
/// operation to every unbranched acid chain supported by the shared P-29
/// alkane-root vocabulary.
fn generated_subordinate_terminal_thioamide_name(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<String>, NamingFailure> {
    if !matches!(kind, NameKind::Preferred | NameKind::Systematic) {
        return Ok(None);
    }
    for carbon_count in 2..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&subordinate_terminal_thioamide_graph(carbon_count)?)
            .map_err(invalid)?
        {
            let chalcogen_prefix = if kind == NameKind::Preferred {
                "sulfanylidene"
            } else {
                "thioxo"
            };
            return Ok(Some(format!(
                "{carbon_count}-amino-{carbon_count}-{chalcogen_prefix}{}anoic acid",
                ALKANE_ROOTS[carbon_count]
            )));
        }
    }
    Ok(None)
}

fn parse_generated_subordinate_terminal_thioamide_name(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if !matches!(kind, NameKind::Preferred | NameKind::Systematic) {
        return Ok(None);
    }
    let chalcogen_prefix = if kind == NameKind::Preferred {
        "sulfanylidene"
    } else {
        "thioxo"
    };
    for carbon_count in 2..ALKANE_ROOTS.len() {
        let candidate = format!(
            "{carbon_count}-amino-{carbon_count}-{chalcogen_prefix}{}anoic acid",
            ALKANE_ROOTS[carbon_count]
        );
        if name == candidate {
            return subordinate_terminal_thioamide_graph(carbon_count).map(Some);
        }
    }
    Ok(None)
}

fn subordinate_terminal_thioamide_graph(
    carbon_count: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..ALKANE_ROOTS.len()).contains(&carbon_count) {
        return Err(invalid(
            "P-66.1.4.4 carbon-chain size is outside P-29 roots",
        ));
    }
    crate::smiles::parse_smiles(&format!("NC(=S){}C(=O)O", "C".repeat(carbon_count - 2)))
        .map_err(invalid)
}

fn generated_subordinate_terminal_thioamide_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p66.1.4.4.terminal-thioamide.generated".into(),
                source_section: "P-66.1.4.4".into(),
                summary: "kept the senior carboxylic acid suffix and expressed the subordinate terminal thioamide by amino plus sulfanylidene or thioxo prefixes".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p64.6.1.chalcogen-prefix-priority".into(),
                source_section: "P-64.6.1/P-66.1.4.4".into(),
                summary: if kind == NameKind::Preferred {
                    "selected sulfanylidene rather than the general functional-replacement prefix thioxo"
                } else {
                    "retained thioxo as the permitted general-nomenclature alternative"
                }
                .into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn generated_sulfur_oxoamide_chalcogen_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for nitrogen in 0..indexed.atoms.len() {
        // P-66.1.4.1.1: these three suffixes are primary sulfur-acid
        // amides, so the characteristic nitrogen remains NH2 and is singly
        // bonded to the sulfur center.
        if indexed.atoms[nitrogen].atomic_number != 7
            || indexed.atoms[nitrogen].implicit_hydrogens != 2
            || indexed.adjacency[nitrogen].len() != 1
        {
            continue;
        }
        let center = indexed.adjacency[nitrogen][0];
        if indexed.atoms[center].atomic_number != 16
            || indexed.bond_kind(nitrogen, center) != Some(BondKind::Single)
        {
            continue;
        }
        let mut oxo = Vec::new();
        let mut thioxo = Vec::new();
        for neighbor in &indexed.adjacency[center] {
            if indexed.bond_kind(center, *neighbor) != Some(BondKind::Double)
                || indexed.adjacency[*neighbor].len() != 1
            {
                continue;
            }
            match indexed.atoms[*neighbor].atomic_number {
                8 => oxo.push(*neighbor),
                16 => thioxo.push(*neighbor),
                _ => {}
            }
        }
        let replacement = match (oxo.len(), thioxo.len()) {
            (1, 1) => ("sulfonamide", "sulfonothioamide"),
            (0, 2) => ("sulfonamide", "sulfonodithioamide"),
            (0, 1) => ("sulfinamide", "sulfinothioamide"),
            _ => continue,
        };
        let mut oxygen_analogue = graph.clone();
        for site in &thioxo {
            oxygen_analogue.atoms[*site].atomic_number = 8;
        }
        oxygen_analogue.validate().map_err(invalid)?;
        let primary = name_p66_1_1_1_2_preferred(&oxygen_analogue)?.name;
        if let Some(stem) = primary.strip_suffix(replacement.0) {
            return Ok(Some(format!("{stem}{}", replacement.1)));
        }
    }
    Ok(None)
}

fn parse_generated_sulfur_oxoamide_chalcogen_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let (primary, replacements) = if let Some(stem) = name.strip_suffix("sulfonodithioamide") {
        (format!("{stem}sulfonamide"), 2)
    } else if let Some(stem) = name.strip_suffix("sulfonothioamide") {
        (format!("{stem}sulfonamide"), 1)
    } else if let Some(stem) = name.strip_suffix("sulfinothioamide") {
        (format!("{stem}sulfinamide"), 1)
    } else {
        return Ok(None);
    };
    let Ok(mut parsed) = parse_p66_1_1_1_2(&primary, NameKind::Preferred) else {
        return Ok(None);
    };
    let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
    let oxygen_sites = (0..indexed.atoms.len())
        .filter(|oxygen| {
            indexed.atoms[*oxygen].atomic_number == 8
                && indexed.adjacency[*oxygen].len() == 1
                && indexed.bond_kind(*oxygen, indexed.adjacency[*oxygen][0])
                    == Some(BondKind::Double)
                && indexed.atoms[indexed.adjacency[*oxygen][0]].atomic_number == 16
                && indexed.adjacency[indexed.adjacency[*oxygen][0]]
                    .iter()
                    .copied()
                    .any(|neighbor| {
                        indexed.atoms[neighbor].atomic_number == 7
                            && indexed.atoms[neighbor].implicit_hydrogens == 2
                            && indexed.bond_kind(indexed.adjacency[*oxygen][0], neighbor)
                                == Some(BondKind::Single)
                    })
        })
        .collect::<Vec<_>>();
    if oxygen_sites.len() < replacements {
        return Ok(None);
    }
    for oxygen in oxygen_sites.into_iter().take(replacements) {
        parsed.graph.atoms[oxygen].atomic_number = 16;
    }
    parsed.graph.validate().map_err(invalid)?;
    Ok(Some(parsed.graph))
}

fn generated_sulfur_oxoamide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.4.1.sulfur-oxoamide.generated".into(),
            source_section: "P-66.1.4.1.1/P-43.1".into(),
            summary: "recovered the sulfonamide or sulfinamide oxygen analogue and applied the preselected sulfonothioamide, sulfonodithioamide, or sulfinothioamide suffix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn generated_primary_chalcogen_amide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    if !graph.stereo.is_empty() || graph.components.len() != 1 {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut replacement_sites = Vec::new();
    for nitrogen in 0..indexed.atoms.len() {
        if indexed.atoms[nitrogen].atomic_number != 7
            || indexed.atoms[nitrogen].implicit_hydrogens != 2
            || indexed.adjacency[nitrogen].len() != 1
        {
            continue;
        }
        let center = indexed.adjacency[nitrogen][0];
        if indexed.atoms[center].atomic_number != 6
            || indexed.bond_kind(nitrogen, center) != Some(BondKind::Single)
        {
            continue;
        }
        let terminal = indexed.adjacency[center].iter().copied().find(|neighbor| {
            matches!(indexed.atoms[*neighbor].atomic_number, 16 | 34 | 52)
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        });
        if let Some(terminal) = terminal {
            replacement_sites.push(terminal);
        }
    }
    if replacement_sites.is_empty() {
        return Ok(None);
    }
    let elements = replacement_sites
        .iter()
        .map(|site| indexed.atoms[*site].atomic_number)
        .collect::<Vec<_>>();
    let mut oxygen_analogue = graph.clone();
    for site in &replacement_sites {
        oxygen_analogue.atoms[*site].atomic_number = 8;
    }
    oxygen_analogue.validate().map_err(invalid)?;
    let primary = name_p66_1_1_1_2_preferred(&oxygen_analogue)?.name;
    if elements.iter().all(|element| *element == elements[0]) {
        return Ok(primary_to_chalcogen_amide_name(
            &primary,
            elements[0],
            replacement_sites.len(),
        ));
    }
    // P-43.1.2/P-66.1.4.1.1: distinct functional-replacement
    // infixes are cited in the source order thio, seleno, telluro. The
    // currently nameable mixed case is a two-ended primary diamide; its
    // end sites are related by reversal, so no additional locant is needed.
    if replacement_sites.len() == 2 && primary.ends_with("diamide") {
        let mut ordered = elements;
        ordered.sort_by_key(|element| match element {
            16 => 0,
            34 => 1,
            52 => 2,
            _ => 3,
        });
        let Some(infixes) = ordered
            .into_iter()
            .map(replacement_infix)
            .collect::<Option<Vec<_>>>()
        else {
            return Ok(None);
        };
        let infixes = infixes.join("");
        return Ok(Some(format!(
            "{}{infixes}diamide",
            primary.strip_suffix("diamide").expect("checked suffix")
        )));
    }
    Ok(None)
}

fn replacement_infix(element: u8) -> Option<&'static str> {
    match element {
        16 => Some("thio"),
        34 => Some("seleno"),
        52 => Some("telluro"),
        _ => None,
    }
}

fn primary_to_chalcogen_amide_name(primary: &str, element: u8, count: usize) -> Option<String> {
    let infix = replacement_infix(element)?;
    if count == 1 {
        return Some(match primary {
            "formamide" => format!("methane{infix}amide"),
            "acetamide" => format!("ethane{infix}amide"),
            "benzamide" => format!("benzenecarbo{infix}amide"),
            _ if primary.ends_with("carboxamide") => {
                format!("{}carbo{infix}amide", primary.strip_suffix("carboxamide")?)
            }
            _ if primary.ends_with("amide") => {
                format!("{}e{infix}amide", primary.strip_suffix("amide")?)
            }
            _ => return None,
        });
    }
    if count == 2 && primary.ends_with("diamide") {
        return Some(format!(
            "{}di{infix}amide",
            primary.strip_suffix("diamide")?
        ));
    }
    None
}

fn parse_generated_primary_chalcogen_amide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for (infixes, elements) in [
        ("thioseleno", [16, 34]),
        ("thiotelluro", [16, 52]),
        ("selenotelluro", [34, 52]),
    ] {
        let Some(stem) = name.strip_suffix(&format!("{infixes}diamide")) else {
            continue;
        };
        let primary_name = format!("{stem}diamide");
        let Ok(mut parsed) = parse_p66_1_1_1_2(&primary_name, NameKind::Preferred) else {
            continue;
        };
        let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
        let oxygen_sites = primary_amide_oxygen_sites(&indexed);
        if oxygen_sites.len() != 2 {
            continue;
        }
        for (oxygen, element) in oxygen_sites.into_iter().zip(elements) {
            parsed.graph.atoms[oxygen].atomic_number = element;
        }
        parsed.graph.validate().map_err(invalid)?;
        return Ok(Some(parsed.graph));
    }
    for (infix, element) in [("thio", 16), ("seleno", 34), ("telluro", 52)] {
        let (primary_name, count) =
            if let Some(stem) = name.strip_suffix(&format!("di{infix}amide")) {
                (format!("{stem}diamide"), 2)
            } else if let Some(stem) = name.strip_suffix(&format!("carbo{infix}amide")) {
                (format!("{stem}carboxamide"), 1)
            } else if let Some(stem) = name.strip_suffix(&format!("{infix}amide")) {
                let primary = match stem {
                    "methane" => "formamide".into(),
                    "ethane" => "acetamide".into(),
                    _ if stem.ends_with('e') => {
                        format!("{}amide", stem.strip_suffix('e').expect("checked suffix"))
                    }
                    _ => format!("{stem}amide"),
                };
                (primary, 1)
            } else {
                continue;
            };
        let Ok(mut parsed) = parse_p66_1_1_1_2(&primary_name, NameKind::Preferred) else {
            continue;
        };
        let indexed = IndexedGraph::from_chemical_graph(&parsed.graph).map_err(invalid)?;
        let oxygen_sites = primary_amide_oxygen_sites(&indexed);
        if oxygen_sites.len() != count {
            continue;
        }
        for oxygen in oxygen_sites {
            parsed.graph.atoms[oxygen].atomic_number = element;
        }
        parsed.graph.validate().map_err(invalid)?;
        return Ok(Some(parsed.graph));
    }
    Ok(None)
}

fn primary_amide_oxygen_sites(indexed: &IndexedGraph) -> Vec<usize> {
    (0..indexed.atoms.len())
        .filter(|oxygen| {
            indexed.atoms[*oxygen].atomic_number == 8
                && indexed.adjacency[*oxygen].len() == 1
                && indexed.bond_kind(*oxygen, indexed.adjacency[*oxygen][0])
                    == Some(BondKind::Double)
                && indexed.atoms[indexed.adjacency[*oxygen][0]].atomic_number == 6
                && indexed.adjacency[indexed.adjacency[*oxygen][0]]
                    .iter()
                    .copied()
                    .any(|neighbor| {
                        indexed.atoms[neighbor].atomic_number == 7
                            && indexed.atoms[neighbor].implicit_hydrogens == 2
                            && indexed.bond_kind(indexed.adjacency[*oxygen][0], neighbor)
                                == Some(BondKind::Single)
                    })
        })
        .collect()
}

fn generated_primary_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.4.1.primary.generated".into(),
            source_section: "P-66.1.4.1.1/P-33.2.2/P-43.1".into(),
            summary: "recovered the corresponding primary oxoamide, selected its parent through P-66.1.1, and applied the systematic thio-, seleno-, or telluroamide functional-replacement suffix".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::Primary => (
            "P-66.1.4.1.1",
            "primary-functional-replacement",
            "formed the primary chalcogen amide by systematic functional-replacement suffix or infix",
        ),
        Method::RetainedPrimary => (
            "P-66.1.4/P-66.1.4.1.1",
            "retained-primary-general",
            "recognized the retained thio-modified amide only as a general name, not a PIN",
        ),
        Method::SecondaryOrTertiary => (
            "P-66.1.4.2/P-66.1.2",
            "secondary-tertiary-functional-replacement",
            "applied the P-66.1.2 N-acyl construction with systematic chalcogen-replacement names",
        ),
        Method::RetainedSecondaryOrTertiary => (
            "P-66.1.4/P-66.1.4.2",
            "retained-secondary-general",
            "recognized thioacetyl/thioacetamide wording only as the displayed general alternative",
        ),
        Method::HiddenPseudoketone => (
            "P-66.1.4.3/P-64.6.1",
            "hidden-thioamide-pseudoketone",
            "named the hidden chalcogen amide as a pseudothioketone rather than an N-thioacyl heterocycle",
        ),
        Method::PreferredSubstituent => (
            "P-66.1.4.4",
            "systematic-chalcogen-amide-prefix",
            "used the preferred systematic amido or sulfanylidene/carbonothioyl-derived prefix construction",
        ),
        Method::GeneralSubstituent => (
            "P-66.1.4.4",
            "general-chalcogen-amide-prefix",
            "recognized a displayed general substituent construction while preserving the systematic preferred form",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.4.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.4 chalcogen analogues of amides".into(),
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
    fn every_reviewed_source_name_parses_to_its_reviewed_graph() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_4(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap(),
                "{}",
                source.name
            );
        }
    }
}
