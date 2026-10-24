//! P-66.1.6.2-.3 cyanic-acid and di/polycarbonic-acid amides.

use crate::graph::{BondKind, ChemicalGraphV1, IndexedGraph};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P661623ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    CyanamideRetainedPin,
    CarbononitridicGeneral,
    CyanamideSubstitution,
    PolycarbonicDiamide,
    PolycarbonicSubstitution,
    PolycarbonicChalcogen,
    PolycarbonicRetainedGeneral,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.6.2: retained cyanamide is a PIN; substitution is confined to
    // the amino nitrogen. Carbononitridic amide is the systematic alternative.
    pin("cyanamide", "NC#N", Method::CyanamideRetainedPin),
    general(
        "carbononitridic amide",
        "NC#N",
        Method::CarbononitridicGeneral,
    ),
    pin(
        "(propan-2-yl)cyanamide",
        "CC(C)NC#N",
        Method::CyanamideSubstitution,
    ),
    general(
        "(propan-2-yl)carbononitridic amide",
        "CC(C)NC#N",
        Method::CarbononitridicGeneral,
    ),
    pin(
        "diethylcyanamide",
        "C(C)N(C#N)CC",
        Method::CyanamideSubstitution,
    ),
    general(
        "diethylcarbononitridic amide",
        "C(C)N(C#N)CC",
        Method::CarbononitridicGeneral,
    ),
    // P-66.1.6.3: add the functional-class name "amide" to the corresponding
    // di/polycarbonic acid; "diamide" records the two terminal NH2 groups.
    pin(
        "dicarbonic diamide",
        "C(=O)(N)OC(=O)N",
        Method::PolycarbonicDiamide,
    ),
    pin(
        "tricarbonic diamide",
        "C(=O)(N)OC(=O)OC(=O)N",
        Method::PolycarbonicDiamide,
    ),
    pin(
        "N1-(propan-2-yl)dicarbonic diamide",
        "CC(C)NC(=O)OC(=O)N",
        Method::PolycarbonicSubstitution,
    ),
    general(
        "N-isopropyldicarbonic diamide",
        "CC(C)NC(=O)OC(=O)N",
        Method::PolycarbonicRetainedGeneral,
    ),
    pin(
        "N1-methyl-2-thiotricarbonic diamide",
        "CNC(=O)SC(=O)OC(=O)N",
        Method::PolycarbonicChalcogen,
    ),
    pin(
        "1,2,3-trithiodicarbonic diamide",
        "C(=S)(N)SC(=S)N",
        Method::PolycarbonicChalcogen,
    ),
    pin(
        "2-dithioperoxy-1,3-dithiodicarbonic diamide",
        "NC(=S)SSC(=S)N",
        Method::PolycarbonicChalcogen,
    ),
];

const REJECTED: &[&str] = &["thiuram monosulfide", "thiuram disulfide"];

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

pub(crate) fn p66_1_6_2_3_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_6_2_3_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_6_2_3_systematic(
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
    if let Some(substituents) = cyanamide_substituents(graph)? {
        let prefix = render_cyanamide_substituents(&substituents)?;
        let parent = match kind {
            NameKind::Preferred => "cyanamide",
            NameKind::Systematic => "carbononitridic amide",
            _ => return Err(unsupported("P-66 cyanamide name category")),
        };
        return Ok(generated_cyanamide_result(
            &format!("{prefix}{parent}"),
            kind,
        ));
    }
    if kind == NameKind::Preferred
        && let Some(carbonyl_count) = unsubstituted_polycarbonic_diamide_length(graph)?
    {
        let name = polycarbonic_diamide_name(carbonyl_count)?;
        return Ok(generated_polycarbonic_diamide_result(&name));
    }
    if kind == NameKind::Preferred
        && let Some((count, substituents)) = substituted_polycarbonic_diamide(graph)?
    {
        let prefix = render_polycarbonic_n_substituents(count, &substituents)?;
        let parent = polycarbonic_diamide_name(count)?;
        return Ok(generated_polycarbonic_substitution_result(&format!(
            "{prefix}{parent}"
        )));
    }
    if kind == NameKind::Preferred
        && let Some(elements) = replaced_polycarbonic_diamide_elements(graph)?
    {
        let name = replaced_polycarbonic_diamide_name(&elements)?;
        return Ok(generated_replaced_polycarbonic_result(&name));
    }
    if kind == NameKind::Preferred
        && let Some((terminals, bridge)) = dicarbonic_peroxy_elements(graph)?
    {
        let name = dicarbonic_peroxy_name(terminals, bridge)?;
        return Ok(generated_peroxy_polycarbonic_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.6.2-.3 structures",
    ))
}

pub(crate) fn parse_p66_1_6_2_3(
    name: &str,
    kind: NameKind,
) -> Result<P661623ParseResult, NamingFailure> {
    if p66_1_6_2_3_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.6.3"),
        });
    }
    // Preserve directly reviewed mixed locant examples before the open
    // grammars. A source name can deliberately combine terminal-N
    // substitution with bridge/terminal functional replacement; neither
    // one-dimensional parser should consume it partially and prevent the
    // exact reviewed route from being reached.
    if let Some(source) = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        let graph = source_graph(source)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P661623ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_cyanamide(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.2 cyanamide name; canonical form is {}",
                named.name
            )));
        }
        return Ok(P661623ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred {
        for count in 2..=20 {
            if polycarbonic_diamide_name(count)? == name {
                let graph = polycarbonic_diamide_graph(count)?;
                let named = name_with_kind(&graph, kind)?;
                return Ok(P661623ParseResult {
                    graph,
                    canonical_name: named.name,
                    decisions: named.decisions,
                    kind,
                });
            }
        }
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_polycarbonic_substitution(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.3 substituted polycarbonic diamide; canonical form is {}",
                named.name
            )));
        }
        return Ok(P661623ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_replaced_polycarbonic(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        return Ok(P661623ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_dicarbonic_peroxy(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        return Ok(P661623ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported(
        "name is not in the implemented P-66.1.6.2-.3 grammar",
    ))
}

fn cyanamide_substituents(graph: &ChemicalGraphV1) -> Result<Option<Vec<String>>, NamingFailure> {
    // P-66.1.6.2: substitution is allowed only on the amino nitrogen of
    // N≡C-NH2.  The nitrile nitrogen is therefore part of the immutable core;
    // every carbon branch detached from the amino N is named through P-29.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let centers = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].len() == 2
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        indexed.atoms[**neighbor].atomic_number == 7
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Triple)
                    })
                    .count()
                    == 1
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        indexed.atoms[**neighbor].atomic_number == 7
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Single)
                    })
                    .count()
                    == 1
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(None);
    }
    let center = centers[0];
    let amino = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| indexed.bond_kind(center, *neighbor) == Some(BondKind::Single))
        .unwrap();
    let mut substituents = Vec::new();
    for attachment in indexed.adjacency[amino]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != center)
    {
        let branch = super::p66_urea_isourea::branch_without_atom(&indexed, attachment, amino);
        if branch.iter().any(|atom| *atom == center) {
            return Ok(None);
        }
        let fragment =
            super::p66_urea_isourea::induced_alkyl_fragment(graph, &indexed, attachment, &branch)?;
        // P-66.1.6.2 imposes no saturated-alkyl restriction on amino-N
        // substitution. Delegate the detached monovalent graph to the P-29
        // prefix families in their normal order, including mancude and
        // compound prefixes, instead of treating every branch as an alkyl.
        let name = super::p29_acyclic_prefixes::name_p29_acyclic_prefix(&fragment)
            .or_else(|_| {
                super::p29_saturated_cyclic_prefixes::name_p29_saturated_cyclic_prefix(&fragment)
            })
            .or_else(|_| super::p29_mancude_prefixes::name_p29_mancude_prefix(&fragment))
            .or_else(|_| super::p29_compound_prefixes::name_p29_compound_prefix(&fragment))
            .map(|named| named.name)
            .or_else(|_| super::alkane::name_isolated_alkyl_fragment(&fragment))
            .or_else(|_| name_cyanamide_cyclic_substituent(&fragment))?;
        substituents.push(name);
    }
    if substituents.is_empty() {
        return Ok(None);
    }
    substituents.sort();
    Ok(Some(substituents))
}

fn render_cyanamide_substituents(names: &[String]) -> Result<String, NamingFailure> {
    let render_one = |name: &str| {
        if name.bytes().all(|byte| byte.is_ascii_alphabetic()) {
            name.to_owned()
        } else {
            format!("({name})")
        }
    };
    match names {
        [one] => Ok(render_one(one)),
        [first, second] if first == second => {
            if first.bytes().all(|byte| byte.is_ascii_alphabetic()) {
                Ok(format!("di{first}"))
            } else {
                Ok(format!("bis({first})"))
            }
        }
        [first, second] => Ok(format!("{}{}", render_one(first), render_one(second))),
        _ => Err(unsupported(
            "cyanamide amino nitrogen accepts at most two substituents",
        )),
    }
}

fn parse_generated_cyanamide(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let parent = match kind {
        NameKind::Preferred => "cyanamide",
        NameKind::Systematic => "carbononitridic amide",
        _ => return Ok(None),
    };
    let Some(prefix) = name.strip_suffix(parent) else {
        return Ok(None);
    };
    if prefix.is_empty() {
        return Ok(None);
    }
    let names = parse_cyanamide_substituent_prefix(prefix)?;
    build_substituted_cyanamide_graph(&names).map(Some)
}

fn parse_cyanamide_substituent_prefix(prefix: &str) -> Result<Vec<String>, NamingFailure> {
    if let Some(body) = prefix
        .strip_prefix("bis(")
        .and_then(|body| body.strip_suffix(')'))
    {
        parse_cyanamide_substituent_graph(body)?;
        return Ok(vec![body.to_owned(), body.to_owned()]);
    }
    if let Some(body) = prefix.strip_prefix("di")
        && parse_cyanamide_substituent_graph(body).is_ok()
    {
        return Ok(vec![body.to_owned(), body.to_owned()]);
    }
    if let Some(body) = prefix
        .strip_prefix('(')
        .and_then(|body| body.strip_suffix(')'))
        && parse_cyanamide_substituent_graph(body).is_ok()
    {
        return Ok(vec![body.to_owned()]);
    }
    if parse_cyanamide_substituent_graph(prefix).is_ok() {
        return Ok(vec![prefix.to_owned()]);
    }
    for split in prefix.char_indices().skip(1).map(|(index, _)| index) {
        let (left, right) = prefix.split_at(split);
        let left = left
            .strip_prefix('(')
            .and_then(|body| body.strip_suffix(')'))
            .unwrap_or(left);
        let right = right
            .strip_prefix('(')
            .and_then(|body| body.strip_suffix(')'))
            .unwrap_or(right);
        if parse_cyanamide_substituent_graph(left).is_ok()
            && parse_cyanamide_substituent_graph(right).is_ok()
        {
            let mut names = vec![left.to_owned(), right.to_owned()];
            names.sort();
            return Ok(names);
        }
    }
    Err(invalid(
        "P-66 cyanamide substituent prefix is not a canonical P-29 alkyl sequence",
    ))
}

fn parse_cyanamide_substituent_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(name)
        .map(|parsed| parsed.graph)
        .or_else(|_| {
            super::p29_saturated_cyclic_prefixes::parse_p29_saturated_cyclic_prefix(name)
                .map(|parsed| parsed.graph)
        })
        .or_else(|_| {
            super::p29_mancude_prefixes::parse_p29_mancude_prefix(name).map(|parsed| parsed.graph)
        })
        .or_else(|_| {
            super::p29_compound_prefixes::parse_p29_compound_prefix(name).map(|parsed| parsed.graph)
        })
        .or_else(|_| parse_cyanamide_cyclic_substituent(name))
        .and_then(ensure_single_prefix_free_valence)
}

fn ensure_single_prefix_free_valence(
    mut graph: ChemicalGraphV1,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !graph
        .free_valence_topology()
        .map_err(invalid)?
        .sites
        .is_empty()
    {
        return Ok(graph);
    }
    let centers = graph
        .atoms
        .iter()
        .filter(|atom| atom.radical == crate::graph::RadicalState::Doublet)
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(graph);
    }
    graph
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1 {
            sites: vec![crate::graph::FreeValenceSiteV1 {
                atom: centers[0].clone(),
                order: crate::graph::FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn cyanamide_cyclic_substituent_name(ring_size: usize) -> String {
    format!("cyclo{}yl", super::alkane::ALKANE_ROOTS[ring_size])
}

fn cyanamide_cyclic_substituent_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph =
        crate::smiles::parse_smiles(&format!("C1{}1", "C".repeat(ring_size.saturating_sub(1))))
            .map_err(invalid)?;
    let attachment = graph
        .atoms
        .first_mut()
        .ok_or_else(|| invalid("P-66 cyanamide cyclic substituent has no attachment atom"))?;
    attachment.implicit_hydrogens = attachment
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66 cyanamide cyclic attachment has no removable hydrogen"))?;
    attachment.radical = crate::graph::RadicalState::Doublet;
    let atom = attachment.id.clone();
    graph
        .set_free_valence_topology(crate::graph::FreeValenceTopologyV1 {
            sites: vec![crate::graph::FreeValenceSiteV1 {
                atom,
                order: crate::graph::FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn name_cyanamide_cyclic_substituent(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-29.3.3 method (1): saturated cycloalkane monovalent substituents
    // use cycloalkyl names. Compare the complete typed fragment, including
    // its attachment valence, rather than accepting an arbitrary carbon ring.
    for ring_size in 3..super::alkane::ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&cyanamide_cyclic_substituent_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(cyanamide_cyclic_substituent_name(ring_size));
        }
    }
    Err(unsupported(
        "cyanamide cyclic substituent is outside the saturated cycloalkyl grammar",
    ))
}

fn parse_cyanamide_cyclic_substituent(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    for ring_size in 3..super::alkane::ALKANE_ROOTS.len() {
        if name == cyanamide_cyclic_substituent_name(ring_size) {
            return cyanamide_cyclic_substituent_graph(ring_size);
        }
    }
    Err(unsupported(
        "cyanamide cyclic substituent is outside the saturated cycloalkyl grammar",
    ))
}

fn build_substituted_cyanamide_graph(names: &[String]) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("NC#N").map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let center = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6)
        .unwrap();
    let amino = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| indexed.bond_kind(center, *neighbor) == Some(BondKind::Single))
        .unwrap();
    for name in names {
        let prefix = parse_cyanamide_substituent_graph(name)?;
        super::p66_urea_isourea::attach_prefix_graph(&mut graph, amino, prefix)?;
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_cyanamide_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.2.n-alkyl-cyanamide.generated".into(),
            source_section: "P-66.1.6.2/P-29".into(),
            summary: if kind == NameKind::Preferred {
                "recognized substitution exclusively on cyanamide's amino nitrogen and retained the cyanamide PIN"
            } else {
                "recognized substitution exclusively on the amino nitrogen of systematic carbononitridic amide"
            }.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsubstituted_polycarbonic_diamide_length(
    graph: &ChemicalGraphV1,
) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.6.3: the amides of di/polycarbonic acids have two terminal
    // -NH2 groups regardless of chain length; the intervening acid oxygens
    // link a linear series of carbonyl carbons.  `diamide` records those two
    // terminal amides, while the numerical prefix counts carbonic units.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let carbons = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 6)
        .collect::<Vec<_>>();
    let nitrogens = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 7)
        .collect::<Vec<_>>();
    let oxygens = (0..indexed.atoms.len())
        .filter(|index| indexed.atoms[*index].atomic_number == 8)
        .collect::<Vec<_>>();
    let n = carbons.len();
    if !(2..=20).contains(&n)
        || nitrogens.len() != 2
        || oxygens.len() != 2 * n - 1
        || indexed.atoms.len() != 3 * n + 1
        || nitrogens
            .iter()
            .any(|nitrogen| indexed.adjacency[*nitrogen].len() != 1)
    {
        return Ok(None);
    }
    let mut bridge_count = 0usize;
    for oxygen in &oxygens {
        match indexed.adjacency[*oxygen].len() {
            1 => {
                let carbon = indexed.adjacency[*oxygen][0];
                if indexed.bond_kind(*oxygen, carbon) != Some(BondKind::Double) {
                    return Ok(None);
                }
            }
            2 => {
                if indexed.adjacency[*oxygen].iter().any(|neighbor| {
                    indexed.atoms[*neighbor].atomic_number != 6
                        || indexed.bond_kind(*oxygen, *neighbor) != Some(BondKind::Single)
                }) {
                    return Ok(None);
                }
                bridge_count += 1;
            }
            _ => return Ok(None),
        }
    }
    if bridge_count != n - 1 {
        return Ok(None);
    }
    for carbon in carbons {
        let oxo = indexed.adjacency[carbon]
            .iter()
            .filter(|neighbor| {
                indexed.atoms[**neighbor].atomic_number == 8
                    && indexed.bond_kind(carbon, **neighbor) == Some(BondKind::Double)
            })
            .count();
        let single = indexed.adjacency[carbon]
            .iter()
            .filter(|neighbor| {
                matches!(indexed.atoms[**neighbor].atomic_number, 7 | 8)
                    && indexed.bond_kind(carbon, **neighbor) == Some(BondKind::Single)
            })
            .count();
        if oxo != 1 || single != 2 || indexed.adjacency[carbon].len() != 3 {
            return Ok(None);
        }
    }
    Ok(Some(n))
}

fn polycarbonic_multiplier(count: usize) -> Option<&'static str> {
    match count {
        2 => Some("di"),
        3 => Some("tri"),
        4 => Some("tetra"),
        5 => Some("penta"),
        6 => Some("hexa"),
        7 => Some("hepta"),
        8 => Some("octa"),
        9 => Some("nona"),
        10 => Some("deca"),
        11 => Some("undeca"),
        12 => Some("dodeca"),
        13 => Some("trideca"),
        14 => Some("tetradeca"),
        15 => Some("pentadeca"),
        16 => Some("hexadeca"),
        17 => Some("heptadeca"),
        18 => Some("octadeca"),
        19 => Some("nonadeca"),
        20 => Some("icosa"),
        _ => None,
    }
}

fn polycarbonic_diamide_name(count: usize) -> Result<String, NamingFailure> {
    let multiplier = polycarbonic_multiplier(count)
        .ok_or_else(|| unsupported("P-66 polycarbonic diamide chain length above 20"))?;
    Ok(format!("{multiplier}carbonic diamide"))
}

fn polycarbonic_diamide_graph(count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..=20).contains(&count) {
        return Err(invalid(
            "P-66 polycarbonic diamide generator supports 2-20 units",
        ));
    }
    let mut smiles = String::from("NC(=O)");
    for _ in 1..count {
        smiles.push_str("OC(=O)");
    }
    smiles.push('N');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_diamide_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.3.polycarbonic-diamide.generated".into(),
            source_section: "P-66.1.6.3".into(),
            summary: "recognized a linear di/polycarbonic-acid diamide, counted its carbonic units, and retained two terminal amide groups".into(),
        }],
        warnings: Vec::new(),
    }
}

fn substituted_polycarbonic_diamide(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, [Vec<String>; 2])>, NamingFailure> {
    // P-66.1.6.3: letter locants combine N with the numerical position of
    // the terminal carbonic unit.  Thus an n-unit chain has terminal sites
    // N1 and N(2n-1); the graph's atom order is irrelevant.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let centers = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].len() == 3
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        indexed.atoms[**neighbor].atomic_number == 8
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Double)
                            && indexed.adjacency[**neighbor].len() == 1
                    })
                    .count()
                    == 1
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        matches!(indexed.atoms[**neighbor].atomic_number, 7 | 8)
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Single)
                    })
                    .count()
                    == 2
        })
        .collect::<Vec<_>>();
    let n = centers.len();
    if !(2..=20).contains(&n) {
        return Ok(None);
    }
    let center_set = centers
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let bridges = (0..indexed.atoms.len())
        .filter(|index| {
            indexed.atoms[*index].atomic_number == 8
                && indexed.adjacency[*index].len() == 2
                && indexed.adjacency[*index]
                    .iter()
                    .all(|neighbor| center_set.contains(neighbor))
                && indexed.adjacency[*index]
                    .iter()
                    .all(|neighbor| indexed.bond_kind(*index, *neighbor) == Some(BondKind::Single))
        })
        .collect::<Vec<_>>();
    let terminal_n = (0..indexed.atoms.len())
        .filter(|index| {
            indexed.atoms[*index].atomic_number == 7
                && indexed.adjacency[*index]
                    .iter()
                    .filter(|neighbor| center_set.contains(neighbor))
                    .count()
                    == 1
        })
        .collect::<Vec<_>>();
    if bridges.len() != n - 1 || terminal_n.len() != 2 {
        return Ok(None);
    }
    let mut sides = [Vec::new(), Vec::new()];
    for (side, nitrogen) in terminal_n.iter().copied().enumerate() {
        let center = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .find(|neighbor| center_set.contains(neighbor))
            .unwrap();
        for attachment in indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
        {
            let branch =
                super::p66_urea_isourea::branch_without_atom(&indexed, attachment, nitrogen);
            if branch.iter().any(|atom| center_set.contains(atom)) {
                return Ok(None);
            }
            let fragment = super::p66_urea_isourea::induced_alkyl_fragment(
                graph, &indexed, attachment, &branch,
            )?;
            sides[side].push(super::alkane::name_isolated_alkyl_fragment(&fragment)?);
        }
        sides[side].sort();
    }
    if sides[0].is_empty() && sides[1].is_empty() {
        return Ok(None);
    }
    if sides[1].len() > sides[0].len() || (sides[1].len() == sides[0].len() && sides[1] < sides[0])
    {
        sides.swap(0, 1);
    }
    Ok(Some((n, sides)))
}

fn render_polycarbonic_n_substituents(
    count: usize,
    sides: &[Vec<String>; 2],
) -> Result<String, NamingFailure> {
    let last = 2 * count - 1;
    let mut grouped = std::collections::BTreeMap::<String, Vec<String>>::new();
    for (side, names) in sides.iter().enumerate() {
        for name in names {
            grouped.entry(name.clone()).or_default().push(if side == 0 {
                "N1".into()
            } else {
                format!("N{last}")
            });
        }
    }
    let mut parts = Vec::new();
    for (name, locants) in grouped {
        let locants_text = locants.join(",");
        let simple = name.bytes().all(|byte| byte.is_ascii_alphabetic());
        let rendered = match locants.len() {
            1 if simple => format!("{locants_text}-{name}"),
            1 => format!("{locants_text}-({name})"),
            2 if simple => format!("{locants_text}-di{name}"),
            3 if simple => format!("{locants_text}-tri{name}"),
            4 if simple => format!("{locants_text}-tetra{name}"),
            2 => format!("{locants_text}-bis({name})"),
            3 => format!("{locants_text}-tris({name})"),
            4 => format!("{locants_text}-tetrakis({name})"),
            _ => {
                return Err(unsupported(
                    "polycarbonic terminal N substitution above four groups",
                ));
            }
        };
        parts.push(rendered);
    }
    Ok(parts.join("-"))
}

fn parse_generated_polycarbonic_substitution(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for count in 2..=20 {
        let parent = polycarbonic_diamide_name(count)?;
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        if prefix.is_empty() || !prefix.starts_with('N') {
            continue;
        }
        let placements = parse_polycarbonic_n_prefix(count, prefix)?;
        let mut graph = polycarbonic_diamide_graph(count)?;
        let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
        let centers = (0..indexed.atoms.len())
            .filter(|index| indexed.atoms[*index].atomic_number == 6)
            .collect::<std::collections::HashSet<_>>();
        let terminal_n = (0..indexed.atoms.len())
            .filter(|index| {
                indexed.atoms[*index].atomic_number == 7
                    && indexed.adjacency[*index]
                        .iter()
                        .any(|neighbor| centers.contains(neighbor))
            })
            .collect::<Vec<_>>();
        for (side, names) in placements.iter().enumerate() {
            for substituent in names {
                let prefix =
                    super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(substituent)?.graph;
                super::p66_urea_isourea::attach_prefix_graph(&mut graph, terminal_n[side], prefix)?;
            }
        }
        graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
        graph.validate().map_err(invalid)?;
        return Ok(Some(graph));
    }
    Ok(None)
}

fn parse_polycarbonic_n_prefix(
    count: usize,
    prefix: &str,
) -> Result<[Vec<String>; 2], NamingFailure> {
    let last = 2 * count - 1;
    let prefix = prefix.strip_suffix('-').unwrap_or(prefix);
    let mut boundaries = vec![0usize];
    boundaries.extend(prefix.match_indices("-N").map(|(index, _)| index + 1));
    boundaries.push(prefix.len());
    let mut placements = [Vec::new(), Vec::new()];
    for window in boundaries.windows(2) {
        let part = prefix[window[0]..window[1]]
            .strip_suffix('-')
            .unwrap_or(&prefix[window[0]..window[1]]);
        let (locants, payload) = part
            .split_once('-')
            .ok_or_else(|| invalid("polycarbonic N substituent lacks a locant separator"))?;
        let locants = locants.split(',').collect::<Vec<_>>();
        let count_locants = locants.len();
        let substituent = if count_locants == 1 {
            payload
                .strip_prefix('(')
                .and_then(|body| body.strip_suffix(')'))
                .unwrap_or(payload)
        } else if payload.starts_with("bis(") && payload.ends_with(')') {
            &payload[4..payload.len() - 1]
        } else if payload.starts_with("tris(") && payload.ends_with(')') {
            &payload[5..payload.len() - 1]
        } else if payload.starts_with("tetrakis(") && payload.ends_with(')') {
            &payload[9..payload.len() - 1]
        } else {
            let multiplier = match count_locants {
                2 => "di",
                3 => "tri",
                4 => "tetra",
                _ => return Err(invalid("invalid polycarbonic N multiplier")),
            };
            payload
                .strip_prefix(multiplier)
                .ok_or_else(|| invalid("polycarbonic N multiplier does not match locants"))?
        };
        super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(substituent)?;
        for locant in locants {
            let side = if locant == "N1" {
                0
            } else if locant == format!("N{last}") {
                1
            } else {
                return Err(invalid(
                    "polycarbonic terminal N locant is outside this chain",
                ));
            };
            placements[side].push(substituent.to_owned());
        }
    }
    Ok(placements)
}

fn generated_polycarbonic_substitution_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.3.terminal-n-substitution.generated".into(),
            source_section: "P-66.1.6.3/P-29".into(),
            summary: "recognized graph-derived alkyl substitution on a terminal polycarbonic-diamide nitrogen and combined its N letter locant with the chain position".into(),
        }],
        warnings: Vec::new(),
    }
}

fn replaced_polycarbonic_diamide_elements(
    graph: &ChemicalGraphV1,
) -> Result<Option<Vec<u8>>, NamingFailure> {
    // P-66.1.6.3: numerical positions alternate terminal double-bonded
    // chalcogens (odd locants) and single-atom chalcogen bridges (even
    // locants). This function handles the ordinary one-atom bridge topology;
    // peroxy/dithioperoxy bridges are intentionally classified separately.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let centers = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].len() == 3
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        matches!(indexed.atoms[**neighbor].atomic_number, 8 | 16 | 34 | 52)
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Double)
                            && indexed.adjacency[**neighbor].len() == 1
                    })
                    .count()
                    == 1
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        (indexed.atoms[**neighbor].atomic_number == 7
                            || matches!(indexed.atoms[**neighbor].atomic_number, 8 | 16 | 34 | 52))
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Single)
                    })
                    .count()
                    == 2
        })
        .collect::<Vec<_>>();
    let n = centers.len();
    if !(2..=10).contains(&n) {
        return Ok(None);
    }
    let center_set = centers
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let terminal_n = (0..indexed.atoms.len())
        .filter(|index| {
            indexed.atoms[*index].atomic_number == 7
                && indexed.adjacency[*index].len() == 1
                && center_set.contains(&indexed.adjacency[*index][0])
        })
        .collect::<Vec<_>>();
    let bridges = (0..indexed.atoms.len())
        .filter(|index| {
            matches!(indexed.atoms[*index].atomic_number, 8 | 16 | 34 | 52)
                && indexed.adjacency[*index].len() == 2
                && indexed.adjacency[*index]
                    .iter()
                    .all(|neighbor| center_set.contains(neighbor))
                && indexed.adjacency[*index]
                    .iter()
                    .all(|neighbor| indexed.bond_kind(*index, *neighbor) == Some(BondKind::Single))
        })
        .collect::<Vec<_>>();
    if terminal_n.len() != 2 || bridges.len() != n - 1 {
        return Ok(None);
    }
    let mut elements = Vec::with_capacity(2 * n - 1);
    let mut current_carbon = indexed.adjacency[terminal_n[0]][0];
    let mut previous_bridge = None;
    loop {
        let terminal = indexed.adjacency[current_carbon]
            .iter()
            .copied()
            .find(|neighbor| {
                matches!(indexed.atoms[*neighbor].atomic_number, 8 | 16 | 34 | 52)
                    && indexed.bond_kind(current_carbon, *neighbor) == Some(BondKind::Double)
            })
            .unwrap();
        elements.push(indexed.atoms[terminal].atomic_number);
        let next_bridge = indexed.adjacency[current_carbon]
            .iter()
            .copied()
            .find(|neighbor| Some(*neighbor) != previous_bridge && bridges.contains(neighbor));
        let Some(bridge) = next_bridge else { break };
        elements.push(indexed.atoms[bridge].atomic_number);
        let next_carbon = indexed.adjacency[bridge]
            .iter()
            .copied()
            .find(|neighbor| *neighbor != current_carbon)
            .unwrap();
        previous_bridge = Some(bridge);
        current_carbon = next_carbon;
    }
    if elements.len() != 2 * n - 1 || elements.iter().all(|element| *element == 8) {
        return Ok(None);
    }
    let reversed = elements.iter().copied().rev().collect::<Vec<_>>();
    if replacement_orientation_key(&reversed) < replacement_orientation_key(&elements) {
        elements = reversed;
    }
    Ok(Some(elements))
}

fn replacement_orientation_key(elements: &[u8]) -> Vec<u8> {
    elements
        .iter()
        .map(|element| match element {
            34 => 0,
            52 => 1,
            16 => 2,
            8 => 9,
            _ => 10,
        })
        .collect()
}

fn replaced_polycarbonic_diamide_name(elements: &[u8]) -> Result<String, NamingFailure> {
    if elements.len() < 3 || elements.len() % 2 == 0 || elements.iter().all(|element| *element == 8)
    {
        return Err(unsupported("P-66 replaced polycarbonic sequence"));
    }
    let mut terms = Vec::new();
    for (element, term) in [(34, "seleno"), (52, "telluro"), (16, "thio")] {
        let locants = elements
            .iter()
            .enumerate()
            .filter_map(|(index, found)| (*found == element).then_some(index + 1))
            .collect::<Vec<_>>();
        if !locants.is_empty() {
            let locants_text = locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = match locants.len() {
                1 => "",
                2 => "di",
                3 => "tri",
                4 => "tetra",
                5 => "penta",
                6 => "hexa",
                7 => "hepta",
                8 => "octa",
                9 => "nona",
                _ => return Err(unsupported("P-66 replacement multiplicity above nine")),
            };
            terms.push(format!("{locants_text}-{multiplier}{term}"));
        }
    }
    let n = (elements.len() + 1) / 2;
    Ok(format!(
        "{}{}",
        terms.join("-"),
        polycarbonic_diamide_name(n)?
    ))
}

fn parse_generated_replaced_polycarbonic(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for n in 2..=4 {
        let positions = 2 * n - 1;
        for encoded in 1..4usize.pow(positions as u32) {
            let mut value = encoded;
            let mut elements = Vec::with_capacity(positions);
            for _ in 0..positions {
                elements.push([8, 16, 34, 52][value % 4]);
                value /= 4;
            }
            let reversed = elements.iter().copied().rev().collect::<Vec<_>>();
            if replacement_orientation_key(&reversed) < replacement_orientation_key(&elements) {
                elements = reversed;
            }
            if replaced_polycarbonic_diamide_name(&elements)? == name {
                return replaced_polycarbonic_graph(&elements).map(Some);
            }
        }
    }
    Ok(None)
}

fn replaced_polycarbonic_graph(elements: &[u8]) -> Result<ChemicalGraphV1, NamingFailure> {
    let token = |element| match element {
        8 => Ok("O"),
        16 => Ok("S"),
        34 => Ok("[Se]"),
        52 => Ok("[Te]"),
        _ => Err(invalid("P-66 replacement must be O/S/Se/Te")),
    };
    let n = (elements.len() + 1) / 2;
    let mut smiles = format!("NC(={})", token(elements[0])?);
    for index in 1..n {
        smiles.push_str(token(elements[2 * index - 1])?);
        smiles.push_str(&format!("C(={})", token(elements[2 * index])?));
    }
    smiles.push('N');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_replaced_polycarbonic_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(), language: NamingLanguage::English, kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.3.chalcogen-replacement.generated".into(),
            source_section: "P-66.1.6.3/P-65.2".into(),
            summary: "read odd terminal and even bridging O/S/Se/Te positions from the polycarbonic chain, selected its orientation, and generated alphabetized functional-replacement prefixes".into(),
        }], warnings: Vec::new(),
    }
}

fn dicarbonic_peroxy_elements(
    graph: &ChemicalGraphV1,
) -> Result<Option<([u8; 2], u8)>, NamingFailure> {
    // P-66.1.6.3: a peroxy bridge contains two consecutive chalcogen atoms
    // between the carbonic units. It is constitutionally different from the
    // ordinary single-atom bridge at locant 2 and must not be collapsed to it.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let centers = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].iter().any(|neighbor| {
                    matches!(indexed.atoms[*neighbor].atomic_number, 8 | 16 | 34 | 52)
                        && indexed.bond_kind(*center, *neighbor) == Some(BondKind::Double)
                        && indexed.adjacency[*neighbor].len() == 1
                })
        })
        .collect::<Vec<_>>();
    if centers.len() != 2 {
        return Ok(None);
    }
    let mut terminal_elements = [0u8; 2];
    let mut bridge_ends = [0usize; 2];
    for (side, center) in centers.iter().copied().enumerate() {
        let nitrogens = indexed.adjacency[center]
            .iter()
            .filter(|neighbor| {
                indexed.atoms[**neighbor].atomic_number == 7
                    && indexed.bond_kind(center, **neighbor) == Some(BondKind::Single)
            })
            .count();
        let terminal = indexed.adjacency[center].iter().copied().find(|neighbor| {
            matches!(indexed.atoms[*neighbor].atomic_number, 8 | 16 | 34 | 52)
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
                && indexed.adjacency[*neighbor].len() == 1
        });
        let bridge = indexed.adjacency[center].iter().copied().find(|neighbor| {
            matches!(indexed.atoms[*neighbor].atomic_number, 8 | 16 | 34 | 52)
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Single)
        });
        if nitrogens != 1
            || terminal.is_none()
            || bridge.is_none()
            || indexed.adjacency[center].len() != 3
        {
            return Ok(None);
        }
        terminal_elements[side] = indexed.atoms[terminal.unwrap()].atomic_number;
        bridge_ends[side] = bridge.unwrap();
    }
    if bridge_ends[0] == bridge_ends[1]
        || indexed.bond_kind(bridge_ends[0], bridge_ends[1]) != Some(BondKind::Single)
        || indexed.adjacency[bridge_ends[0]].len() != 2
        || indexed.adjacency[bridge_ends[1]].len() != 2
        || indexed.atoms[bridge_ends[0]].atomic_number
            != indexed.atoms[bridge_ends[1]].atomic_number
    {
        return Ok(None);
    }
    let bridge = indexed.atoms[bridge_ends[0]].atomic_number;
    if replacement_orientation_key(&[terminal_elements[1], terminal_elements[0]])
        < replacement_orientation_key(&terminal_elements)
    {
        terminal_elements.swap(0, 1);
    }
    Ok(Some((terminal_elements, bridge)))
}

fn dicarbonic_peroxy_name(terminals: [u8; 2], bridge: u8) -> Result<String, NamingFailure> {
    let peroxy = match bridge {
        8 => "2-peroxy",
        16 => "2-dithioperoxy",
        34 => "2-diselenoperoxy",
        52 => "2-ditelluroperoxy",
        _ => return Err(invalid("P-66 peroxy bridge must be O/S/Se/Te")),
    };
    let mut terms = vec![peroxy.to_owned()];
    for (element, term) in [(34, "seleno"), (52, "telluro"), (16, "thio")] {
        let locants = terminals
            .iter()
            .enumerate()
            .filter_map(|(index, found)| (*found == element).then_some(2 * index + 1))
            .collect::<Vec<_>>();
        if !locants.is_empty() {
            let locants_text = locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = if locants.len() == 2 { "di" } else { "" };
            terms.push(format!("{locants_text}-{multiplier}{term}"));
        }
    }
    Ok(format!("{}dicarbonic diamide", terms.join("-")))
}

fn parse_generated_dicarbonic_peroxy(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for left in [8, 16, 34, 52] {
        for right in [8, 16, 34, 52] {
            for bridge in [8, 16, 34, 52] {
                let mut terminals = [left, right];
                if replacement_orientation_key(&[right, left])
                    < replacement_orientation_key(&terminals)
                {
                    terminals.swap(0, 1);
                }
                if dicarbonic_peroxy_name(terminals, bridge)? == name {
                    return dicarbonic_peroxy_graph(terminals, bridge).map(Some);
                }
            }
        }
    }
    Ok(None)
}

fn dicarbonic_peroxy_graph(
    terminals: [u8; 2],
    bridge: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let token = |element| match element {
        8 => Ok("O"),
        16 => Ok("S"),
        34 => Ok("[Se]"),
        52 => Ok("[Te]"),
        _ => Err(invalid("P-66 peroxy graph requires O/S/Se/Te")),
    };
    let smiles = format!(
        "NC(={}){}{}C(={})N",
        token(terminals[0])?,
        token(bridge)?,
        token(bridge)?,
        token(terminals[1])?
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_peroxy_polycarbonic_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(), language: NamingLanguage::English, kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.3.peroxy-bridge.generated".into(),
            source_section: "P-66.1.6.3/P-65.2".into(),
            summary: "distinguished a two-chalcogen peroxy bridge from an ordinary one-atom bridge and generated its locanted peroxy functional-replacement prefix".into(),
        }], warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::CyanamideRetainedPin => (
            "P-66.1.6.2",
            "cyanamide-retained-pin",
            "selected retained cyanamide as the PIN",
        ),
        Method::CarbononitridicGeneral => (
            "P-66.1.6.2",
            "carbononitridic-amide-general",
            "recognized the systematic carbononitridic amide alternative",
        ),
        Method::CyanamideSubstitution => (
            "P-66.1.6.2",
            "cyanamide-amino-n-substitution",
            "applied substitution to the amino nitrogen of retained cyanamide",
        ),
        Method::PolycarbonicDiamide => (
            "P-66.1.6.3",
            "polycarbonic-diamide",
            "formed the amide functional-class name from the corresponding di/polycarbonic acid",
        ),
        Method::PolycarbonicSubstitution => (
            "P-66.1.6.3",
            "polycarbonic-amide-substitution",
            "used the prescribed letter and numerical locants for a substituted polycarbonic diamide",
        ),
        Method::PolycarbonicChalcogen => (
            "P-66.1.6.3",
            "polycarbonic-chalcogen-replacement",
            "applied functional-replacement prefixes and numerical locants to the polycarbonic diamide",
        ),
        Method::PolycarbonicRetainedGeneral => (
            "P-66.1.6.3",
            "polycarbonic-general-locant",
            "recognized the displayed general substituent wording",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.1.6.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.6.2-.3 cyanic and polycarbonic amides".into(),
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
    fn source_names_reconstruct_reviewed_graphs() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_6_2_3(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
    }

    #[test]
    fn phenyl_branch_uses_the_p29_mancude_prefix() {
        let graph = crate::smiles::parse_smiles("C1=CC=CC=C1NC#N").unwrap();
        let indexed = IndexedGraph::from_chemical_graph(&graph).unwrap();
        let amino = indexed
            .atoms
            .iter()
            .position(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens == 1)
            .unwrap();
        let attachment = indexed.adjacency[amino]
            .iter()
            .copied()
            .find(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.adjacency[*neighbor].len() == 3
            })
            .unwrap();
        let branch =
            super::super::p66_urea_isourea::branch_without_atom(&indexed, attachment, amino);
        let fragment = super::super::p66_urea_isourea::induced_alkyl_fragment(
            &graph, &indexed, attachment, &branch,
        )
        .unwrap();
        let expected = ensure_single_prefix_free_valence(
            super::super::p29_mancude_prefixes::parse_p29_mancude_prefix("phenyl")
                .unwrap()
                .graph,
        )
        .unwrap();
        assert!(
            fragment.is_isomorphic_to(&expected).unwrap(),
            "fragment={fragment:?}\nexpected={expected:?}"
        );
        assert_eq!(
            cyanamide_substituents(&graph).unwrap(),
            Some(vec!["phenyl".into()])
        );
    }
}
