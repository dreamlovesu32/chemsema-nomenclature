//! P-66.1.6.1.3-.4 chalcogen analogues and condensed ureas.

use crate::RuleSetId;
use crate::graph::{
    BondKind, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, IndexedGraph,
};
use crate::{ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision};

#[derive(Debug)]
pub(crate) struct P6616134ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    ThioureaPin,
    ChalcogenUreaGeneral,
    ChalcogenUreaSubstitutionPin,
    ChalcogenIsoureaPin,
    ChalcogenPrefixPreferred,
    ChalcogenPrefixGeneral,
    CondensedSystematicPin,
    CondensedRetainedGeneral,
    PolyuretReplacement,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.6.1.3.1: retained thiourea is the PIN; systematic functional
    // replacement and numerical locants remain general nomenclature.
    general(
        "carbonothioic diamide",
        "NC(=S)N",
        Method::ChalcogenUreaGeneral,
    ),
    pin("thiourea", "NC(=S)N", Method::ThioureaPin),
    pin(
        "N-(butan-2-yl)seloneurea",
        "[Se]=C(N)NC(C)CC",
        Method::ChalcogenUreaSubstitutionPin,
    ),
    general(
        "N-(1-methylpropyl)selenourea",
        "[Se]=C(N)NC(C)CC",
        Method::ChalcogenUreaGeneral,
    ),
    general(
        "N-(butan-2-yl)carbonoselenoic diamide",
        "[Se]=C(N)NC(C)CC",
        Method::ChalcogenUreaGeneral,
    ),
    // P-66.1.6.1.3.2: functional-replacement imidic-acid names replace
    // isothiourea; unknown double-bond position uses S/Se/Te and N locants.
    pin(
        "carbamimidothioic acid",
        "C(N)(=N)S",
        Method::ChalcogenIsoureaPin,
    ),
    pin(
        "ethyl N,N-dimethylcarbamimidothioate",
        "CN(C(=N)SCC)C",
        Method::ChalcogenIsoureaPin,
    ),
    pin(
        "ethyl N'-methylcarbamimidothioate",
        "CN=C(N)SCC",
        Method::ChalcogenIsoureaPin,
    ),
    pin(
        "ethyl N-methylcarbamimidothioate",
        "CNC(=N)SCC",
        Method::ChalcogenIsoureaPin,
    ),
    // P-66.1.6.1.3.3 source compound using the preferred open group.
    pin(
        "3-(carbamothioylamino)propanoic acid",
        "C(N)(=S)NCCC(=O)O",
        Method::ChalcogenPrefixPreferred,
    ),
    general(
        "3-{[amino(sulfanylidene)methyl]amino}propanoic acid",
        "C(N)(=S)NCCC(=O)O",
        Method::ChalcogenPrefixGeneral,
    ),
    // P-66.1.6.1.4: systematic imido(di/polycarbonic acid) diamides are
    // PINs. Biuret/triuret names and the former numerical system are general.
    pin(
        "2-imidodicarbonic diamide",
        "C(=O)(N)NC(=O)N",
        Method::CondensedSystematicPin,
    ),
    general(
        "biuret",
        "C(=O)(N)NC(=O)N",
        Method::CondensedRetainedGeneral,
    ),
    pin(
        "2,4-diimidotricarbonic diamide",
        "C(=O)(N)NC(=O)NC(=O)N",
        Method::CondensedSystematicPin,
    ),
    general(
        "triuret",
        "C(=O)(N)NC(=O)NC(=O)N",
        Method::CondensedRetainedGeneral,
    ),
    pin(
        "N1-methyl-2-imidodicarbonic diamide",
        "CNC(=O)NC(=O)N",
        Method::CondensedSystematicPin,
    ),
    general(
        "1-methylbiuret",
        "CNC(=O)NC(=O)N",
        Method::CondensedRetainedGeneral,
    ),
    pin(
        "N1-methyl-2-imido-1-thiodicarbonic diamide",
        "CNC(=S)NC(=O)N",
        Method::CondensedSystematicPin,
    ),
    general(
        "1-methyl-2-thiobiuret",
        "CNC(=S)NC(=O)N",
        Method::CondensedRetainedGeneral,
    ),
    pin(
        "N1-methyl-2,4-diimido-3-thiotricarbonic diamide",
        "CNC(=O)NC(=S)NC(=O)N",
        Method::CondensedSystematicPin,
    ),
    general(
        "1-methyl-4-thiotriuret",
        "CNC(=O)NC(=S)NC(=O)N",
        Method::CondensedRetainedGeneral,
    ),
    // For n >= 5, skeletal replacement ("a") nomenclature supplies PINs.
    pin(
        "3,5,7-trioxo-2,4,6,8-tetraazanonane-1,9-diamide",
        "O=C(NC(=O)N)NC(NC(NC(=O)N)=O)=O",
        Method::PolyuretReplacement,
    ),
    general(
        "pentauret",
        "O=C(NC(=O)N)NC(NC(NC(=O)N)=O)=O",
        Method::CondensedRetainedGeneral,
    ),
];

const REJECTED: &[&str] = &[
    "1,3-thiourea",
    "isothiourea",
    "S-ethyl-N,N-dimethylisothiourea",
    "S-ethyl-N'-methylisothiourea",
    "S-ethyl-N-methylisothiourea",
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

pub(crate) fn p66_1_6_1_3_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_6_1_3_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_6_1_3_4_systematic(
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
    for prefix in PREFIXES.iter().filter(|prefix| prefix.kind == kind) {
        if graph
            .is_isomorphic_to(&prefix_graph(prefix.form)?)
            .map_err(invalid)?
        {
            return Ok(prefix_result(prefix));
        }
    }
    if let Some((element, substituents)) = chalcogen_urea_substituents(graph)? {
        let prefix = super::p66_urea_isourea::render_n_substitution_prefix(&substituents)?;
        let parent = match (kind, element) {
            (NameKind::Preferred, 16) => "thiourea",
            (NameKind::Preferred, 34) => "seloneurea",
            (NameKind::Preferred, 52) => "telloneurea",
            (NameKind::Systematic, 16) => "carbonothioic diamide",
            (NameKind::Systematic, 34) => "carbonoselenoic diamide",
            (NameKind::Systematic, 52) => "carbonotelluroic diamide",
            _ => return Err(unsupported("P-66 chalcogen-urea name category")),
        };
        return Ok(generated_chalcogen_urea_result(
            &format!("{prefix}{parent}"),
            kind,
        ));
    }
    if kind == NameKind::Preferred
        && let Some((element, alkyl, substituents)) = alkyl_carbamimidochalcogenoate(graph)?
    {
        let prefix = super::p66_urea_isourea::render_n_substitution_prefix(&substituents)?;
        let suffix = carbamimidochalcogenoate_suffix(element)?;
        return Ok(generated_carbamimidochalcogenoate_result(&format!(
            "{alkyl} {prefix}{suffix}"
        )));
    }
    if let Some(carbonyl_count) = unsubstituted_condensed_urea_length(graph)? {
        let name = match kind {
            NameKind::Preferred => preferred_condensed_urea_name(carbonyl_count),
            NameKind::Systematic => general_condensed_urea_name(carbonyl_count),
            _ => None,
        };
        if let Some(name) = name {
            return Ok(generated_condensed_urea_result(&name, kind));
        }
    }
    if kind == NameKind::Preferred
        && let Some(elements) = chalcogen_condensed_urea_elements(graph)?
    {
        let name = preferred_chalcogen_condensed_urea_name(&elements)?;
        return Ok(generated_chalcogen_condensed_urea_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.6.1.3-.4 structures",
    ))
}

pub(crate) fn parse_p66_1_6_1_3_4(
    name: &str,
    kind: NameKind,
) -> Result<P6616134ParseResult, NamingFailure> {
    if p66_1_6_1_3_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.6.1.3-.4"),
        });
    }
    if let Some(prefix) = PREFIXES
        .iter()
        .find(|prefix| prefix.name == name && prefix.kind == kind)
    {
        let graph = prefix_graph(prefix.form)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6616134ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_chalcogen_urea(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.1.3.1 chalcogen-urea name; canonical form is {}",
                named.name
            )));
        }
        return Ok(P6616134ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_carbamimidochalcogenoate(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.1.3.2 name; canonical form is {}",
                named.name
            )));
        }
        return Ok(P6616134ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let condensed_length = (2..=20).find(|count| match kind {
        NameKind::Preferred => preferred_condensed_urea_name(*count).as_deref() == Some(name),
        NameKind::Systematic => general_condensed_urea_name(*count).as_deref() == Some(name),
        _ => false,
    });
    if let Some(count) = condensed_length {
        let graph = condensed_urea_graph(count)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6616134ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_chalcogen_condensed_urea(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6616134ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not in the implemented P-66.1.6.1.3-.4 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6616134ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn chalcogen_urea_substituents(
    graph: &ChemicalGraphV1,
) -> Result<Option<(u8, [Vec<String>; 2])>, NamingFailure> {
    // P-66.1.6.1.3.1: functional replacement of urea's carbonyl oxygen by
    // S, Se, or Te retains the two amide nitrogens and their N/N' locants.
    // Carbon branches are delegated to the same P-29 prefix implementation
    // used for ordinary N-substituted ureas.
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
                        matches!(indexed.atoms[**neighbor].atomic_number, 16 | 34 | 52)
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Double)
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
                    == 2
        })
        .collect::<Vec<_>>();
    if centers.len() != 1 {
        return Ok(None);
    }
    let center = centers[0];
    let element = indexed.adjacency[center]
        .iter()
        .copied()
        .find_map(|neighbor| {
            matches!(indexed.atoms[neighbor].atomic_number, 16 | 34 | 52)
                .then_some(indexed.atoms[neighbor].atomic_number)
        })
        .unwrap();
    let nitrogens = indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
        .collect::<Vec<_>>();
    let mut sides = [Vec::new(), Vec::new()];
    for (side, nitrogen) in nitrogens.iter().copied().enumerate() {
        for attachment in indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
        {
            let branch =
                super::p66_urea_isourea::branch_without_atom(&indexed, attachment, nitrogen);
            if branch.iter().any(|atom| *atom == center) {
                return Ok(None);
            }
            let fragment = super::p66_urea_isourea::induced_alkyl_fragment(
                graph, &indexed, attachment, &branch,
            )?;
            sides[side].push(super::alkane::name_isolated_alkyl_fragment(&fragment)?);
        }
        sides[side].sort();
    }
    if sides[1].len() > sides[0].len() || (sides[1].len() == sides[0].len() && sides[1] < sides[0])
    {
        sides.swap(0, 1);
    }
    Ok(Some((element, sides)))
}

fn parse_generated_chalcogen_urea(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let parents = match kind {
        NameKind::Preferred => [("thiourea", 16), ("seloneurea", 34), ("telloneurea", 52)],
        NameKind::Systematic => [
            ("carbonothioic diamide", 16),
            ("carbonoselenoic diamide", 34),
            ("carbonotelluroic diamide", 52),
        ],
        _ => return Ok(None),
    };
    let Some((prefix, element)) = parents
        .iter()
        .find_map(|(parent, element)| name.strip_suffix(parent).map(|prefix| (prefix, *element)))
    else {
        return Ok(None);
    };
    let placements = if prefix.is_empty() {
        [Vec::new(), Vec::new()]
    } else {
        super::p66_urea_isourea::parse_n_substitution_prefix(prefix)?
    };
    build_chalcogen_urea_graph(element, &placements).map(Some)
}

fn build_chalcogen_urea_graph(
    element: u8,
    placements: &[Vec<String>; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = match element {
        16 => "S=C(N)N",
        34 => "[Se]=C(N)N",
        52 => "[Te]=C(N)N",
        _ => return Err(invalid("P-66 chalcogen urea requires S, Se, or Te")),
    };
    let mut graph = crate::smiles::parse_smiles(smiles).map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let center = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6)
        .unwrap();
    let nitrogens = indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
        .collect::<Vec<_>>();
    for (side, substituents) in placements.iter().enumerate() {
        for substituent in substituents {
            let prefix = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(substituent)?.graph;
            super::p66_urea_isourea::attach_prefix_graph(&mut graph, nitrogens[side], prefix)?;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_chalcogen_urea_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.3.1.n-alkyl-chalcogen-urea.generated".into(),
            source_section: "P-66.1.6.1.3.1/P-29".into(),
            summary: if kind == NameKind::Preferred {
                "recognized an S/Se/Te functional-replacement urea and applied N/N' substitution to its preferred parent"
            } else {
                "recognized an S/Se/Te functional-replacement urea and generated its systematic carbonochalcogenoic diamide alternative"
            }.into(),
        }],
        warnings: Vec::new(),
    }
}

fn carbamimidochalcogenoate_suffix(element: u8) -> Result<&'static str, NamingFailure> {
    match element {
        16 => Ok("carbamimidothioate"),
        34 => Ok("carbamimidoselenoate"),
        52 => Ok("carbamimidotelluroate"),
        _ => Err(invalid(
            "P-66 carbamimidochalcogenoate requires S, Se, or Te",
        )),
    }
}

fn alkyl_carbamimidochalcogenoate(
    graph: &ChemicalGraphV1,
) -> Result<Option<(u8, String, [Vec<String>; 2])>, NamingFailure> {
    // P-66.1.6.1.3.2: functional replacement of carbamimidic acid uses the
    // chalcogen infix in `carbamimido...ate`; it does not create an
    // `isothiourea` name.  N is the amino nitrogen and N' the imino nitrogen.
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
                    .filter(|neighbor| indexed.atoms[**neighbor].atomic_number == 7)
                    .count()
                    == 2
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        indexed.atoms[**neighbor].atomic_number == 7
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Double)
                    })
                    .count()
                    == 1
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        matches!(indexed.atoms[**neighbor].atomic_number, 16 | 34 | 52)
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
    let chalcogen = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| matches!(indexed.atoms[*neighbor].atomic_number, 16 | 34 | 52))
        .unwrap();
    let element = indexed.atoms[chalcogen].atomic_number;
    let chalcogen_branches = indexed.adjacency[chalcogen]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != center)
        .collect::<Vec<_>>();
    if chalcogen_branches.len() != 1 {
        return Ok(None);
    }
    let x_attachment = chalcogen_branches[0];
    let x_branch = super::p66_urea_isourea::branch_without_atom(&indexed, x_attachment, chalcogen);
    let alkyl = super::alkane::name_isolated_alkyl_fragment(
        &super::p66_urea_isourea::induced_alkyl_fragment(graph, &indexed, x_attachment, &x_branch)?,
    )?;
    let mut sides = [Vec::new(), Vec::new()];
    for nitrogen in indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
    {
        let side = usize::from(indexed.bond_kind(center, nitrogen) == Some(BondKind::Double));
        for attachment in indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
        {
            let branch =
                super::p66_urea_isourea::branch_without_atom(&indexed, attachment, nitrogen);
            if branch.iter().any(|atom| *atom == center) {
                return Ok(None);
            }
            let fragment = super::p66_urea_isourea::induced_alkyl_fragment(
                graph, &indexed, attachment, &branch,
            )?;
            sides[side].push(super::alkane::name_isolated_alkyl_fragment(&fragment)?);
        }
        sides[side].sort();
    }
    Ok(Some((element, alkyl, sides)))
}

fn parse_generated_carbamimidochalcogenoate(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let suffixes = [
        ("carbamimidothioate", 16),
        ("carbamimidoselenoate", 34),
        ("carbamimidotelluroate", 52),
    ];
    let Some((body, element)) = suffixes
        .iter()
        .find_map(|(suffix, element)| name.strip_suffix(suffix).map(|body| (body, *element)))
    else {
        return Ok(None);
    };
    let body = body.trim_end();
    let (alkyl, n_prefix) = body.split_once(' ').unwrap_or((body, ""));
    if alkyl.is_empty() {
        return Ok(None);
    }
    let alkyl = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(alkyl)?.graph;
    let placements = if n_prefix.is_empty() {
        [Vec::new(), Vec::new()]
    } else {
        super::p66_urea_isourea::parse_n_substitution_prefix(n_prefix)?
    };
    build_carbamimidochalcogenoate_graph(element, alkyl, &placements).map(Some)
}

fn build_carbamimidochalcogenoate_graph(
    element: u8,
    alkyl: ChemicalGraphV1,
    placements: &[Vec<String>; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = match element {
        16 => "NC(=N)S",
        34 => "NC(=N)[SeH]",
        52 => "NC(=N)[TeH]",
        _ => {
            return Err(invalid(
                "P-66 carbamimidochalcogenoate requires S, Se, or Te",
            ));
        }
    };
    let mut graph = crate::smiles::parse_smiles(smiles).map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let center = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6)
        .unwrap();
    let chalcogen = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| matches!(indexed.atoms[*neighbor].atomic_number, 16 | 34 | 52))
        .unwrap();
    let single_n = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Single)
        })
        .unwrap();
    let double_n = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 7
                && indexed.bond_kind(center, *neighbor) == Some(BondKind::Double)
        })
        .unwrap();
    super::p66_urea_isourea::attach_prefix_graph(&mut graph, chalcogen, alkyl)?;
    for (side, nitrogen) in [single_n, double_n].into_iter().enumerate() {
        for substituent in &placements[side] {
            let prefix = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(substituent)?.graph;
            super::p66_urea_isourea::attach_prefix_graph(&mut graph, nitrogen, prefix)?;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_carbamimidochalcogenoate_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.3.2.carbamimidochalcogenoate.generated".into(),
            source_section: "P-66.1.6.1.3.2/P-29".into(),
            summary: "generated the S/Se/Te functional-replacement carbamimidate name with explicit amino/imino N locants and no isochalcogenourea class name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsubstituted_condensed_urea_length(
    graph: &ChemicalGraphV1,
) -> Result<Option<usize>, NamingFailure> {
    // P-66.1.6.1.4: H2N-[CO-NH]n-H is a linear alternating chain of
    // carbonyl carbons and nitrogens.  Recognize the constitution itself,
    // rather than the finite biuret/triuret captions printed below the rule.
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
        || oxygens.len() != n
        || nitrogens.len() != n + 1
        || indexed.atoms.len() != 3 * n + 1
    {
        return Ok(None);
    }
    for carbon in &carbons {
        let oxo = indexed.adjacency[*carbon]
            .iter()
            .filter(|neighbor| {
                indexed.atoms[**neighbor].atomic_number == 8
                    && indexed.bond_kind(*carbon, **neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[**neighbor].len() == 1
            })
            .count();
        let amide_n = indexed.adjacency[*carbon]
            .iter()
            .filter(|neighbor| {
                indexed.atoms[**neighbor].atomic_number == 7
                    && indexed.bond_kind(*carbon, **neighbor) == Some(BondKind::Single)
            })
            .count();
        if oxo != 1 || amide_n != 2 || indexed.adjacency[*carbon].len() != 3 {
            return Ok(None);
        }
    }
    let terminal_n = nitrogens
        .iter()
        .filter(|nitrogen| indexed.adjacency[**nitrogen].len() == 1)
        .count();
    if terminal_n != 2
        || nitrogens.iter().any(|nitrogen| {
            !matches!(indexed.adjacency[*nitrogen].len(), 1 | 2)
                || indexed.adjacency[*nitrogen]
                    .iter()
                    .any(|neighbor| indexed.atoms[*neighbor].atomic_number != 6)
        })
    {
        return Ok(None);
    }
    Ok(Some(n))
}

fn simple_multiplier(count: usize) -> Option<&'static str> {
    match count {
        1 => Some(""),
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

fn preferred_condensed_urea_name(n: usize) -> Option<String> {
    if (2..=4).contains(&n) {
        let locants = (1..n)
            .map(|index| (2 * index).to_string())
            .collect::<Vec<_>>()
            .join(",");
        let imido = simple_multiplier(n - 1)?;
        let carbonic = match n {
            2 => "dicarbonic",
            3 => "tricarbonic",
            4 => "tetracarbonic",
            _ => unreachable!(),
        };
        return Some(format!("{locants}-{imido}imido{carbonic} diamide"));
    }
    if !(5..=20).contains(&n) {
        return None;
    }
    // P-66.1.6.1.4: n >= 5 uses skeletal replacement. Terminal carbonyl
    // carbons form the parent diamide; internal carbonyls are oxo prefixes
    // and every intervening nitrogen is an `aza` replacement atom.
    let chain_len = 2 * n - 1;
    let oxo_locants = (1..n - 1)
        .map(|index| (2 * index + 1).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let aza_locants = (1..n)
        .map(|index| (2 * index).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let oxo = simple_multiplier(n - 2)?;
    let aza = simple_multiplier(n - 1)?;
    let alkane = super::alkane::alkane_parent_name(chain_len)?;
    Some(format!(
        "{oxo_locants}-{oxo}oxo-{aza_locants}-{aza}aza{alkane}-1,{chain_len}-diamide"
    ))
}

fn general_condensed_urea_name(n: usize) -> Option<String> {
    let prefix = match n {
        2 => "bi",
        3 => "tri",
        4 => "tetra",
        5 => "penta",
        6 => "hexa",
        7 => "hepta",
        8 => "octa",
        9 => "nona",
        10 => "deca",
        _ => return None,
    };
    Some(format!("{prefix}uret"))
}

fn condensed_urea_graph(n: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..=20).contains(&n) {
        return Err(invalid("P-66 condensed urea generator supports n=2..20"));
    }
    let mut smiles = String::from("N");
    for _ in 0..n {
        smiles.push_str("C(=O)N");
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_condensed_urea_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.4.condensed-urea.generated".into(),
            source_section: if kind == NameKind::Preferred {
                "P-66.1.6.1.4/P-15"
            } else {
                "P-66.1.6.1.4"
            }
            .into(),
            summary: if kind == NameKind::Preferred {
                "recognized a linear condensed urea and selected imidopolycarbonic-diamide nomenclature for n=2-4 or skeletal replacement for n at least 5"
            } else {
                "recognized the retained biuret/polyuret general name for a linear condensed urea"
            }.into(),
        }],
        warnings: Vec::new(),
    }
}

fn chalcogen_condensed_urea_elements(
    graph: &ChemicalGraphV1,
) -> Result<Option<Vec<u8>>, NamingFailure> {
    // P-66.1.6.1.4: for n=2,3,4, chalcogen replacement prefixes share the
    // same locant system as `imido` and are cited with it alphabetically.
    // Recover the alternating chain and orient it from graph attributes, not
    // from atom identifiers or input order.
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
    let n = carbons.len();
    if !(2..=4).contains(&n) || nitrogens.len() != n + 1 || indexed.atoms.len() != 3 * n + 1 {
        return Ok(None);
    }
    let mut element_at_carbon = std::collections::HashMap::new();
    for carbon in &carbons {
        let terminal = indexed.adjacency[*carbon]
            .iter()
            .copied()
            .filter(|neighbor| {
                matches!(indexed.atoms[*neighbor].atomic_number, 8 | 16 | 34 | 52)
                    && indexed.bond_kind(*carbon, *neighbor) == Some(BondKind::Double)
                    && indexed.adjacency[*neighbor].len() == 1
            })
            .collect::<Vec<_>>();
        let amide_n = indexed.adjacency[*carbon]
            .iter()
            .copied()
            .filter(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 7
                    && indexed.bond_kind(*carbon, *neighbor) == Some(BondKind::Single)
            })
            .collect::<Vec<_>>();
        if terminal.len() != 1 || amide_n.len() != 2 || indexed.adjacency[*carbon].len() != 3 {
            return Ok(None);
        }
        element_at_carbon.insert(*carbon, indexed.atoms[terminal[0]].atomic_number);
    }
    let terminal_n = nitrogens
        .iter()
        .copied()
        .filter(|nitrogen| indexed.adjacency[*nitrogen].len() == 1)
        .collect::<Vec<_>>();
    if terminal_n.len() != 2
        || nitrogens.iter().any(|nitrogen| {
            !matches!(indexed.adjacency[*nitrogen].len(), 1 | 2)
                || indexed.adjacency[*nitrogen]
                    .iter()
                    .any(|neighbor| indexed.atoms[*neighbor].atomic_number != 6)
        })
    {
        return Ok(None);
    }
    let mut ordered = Vec::with_capacity(n);
    let mut previous_n = None;
    let mut current_n = terminal_n[0];
    loop {
        let Some(carbon) = indexed.adjacency[current_n]
            .iter()
            .copied()
            .find(|neighbor| Some(*neighbor) != previous_n)
        else {
            break;
        };
        ordered.push(element_at_carbon[&carbon]);
        let next_n = indexed.adjacency[carbon]
            .iter()
            .copied()
            .find(|neighbor| indexed.atoms[*neighbor].atomic_number == 7 && *neighbor != current_n)
            .unwrap();
        previous_n = Some(carbon);
        current_n = next_n;
        if indexed.adjacency[current_n].len() == 1 {
            break;
        }
    }
    if ordered.len() != n || ordered.iter().all(|element| *element == 8) {
        return Ok(None);
    }
    let reversed = ordered.iter().copied().rev().collect::<Vec<_>>();
    if chalcogen_orientation_key(&reversed) < chalcogen_orientation_key(&ordered) {
        ordered = reversed;
    }
    Ok(Some(ordered))
}

fn chalcogen_orientation_key(elements: &[u8]) -> Vec<u8> {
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

fn preferred_chalcogen_condensed_urea_name(elements: &[u8]) -> Result<String, NamingFailure> {
    let n = elements.len();
    if !(2..=4).contains(&n) || elements.iter().all(|element| *element == 8) {
        return Err(unsupported(
            "P-66 chalcogen condensed urea requires n=2..4 and a replacement",
        ));
    }
    let mut terms = vec![("imido", (1..n).map(|index| 2 * index).collect::<Vec<_>>())];
    for (element, term) in [(34, "seleno"), (52, "telluro"), (16, "thio")] {
        let locants = elements
            .iter()
            .enumerate()
            .filter_map(|(index, found)| (*found == element).then_some(2 * index + 1))
            .collect::<Vec<_>>();
        if !locants.is_empty() {
            terms.push((term, locants));
        }
    }
    let prefixes = terms
        .into_iter()
        .map(|(term, locants)| {
            let locants_text = locants
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let multiplier = simple_multiplier(locants.len()).unwrap();
            format!("{locants_text}-{multiplier}{term}")
        })
        .collect::<Vec<_>>()
        .join("-");
    let carbonic = match n {
        2 => "dicarbonic",
        3 => "tricarbonic",
        4 => "tetracarbonic",
        _ => unreachable!(),
    };
    Ok(format!("{prefixes}{carbonic} diamide"))
}

fn parse_generated_chalcogen_condensed_urea(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for n in 2..=4 {
        let combinations = 4usize.pow(n as u32);
        for encoded in 0..combinations {
            let mut value = encoded;
            let mut elements = Vec::with_capacity(n);
            for _ in 0..n {
                elements.push([8, 16, 34, 52][value % 4]);
                value /= 4;
            }
            if elements.iter().all(|element| *element == 8) {
                continue;
            }
            let reversed = elements.iter().copied().rev().collect::<Vec<_>>();
            if chalcogen_orientation_key(&reversed) < chalcogen_orientation_key(&elements) {
                elements = reversed;
            }
            if preferred_chalcogen_condensed_urea_name(&elements)? == name {
                return condensed_chalcogen_urea_graph(&elements).map(Some);
            }
        }
    }
    Ok(None)
}

fn condensed_chalcogen_urea_graph(elements: &[u8]) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut smiles = String::from("N");
    for element in elements {
        let terminal = match element {
            8 => "O",
            16 => "S",
            34 => "[Se]",
            52 => "[Te]",
            _ => return Err(invalid("P-66 condensed-urea replacement must be O/S/Se/Te")),
        };
        smiles.push_str(&format!("C(={terminal})N"));
    }
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_chalcogen_condensed_urea_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.4.chalcogen-condensed-urea.generated".into(),
            source_section: "P-66.1.6.1.4/P-14".into(),
            summary: "recognized a chalcogen-replaced condensed urea, selected its chain orientation from replacement locants, and alphabetized replacement prefixes with imido".into(),
        }],
        warnings: Vec::new(),
    }
}

#[derive(Clone, Copy)]
enum PrefixForm {
    Carbamothioylamino,
    SulfanylCarbonimidoylAmino,
    AminoSulfanylMethylideneAmino,
}

#[derive(Clone, Copy)]
struct PrefixName {
    name: &'static str,
    kind: NameKind,
    form: PrefixForm,
}

const PREFIXES: &[PrefixName] = &[
    PrefixName {
        name: "carbamothioylamino",
        kind: NameKind::Preferred,
        form: PrefixForm::Carbamothioylamino,
    },
    PrefixName {
        name: "[amino(sulfanylidene)methyl]amino",
        kind: NameKind::Systematic,
        form: PrefixForm::Carbamothioylamino,
    },
    PrefixName {
        name: "(C-sulfanylcarbonimidoyl)amino",
        kind: NameKind::Preferred,
        form: PrefixForm::SulfanylCarbonimidoylAmino,
    },
    PrefixName {
        name: "[imino(sulfanyl)methyl]amino",
        kind: NameKind::Systematic,
        form: PrefixForm::SulfanylCarbonimidoylAmino,
    },
    PrefixName {
        name: "[amino(sulfanyl)methylidene]amino",
        kind: NameKind::Preferred,
        form: PrefixForm::AminoSulfanylMethylideneAmino,
    },
];

fn prefix_graph(form: PrefixForm) -> Result<ChemicalGraphV1, NamingFailure> {
    let smiles = match form {
        PrefixForm::Carbamothioylamino => "NC(=S)N",
        PrefixForm::SulfanylCarbonimidoylAmino | PrefixForm::AminoSulfanylMethylideneAmino => {
            "NC(S)=N"
        }
    };
    let mut graph = crate::smiles::parse_smiles(smiles).map_err(invalid)?;
    let nitrogens = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 7).then_some(index))
        .collect::<Vec<_>>();
    let index = if matches!(form, PrefixForm::SulfanylCarbonimidoylAmino) {
        *nitrogens
            .first()
            .ok_or_else(|| invalid("P-66.1.6.1.3 prefix has no nitrogen"))?
    } else {
        *nitrogens
            .last()
            .ok_or_else(|| invalid("P-66.1.6.1.3 prefix has no nitrogen"))?
    };
    graph.atoms[index].implicit_hydrogens = graph.atoms[index].implicit_hydrogens.saturating_sub(1);
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: graph.atoms[index].id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::ThioureaPin => (
            "P-66.1.6.1.3.1",
            "thiourea-retained-pin",
            "selected retained thiourea as the PIN without numerical locants",
        ),
        Method::ChalcogenUreaGeneral => (
            "P-66.1.6.1.3.1",
            "chalcogen-urea-general",
            "recognized the functional-replacement or retained general alternative",
        ),
        Method::ChalcogenUreaSubstitutionPin => (
            "P-66.1.6.1.3.1",
            "chalcogen-urea-substitution",
            "applied N/N' substitution to the retained chalcogen-urea PIN",
        ),
        Method::ChalcogenIsoureaPin => (
            "P-66.1.6.1.3.2",
            "chalcogen-carbamimidic-route",
            "used functional-replacement carbamimidic acid/thioate nomenclature instead of isothiourea",
        ),
        Method::ChalcogenPrefixPreferred => (
            "P-66.1.6.1.3.3",
            "chalcogen-urea-prefix",
            "used the preferred systematic open-valence chalcogen-urea group",
        ),
        Method::ChalcogenPrefixGeneral => (
            "P-66.1.6.1.3.3",
            "chalcogen-urea-prefix-general",
            "recognized the displayed general sulfanylidene prefix construction",
        ),
        Method::CondensedSystematicPin => (
            "P-66.1.6.1.4",
            "condensed-urea-systematic",
            "used systematic imido-di/polycarbonic diamide nomenclature with letter locants",
        ),
        Method::CondensedRetainedGeneral => (
            "P-66.1.6.1.4",
            "condensed-urea-retained-general",
            "recognized a biuret/triuret-style retained or former numerical general name",
        ),
        Method::PolyuretReplacement => (
            "P-66.1.6.1.4",
            "polyuret-skeletal-replacement",
            "used skeletal replacement nomenclature for a polyuret with n at least five",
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

fn prefix_result(prefix: &PrefixName) -> NamingResult {
    NamingResult {
        name: prefix.name.into(),
        language: NamingLanguage::English,
        kind: prefix.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.chalcogen-urea-prefix".into(),
            source_section: "P-66.1.6.1.3.3".into(),
            summary: "constructed the source-defined open-valence chalcogen-urea group".into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.6.1.3-.4 chalcogen and condensed ureas".into(),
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
    fn source_names_and_prefixes_reconstruct_graphs() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_6_1_3_4(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
        for prefix in PREFIXES {
            let parsed = parse_p66_1_6_1_3_4(prefix.name, prefix.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", prefix.name));
            assert_eq!(parsed.graph.free_valence_topology().unwrap().sites.len(), 1);
        }
    }
}
