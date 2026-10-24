//! P-66.1.6.1.1-.2 urea, isourea, and their substituent groups.

use crate::RuleSetId;
use crate::graph::{
    BondKind, BondV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    IndexedGraph, RadicalState,
};
use crate::{ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision};

#[derive(Debug)]
pub(crate) struct P6616112ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    UreaRetainedPin,
    CarbonicDiamideGeneral,
    UreaSubstitutionPin,
    CarbonicDiamideSubstitutionGeneral,
    UreaPrefixPreferred,
    UreaPrefixGeneral,
    UreaAcid,
    UreaSeniority,
    IsoureaSystematicPin,
    IsoureaPrefixPreferred,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.1.6.1.1.1-.2: retained urea is the PIN; carbonic diamide and its
    // substitution products remain systematic alternatives.
    pin("urea", "NC(=O)N", Method::UreaRetainedPin),
    general(
        "carbonic diamide",
        "NC(=O)N",
        Method::CarbonicDiamideGeneral,
    ),
    pin(
        "N,N'-dimethylurea",
        "CNC(=O)NC",
        Method::UreaSubstitutionPin,
    ),
    general(
        "N,N'-dimethylcarbonic diamide",
        "CNC(=O)NC",
        Method::CarbonicDiamideSubstitutionGeneral,
    ),
    pin(
        "N-(propan-2-ylidene)urea",
        "CC(C)=NC(=O)N",
        Method::UreaSubstitutionPin,
    ),
    general(
        "isopropylideneurea",
        "CC(C)=NC(=O)N",
        Method::UreaPrefixGeneral,
    ),
    general(
        "N-(propan-2-ylidene)carbonic diamide",
        "CC(C)=NC(=O)N",
        Method::CarbonicDiamideSubstitutionGeneral,
    ),
    pin(
        "N-[1-cyano-3-(methylsulfanyl)propyl]-N'-methylurea",
        "C(#N)C(CCSC)NC(=O)NC",
        Method::UreaSubstitutionPin,
    ),
    general(
        "N-[1-cyano-3-(methylsulfanyl)propyl]-N'-methylcarbonic diamide",
        "C(#N)C(CCSC)NC(=O)NC",
        Method::CarbonicDiamideSubstitutionGeneral,
    ),
    // P-66.1.6.1.1.3: preferred substituent-group constructions.
    pin(
        "2-[(methylcarbamoyl)amino]naphthalene-1-carboxylic acid",
        "CNC(=O)NC1=C(C2=CC=CC=C2C=C1)C(=O)O",
        Method::UreaPrefixPreferred,
    ),
    general(
        "2-{[(methylamino)carbonyl]amino}-1-naphthoic acid",
        "CNC(=O)NC1=C(C2=CC=CC=C2C=C1)C(=O)O",
        Method::UreaPrefixGeneral,
    ),
    pin(
        "7,7'-[carbonylbis(azanediyl)]di(naphthalene-2-sulfonic acid)",
        "C(=O)(NC1=CC=C2C=CC(=CC2=C1)S(=O)(=O)O)NC1=CC=C2C=CC(=CC2=C1)S(=O)(=O)O",
        Method::UreaPrefixPreferred,
    ),
    pin(
        "N-carbamoylbenzamide",
        "C(N)(=O)NC(C1=CC=CC=C1)=O",
        Method::UreaPrefixPreferred,
    ),
    general(
        "N-(aminocarbonyl)benzamide",
        "C(N)(=O)NC(C1=CC=CC=C1)=O",
        Method::UreaPrefixGeneral,
    ),
    pin(
        "N-carbamoylbenzenesulfonamide",
        "C(N)(=O)NS(=O)(=O)C1=CC=CC=C1",
        Method::UreaPrefixPreferred,
    ),
    general(
        "N-(aminocarbonyl)benzenesulfonamide",
        "C(N)(=O)NS(=O)(=O)C1=CC=CC=C1",
        Method::UreaPrefixGeneral,
    ),
    pin(
        "N-carbamoyl-2-phenylacetamide",
        "C(N)(=O)NC(CC1=CC=CC=C1)=O",
        Method::UreaPrefixPreferred,
    ),
    general(
        "N-(aminocarbonyl)-2-phenylacetamide",
        "C(N)(=O)NC(CC1=CC=CC=C1)=O",
        Method::UreaPrefixGeneral,
    ),
    // P-66.1.6.1.1.4: obsolete allophanic/hydantoic names are replaced by
    // systematic carbamoyl constructions.
    pin(
        "carbamoylcarbamic acid",
        "C(N)(=O)NC(O)=O",
        Method::UreaAcid,
    ),
    general(
        "(aminocarbonyl)carbamic acid",
        "C(N)(=O)NC(O)=O",
        Method::UreaPrefixGeneral,
    ),
    pin("N-carbamoylglycine", "C(N)(=O)NCC(=O)O", Method::UreaAcid),
    general(
        "(carbamoylamino)acetic acid",
        "C(N)(=O)NCC(=O)O",
        Method::UreaPrefixGeneral,
    ),
    // P-66.1.6.1.1.5/P-42: carboxylic-acid amides, including formamide,
    // are senior to urea and therefore retain the suffix.
    pin(
        "N-[2-(carbamoylamino)ethyl]acetamide",
        "C(N)(=O)NCCNC(C)=O",
        Method::UreaSeniority,
    ),
    general(
        "N-{2-[(aminocarbonyl)amino]ethyl}acetamide",
        "C(N)(=O)NCCNC(C)=O",
        Method::UreaPrefixGeneral,
    ),
    pin(
        "N-[3-(carbamoylamino)propyl]formamide",
        "C(N)(=O)NCCCNC=O",
        Method::UreaSeniority,
    ),
    // P-66.1.6.1.2.1: carbamimidic acid/carbamimidates replace isourea.
    pin(
        "carbamimidic acid",
        "C(N)(O)=N",
        Method::IsoureaSystematicPin,
    ),
    pin(
        "ethyl N'-methyl-N,N-diphenylcarbamimidate",
        "CN=C(N(C1=CC=CC=C1)C1=CC=CC=C1)OCC",
        Method::IsoureaSystematicPin,
    ),
    pin(
        "ethyl N,N-diphenylcarbamimidate",
        "C1(=CC=CC=C1)N(C(OCC)=N)C1=CC=CC=C1",
        Method::IsoureaSystematicPin,
    ),
    pin(
        "ethyl N-phenylcarbamimidate",
        "C1(=CC=CC=C1)NC(OCC)=N",
        Method::IsoureaSystematicPin,
    ),
    // P-66.1.6.1.2.2 preferred imidic-acid-derived prefix example.
    pin(
        "7-{[(dimethylamino)ethoxymethylidene]amino}naphthalene-2-carboxylic acid",
        "CN(C)CCOC=NC1=CC=C2C=CC(=CC2=C1)C(=O)O",
        Method::IsoureaPrefixPreferred,
    ),
];

const REJECTED: &[&str] = &[
    // P-66.1.6.1.1.1/.3-.5.
    "1,3-dimethylurea",
    "ureido",
    "ureylene",
    "2-(3-methylureido)naphthalene-1-carboxylic acid",
    "7,7'-ureylenedi(naphthalene-2-sulfonic acid)",
    "allophanic acid",
    "hydantoic acid",
    "N-(3-formamidopropyl)urea",
    "N-[3-(formylamino)propyl]urea",
    // P-66.1.6.1.2.1-.2.
    "isourea",
    "O-ethyl-N''-methyl-N,N-diphenylisourea",
    "O-ethyl-N,N-diphenylisourea",
    "O-ethyl-N-phenylisourea",
    "1-isoureido",
    "3-isoureido",
    "7-(2-ethyl-1,1-dimethyl-3-isoureido)naphthalene-2-carboxylic acid",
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

pub(crate) fn p66_1_6_1_1_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p66_1_6_1_1_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_1_6_1_1_2_systematic(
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
    if let Some(substituents) = n_alkyl_urea_substituents(graph)? {
        let name = render_n_alkyl_urea_name(&substituents, kind)?;
        return Ok(generated_n_alkyl_urea_result(&name, kind));
    }
    if kind == NameKind::Preferred
        && let Some((alkyl, substituents)) = alkyl_carbamimidate_substituents(graph)?
    {
        let prefix = render_n_substitution_prefix(&substituents)?;
        let name = format!("{alkyl} {prefix}carbamimidate");
        return Ok(generated_alkyl_carbamimidate_result(&name));
    }
    Err(unsupported(
        "graph is outside the currently implemented P-66.1.6.1.1-.2 structures",
    ))
}

pub(crate) fn parse_p66_1_6_1_1_2(
    name: &str,
    kind: NameKind,
) -> Result<P6616112ParseResult, NamingFailure> {
    if p66_1_6_1_1_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.1.6.1.1-.2"),
        });
    }
    if let Some(prefix) = PREFIXES
        .iter()
        .find(|prefix| prefix.name == name && prefix.kind == kind)
    {
        let graph = prefix_graph(prefix.form)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6616112ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    // A reviewed urea name may contain non-alkyl substitution such as an
    // ylidene group. Preserve exact source compounds before asking the open
    // saturated-alkyl grammar to classify the prefix; that narrower grammar
    // must not turn a valid reviewed name into an early error.
    if let Some(source) = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
    {
        let graph = source_graph(source)?;
        let named = name_with_kind(&graph, kind)?;
        return Ok(P6616112ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if let Some(graph) = parse_generated_n_alkyl_urea(name, kind)? {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.1.1.2 urea name; canonical form is {}",
                named.name
            )));
        }
        return Ok(P6616112ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    if kind == NameKind::Preferred
        && let Some(graph) = parse_generated_alkyl_carbamimidate(name)?
    {
        let named = name_with_kind(&graph, kind)?;
        if named.name != name {
            return Err(invalid(format!(
                "noncanonical P-66.1.6.1.2.1 carbamimidate name; canonical form is {}",
                named.name
            )));
        }
        return Ok(P6616112ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind,
        });
    }
    Err(unsupported(
        "name is not in the implemented P-66.1.6.1.1-.2 grammar",
    ))
}

fn n_alkyl_urea_substituents(
    graph: &ChemicalGraphV1,
) -> Result<Option<[Vec<String>; 2]>, NamingFailure> {
    // P-66.1.6.1.1.2: treat retained urea as the amide parent and place
    // substituent locants on its two nitrogens as N and N'.  Each detached
    // carbon branch is named by the existing P-29 graph-derived alkyl rule;
    // no finite methyl/ethyl caption table is used here.
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let cores = (0..indexed.atoms.len())
        .filter(|center| {
            indexed.atoms[*center].atomic_number == 6
                && indexed.adjacency[*center].len() == 3
                && indexed.adjacency[*center]
                    .iter()
                    .filter(|neighbor| {
                        indexed.atoms[**neighbor].atomic_number == 8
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
    if cores.len() != 1 {
        return Ok(None);
    }
    let center = cores[0];
    let nitrogens = indexed.adjacency[center]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
        .collect::<Vec<_>>();
    let mut sides = [Vec::new(), Vec::new()];
    for (side, nitrogen) in nitrogens.iter().copied().enumerate() {
        if indexed.atoms[nitrogen].formal_charge != 0
            || indexed.atoms[nitrogen].isotope.is_some()
            || indexed.adjacency[nitrogen].len() > 3
        {
            return Ok(None);
        }
        for attachment in indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
        {
            let branch = branch_without_atom(&indexed, attachment, nitrogen);
            if branch.iter().any(|atom| *atom == center) {
                return Ok(None);
            }
            let fragment = induced_alkyl_fragment(graph, &indexed, attachment, &branch)?;
            let name = super::alkane::name_isolated_alkyl_fragment(&fragment)
                .or_else(|_| name_urea_cyclic_substituent(&fragment))?;
            sides[side].push(name);
        }
        sides[side].sort();
    }
    if sides[0].is_empty() && sides[1].is_empty() {
        return Ok(None);
    }
    // P-14/P-66: choose the unprimed nitrogen deterministically from the
    // first-cited substituent sequence; atom order cannot decide N versus N'.
    if sides[1].len() > sides[0].len() || (sides[1].len() == sides[0].len() && sides[1] < sides[0])
    {
        sides.swap(0, 1);
    }
    Ok(Some(sides))
}

pub(super) fn branch_without_atom(
    indexed: &IndexedGraph,
    start: usize,
    removed: usize,
) -> Vec<usize> {
    let mut seen = std::collections::HashSet::from([removed]);
    let mut stack = vec![start];
    let mut branch = Vec::new();
    while let Some(atom) = stack.pop() {
        if !seen.insert(atom) {
            continue;
        }
        branch.push(atom);
        stack.extend(indexed.adjacency[atom].iter().copied());
    }
    branch
}

pub(super) fn induced_alkyl_fragment(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    attachment: usize,
    branch: &[usize],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let ids = branch
        .iter()
        .map(|index| indexed.atoms[*index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = graph
        .atoms
        .iter()
        .filter(|atom| ids.contains(atom.id.as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let free = atoms
        .iter_mut()
        .find(|atom| atom.id == indexed.atoms[attachment].id)
        .ok_or_else(|| invalid("P-66 urea substituent attachment is outside its branch"))?;
    free.radical = RadicalState::Doublet;
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| ids.contains(bond.atoms[0].as_str()) && ids.contains(bond.atoms[1].as_str()))
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect();
    let mut fragment = ChemicalGraphV1 {
        schema: graph.schema.clone(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "p6616112-alkyl-c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    };
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: indexed.atoms[attachment].id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    fragment.validate().map_err(invalid)?;
    Ok(fragment)
}

fn render_n_alkyl_urea_name(
    sides: &[Vec<String>; 2],
    kind: NameKind,
) -> Result<String, NamingFailure> {
    let prefix = render_n_substitution_prefix(sides)?;
    let parent = match kind {
        NameKind::Preferred => "urea",
        NameKind::Systematic => "carbonic diamide",
        _ => return Err(unsupported("P-66 urea generated-name category")),
    };
    Ok(format!("{prefix}{parent}"))
}

pub(super) fn render_n_substitution_prefix(
    sides: &[Vec<String>; 2],
) -> Result<String, NamingFailure> {
    let mut grouped = std::collections::BTreeMap::<String, Vec<&str>>::new();
    for (side, names) in sides.iter().enumerate() {
        for name in names {
            grouped
                .entry(name.clone())
                .or_default()
                .push(if side == 0 { "N" } else { "N'" });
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
            _ => return Err(unsupported("urea nitrogen substitution above four groups")),
        };
        parts.push(rendered);
    }
    Ok(if parts.is_empty() {
        String::new()
    } else {
        parts.join("-")
    })
}

fn parse_generated_n_alkyl_urea(
    name: &str,
    kind: NameKind,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let parent = match kind {
        NameKind::Preferred => "urea",
        NameKind::Systematic => "carbonic diamide",
        _ => return Ok(None),
    };
    let Some(prefixes) = name.strip_suffix(parent) else {
        return Ok(None);
    };
    if prefixes.is_empty() || !prefixes.starts_with('N') {
        return Ok(None);
    }
    let placements = parse_n_substitution_prefix(prefixes)?;
    Ok(Some(build_n_alkyl_urea_graph(&placements)?))
}

pub(super) fn parse_n_substitution_prefix(
    prefixes: &str,
) -> Result<[Vec<String>; 2], NamingFailure> {
    let prefixes = prefixes.strip_suffix('-').unwrap_or(prefixes);
    let mut boundaries = vec![0usize];
    for (index, _) in prefixes.match_indices("-N") {
        boundaries.push(index + 1);
    }
    boundaries.push(prefixes.len());
    let mut placements = [Vec::<String>::new(), Vec::<String>::new()];
    for window in boundaries.windows(2) {
        let mut part = &prefixes[window[0]..window[1]];
        part = part.strip_suffix('-').unwrap_or(part);
        let (locants, payload) = part
            .split_once('-')
            .ok_or_else(|| invalid("P-66 urea substituent lacks an N-locant separator"))?;
        let locants = locants.split(',').collect::<Vec<_>>();
        if locants.iter().any(|locant| !matches!(*locant, "N" | "N'")) {
            return Err(invalid("P-66 urea substituent locants must be N or N'"));
        }
        let count = locants.len();
        let substituent = if count == 1 {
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
            let multiplier = match count {
                2 => "di",
                3 => "tri",
                4 => "tetra",
                _ => return Err(invalid("invalid P-66 urea substituent multiplicity")),
            };
            payload
                .strip_prefix(multiplier)
                .ok_or_else(|| invalid("P-66 urea multiplier does not match its locants"))?
        };
        parse_urea_substituent_graph(substituent)?;
        for locant in locants {
            placements[usize::from(locant == "N'")].push(substituent.to_owned());
        }
    }
    Ok(placements)
}

fn build_n_alkyl_urea_graph(
    placements: &[Vec<String>; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("NC(=O)N").map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let carbonyl = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6)
        .unwrap();
    let nitrogens = indexed.adjacency[carbonyl]
        .iter()
        .copied()
        .filter(|neighbor| indexed.atoms[*neighbor].atomic_number == 7)
        .collect::<Vec<_>>();
    for (side, substituents) in placements.iter().enumerate() {
        for substituent in substituents {
            if graph.atoms[nitrogens[side]].implicit_hydrogens == 0 {
                return Err(invalid(
                    "urea nitrogen has no hydrogen left for substitution",
                ));
            }
            let parsed = parse_urea_substituent_graph(substituent)?;
            attach_prefix_graph(&mut graph, nitrogens[side], parsed)?;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn urea_cyclic_substituent_name(ring_size: usize) -> String {
    format!("cyclo{}yl", super::alkane::ALKANE_ROOTS[ring_size])
}

fn urea_cyclic_substituent_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph =
        crate::smiles::parse_smiles(&format!("C1{}1", "C".repeat(ring_size.saturating_sub(1))))
            .map_err(invalid)?;
    let attachment = graph
        .atoms
        .first_mut()
        .ok_or_else(|| invalid("P-66 urea cyclic substituent has no attachment atom"))?;
    attachment.implicit_hydrogens = attachment
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66 urea cyclic attachment has no removable hydrogen"))?;
    attachment.radical = RadicalState::Doublet;
    let atom = attachment.id.clone();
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

fn name_urea_cyclic_substituent(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    // P-66.1.6.1.1.2 invokes normal substituent nomenclature; P-29.3.3
    // supplies saturated cycloalkyl names for monovalent carbon rings.
    for ring_size in 3..super::alkane::ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&urea_cyclic_substituent_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(urea_cyclic_substituent_name(ring_size));
        }
    }
    Err(unsupported(
        "urea cyclic substituent is outside the saturated cycloalkyl grammar",
    ))
}

fn parse_urea_cyclic_substituent(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    for ring_size in 3..super::alkane::ALKANE_ROOTS.len() {
        if name == urea_cyclic_substituent_name(ring_size) {
            return urea_cyclic_substituent_graph(ring_size);
        }
    }
    Err(unsupported(
        "urea cyclic substituent is outside the saturated cycloalkyl grammar",
    ))
}

fn parse_urea_substituent_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(name)
        .map(|parsed| parsed.graph)
        .or_else(|_| parse_urea_cyclic_substituent(name))
}

pub(super) fn attach_prefix_graph(
    parent: &mut ChemicalGraphV1,
    nitrogen: usize,
    mut prefix: ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-66 urea requires one monovalent alkyl attachment",
        ));
    }
    let old_attachment = topology.sites[0].atom.clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    let ordinal = parent.atoms.len();
    let mut id_map = std::collections::HashMap::new();
    for (index, atom) in prefix.atoms.iter_mut().enumerate() {
        let old = atom.id.clone();
        atom.id = format!("p6616112-g{ordinal}-a{index}");
        if old_attachment == old {
            atom.radical = RadicalState::None;
        }
        id_map.insert(old, atom.id.clone());
    }
    for (index, bond) in prefix.bonds.iter_mut().enumerate() {
        bond.id = format!("p6616112-g{ordinal}-b{index}");
        bond.atoms = [
            id_map[&bond.atoms[0]].clone(),
            id_map[&bond.atoms[1]].clone(),
        ];
    }
    let attachment = id_map[&old_attachment].clone();
    parent.atoms[nitrogen].implicit_hydrogens -= 1;
    parent.bonds.push(BondV1 {
        id: format!("p6616112-attach-b{}", parent.bonds.len()),
        atoms: [parent.atoms[nitrogen].id.clone(), attachment],
        kind: BondKind::Single,
        dative_direction: None,
    });
    parent.atoms.extend(prefix.atoms);
    parent.bonds.extend(prefix.bonds);
    Ok(())
}

fn generated_n_alkyl_urea_result(name: &str, kind: NameKind) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.1.2.n-alkyl-urea.generated".into(),
            source_section: "P-66.1.6.1.1.2/P-29/P-14".into(),
            summary: if kind == NameKind::Preferred {
                "recognized graph-derived N-alkyl substitution on retained urea and assigned N/N' locants independently of atom order"
            } else {
                "recognized graph-derived N-alkyl substitution on the systematic carbonic diamide parent"
            }.into(),
        }],
        warnings: Vec::new(),
    }
}

fn alkyl_carbamimidate_substituents(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, [Vec<String>; 2])>, NamingFailure> {
    // P-66.1.6.1.2.1: carbamimidates are the O-esters of carbamimidic acid.
    // N denotes the single-bonded amino nitrogen and N' the imino nitrogen;
    // unlike obsolete isourea nomenclature, numerical locants are not used.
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
                        indexed.atoms[**neighbor].atomic_number == 8
                            && indexed.bond_kind(*center, **neighbor) == Some(BondKind::Single)
                    })
                    .count()
                    == 1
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
    let oxygen = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| indexed.atoms[*neighbor].atomic_number == 8)
        .unwrap();
    let oxygen_branches = indexed.adjacency[oxygen]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != center)
        .collect::<Vec<_>>();
    if oxygen_branches.len() != 1 {
        return Ok(None);
    }
    let o_attachment = oxygen_branches[0];
    let o_branch = branch_without_atom(&indexed, o_attachment, oxygen);
    let alkyl = super::alkane::name_isolated_alkyl_fragment(&induced_alkyl_fragment(
        graph,
        &indexed,
        o_attachment,
        &o_branch,
    )?)?;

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
            let branch = branch_without_atom(&indexed, attachment, nitrogen);
            if branch.iter().any(|atom| *atom == center) {
                return Ok(None);
            }
            let fragment = induced_alkyl_fragment(graph, &indexed, attachment, &branch)?;
            sides[side].push(super::alkane::name_isolated_alkyl_fragment(&fragment)?);
        }
        sides[side].sort();
    }
    Ok(Some((alkyl, sides)))
}

fn parse_generated_alkyl_carbamimidate(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(body) = name.strip_suffix("carbamimidate") else {
        return Ok(None);
    };
    let body = body.trim_end();
    let (alkyl, n_prefix) = body.split_once(' ').unwrap_or((body, ""));
    let alkyl_graph = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(alkyl)?.graph;
    let placements = if n_prefix.is_empty() {
        [Vec::new(), Vec::new()]
    } else {
        parse_n_substitution_prefix(n_prefix)?
    };
    Ok(Some(build_alkyl_carbamimidate_graph(
        alkyl_graph,
        &placements,
    )?))
}

fn build_alkyl_carbamimidate_graph(
    alkyl: ChemicalGraphV1,
    placements: &[Vec<String>; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = crate::smiles::parse_smiles("NC(=N)O").map_err(invalid)?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let center = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 6)
        .unwrap();
    let oxygen = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|neighbor| indexed.atoms[*neighbor].atomic_number == 8)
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
    attach_prefix_graph(&mut graph, oxygen, alkyl)?;
    for (side, nitrogen) in [single_n, double_n].into_iter().enumerate() {
        for substituent in &placements[side] {
            let prefix = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(substituent)?.graph;
            attach_prefix_graph(&mut graph, nitrogen, prefix)?;
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_alkyl_carbamimidate_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p66.1.6.1.2.1.alkyl-carbamimidate.generated".into(),
            source_section: "P-66.1.6.1.2.1/P-29".into(),
            summary: "recognized an O-alkyl carbamimidic-acid derivative, retained N/N' imidic-acid locants, and avoided obsolete isourea nomenclature".into(),
        }],
        warnings: Vec::new(),
    }
}

#[derive(Clone, Copy)]
enum PrefixForm {
    Carbamoylamino,
    CarbonylBisAzanediyl,
    Carbamoylcarbamoyl,
    HydroxyCarbonimidoylAmino,
    AminoHydroxyMethylideneAmino,
}

#[derive(Clone, Copy)]
struct PrefixName {
    name: &'static str,
    kind: NameKind,
    form: PrefixForm,
    section: &'static str,
}

const PREFIXES: &[PrefixName] = &[
    PrefixName {
        name: "carbamoylamino",
        kind: NameKind::Preferred,
        form: PrefixForm::Carbamoylamino,
        section: "P-66.1.6.1.1.3",
    },
    PrefixName {
        name: "(aminocarbonyl)amino",
        kind: NameKind::Systematic,
        form: PrefixForm::Carbamoylamino,
        section: "P-66.1.6.1.1.3",
    },
    PrefixName {
        name: "carbonylbis(azanediyl)",
        kind: NameKind::Preferred,
        form: PrefixForm::CarbonylBisAzanediyl,
        section: "P-66.1.6.1.1.3",
    },
    PrefixName {
        name: "carbamoylcarbamoyl",
        kind: NameKind::Preferred,
        form: PrefixForm::Carbamoylcarbamoyl,
        section: "P-66.1.6.1.1.4",
    },
    PrefixName {
        name: "(C-hydroxycarbonimidoyl)amino",
        kind: NameKind::Preferred,
        form: PrefixForm::HydroxyCarbonimidoylAmino,
        section: "P-66.1.6.1.2.2",
    },
    PrefixName {
        name: "[hydroxy(imino)methyl]amino",
        kind: NameKind::Systematic,
        form: PrefixForm::HydroxyCarbonimidoylAmino,
        section: "P-66.1.6.1.2.2",
    },
    PrefixName {
        name: "[amino(hydroxy)methylidene]amino",
        kind: NameKind::Preferred,
        form: PrefixForm::AminoHydroxyMethylideneAmino,
        section: "P-66.1.6.1.2.2",
    },
];

fn prefix_graph(form: PrefixForm) -> Result<ChemicalGraphV1, NamingFailure> {
    let (smiles, open_element, open_count, open_order) = match form {
        PrefixForm::Carbamoylamino => ("NC(=O)N", 7, 1, FreeValenceOrderV1::Single),
        PrefixForm::CarbonylBisAzanediyl => ("NC(=O)N", 7, 2, FreeValenceOrderV1::Single),
        PrefixForm::Carbamoylcarbamoyl => ("NC(=O)NC=O", 6, 1, FreeValenceOrderV1::Single),
        PrefixForm::HydroxyCarbonimidoylAmino => ("NC(O)=N", 7, 1, FreeValenceOrderV1::Single),
        PrefixForm::AminoHydroxyMethylideneAmino => ("NC(O)=N", 7, 1, FreeValenceOrderV1::Single),
    };
    let mut graph = crate::smiles::parse_smiles(smiles).map_err(invalid)?;
    let candidates = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == open_element).then_some(index))
        .collect::<Vec<_>>();
    let sites = if matches!(form, PrefixForm::CarbonylBisAzanediyl) {
        candidates
            .into_iter()
            .map(|index| {
                graph.atoms[index].implicit_hydrogens =
                    graph.atoms[index].implicit_hydrogens.saturating_sub(1);
                FreeValenceSiteV1 {
                    atom: graph.atoms[index].id.clone(),
                    order: open_order,
                }
            })
            .collect()
    } else {
        // P-66.1.6.1.2.2 distinguishes HN=C(OH)-NH- from
        // H2N-C(OH)=N-. The first opens the single-bonded amino N; the
        // second opens the imino N. They are not interchangeable tautomers
        // at the graph boundary.
        let index = if matches!(form, PrefixForm::HydroxyCarbonimidoylAmino) {
            *candidates
                .first()
                .ok_or_else(|| invalid("P-66.1.6 prefix has no attachment atom"))?
        } else {
            *candidates
                .last()
                .ok_or_else(|| invalid("P-66.1.6 prefix has no attachment atom"))?
        };
        graph.atoms[index].implicit_hydrogens = graph.atoms[index]
            .implicit_hydrogens
            .saturating_sub(open_count);
        vec![FreeValenceSiteV1 {
            atom: graph.atoms[index].id.clone(),
            order: open_order,
        }]
    };
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::UreaRetainedPin => (
            "P-66.1.6.1.1.1",
            "urea-retained-pin",
            "selected retained urea as the PIN without numerical locants",
        ),
        Method::CarbonicDiamideGeneral => (
            "P-66.1.6.1.1.1",
            "carbonic-diamide-general",
            "recognized carbonic diamide as the systematic general alternative to urea",
        ),
        Method::UreaSubstitutionPin => (
            "P-66.1.6.1.1.2",
            "urea-n-substitution",
            "applied N/N' substitution to retained urea according to its amide seniority",
        ),
        Method::CarbonicDiamideSubstitutionGeneral => (
            "P-66.1.6.1.1.2",
            "carbonic-diamide-substitution-general",
            "recognized the corresponding substituted carbonic diamide as a general name",
        ),
        Method::UreaPrefixPreferred => (
            "P-66.1.6.1.1.3",
            "urea-systematic-prefix",
            "used the recommended carbamoylamino or carbonylbis(azanediyl) prefix construction",
        ),
        Method::UreaPrefixGeneral => (
            "P-66.1.6.1.1.3-.4",
            "urea-prefix-general",
            "recognized the displayed general aminocarbonyl construction",
        ),
        Method::UreaAcid => (
            "P-66.1.6.1.1.4",
            "urea-carboxylic-acid-systematic",
            "replaced obsolete allophanic/hydantoic wording by a systematic carbamoyl name",
        ),
        Method::UreaSeniority => (
            "P-66.1.6.1.1.5/P-42",
            "amide-senior-to-urea",
            "kept the carboxylic-acid amide suffix because that amide class is senior to urea",
        ),
        Method::IsoureaSystematicPin => (
            "P-66.1.6.1.2.1",
            "carbamimidic-acid-route",
            "used carbamimidic acid/carbamimidate nomenclature instead of obsolete isourea",
        ),
        Method::IsoureaPrefixPreferred => (
            "P-66.1.6.1.2.2",
            "isourea-systematic-prefix",
            "used the systematic imidic-acid-derived preferred prefix with explicit attachment semantics",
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
            rule_id: "en.iupac2013.p66.1.6.urea-isourea-prefix".into(),
            source_section: prefix.section.into(),
            summary: "constructed the source-defined open-valence urea/isourea substituent group"
                .into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.1.6.1.1-.2 urea and isourea".into(),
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
    fn all_source_names_and_prefixes_reconstruct_graphs() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_1_6_1_1_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
        for prefix in PREFIXES {
            let parsed = parse_p66_1_6_1_1_2(prefix.name, prefix.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", prefix.name));
            assert!(
                !parsed
                    .graph
                    .free_valence_topology()
                    .unwrap()
                    .sites
                    .is_empty()
            );
        }
    }
}
