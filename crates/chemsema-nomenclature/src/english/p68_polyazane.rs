use super::p67_polyacid_derivatives::GraphBuilder;
use super::orthography::basic_multiplicative_prefix;
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P68314ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    structure: Structure,
    section: &'static str,
    kind: NameKind,
}

#[derive(Clone, Copy)]
enum Structure {
    Smiles(&'static str),
    Fragment(Fragment),
}

#[derive(Clone, Copy)]
enum Fragment {
    Triazan1Yl,
    Triaza2En1Yl,
    Tetraazan1Yl,
}

const SPECS: &[Spec] = &[
    // P-68.3.1.4.1, PDF p. 760: an acyclic saturated nitrogen chain is
    // a numerical-prefix + azane parent; the final a of the prefix remains.
    pin_smiles("1-methyltriazane", "CNNN", "P-68.3.1.4.1"),
    pin_smiles("1,2-dimethyltetraazane", "CNN(C)NN", "P-68.3.1.4.1"),
    pin_fragment("triazan-1-yl", Fragment::Triazan1Yl, "P-68.3.1.4.1"),
    pin_fragment("triaza-2-en-1-yl", Fragment::Triaza2En1Yl, "P-68.3.1.4.1"),
    pin_fragment("tetraazan-1-yl", Fragment::Tetraazan1Yl, "P-68.3.1.4.1"),
    pin_smiles(
        "4-(triaza-2-en-1-yl)benzoic acid",
        "N=NNc1ccc(C(=O)O)cc1",
        "P-68.3.1.4.1",
    ),
    pin_smiles(
        "ethyl (tetraazan-1-yl)acetate",
        "NNNNCC(=O)OCC",
        "P-68.3.1.4.1",
    ),
    // P-68.3.1.4.2, PDF pp. 760-761: diazoamino structures are named
    // substitutively as triazene derivatives, not with diazoamino.
    pin_smiles(
        "3-methyl-1,3-diphenyltriaz-1-ene",
        "CN(c1ccccc1)N=Nc1ccccc1",
        "P-68.3.1.4.2",
    ),
    pin_smiles(
        "1,3-diphenyltriaz-1-ene",
        "c1ccccc1NN=Nc1ccccc1",
        "P-68.3.1.4.2",
    ),
    pin_smiles(
        "1,3-di(naphthalen-2-yl)triaz-1-ene",
        "c1ccc2ccccc2c1NN=Nc1ccc2ccccc2c1",
        "P-68.3.1.4.2",
    ),
];

const REJECTED: &[&str] = &[
    "triazano",
    "triazeno",
    "4-(triaza-2-eno)benzoic acid",
    "ethyl tetraazanoacetate",
    "diazoamino",
    "N-methyldiazoaminobenzene",
    "diazoaminobenzene",
    "2,2′-diazoaminonaphthalene",
];

pub fn p68_3_1_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_3_1_4_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn name_p68_3_1_4_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(name) = polyazane_parent_name(graph)? {
        return Ok(polyazane_result(&name));
    }
    for spec in SPECS.iter().filter(|spec| spec.kind == NameKind::Preferred) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    Err(unsupported(
        "not a graph-backed P-68.3.1.4 polyazane structure",
    ))
}

pub fn parse_p68_3_1_4(name: &str) -> Result<P68314ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.3.1.4 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!(
            "P-68.3.1.4 explicitly rejects the name `{name}`"
        )));
    }
    if let Some(graph) = parse_polyazane_parent_name(name) {
        let named = name_p68_3_1_4_preferred(&graph)?;
        return Ok(P68314ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Preferred,
        });
    }
    let spec = SPECS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| unsupported("not a P-68.3.1.4 source name"))?;
    let graph = spec_graph(spec)?;
    let named = name_p68_3_1_4_preferred(&graph)?;
    Ok(P68314ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: spec.kind,
    })
}

/// P-68.3.1.4.1, PDF p. 760: saturated acyclic nitrogen chains use
/// numerical-prefix + `azane`, retaining the final `a`; methyl locants are
/// assigned from the end giving the lowest locant sequence.  This recognizes
/// the graph rule rather than only the two printed methylated examples.
fn polyazane_parent_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    if graph
        .bonds
        .iter()
        .any(|bond| bond.kind != BondKind::Single)
    {
        return Ok(None);
    }
    let nitrogens = graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.atomic_number == 7)
        .map(|(index, _)| index)
        .collect::<Vec<_>>();
    if !(3..=20).contains(&nitrogens.len())
        || graph
            .atoms
            .iter()
            .any(|atom| !matches!(atom.atomic_number, 6 | 7))
    {
        return Ok(None);
    }
    let index_by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut adjacency = vec![Vec::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = index_by_id[bond.atoms[0].as_str()];
        let right = index_by_id[bond.atoms[1].as_str()];
        adjacency[left].push(right);
        adjacency[right].push(left);
    }
    for (index, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number == 6
            && (atom.implicit_hydrogens != 3
                || adjacency[index].len() != 1
                || graph.atoms[adjacency[index][0]].atomic_number != 7)
        {
            return Ok(None);
        }
    }
    let endpoints = nitrogens
        .iter()
        .copied()
        .filter(|index| {
            adjacency[*index]
                .iter()
                .filter(|neighbor| graph.atoms[**neighbor].atomic_number == 7)
                .count()
                == 1
        })
        .collect::<Vec<_>>();
    if endpoints.len() != 2 {
        return Ok(None);
    }
    let mut order = Vec::with_capacity(nitrogens.len());
    let mut previous = None;
    let mut current = endpoints[0];
    loop {
        order.push(current);
        let next = adjacency[current].iter().copied().find(|neighbor| {
            graph.atoms[*neighbor].atomic_number == 7 && Some(*neighbor) != previous
        });
        let Some(next) = next else { break };
        previous = Some(current);
        current = next;
    }
    if order.len() != nitrogens.len() {
        return Ok(None);
    }
    let mut locants = Vec::new();
    for (position, index) in order.iter().copied().enumerate() {
        let methyl_count = adjacency[index]
            .iter()
            .filter(|neighbor| graph.atoms[**neighbor].atomic_number == 6)
            .count();
        let base_hydrogens = if position == 0 || position + 1 == order.len() {
            2
        } else {
            1
        };
        if methyl_count > base_hydrogens
            || graph.atoms[index].implicit_hydrogens as usize
                != base_hydrogens - methyl_count
        {
            return Ok(None);
        }
        locants.extend(std::iter::repeat_n(position + 1, methyl_count));
    }
    let reverse = locants
        .iter()
        .rev()
        .map(|locant| order.len() + 1 - locant)
        .collect::<Vec<_>>();
    if reverse < locants {
        locants = reverse;
    }
    let Some(parent) = polyazane_parent(order.len()) else {
        return Ok(None);
    };
    if locants.is_empty() {
        return Ok(Some(parent));
    }
    let multiplier = if locants.len() == 1 {
        ""
    } else {
        let Some(multiplier) = basic_multiplicative_prefix(locants.len()) else {
            return Ok(None);
        };
        multiplier
    };
    let locant_text = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    Ok(Some(format!("{locant_text}-{multiplier}methyl{parent}")))
}

fn parse_polyazane_parent_name(name: &str) -> Option<ChemicalGraphV1> {
    for length in 3..=20 {
        let parent = polyazane_parent(length)?;
        if name == parent {
            return polyazane_graph(length, &[]);
        }
        let Some(prefix) = name.strip_suffix(&parent) else {
            continue;
        };
        let (locants, substituent) = prefix.rsplit_once('-')?;
        let parsed_locants = locants
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        let expected = if parsed_locants.len() == 1 {
            "methyl".to_string()
        } else {
            format!(
                "{}methyl",
                basic_multiplicative_prefix(parsed_locants.len())?
            )
        };
        if substituent == expected {
            if let Some(graph) = polyazane_graph(length, &parsed_locants) {
                return Some(graph);
            }
        }
    }
    None
}

fn polyazane_parent(length: usize) -> Option<String> {
    Some(format!("{}azane", basic_multiplicative_prefix(length)?))
}

fn polyazane_graph(length: usize, locants: &[usize]) -> Option<ChemicalGraphV1> {
    let mut methyl_counts = vec![0usize; length];
    for &locant in locants {
        let count = methyl_counts.get_mut(locant.checked_sub(1)?)?;
        *count += 1;
    }
    if methyl_counts.iter().enumerate().any(|(index, count)| {
        *count > if index == 0 || index + 1 == length { 2 } else { 1 }
    }) {
        return None;
    }
    let mut builder = GraphBuilder::default();
    let nitrogens = (0..length)
        .map(|index| {
            let base_hydrogens = if index == 0 || index + 1 == length {
                2
            } else {
                1
            };
            builder.add_atom(
                7,
                (base_hydrogens - methyl_counts[index]) as u8,
                0,
                &format!("n{}", index + 1),
            )
        })
        .collect::<Vec<_>>();
    for pair in nitrogens.windows(2) {
        builder.connect(&pair[0], &pair[1], BondKind::Single);
    }
    for (index, count) in methyl_counts.into_iter().enumerate() {
        for branch in 0..count {
            let methyl = builder.add_atom(6, 3, 0, &format!("m{}-{branch}", index + 1));
            builder.connect(&nitrogens[index], &methyl, BondKind::Single);
        }
    }
    Some(builder.finish())
}

fn polyazane_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-68.3.1.4.1".into(),
            source_section: "P-68.3.1.4.1".into(),
            summary: "formed and numbered the complete saturated acyclic nitrogen chain as a polyazane parent".into(),
        }],
        warnings: Vec::new(),
    }
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    match spec.structure {
        Structure::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "{} source structure `{}` could not be represented: {message}",
                spec.section, spec.name
            ))
        }),
        Structure::Fragment(fragment) => Ok(fragment_graph(fragment)),
    }
}

fn fragment_graph(fragment: Fragment) -> ChemicalGraphV1 {
    let (hydrogens, bonds) = match fragment {
        Fragment::Triazan1Yl => (&[2, 1, 1][..], &[BondKind::Single, BondKind::Single][..]),
        Fragment::Triaza2En1Yl => (&[1, 0, 1][..], &[BondKind::Double, BondKind::Single][..]),
        Fragment::Tetraazan1Yl => (
            &[2, 1, 1, 1][..],
            &[BondKind::Single, BondKind::Single, BondKind::Single][..],
        ),
    };
    let mut b = GraphBuilder::default();
    let atoms = hydrogens
        .iter()
        .enumerate()
        .map(|(index, hydrogens)| b.add_atom(7, *hydrogens, 0, &format!("n{}", index + 1)))
        .collect::<Vec<_>>();
    for (index, bond) in bonds.iter().enumerate() {
        b.connect(&atoms[index], &atoms[index + 1], *bond);
    }
    let mut graph = b.finish();
    let atom_id = atoms.last().expect("polyazane prefix is nonempty").clone();
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .expect("polyazane attachment atom exists")
        .radical = RadicalState::Doublet;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom_id,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .expect("polyazane attachment atom exists");
    graph
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary: match spec.section {
                "P-68.3.1.4.1" => "formed the polyazane parent or P-29 prefix while retaining the final a before azane",
                _ => "named the diazoamino connectivity substitutively as a triazene derivative",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

const fn pin_smiles(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Smiles(smiles),
        section,
        kind: NameKind::Preferred,
    }
}

const fn pin_fragment(name: &'static str, fragment: Fragment, section: &'static str) -> Spec {
    Spec {
        name,
        structure: Structure::Fragment(fragment),
        section,
        kind: NameKind::Preferred,
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-68.3.1.4 polyazanes and diazoamino compounds".into(),
    }
}
