//! P-65.6.3.3.2 polyesters derived from one acid component.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656332ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    source(
        "dimethyl butanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OC",
        "fully-esterified",
    ),
    source(
        "dimethyl succinate",
        NameKind::Retained,
        "COC(=O)CCC(=O)OC",
        "retained-acid",
    ),
    source(
        "ethyl methyl propanedioate",
        NameKind::Preferred,
        "CCOC(=O)CC(=O)OC",
        "fully-esterified",
    ),
    source(
        "ethyl methyl malonate",
        NameKind::Retained,
        "CCOC(=O)CC(=O)OC",
        "retained-acid",
    ),
    source(
        "ethyl methyl butanedioate",
        NameKind::Preferred,
        "CCOC(=O)CCC(=O)OC",
        "fully-esterified",
    ),
    source(
        "trimethyl butane-1,1,3-tricarboxylate",
        NameKind::Preferred,
        "CC(C(=O)OC)CC(C(=O)OC)C(=O)OC",
        "fully-esterified",
    ),
    source(
        "1,1-diethyl 3-methyl butane-1,1,3-tricarboxylate",
        NameKind::Preferred,
        "CC(C(=O)OC)CC(C(=O)OCC)C(=O)OCC",
        "fully-esterified",
    ),
    source(
        "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate",
        NameKind::Preferred,
        "COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]",
        "fully-esterified",
    ),
    source(
        "4-[(3-ethoxy-3-oxopropanoyl)oxy]phenyl methyl butanedioate",
        NameKind::Preferred,
        "CCOC(=O)CC(=O)Oc1ccc(OC(=O)CCC(=O)OC)cc1",
        "parent-selection",
    ),
    source(
        "dimethyl 3,3′-oxydibenzoate",
        NameKind::Preferred,
        "COC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1",
        "multiplicative-1",
    ),
    source(
        "3,3′-oxybis(methyl benzoate)",
        NameKind::Systematic,
        "COC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1",
        "multiplicative-2",
    ),
    source(
        "ethyl methyl 3,3′-oxydibenzoate",
        NameKind::Preferred,
        "CCOC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1",
        "multiplicative-1",
    ),
    source(
        "dimethyl butanedioylbis(oxy-2,1-phenylene)dibutanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
        "multiplicative-1",
    ),
    source(
        "butanedioylbis(oxy-2,1-phenylene) bis(methyl butanedioate)",
        NameKind::Systematic,
        "COC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)Oc1ccccc1OC(=O)CCC(=O)OC",
        "multiplicative-2",
    ),
    source(
        "methyl 2-chloro-5-[3-(ethoxycarbonyl)phenoxy]benzoate",
        NameKind::Preferred,
        "COC(=O)c1c(Cl)cc(Oc2cccc(C(=O)OCC)c2)c1",
        "substitutive-parent",
    ),
    source(
        "1′-ethyl 1-methyl 6-chloro-3,3′-oxydibenzoate",
        NameKind::Systematic,
        "COC(=O)c1c(Cl)cc(Oc2cccc(C(=O)OCC)c2)c1",
        "general-multiplicative",
    ),
];

const REJECTED: &[&str] = &[
    "ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate",
    "bis{2-[(4-methoxy-4-oxobutanoyl)oxy]phenyl} butanedioate",
    "ethyl 3-[4-chloro-3-(methoxycarbonyl)phenoxy]benzoate",
];

const fn source(
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind,
        smiles,
        method,
    }
}

pub(crate) fn p65_6_3_3_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_3_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

pub(crate) fn name_p65_6_3_3_2_retained(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Retained)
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
        if let Some((acid_carbons, alcohols)) = analyze_linear_diester(graph)? {
            return Ok(generated_diester_result(&linear_diester_name(
                acid_carbons,
                alcohols,
            )));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.2 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_2(
    name: &str,
    kind: NameKind,
) -> Result<P656332ParseResult, NamingFailure> {
    if p65_6_3_3_2_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is rejected by P-65.6.3.3.2 parent/multiplicative selection"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((acid_carbons, alcohols)) = parse_linear_diester_name(name) {
            let canonical_name = linear_diester_name(acid_carbons, alcohols);
            if canonical_name != name {
                return Err(invalid(format!(
                    "{name} is not in canonical P-65.6.3.3.2 organyl order; use {canonical_name}"
                )));
            }
            let graph = linear_diester_graph(acid_carbons, alcohols)?;
            let named = generated_diester_result(&canonical_name);
            return Ok(P656332ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.2 polyester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656332ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn alkyl_count(name: &str) -> Option<usize> {
    let root = name.strip_suffix("yl")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count > 0)
}

fn acid_chain_count(name: &str) -> Option<usize> {
    let root = name.strip_suffix("anedioate")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)
}

fn linear_diester_name(acid_carbons: usize, mut alcohols: [usize; 2]) -> String {
    let mut organyl = alcohols.map(|count| format!("{}yl", ALKANE_ROOTS[count]));
    organyl.sort();
    alcohols.sort();
    let alcohol_part = if alcohols[0] == alcohols[1] {
        format!("di{}", organyl[0])
    } else {
        format!("{} {}", organyl[0], organyl[1])
    };
    format!("{alcohol_part} {}anedioate", ALKANE_ROOTS[acid_carbons])
}

fn parse_linear_diester_name(name: &str) -> Option<(usize, [usize; 2])> {
    let parts = name.split_whitespace().collect::<Vec<_>>();
    match parts.as_slice() {
        [organyl, acid] => {
            let alkyl = alkyl_count(organyl.strip_prefix("di")?)?;
            Some((acid_chain_count(acid)?, [alkyl, alkyl]))
        }
        [left, right, acid] => Some((
            acid_chain_count(acid)?,
            [alkyl_count(left)?, alkyl_count(right)?],
        )),
        _ => None,
    }
}

fn linear_diester_graph(
    acid_carbons: usize,
    alcohols: [usize; 2],
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.3.2: both acid hydroxy groups are independently replaced by
    // the parsed monovalent organyl components.
    let smiles = format!(
        "{}OC(=O){}C(=O)O{}",
        "C".repeat(alcohols[0]),
        "C".repeat(acid_carbons - 2),
        "C".repeat(alcohols[1])
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn analyze_linear_diester(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, [usize; 2])>, NamingFailure> {
    if graph.components.len() != 1 || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.free_valence_topology().map_or(true, |f| !f.sites.is_empty())
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 8)
                || atom.formal_charge != 0
                || atom.isotope.is_some()
                || atom.radical != crate::graph::RadicalState::None
        })
    {
        return Ok(None);
    }
    let ids = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = ids[bond.atoms[0].as_str()];
        let right = ids[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    let mut esters = Vec::new();
    for (center, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxo = adjacency[center]
            .iter()
            .filter(|(other, kind)| {
                graph.atoms[*other].atomic_number == 8 && *kind == BondKind::Double
            })
            .count();
        let alkoxy = adjacency[center]
            .iter()
            .filter_map(|(oxygen, kind)| {
                if graph.atoms[*oxygen].atomic_number != 8 || *kind != BondKind::Single {
                    return None;
                }
                let carbons = adjacency[*oxygen]
                    .iter()
                    .filter_map(|(other, other_kind)| {
                        (*other != center
                            && graph.atoms[*other].atomic_number == 6
                            && *other_kind == BondKind::Single)
                            .then_some(*other)
                    })
                    .collect::<Vec<_>>();
                (carbons.len() == 1).then(|| (*oxygen, carbons[0]))
            })
            .collect::<Vec<_>>();
        if oxo == 1 && alkoxy.len() == 1 {
            esters.push((center, alkoxy[0].0, alkoxy[0].1));
        }
    }
    if esters.len() != 2 {
        return Ok(None);
    }
    // P-65.6.3.3.2/P-13.6.2: two independent monovalent hydroxylic
    // components cannot be one shared ring oxygen of a cyclic anhydride.
    if esters[0].1==esters[1].1 {return Ok(None);}

    fn carbon_component(
        graph: &ChemicalGraphV1,
        adjacency: &[Vec<(usize, BondKind)>],
        start: usize,
        blocked: Option<usize>,
    ) -> Option<std::collections::HashSet<usize>> {
        let mut stack = vec![start];
        let mut seen = std::collections::HashSet::new();
        while let Some(node) = stack.pop() {
            if Some(node) == blocked || !seen.insert(node) {
                continue;
            }
            if graph.atoms[node].atomic_number != 6 {
                return None;
            }
            for &(next, kind) in &adjacency[node] {
                if Some(next) != blocked
                    && graph.atoms[next].atomic_number == 6
                    && kind == BondKind::Single
                    && !seen.contains(&next)
                {
                    stack.push(next);
                }
            }
        }
        Some(seen)
    }

    let Some(acid) = carbon_component(graph, &adjacency, esters[0].0, None)
        .filter(|nodes| nodes.contains(&esters[1].0))
    else {
        return Ok(None);
    };
    if acid.len() < 2
        || acid.iter().any(|node| {
            adjacency[*node]
                .iter()
                .filter(|(other, kind)| acid.contains(other) && *kind == BondKind::Single)
                .count()
                > 2
        })
    {
        return Ok(None);
    }
    let mut alcohols = [0usize; 2];
    let mut covered=acid.clone();
    let carbon_degree=|node:usize,nodes:&std::collections::HashSet<usize>|adjacency[node].iter()
        .filter(|(other,kind)|nodes.contains(other)&&*kind==BondKind::Single).count();
    // P-65.1.2/P-65.6.3.3.2: the actual acid is an unbranched,
    // saturated carbon path, with the two ester carbonyls as its ends.
    if acid.iter().map(|&i|carbon_degree(i,&acid)).sum::<usize>()!=2*(acid.len()-1)
        || acid.iter().any(|&i| {
            let endpoint=i==esters[0].0||i==esters[1].0;
            carbon_degree(i,&acid)!=if endpoint {1}else{2}
                ||graph.atoms[i].implicit_hydrogens!=if endpoint {0}else{2}
        }) {return Ok(None);}
    let mut oxygens=std::collections::HashSet::new();
    for &(center,carrier,_) in &esters {
        if adjacency[carrier].len()!=2||graph.atoms[carrier].implicit_hydrogens!=0 {return Ok(None);}
        let oxo=adjacency[center].iter().find_map(|&(other,kind)|
            (graph.atoms[other].atomic_number==8&&kind==BondKind::Double).then_some(other)).unwrap();
        if adjacency[oxo].len()!=1||graph.atoms[oxo].implicit_hydrogens!=0
            ||!oxygens.insert(oxo)||!oxygens.insert(carrier) {return Ok(None);}
    }
    for (index, (_, oxygen, first)) in esters.iter().enumerate() {
        let component = carbon_component(graph, &adjacency, *first, Some(*oxygen))
            .ok_or_else(|| invalid("P-65.6.3.3.2 alcohol component is not carbon-only"))?;
        if !component.is_disjoint(&covered) || component.iter().any(|node| {
            adjacency[*node]
                .iter()
                .filter(|(other, kind)| component.contains(other) && *kind == BondKind::Single)
                .count()
                > 2
        }) {
            return Ok(None);
        }
        // P-13.6.2: each organyl is a separate complete saturated chain
        // attached through its terminal carbon, not a recount of the acid.
        if component.iter().map(|&i|carbon_degree(i,&component)).sum::<usize>()!=2*(component.len()-1)
            ||carbon_degree(*first,&component)>1
            ||component.iter().any(|&i|graph.atoms[i].implicit_hydrogens as usize
                !=4-carbon_degree(i,&component)-usize::from(i==*first)) {return Ok(None);}
        covered.extend(component.iter().copied());
        alcohols[index] = component.len();
    }
    // P-12/P-13.6.2: all original atoms/bonds must belong to the proved
    // components. Extra OH, multiple bonds or cyclic reconnections cannot vanish.
    covered.extend(oxygens);
    if covered.len()!=graph.atoms.len() || graph.bonds.iter().any(|bond| {
        bond.kind!=BondKind::Single && !(bond.kind==BondKind::Double
            && esters.iter().any(|(center,_,_)|bond.atoms.iter().any(|id|id==&graph.atoms[*center].id)
                && bond.atoms.iter().any(|id|graph.atoms[ids[id.as_str()]].atomic_number==8)))
    }) {return Ok(None);}
    Ok(Some((acid.len(), alcohols)))
}

fn generated_diester_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.3.2.fully-esterified".into(),
            source_section: "P-65.6.3.3.2/P-13.6.2/P-14.5".into(),
            summary: "identified one linear dibasic acid component, cited its two monovalent organyl components alphanumerically, and used di for identical components".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let summary = match source.method {
        "fully-esterified" => {
            "cited all hydroxylic organyl components before the one acid-component anion; identical organyl groups take multiplicative prefixes and different groups use alphanumerical order"
        }
        "retained-acid" => {
            "retained an authorized acid-derived anion name as a nonpreferred retained alternative"
        }
        "parent-selection" => {
            "selected the source parent with more substituents and respected the preference of butanedioic over propanedioic acid"
        }
        "multiplicative-1" => {
            "used preferred method (1), citing every hydroxylic organyl component before the multiplied acid-component name"
        }
        "multiplicative-2" => {
            "retained method (2) as a general alternative because the two hydroxylic organyl components are identical"
        }
        "substitutive-parent" => {
            "named the nonqualifying polyester as a monoester with the remaining ester component expressed substitutively on the parent having more substituents"
        }
        "general-multiplicative" => {
            "retained the printed multiplicative construction only as a general name"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.6.3.3.2.{}", source.method),
            source_section: "P-65.6.3.3.2/P-13.6.2/P-14.5".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.2 polyesters from one acid component".into(),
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
    fn independent_diester_components_cannot_overlap_or_drop_other_atoms() {
        for smiles in [
            "O=C1OC(=O)C(O)C1", // shared anhydride oxygen and acid path
            "O=C1OCCOC1=O", // one connected divalent alcohol, not two arms
            "COC(=O)C(O)CC(=O)OC", // an OH cannot be discarded
            "COC(=O)C=CC(=O)OC", // a multiple bond cannot become saturated
            "COC(=O)[13CH2]CC(=O)OC", // isotope information is structural
        ] {
            let graph=crate::smiles::parse_smiles(smiles).unwrap();
            assert!(analyze_linear_diester(&graph).unwrap().is_none(),"{smiles}");
        }
        for (smiles,acid,mut alcohols) in [
            ("COC(=O)CCC(=O)OC",4,[1,1]),
            ("CCOC(=O)CC(=O)OC",3,[1,2]),
        ] {
            let graph=crate::smiles::parse_smiles(smiles).unwrap();
            let (actual,mut arms)=analyze_linear_diester(&graph).unwrap().unwrap();
            arms.sort_unstable();alcohols.sort_unstable();assert_eq!((actual,arms),(acid,alcohols));
        }
    }

    #[test]
    fn all_displayed_names_and_rejections_are_executable() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_2(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert_eq!(
                name_with_kind(&parsed.graph, source.kind).unwrap().name,
                source.name
            );
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_3_2(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn linear_diesters_are_generated_and_ordered() {
        for name in [
            "diethyl pentanedioate",
            "ethyl propyl hexanedioate",
            "butyl methyl heptanedioate",
        ] {
            let parsed = parse_p65_6_3_3_2(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_2_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
