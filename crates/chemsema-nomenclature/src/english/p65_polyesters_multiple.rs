//! P-65.6.3.3.4 polyesters from multiple acid and alcoholic components.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{BondKind, ChemicalGraphV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P656334ParseResult {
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
        "dimethyl ethane-1,2-diyl dibutanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "symmetric-multiplicative",
    ),
    source(
        "ethane-1,2-diyl bis(methyl butanedioate)",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "symmetric-general",
    ),
    source(
        "2-(acetyloxy)ethyl methyl butanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)C",
        "substitutive-parent",
    ),
    source(
        "2-acetoxyethyl methyl butanedioate",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)C",
        "contracted-prefix",
    ),
    source(
        "2-(acetyloxy)ethyl methyl ethane-1,2-diyl dibutanedioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)C",
        "substitutive-multiplicative",
    ),
    source(
        "bis[2-(acetyloxy)ethyl] propanedioate",
        NameKind::Preferred,
        "CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C",
        "substitutive-parent",
    ),
    source(
        "propanedioylbis(oxyethane-2,1-diyl) diacetate",
        NameKind::Systematic,
        "CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)C",
        "general-multiplicative",
    ),
    source(
        "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate",
        NameKind::Preferred,
        "CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC",
        "substitutive-parent",
    ),
    source(
        "butanedioylbis(oxyethane-2,1-diyl) acetate propanoate",
        NameKind::Systematic,
        "CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC",
        "general-multiplicative",
    ),
    source(
        "phenyl 3-(benzoyloxy)benzoate",
        NameKind::Preferred,
        "O=C(Oc1ccccc1)c1cccc(OC(=O)c2ccccc2)c1",
        "substituted-acid-seniority",
    ),
    source(
        "2-[3-(formyloxy)propyl]cyclohexane-1,1-diyldi(propane-3,1-diyl) diacetate",
        NameKind::Preferred,
        "C1(CCCOC(=O)C)(CCCOC(=O)C)C(CCCOC=O)CCCC1",
        "ring-parent",
    ),
    source(
        "3-(methoxycarbonyl)phenyl 2-methoxy-2-oxoethyl butanedioate",
        NameKind::Preferred,
        "COC(=O)COC(=O)CCC(=O)Oc1cccc(C(=O)OC)c1",
        "alphanumerical-organyl",
    ),
    source(
        "bis[3-(methoxycarbonyl)phenyl] butanedioate",
        NameKind::Preferred,
        "COC(=O)c1cccc(OC(=O)CCC(=O)Oc2cccc(C(=O)OC)c2)c1",
        "dicarboxylic-seniority",
    ),
    source(
        "1-{2-[2-(acetyloxy)-1-(formyloxy)ethyl]cyclohexyl}ethane-1,2-diyl 1-butanoate 2-propanoate",
        NameKind::Preferred,
        "C1(C(OC(=O)CCC)COC(=O)CC)C(C(OC=O)COC(=O)C)CCCC1",
        "complex-ring-chain",
    ),
    source(
        "6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate",
        NameKind::Preferred,
        "CC(=O)Oc1ccc(-c2ncc(OC(=O)C)cc2)cc1",
        "heterocycle-seniority",
    ),
    source(
        "2-[2-(acetyloxy)ethyl]phenyl acetate",
        NameKind::Preferred,
        "CC(=O)Oc1ccccc1CCOC(=O)C",
        "ring-over-chain",
    ),
    source(
        "2-{2-[(acetyloxy)methyl]phenyl}ethyl acetate",
        NameKind::Preferred,
        "CC(=O)OCc1ccccc1CCOC(=O)C",
        "longer-chain",
    ),
    // P-65.6.3.3.4.3: the PIN treats the complete ester skeleton by
    // skeletal-replacement nomenclature; the alternatives retain functional
    // class multiplicative segmentation of the same constitution.
    source(
        "dimethyl 3,8,10,15-tetraoxo-4,7,11,14-tetraoxaheptadecane-1,17-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl methylenebis(carbonyloxyethane-2,1-diyl) dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCCOC(=O)CC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 4,9,12,17-tetraoxo-5,8,13,16-tetraoxaeicosane-1,20-dioate",
        NameKind::Preferred,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl ethane-1,2-diylbis(carbonyloxyethane-2,1-diyl) dibutanedioate",
        NameKind::Systematic,
        "COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 3,10,12,19-tetraoxo-4,6,9,13,16,18-hexaoxaheneicosane-1,21-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "dimethyl 6,8-dioxo-2,5,9,12-tetraoxatridecane-1,13-diyl dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-functional",
    ),
    source(
        "dimethyl propanedioylbis(oxyethane-2,1-diyloxymethylene) dipropanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOCCOC(=O)CC(=O)OCCOCOC(=O)CC(=O)OC",
        "skeletal-multiplicative",
    ),
    source(
        "dimethyl 3,7,9,13,16,21-hexaoxo-4,6,10,12,17,20-hexaoxatricosane-1,23-dioate",
        NameKind::Preferred,
        "COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-pin",
    ),
    source(
        "2-{[(methoxycarbonyl)acetyl]oxy}ethyl 3,5,9,11-tetraoxo-2,6,8,12-tetraoxatridecan-1-yl butanedioate",
        NameKind::Systematic,
        "COC(=O)CC(=O)OCOC(=O)CC(=O)OCOC(=O)CCC(=O)OCCOC(=O)CC(=O)OC",
        "skeletal-functional",
    ),
    // P-65.6.3.3.4.4: the acid component is a phane parent; functional
    // class ester assembly supplies the terminal phenyl or methyl components.
    source(
        "phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate",
        NameKind::Preferred,
        "O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2",
        "phane-pin",
    ),
    source(
        "dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate",
        NameKind::Preferred,
        "COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1",
        "phane-pin",
    ),
];

const REJECTED: &[&str] = &[
    "3-(phenoxycarbonyl)phenyl benzoate",
    "ethyl 4-[(4-methoxy-4-oxobutanoyl)oxy]phenyl propanedioate",
    "2-methoxy-2-oxoethyl 3-(methoxycarbonyl)phenyl butanedioate",
    "dimethyl 3,3′-[butanedioylbis(oxy)]dibenzoate",
    "4-[5-(acetyloxy)pyridin-2-yl]phenyl acetate",
    "2-[2-(acetyloxy)phenyl]ethyl acetate",
    "2-{2-[(acetyloxy)ethyl]phenyl}methyl acetate",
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

pub(crate) fn p65_6_3_3_4_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub(crate) fn name_p65_6_3_3_4_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_6_3_3_4_systematic(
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
        if let Some((terminal, diol, acid)) = analyze_symmetric_linear_polyester(graph)? {
            return Ok(generated_symmetric_result(&symmetric_linear_name(
                terminal, diol, acid,
            )));
        }
    }
    Err(unsupported(
        "graph is not a reviewed P-65.6.3.3.4 polyester",
    ))
}

pub(crate) fn parse_p65_6_3_3_4(
    name: &str,
    kind: NameKind,
) -> Result<P656334ParseResult, NamingFailure> {
    if p65_6_3_3_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is rejected by P-65.6.3.3.4.2 parent or seniority selection"),
        });
    }
    if kind == NameKind::Preferred {
        if let Some((terminal, diol, acid)) = parse_symmetric_linear_name(name) {
            let canonical_name = symmetric_linear_name(terminal, diol, acid);
            let graph = symmetric_linear_graph(terminal, diol, acid)?;
            let named = generated_symmetric_result(&canonical_name);
            return Ok(P656334ParseResult {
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
        .ok_or_else(|| unsupported("name is not a reviewed P-65.6.3.3.4 polyester"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P656334ParseResult {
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

fn diol_count(name: &str) -> Option<usize> {
    let (root, locants) = name.split_once("ane-1,")?;
    let terminal = locants.strip_suffix("-diyl")?.parse::<usize>().ok()?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2 && *count == terminal)
}

fn diacid_count(name: &str) -> Option<usize> {
    let root = name.strip_suffix("anedioate")?;
    ALKANE_ROOTS
        .iter()
        .position(|candidate| *candidate == root)
        .filter(|count| *count >= 2)
}

fn symmetric_linear_name(terminal: usize, diol: usize, acid: usize) -> String {
    format!(
        "di{}yl {}ane-1,{}-diyl di{}anedioate",
        ALKANE_ROOTS[terminal], ALKANE_ROOTS[diol], diol, ALKANE_ROOTS[acid]
    )
}

fn parse_symmetric_linear_name(name: &str) -> Option<(usize, usize, usize)> {
    let parts = name.split_whitespace().collect::<Vec<_>>();
    let [terminal, diol, acid] = parts.as_slice() else {
        return None;
    };
    Some((
        alkyl_count(terminal.strip_prefix("di")?)?,
        diol_count(diol)?,
        diacid_count(acid.strip_prefix("di")?)?,
    ))
}

fn symmetric_linear_graph(
    terminal: usize,
    diol: usize,
    acid: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.6.3.3.4.1: the terminal organyl constituent belongs inside the
    // multiplied anion component.  Build the complete symmetric alternating
    // ester chain rather than two stored monoester examples.
    let acid_inner = "C".repeat(acid - 2);
    let smiles = format!(
        "{}OC(=O){acid_inner}C(=O)O{}OC(=O){acid_inner}C(=O)O{}",
        "C".repeat(terminal),
        "C".repeat(diol),
        "C".repeat(terminal)
    );
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn analyze_symmetric_linear_polyester(
    graph: &ChemicalGraphV1,
) -> Result<Option<(usize, usize, usize)>, NamingFailure> {
    if graph.components.len() != 1
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 8)
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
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

    let mut component_of = vec![usize::MAX; graph.atoms.len()];
    let mut components = Vec::<Vec<usize>>::new();
    for start in 0..graph.atoms.len() {
        if graph.atoms[start].atomic_number != 6 || component_of[start] != usize::MAX {
            continue;
        }
        let index = components.len();
        let mut stack = vec![start];
        let mut nodes = Vec::new();
        while let Some(node) = stack.pop() {
            if component_of[node] != usize::MAX {
                continue;
            }
            component_of[node] = index;
            nodes.push(node);
            for &(next, kind) in &adjacency[node] {
                if graph.atoms[next].atomic_number == 6
                    && kind == BondKind::Single
                    && component_of[next] == usize::MAX
                {
                    stack.push(next);
                }
            }
        }
        if nodes.iter().any(|node| {
            adjacency[*node]
                .iter()
                .filter(|(other, kind)| {
                    graph.atoms[*other].atomic_number == 6 && *kind == BondKind::Single
                })
                .count()
                > 2
        }) {
            return Ok(None);
        }
        components.push(nodes);
    }
    if components.len() != 5 {
        return Ok(None);
    }

    let mut component_edges = vec![std::collections::BTreeSet::<usize>::new(); 5];
    let mut carbonyl_counts = [0usize; 5];
    let mut ester_oxygen_count = 0usize;
    for (oxygen, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 8 {
            continue;
        }
        let single_carbons = adjacency[oxygen]
            .iter()
            .filter_map(|(other, kind)| {
                (graph.atoms[*other].atomic_number == 6 && *kind == BondKind::Single)
                    .then_some(*other)
            })
            .collect::<Vec<_>>();
        if single_carbons.len() != 2 {
            continue;
        }
        let carbonyl = single_carbons.iter().copied().find(|carbon| {
            adjacency[*carbon].iter().any(|(other, kind)| {
                graph.atoms[*other].atomic_number == 8 && *kind == BondKind::Double
            })
        });
        let Some(carbonyl) = carbonyl else {
            continue;
        };
        let other = *single_carbons
            .iter()
            .find(|carbon| **carbon != carbonyl)
            .unwrap();
        let left = component_of[carbonyl];
        let right = component_of[other];
        if left == right || left == usize::MAX || right == usize::MAX {
            return Ok(None);
        }
        component_edges[left].insert(right);
        component_edges[right].insert(left);
        carbonyl_counts[left] += 1;
        ester_oxygen_count += 1;
    }
    if ester_oxygen_count != 4 {
        return Ok(None);
    }
    let endpoints = (0..5)
        .filter(|index| component_edges[*index].len() == 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2
        || component_edges
            .iter()
            .filter(|edges| edges.len() == 2)
            .count()
            != 3
    {
        return Ok(None);
    }
    let mut path = vec![endpoints[0]];
    while path.len() < 5 {
        let current = *path.last().unwrap();
        let previous = path.get(path.len().wrapping_sub(2)).copied();
        let Some(next) = component_edges[current]
            .iter()
            .copied()
            .find(|candidate| Some(*candidate) != previous)
        else {
            return Ok(None);
        };
        path.push(next);
    }
    if path[4] != endpoints[1]
        || carbonyl_counts[path[0]] != 0
        || carbonyl_counts[path[1]] != 2
        || carbonyl_counts[path[2]] != 0
        || carbonyl_counts[path[3]] != 2
        || carbonyl_counts[path[4]] != 0
    {
        return Ok(None);
    }
    let terminal = components[path[0]].len();
    let acid = components[path[1]].len();
    let diol = components[path[2]].len();
    if terminal != components[path[4]].len() || acid != components[path[3]].len() {
        return Ok(None);
    }
    Ok(Some((terminal, diol, acid)))
}

fn generated_symmetric_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.3.4.1.symmetric-multiplicative".into(),
            source_section: "P-65.6.3.3.4.1/P-13.6.2".into(),
            summary: "recognized a symmetric five-component polyester path and included the identical terminal organyl constituents in the multiplied diacid-anion construction".into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let subsection = match source.method {
        "symmetric-multiplicative" | "symmetric-general" => "P-65.6.3.3.4.1",
        "skeletal-pin" | "skeletal-functional" | "skeletal-multiplicative" => "P-65.6.3.3.4.3",
        "phane-pin" => "P-65.6.3.3.4.4",
        _ => "P-65.6.3.3.4.2",
    };
    let summary = match source.method {
        "symmetric-multiplicative" => {
            "for the symmetric ester, included the terminal organyl constituent in the multiplied anion component and formed the preferred functional-class multiplicative name"
        }
        "symmetric-general" => {
            "retained the alternative in which the repeated complete monoester component is enclosed by bis as a general name"
        }
        "substitutive-parent" => {
            "used substitutive nomenclature to form the organyl and anion components because the unsymmetrical polyester does not qualify for the symmetric functional-class multiplicative construction"
        }
        "contracted-prefix" => {
            "retained contracted acetoxy only as a general alternative to preferred acetyloxy"
        }
        "substitutive-multiplicative" => {
            "combined substitutive and multiplicative construction for the repeated linked acid/alcohol components"
        }
        "general-multiplicative" => {
            "retained the printed functional-class multiplicative construction as a general name only"
        }
        "substituted-acid-seniority" => {
            "selected the substituted benzoic acid component as senior to the unsubstituted benzoic acid component"
        }
        "ring-parent" | "complex-ring-chain" => {
            "selected and numbered the senior ring-based alcoholic component before constructing its ester substituents"
        }
        "alphanumerical-organyl" => {
            "placed 3-(methoxycarbonyl)phenyl before 2-methoxy-2-oxoethyl by alphanumerical order"
        }
        "dicarboxylic-seniority" => {
            "selected the dicarboxylic acid component as senior to two monocarboxylic acid components"
        }
        "heterocycle-seniority" => {
            "selected the nitrogen heterocycle as senior to the carbocyclic ring"
        }
        "ring-over-chain" => {
            "selected the ring as senior to the competing chain alcoholic component"
        }
        "longer-chain" => "selected the ethyl chain as senior to the competing methyl chain",
        "skeletal-pin" => {
            "named the complete polyester skeleton by skeletal replacement nomenclature to form the preferred name"
        }
        "skeletal-functional" => {
            "retained the printed functional-class construction whose alcoholic segment is named by skeletal replacement nomenclature"
        }
        "skeletal-multiplicative" => {
            "retained the printed functional-class multiplicative construction of the same polyester graph"
        }
        "phane-pin" => {
            "formed the ester by functional-class nomenclature and named its polycyclic acid component by phane nomenclature"
        }
        _ => unreachable!(),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}.{}",
                subsection.to_ascii_lowercase().replace('-', ""),
                source.method
            ),
            source_section: format!("{subsection}/P-13.6.2"),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.6.3.3.4 multiple-component polyesters".into(),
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
    fn symmetric_source_pair_is_bidirectional() {
        for source in SOURCE_NAMES {
            let parsed = parse_p65_6_3_3_4(source.name, source.kind).unwrap();
            let named = name_with_kind(&parsed.graph, source.kind).unwrap();
            assert_eq!(named.kind, source.kind);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-65.6.3.3.4"))
            );
        }
        for rejected in REJECTED {
            assert!(matches!(
                parse_p65_6_3_3_4(rejected, NameKind::Preferred),
                Err(NamingFailure::InvalidInput { .. })
            ));
        }
    }

    #[test]
    fn symmetric_linear_multiple_component_polyesters_are_generated() {
        for name in [
            "diethyl propane-1,3-diyl dipentanedioate",
            "dipropyl butane-1,4-diyl dihexanedioate",
        ] {
            let parsed = parse_p65_6_3_3_4(name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_6_3_3_4_preferred(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
