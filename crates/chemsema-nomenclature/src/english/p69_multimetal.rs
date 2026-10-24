use super::fundamentals::basic_numerical_term;
use super::p69_multicenter::V2Builder;
use super::p69_seniority::{
    p69_5_1_senior_element, p69_5_2_additive_central_atom, p69_5_3_parent_element,
    p69_class1_metal_atomic_numbers, p69_class1_metal_name, p69_class1_metal_symbol,
};
use crate::graph::BondKind;
use crate::graph_v2::ChemicalGraphV2;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P695ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Source {
    Dimercury,
    MercuryAntimony,
    BismuthLead,
    BismuthGermanium,
    LeadTin,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    source: Source,
    section: &'static str,
    kind: NameKind,
}

const SPECS: &[Spec] = &[
    spec(
        "1-[4-(dimethylarsanyl)pyridin-3-yl]-2-hydroxido-μ-thiophene-2,5-diyl-dimercury",
        Source::Dimercury,
        "P-69.5.1",
        NameKind::Systematic,
    ),
    spec(
        "[4-(diphenylstibanyl)phenyl](phenyl)mercury",
        Source::MercuryAntimony,
        "P-69.5.2",
        NameKind::Systematic,
    ),
    spec(
        "diphenyl[3-(triethylplumbyl)propyl]bismuthane",
        Source::BismuthLead,
        "P-69.5.3",
        NameKind::Preferred,
    ),
    spec(
        "germylbismuthane",
        Source::BismuthGermanium,
        "P-69.5.3",
        NameKind::Systematic,
    ),
    spec(
        "plumbanetetrayltetrakis(stannane)",
        Source::LeadTin,
        "P-69.5.3",
        NameKind::Systematic,
    ),
];

pub fn p69_5_source_names() -> Vec<&'static str> {
    SPECS.iter().map(|spec| spec.name).collect()
}

pub fn name_p69_5_graph_v2(
    graph: &ChemicalGraphV2,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_5_graph_v2(graph, kind))
        .into_result(|| {
            unsupported(
                "no P-69.5 source or supported generated name for this graph and requested kind",
            )
        })
}

pub(crate) fn attempt_p69_5_graph_v2(
    graph: &ChemicalGraphV2,
    request: NameKind,
) -> crate::family::FamilyAttempt<NamingResult> {
    // P-12.1/.4: general use permits a general, preferred or retained form.
    // This is a request policy inside one family, not an inter-family PIN rank.
    let permitted = if request == NameKind::Systematic {
        &[
            NameKind::Systematic,
            NameKind::Preferred,
            NameKind::Retained,
        ][..]
    } else {
        std::slice::from_ref(&request)
    };
    let mut failures = Vec::new();
    for &kind in permitted {
        match recognize_p69_5_graph_v2(graph, kind) {
            Ok(Some(named)) => return crate::family::FamilyAttempt::Owned(Ok(named)),
            Ok(None) => {}
            Err(error) => failures.push(error),
        }
    }
    if failures.is_empty() {
        crate::family::FamilyAttempt::NotApplicable
    } else if failures.len() == 1 {
        crate::family::FamilyAttempt::Owned(Err(failures.pop().unwrap()))
    } else {
        crate::family::FamilyAttempt::Owned(Err(NamingFailure::Unresolved {
            message: "recognized family has no qualified permitted construction".into(),
            rule_area: "P-12.4/P-69.5".into(),
            causes: failures,
        }))
    }
}

// P-69.5/P-12.4: match the full structure before category qualification.
fn recognize_p69_5_graph_v2(
    graph: &ChemicalGraphV2,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let mut recognized = false;
    for spec in SPECS {
        let source = source_graph(spec.source);
        if graph != &source && !graph.is_isomorphic_to(&source).map_err(invalid)? {
            continue;
        }
        recognized = true;
        if spec.kind == kind {
            return Ok(Some(result(spec)));
        }
    }
    let generated = if let Some(name) = binary_class1_carbonyl_name(graph)? {
        Some(binary_class1_result(&name))
    } else if let Some(name) = class1_class2_phenyl_name(graph)? {
        Some(class1_class2_result(&name))
    } else {
        binary_class2_hydride_name(graph)?.map(|name| binary_class2_result(&name))
    };
    if let Some(named) = generated {
        recognized = true;
        if kind == NameKind::Systematic {
            return Ok(Some(named));
        }
    }
    if recognized {
        return Err(unsupported(
            "recognized P-69.5 structure has no supported name in the requested category",
        ));
    }
    Ok(None)
}

pub fn parse_p69_5_name_v2(name: &str) -> Result<P695ParseResultV2, NamingFailure> {
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec);
        return Ok(P695ParseResultV2 {
            graph: source_graph(spec.source),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: spec.kind,
        });
    }
    if let Some(graph) = parse_binary_class1_carbonyl_name(name) {
        let named = name_p69_5_graph_v2(&graph, NameKind::Systematic)?;
        return Ok(P695ParseResultV2 {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    if let Some(graph) = parse_binary_class2_hydride_name(name) {
        let named = name_p69_5_graph_v2(&graph, NameKind::Systematic)?;
        return Ok(P695ParseResultV2 {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    if let Some(graph) = parse_class1_class2_phenyl_name(name) {
        let named = name_p69_5_graph_v2(&graph, NameKind::Systematic)?;
        return Ok(P695ParseResultV2 {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    Err(unsupported("not a P-69.5 source or generated binary name"))
}

/// P-69.5.1 and Red Book IR-9.2.5: two different class-(1) central atoms
/// are ordered by the Element Sequence Table. The less senior atom is central
/// locant 1 and is cited first; the more senior atom is locant 2 and is cited
/// last. Explicit carbonyl distributions and the direct central-atom bond are
/// retained in the name.
fn binary_class1_carbonyl_name(graph: &ChemicalGraphV2) -> Result<Option<String>, NamingFailure> {
    let metals = graph
        .atoms
        .iter()
        .filter(|atom| p69_class1_metal_name(atom.atomic_number).is_some())
        .collect::<Vec<_>>();
    if metals.len() != 2 || metals[0].atomic_number == metals[1].atomic_number {
        return Ok(None);
    }
    let carbonyl_count = |metal_id: &str| {
        graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single || !bond.atoms.iter().any(|id| id == metal_id) {
                    return None;
                }
                let other = if bond.atoms[0] == metal_id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .find(|atom| atom.id == *other && atom.atomic_number == 6)
                    .map(|_| ())
            })
            .count()
    };
    let left = metals[0].atomic_number;
    let right = metals[1].atomic_number;
    let left_count = carbonyl_count(&metals[0].id);
    let right_count = carbonyl_count(&metals[1].id);
    if !(1..=8).contains(&left_count) || !(1..=8).contains(&right_count) {
        return Ok(None);
    }
    let candidate = binary_class1_carbonyl_graph(left, left_count, right, right_count);
    if graph != &candidate && !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Ok(None);
    }
    Ok(binary_class1_carbonyl_render(
        left,
        left_count,
        right,
        right_count,
    ))
}

fn parse_binary_class1_carbonyl_name(name: &str) -> Option<ChemicalGraphV2> {
    let elements = p69_class1_metal_atomic_numbers();
    for (left_index, &left) in elements.iter().enumerate() {
        for &right in &elements[left_index + 1..] {
            for left_count in 1..=8 {
                for right_count in 1..=8 {
                    if binary_class1_carbonyl_render(left, left_count, right, right_count)
                        .as_deref()
                        == Some(name)
                    {
                        return Some(binary_class1_carbonyl_graph(
                            left,
                            left_count,
                            right,
                            right_count,
                        ));
                    }
                }
            }
        }
    }
    None
}

fn binary_class1_carbonyl_render(
    left: u8,
    left_count: usize,
    right: u8,
    right_count: usize,
) -> Option<String> {
    let senior = p69_5_1_senior_element(left, right)?;
    let (first, first_count, second, second_count) = if senior == left {
        (right, right_count, left, left_count)
    } else {
        (left, left_count, right, right_count)
    };
    let total = first_count + second_count;
    let multiplier = basic_numerical_term(total).ok()?;
    let first_name = p69_class1_metal_name(first)?;
    let second_name = p69_class1_metal_name(second)?;
    let first_symbol = p69_class1_metal_symbol(first)?;
    let second_symbol = p69_class1_metal_symbol(second)?;
    Some(format!(
        "{multiplier}carbonyl-1κ{}C,2κ{}C-{first_name}{second_name}({first_symbol}—{second_symbol})",
        superscript_count(first_count),
        superscript_count(second_count),
    ))
}

fn superscript_count(count: usize) -> &'static str {
    match count {
        1 => "",
        2 => "²",
        3 => "³",
        4 => "⁴",
        5 => "⁵",
        6 => "⁶",
        7 => "⁷",
        8 => "⁸",
        _ => unreachable!("generated class-(1) carbonyl count is bounded"),
    }
}

fn binary_class1_carbonyl_graph(
    left: u8,
    left_count: usize,
    right: u8,
    right_count: usize,
) -> ChemicalGraphV2 {
    let mut builder = V2Builder::new();
    builder.atom("left", left, 0, 0);
    builder.atom("right", right, 0, 0);
    builder.bond("left", "right", BondKind::Single);
    for (metal, stem, count) in [("left", "lco", left_count), ("right", "rco", right_count)] {
        for index in 1..=count {
            let carbon = format!("{stem}{index}c");
            let oxygen = format!("{stem}{index}o");
            builder.atom(&carbon, 6, 0, 0);
            builder.atom(&oxygen, 8, 0, 0);
            builder.bond(metal, &carbon, BondKind::Single);
            builder.bond(&carbon, &oxygen, BondKind::Triple);
        }
    }
    builder.finish()
}

fn binary_class1_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-69.5.1".into(),
            source_section: "P-69.5.1".into(),
            summary: "used the Element Sequence Table to order and number the two class-(1) central atoms, retained the represented carbonyl distribution with kappa descriptors, and cited the direct central-atom bond".into(),
        }],
        warnings: Vec::new(),
    }
}

/// P-69.5.2, PDF pp. 782-783 and its Red Book IR-10.4.2 cross-reference:
/// when a class-(1) and class-(2) atom occur together, the class-(1) metal is
/// the additive centre. The source's (triphenylgermyl)lithium pattern is
/// generalized across the two explicit element domains; class-(2) valence
/// determines whether two or three phenyl groups remain on its ligand atom.
fn class1_class2_phenyl_name(graph: &ChemicalGraphV2) -> Result<Option<String>, NamingFailure> {
    let class1 = graph
        .atoms
        .iter()
        .filter(|atom| p69_class1_metal_name(atom.atomic_number).is_some())
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    let class2 = graph
        .atoms
        .iter()
        .filter(|atom| class2_element(atom.atomic_number).is_some())
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    if class1.len() != 1 || class2.len() != 1 {
        return Ok(None);
    }
    let central = p69_5_2_additive_central_atom(class1[0], class2[0])
        .expect("identified atoms belong to opposite P-69.5 classes");
    let candidate = class1_class2_phenyl_graph(central, class2[0]);
    if graph != &candidate && !graph.is_isomorphic_to(&candidate).map_err(invalid)? {
        return Ok(None);
    }
    Ok(class1_class2_phenyl_render(central, class2[0]))
}

fn parse_class1_class2_phenyl_name(name: &str) -> Option<ChemicalGraphV2> {
    for &class1 in p69_class1_metal_atomic_numbers() {
        for &(class2, _, _, _) in class2_elements() {
            if class1_class2_phenyl_render(class1, class2).as_deref() == Some(name) {
                return Some(class1_class2_phenyl_graph(class1, class2));
            }
        }
    }
    None
}

fn class1_class2_phenyl_render(class1: u8, class2: u8) -> Option<String> {
    let central_name = p69_class1_metal_name(class1)?;
    let (_, _, prefix, valence) = class2_element(class2)?;
    let multiplier = match valence - 1 {
        2 => "di",
        3 => "tri",
        _ => return None,
    };
    Some(format!("({multiplier}phenyl{prefix}){central_name}"))
}

fn class1_class2_phenyl_graph(class1: u8, class2: u8) -> ChemicalGraphV2 {
    let (_, _, _, valence) =
        class2_element(class2).expect("class-(2) phenyl ligand graph requires a reviewed element");
    let mut builder = V2Builder::new();
    builder.atom("central", class1, 0, 0);
    builder.atom("ligator", class2, 0, 0);
    builder.bond("central", "ligator", BondKind::Single);
    for index in 1..valence {
        let ring = builder.ring(&format!("ph{index}"), 6, 0);
        builder.bond("ligator", &ring[0], BondKind::Single);
    }
    builder.finish()
}

fn class1_class2_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-69.5.2".into(),
            source_section: "P-69.5.2".into(),
            summary: "selected the represented Groups 1-12 atom as the additive central atom and named the Groups 13-16 atom with its complete phenyl-substituted ligand prefix".into(),
        }],
        warnings: Vec::new(),
    }
}

/// P-69.5.3, PDF p. 783: for two class-(2) atoms the stated priority
/// chain selects the parent hydride and the junior atom becomes a prefix.
/// This realizes that priority in naming simple binary hydrides instead of
/// leaving it as a detached comparison utility.
fn binary_class2_hydride_name(graph: &ChemicalGraphV2) -> Result<Option<String>, NamingFailure> {
    for &(left, left_parent, left_prefix, left_valence) in class2_elements() {
        for &(right, right_parent, right_prefix, right_valence) in class2_elements() {
            if left >= right {
                continue;
            }
            let candidate = binary_class2_hydride_graph(left, left_valence, right, right_valence);
            if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let parent = p69_5_3_parent_element(left, right)
                    .expect("both atoms are in the complete P-69.5.3 priority chain");
                return Ok(Some(if parent == left {
                    format!("{right_prefix}{left_parent}")
                } else {
                    format!("{left_prefix}{right_parent}")
                }));
            }
        }
    }
    Ok(None)
}

fn parse_binary_class2_hydride_name(name: &str) -> Option<ChemicalGraphV2> {
    for &(left, left_parent, left_prefix, left_valence) in class2_elements() {
        for &(right, right_parent, right_prefix, right_valence) in class2_elements() {
            if left >= right {
                continue;
            }
            let parent = p69_5_3_parent_element(left, right)?;
            let expected = if parent == left {
                format!("{right_prefix}{left_parent}")
            } else {
                format!("{left_prefix}{right_parent}")
            };
            if name == expected {
                return Some(binary_class2_hydride_graph(
                    left,
                    left_valence,
                    right,
                    right_valence,
                ));
            }
        }
    }
    None
}

fn class2_elements() -> &'static [(u8, &'static str, &'static str, u8)] {
    &[
        (51, "stibane", "stibanyl", 3),
        (83, "bismuthane", "bismuthanyl", 3),
        (32, "germane", "germyl", 4),
        (50, "stannane", "stannyl", 4),
        (82, "plumbane", "plumbyl", 4),
        (13, "alumane", "alumanyl", 3),
        (31, "gallane", "gallanyl", 3),
        (49, "indigane", "indiganyl", 3),
        (81, "thallane", "thallanyl", 3),
    ]
}

fn class2_element(atomic_number: u8) -> Option<(u8, &'static str, &'static str, u8)> {
    class2_elements()
        .iter()
        .copied()
        .find(|(element, _, _, _)| *element == atomic_number)
}

fn binary_class2_hydride_graph(
    left: u8,
    left_valence: u8,
    right: u8,
    right_valence: u8,
) -> ChemicalGraphV2 {
    let mut builder = V2Builder::new();
    builder.atom("left", left, left_valence - 1, 0);
    builder.atom("right", right, right_valence - 1, 0);
    builder.bond("left", "right", BondKind::Single);
    builder.finish()
}

fn binary_class2_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-69.5.3".into(),
            source_section: "P-69.5.3".into(),
            summary: "selected the parent hydride by Sb > Bi > Ge > Sn > Pb > Al > Ga > In > Tl and expressed the junior atom as a prefix".into(),
        }],
        warnings: Vec::new(),
    }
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
                "P-69.5.1" => {
                    "used additive nomenclature and the Red Book Element Sequence Table for class-(1) metals"
                }
                "P-69.5.2" => {
                    "used the Groups 1-12 metal as central atom and the Groups 13-16 atom as substituent"
                }
                _ => {
                    "used P-68 substitutive nomenclature and the printed class-(2) parent-hydride priority"
                }
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: Source) -> ChemicalGraphV2 {
    match source {
        Source::Dimercury => dimercury(),
        Source::MercuryAntimony => mercury_antimony(),
        Source::BismuthLead => bismuth_lead(),
        Source::BismuthGermanium => bismuth_germanium(),
        Source::LeadTin => lead_tin(),
    }
}

fn phenyl(b: &mut V2Builder, stem: &str) -> Vec<String> {
    b.ring(stem, 6, 0)
}

fn methyl(b: &mut V2Builder, parent: &str, id: &str) {
    b.atom(id, 6, 3, 0);
    b.bond(parent, id, BondKind::Single);
}

fn dimercury() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("hg1", 80, 0, 0);
    b.atom("hg2", 80, 0, 0);
    b.atom("s", 16, 0, 0);
    for index in 2..=5 {
        b.atom(
            &format!("t{index}"),
            6,
            if matches!(index, 3 | 4) { 1 } else { 0 },
            0,
        );
    }
    for (left, right) in [
        ("s", "t2"),
        ("t2", "t3"),
        ("t3", "t4"),
        ("t4", "t5"),
        ("t5", "s"),
    ] {
        b.bond(left, right, BondKind::Aromatic);
    }
    b.bond("hg1", "t2", BondKind::Single);
    b.bond("hg2", "t5", BondKind::Single);
    let pyridine = phenyl(&mut b, "p");
    b.set_atomic_number(&pyridine[0], 7);
    b.set_hydrogens(&pyridine[0], 0);
    b.set_hydrogens(&pyridine[2], 0);
    b.set_hydrogens(&pyridine[3], 0);
    b.bond("hg1", &pyridine[2], BondKind::Single);
    b.atom("as", 33, 0, 0);
    b.bond(&pyridine[3], "as", BondKind::Single);
    methyl(&mut b, "as", "asme1");
    methyl(&mut b, "as", "asme2");
    b.atom("oh", 8, 1, 0);
    b.bond("hg2", "oh", BondKind::Single);
    b.finish()
}

fn mercury_antimony() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("hg", 80, 0, 0);
    b.atom("sb", 51, 0, 0);
    let hg_phenyl = phenyl(&mut b, "hp");
    b.bond("hg", &hg_phenyl[0], BondKind::Single);
    let bridge = phenyl(&mut b, "bp");
    b.bond("hg", &bridge[0], BondKind::Single);
    b.bond("sb", &bridge[3], BondKind::Single);
    for stem in ["sa", "sd"] {
        let ring = phenyl(&mut b, stem);
        b.bond("sb", &ring[0], BondKind::Single);
    }
    b.finish()
}

fn bismuth_lead() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("bi", 83, 0, 0);
    b.atom("pb", 82, 0, 0);
    for stem in ["ba", "bd"] {
        let ring = phenyl(&mut b, stem);
        b.bond("bi", &ring[0], BondKind::Single);
    }
    for index in 1..=3 {
        b.atom(&format!("c{index}"), 6, 2, 0);
    }
    b.bond("bi", "c1", BondKind::Single);
    b.bond("c1", "c2", BondKind::Single);
    b.bond("c2", "c3", BondKind::Single);
    b.bond("c3", "pb", BondKind::Single);
    for branch in 1..=3 {
        let c1 = format!("e{branch}a");
        let c2 = format!("e{branch}b");
        b.atom(&c1, 6, 2, 0);
        b.atom(&c2, 6, 3, 0);
        b.bond("pb", &c1, BondKind::Single);
        b.bond(&c1, &c2, BondKind::Single);
    }
    b.finish()
}

fn bismuth_germanium() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("bi", 83, 2, 0);
    b.atom("ge", 32, 3, 0);
    b.bond("bi", "ge", BondKind::Single);
    b.finish()
}

fn lead_tin() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("pb", 82, 0, 0);
    for index in 1..=4 {
        let sn = format!("sn{index}");
        b.atom(&sn, 50, 3, 0);
        b.bond("pb", &sn, BondKind::Single);
    }
    b.finish()
}

const fn spec(name: &'static str, source: Source, section: &'static str, kind: NameKind) -> Spec {
    Spec {
        name,
        source,
        section,
        kind,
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
        rule_area: "P-69.5 multimetal seniority".into(),
    }
}
