use super::p69_multicenter::V2Builder;
use crate::graph::BondKind;
use crate::graph_v2::ChemicalGraphV2;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6927ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Source {
    Base(u8),
    DiacetylFerrocene,
    HydroxyethylOsmocene,
    AminoethylVanadocene,
    BisMethylRuthenocene,
    Diferrocenacyclotetraphane,
    FerrocenePentanoicAcid,
    Benzoferrocene,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    source: Source,
    kind: NameKind,
}

const SPECS: &[Spec] = &[
    spec("ferrocene", Source::Base(26), NameKind::Retained),
    spec("ruthenocene", Source::Base(44), NameKind::Retained),
    spec("osmocene", Source::Base(76), NameKind::Retained),
    spec("nickelocene", Source::Base(28), NameKind::Retained),
    spec("chromocene", Source::Base(24), NameKind::Retained),
    spec("cobaltocene", Source::Base(27), NameKind::Retained),
    spec("vanadocene", Source::Base(23), NameKind::Retained),
    spec(
        "1,1′-(ferrocene-1,1′-diyl)di(ethan-1-one)",
        Source::DiacetylFerrocene,
        NameKind::Preferred,
    ),
    spec(
        "1,1′-diacetylferrocene",
        Source::DiacetylFerrocene,
        NameKind::Systematic,
    ),
    spec(
        "2-(osmocen-1-yl)ethanol",
        Source::HydroxyethylOsmocene,
        NameKind::Preferred,
    ),
    spec(
        "1-(2-hydroxyethyl)osmocene",
        Source::HydroxyethylOsmocene,
        NameKind::Systematic,
    ),
    spec(
        "N,N-dimethyl-1-vanadocenylethan-1-amine",
        Source::AminoethylVanadocene,
        NameKind::Preferred,
    ),
    spec(
        "[1-(dimethylamino)ethyl]vanadocene",
        Source::AminoethylVanadocene,
        NameKind::Systematic,
    ),
    spec(
        "1,1‴-(ethane-1,2-diyl)bis(1″-methylruthenocene)",
        Source::BisMethylRuthenocene,
        NameKind::Preferred,
    ),
    spec(
        "1,3(1,1′)-diferrocenacyclotetraphane",
        Source::Diferrocenacyclotetraphane,
        NameKind::Preferred,
    ),
    spec(
        "3,5-(ferrocene-1,1′-diyl)pentanoic acid",
        Source::FerrocenePentanoicAcid,
        NameKind::Preferred,
    ),
    spec(
        "1,1′-(4-carboxybutane-1,3-diyl)ferrocene",
        Source::FerrocenePentanoicAcid,
        NameKind::Systematic,
    ),
    spec(
        "benzoferrocene",
        Source::Benzoferrocene,
        NameKind::Preferred,
    ),
    spec(
        "(η⁵-cyclopenta-2,4-dien-1-ido)[(1,2,3,3a,7a)-η⁵-1H-inden-1-ido]iron",
        Source::Benzoferrocene,
        NameKind::Systematic,
    ),
    spec(
        "(η⁵-cyclopenta-2,4-dien-1-yl)[(1,2,3,3a,7a)-η⁵-1H-inden-1-yl]iron",
        Source::Benzoferrocene,
        NameKind::Systematic,
    ),
    spec(
        "(η⁵-cyclopentadienido)[(1,2,3,3a,7a)-η⁵-indenido]iron",
        Source::Benzoferrocene,
        NameKind::Systematic,
    ),
];

pub fn p69_2_7_source_names() -> Vec<&'static str> {
    SPECS.iter().map(|spec| spec.name).collect()
}

// P-69.2.7, PDF pp. 778-780: the retained ocene names correspond to
// bis(eta-five cyclopentadienyl) complexes and act as heterocyclic
// parents in ordinary substitutive nomenclature.
pub fn name_p69_2_7_graph_v2(
    graph: &ChemicalGraphV2,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_2_7_graph_v2(graph, kind))
        .into_result(|| {
            unsupported(
                "no P-69.2.7 source or supported generated name for this graph and requested kind",
            )
        })
}

pub(crate) fn attempt_p69_2_7_graph_v2(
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
        match recognize_p69_2_7_graph_v2(graph, kind) {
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
            rule_area: "P-12.4/P-69.2.7".into(),
            causes: failures,
        }))
    }
}

// P-69.2.7/P-12.4: a matched real ocene remains owned even if qualification fails.
fn recognize_p69_2_7_graph_v2(
    graph: &ChemicalGraphV2,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let mut recognized = false;
    for spec in SPECS {
        if !source_graph(spec.source)
            .is_isomorphic_to(graph)
            .map_err(invalid)?
        {
            continue;
        }
        recognized = true;
        if spec.kind != kind {
            continue;
        }
        if kind == NameKind::Preferred {
            if let Some(issue) = supplied_qualification_issue(spec.name) {
                return Err(issue);
            }
        }
        return Ok(Some(result(spec)));
    }
    if let Some((senior, junior)) = mixed_ocene_metals(graph) {
        if mixed_ocene_graph(senior, junior)
            .is_isomorphic_to(graph)
            .map_err(invalid)?
        {
            recognized = true;
            if kind == NameKind::Preferred {
                return Ok(Some(mixed_ocene_result(senior, junior)));
            }
        }
    }
    if recognized {
        return Err(unsupported(
            "recognized P-69.2.7 structure has no supported name in the requested category",
        ));
    }
    Ok(None)
}

pub fn parse_p69_2_7_name_v2(name: &str) -> Result<P6927ParseResultV2, NamingFailure> {
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec);
        return Ok(P6927ParseResultV2 {
            graph: source_graph(spec.source),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: named.kind,
        });
    }
    parse_mixed_ocene_name(name)
}

// P-69.2.7 gives the heterocycle seniority direction through Groups
// 12, 11, ... 1; within the printed ocene set this establishes the
// illustrated nickelocene > cobaltocene > ferrocene ordering.
pub fn p69_2_7_ocene_seniority(atomic_number: u8) -> Option<(u8, u8)> {
    match atomic_number {
        28 => Some((10, 28)),
        27 => Some((9, 27)),
        26 | 44 | 76 => Some((8, atomic_number)),
        24 => Some((6, 24)),
        23 => Some((5, 23)),
        _ => None,
    }
}

fn ocene_name(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        26 => Some("ferrocene"),
        44 => Some("ruthenocene"),
        76 => Some("osmocene"),
        28 => Some("nickelocene"),
        24 => Some("chromocene"),
        27 => Some("cobaltocene"),
        23 => Some("vanadocene"),
        _ => None,
    }
}

fn ocene_substituent_stem(atomic_number: u8) -> Option<&'static str> {
    ocene_name(atomic_number).and_then(|name| name.strip_suffix('e'))
}

fn mixed_ocene_name(senior: u8, junior: u8) -> String {
    format!(
        "1-({}-1-yl){}",
        ocene_substituent_stem(junior).expect("mixed ocene junior has a retained name"),
        ocene_name(senior).expect("mixed ocene senior has a retained name")
    )
}

fn mixed_ocene_metals(graph: &ChemicalGraphV2) -> Option<(u8, u8)> {
    let metals = graph
        .atoms
        .iter()
        .filter_map(|atom| ocene_name(atom.atomic_number).map(|_| atom.atomic_number))
        .collect::<Vec<_>>();
    if metals.len() != 2 || metals[0] == metals[1] {
        return None;
    }
    let left = p69_2_7_ocene_seniority(metals[0])?;
    let right = p69_2_7_ocene_seniority(metals[1])?;
    // P-69.2.7 explicitly supplies the descending metal-group direction.
    // Do not invent the within-one-group tie-break for Fe/Ru/Os here.
    if left.0 == right.0 {
        return None;
    }
    Some(if left.0 > right.0 {
        (metals[0], metals[1])
    } else {
        (metals[1], metals[0])
    })
}

fn parse_mixed_ocene_name(name: &str) -> Result<P6927ParseResultV2, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.2.7 name is empty or has outer whitespace"));
    }
    let senior = [26, 44, 76, 28, 24, 27, 23]
        .into_iter()
        .find(|&metal| {
            ocene_name(metal).is_some_and(|ocene| name.ends_with(ocene) && name.len() > ocene.len())
        })
        .ok_or_else(|| unsupported("mixed-ocene name has no retained ocene parent"))?;
    let parent = ocene_name(senior).expect("retained ocene table is synchronized");
    let prefix = name
        .strip_suffix(parent)
        .and_then(|head| head.strip_prefix("1-("))
        .and_then(|head| head.strip_suffix("-1-yl)"))
        .ok_or_else(|| unsupported("not a supported direct mixed-ocene substitutive name"))?;
    let junior = [26, 44, 76, 28, 24, 27, 23]
        .into_iter()
        .find(|&metal| ocene_substituent_stem(metal) == Some(prefix))
        .ok_or_else(|| unsupported("mixed-ocene substituent is not a retained ocene"))?;
    let (selected_senior, selected_junior) = mixed_ocene_senior_pair(senior, junior)
        .ok_or_else(|| unsupported("mixed ocenes require different reviewed metal groups"))?;
    let named = mixed_ocene_result(selected_senior, selected_junior);
    if named.name != name {
        return Err(invalid(format!(
            "P-69.2.7 ocene seniority requires `{}`",
            named.name
        )));
    }
    Ok(P6927ParseResultV2 {
        graph: mixed_ocene_graph(selected_senior, selected_junior),
        canonical_name: named.name,
        decisions: named.decisions,
        kind: NameKind::Preferred,
    })
}

fn mixed_ocene_senior_pair(left: u8, right: u8) -> Option<(u8, u8)> {
    if left == right {
        return None;
    }
    let left_rank = p69_2_7_ocene_seniority(left)?.0;
    let right_rank = p69_2_7_ocene_seniority(right)?.0;
    if left_rank == right_rank {
        return None;
    }
    Some(if left_rank > right_rank {
        (left, right)
    } else {
        (right, left)
    })
}

fn mixed_ocene_result(senior: u8, junior: u8) -> NamingResult {
    NamingResult {
        name: mixed_ocene_name(senior, junior),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.7.seniority".into(),
                source_section: "P-69.2.7".into(),
                summary: format!(
                    "selected {} over {} as the ocene parent by the stated descending metal-group direction",
                    ocene_name(senior).expect("retained ocene name"),
                    ocene_name(junior).expect("retained ocene name")
                ),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.7.heterocycle".into(),
                source_section: "P-69.2.7".into(),
                summary: "treated the senior ocene as the heterocyclic parent".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-29.2.ocenyl".into(),
                source_section: "P-29.2".into(),
                summary: "removed ring hydrogen from the junior ocene and formed its locanted -1-yl substituent name".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

// P-69.2.7/P-12.4: V3 PDF779 and frozen printed-book erratum2019-06-05
// disagree on the selected hydroxyethyl-osmocene spelling. No precedence
// evidence settles it; this is a qualification boundary, not a graph answer.
pub(crate) fn supplied_qualification_issue(name: &str) -> Option<NamingFailure> {
    (name == "2-(osmocen-1-yl)ethanol").then(|| NamingFailure::Unresolved {
        message: "unresolved frozen-source PIN conflict: V3 PDF779 vs BBerrors P-69.2.7 example2 (2019-06-05); supplied structure remains interpretable".into(),
        rule_area: "P-12.4/P-69.2.7 frozen-source conflict".into(),
        causes: Vec::new(),
    })
}

fn result(spec: &Spec) -> NamingResult {
    let issue = supplied_qualification_issue(spec.name);
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: if issue.is_some() { NameKind::Systematic } else { spec.kind },
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.7.ocene-parent".into(),
                source_section: "P-69.2.7".into(),
                summary: "used the retained ocene as a heterocyclic parent".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.2.7.substitutive".into(),
                source_section: "P-69.2.7".into(),
                summary: "applied ordinary substitutive suffix or prefix nomenclature to the ocene parent"
                    .into(),
            },
        ],
        warnings: issue.map(|e|vec![format!("{e:?}")]).unwrap_or_default(),
    }
}

fn source_graph(source: Source) -> ChemicalGraphV2 {
    match source {
        Source::Base(metal) => base_ocene(metal),
        Source::DiacetylFerrocene => diacetyl_ferrocene(),
        Source::HydroxyethylOsmocene => hydroxyethyl_osmocene(),
        Source::AminoethylVanadocene => aminoethyl_vanadocene(),
        Source::BisMethylRuthenocene => bis_methyl_ruthenocene(),
        Source::Diferrocenacyclotetraphane => diferrocenacyclotetraphane(),
        Source::FerrocenePentanoicAcid => ferrocene_pentanoic_acid(),
        Source::Benzoferrocene => benzoferrocene(),
    }
}

fn add_ocene(b: &mut V2Builder, metal: u8, stem: &str) -> (Vec<String>, Vec<String>) {
    let center = format!("{stem}m");
    b.atom(&center, metal, 0, 2);
    let top = b.ring(&format!("{stem}t"), 5, -1);
    let bottom = b.ring(&format!("{stem}b"), 5, -1);
    b.coordinate(&format!("{stem}i1"), &top, &[&center]);
    b.coordinate(&format!("{stem}i2"), &bottom, &[&center]);
    (top, bottom)
}

fn base_ocene(metal: u8) -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    add_ocene(&mut b, metal, "o");
    b.finish()
}

fn mixed_ocene_graph(senior: u8, junior: u8) -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (senior_top, _) = add_ocene(&mut b, senior, "s");
    let (junior_top, _) = add_ocene(&mut b, junior, "j");
    b.set_hydrogens(&senior_top[0], 0);
    b.set_hydrogens(&junior_top[0], 0);
    b.bond(&senior_top[0], &junior_top[0], BondKind::Single);
    b.finish()
}

fn attach_acetyl(b: &mut V2Builder, ring: &str, stem: &str) {
    b.set_hydrogens(ring, 0);
    b.atom(&format!("{stem}co"), 6, 0, 0);
    b.atom(&format!("{stem}o"), 8, 0, 0);
    b.atom(&format!("{stem}me"), 6, 3, 0);
    b.bond(ring, &format!("{stem}co"), BondKind::Single);
    b.bond(&format!("{stem}co"), &format!("{stem}o"), BondKind::Double);
    b.bond(&format!("{stem}co"), &format!("{stem}me"), BondKind::Single);
}

fn diacetyl_ferrocene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (top, bottom) = add_ocene(&mut b, 26, "f");
    attach_acetyl(&mut b, &top[0], "a");
    attach_acetyl(&mut b, &bottom[0], "d");
    b.finish()
}

fn hydroxyethyl_osmocene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (top, _) = add_ocene(&mut b, 76, "o");
    b.set_hydrogens(&top[0], 0);
    b.atom("c1", 6, 2, 0);
    b.atom("c2", 6, 2, 0);
    b.atom("oh", 8, 1, 0);
    b.bond(&top[0], "c1", BondKind::Single);
    b.bond("c1", "c2", BondKind::Single);
    b.bond("c2", "oh", BondKind::Single);
    b.finish()
}

fn aminoethyl_vanadocene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (top, _) = add_ocene(&mut b, 23, "v");
    b.set_hydrogens(&top[0], 0);
    for (id, z, h) in [
        ("ch", 6, 1),
        ("me", 6, 3),
        ("n", 7, 0),
        ("n1", 6, 3),
        ("n2", 6, 3),
    ] {
        b.atom(id, z, h, 0);
    }
    for (left, right) in [
        (&top[0][..], "ch"),
        ("ch", "me"),
        ("ch", "n"),
        ("n", "n1"),
        ("n", "n2"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    b.finish()
}

fn bis_methyl_ruthenocene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (a_top, a_bottom) = add_ocene(&mut b, 44, "a");
    let (d_top, d_bottom) = add_ocene(&mut b, 44, "d");
    for ring in [&a_top[0], &d_top[0], &a_bottom[0], &d_bottom[0]] {
        b.set_hydrogens(ring, 0);
    }
    b.atom("link1", 6, 2, 0);
    b.atom("link2", 6, 2, 0);
    b.atom("ame", 6, 3, 0);
    b.atom("dme", 6, 3, 0);
    b.bond(&a_top[0], "link1", BondKind::Single);
    b.bond("link1", "link2", BondKind::Single);
    b.bond("link2", &d_top[0], BondKind::Single);
    b.bond(&a_bottom[0], "ame", BondKind::Single);
    b.bond(&d_bottom[0], "dme", BondKind::Single);
    b.finish()
}

fn diferrocenacyclotetraphane() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (a_top, a_bottom) = add_ocene(&mut b, 26, "a");
    let (d_top, d_bottom) = add_ocene(&mut b, 26, "d");
    for ring in [&a_top[0], &d_top[0], &a_bottom[0], &d_bottom[0]] {
        b.set_hydrogens(ring, 0);
    }
    for index in 1..=4 {
        b.atom(&format!("x{index}"), 6, 2, 0);
    }
    for (left, right) in [
        (&a_top[0][..], "x1"),
        ("x1", &d_top[0]),
        (&d_top[0], "x2"),
        ("x2", &d_bottom[0]),
        (&d_bottom[0], "x3"),
        ("x3", &a_bottom[0]),
        (&a_bottom[0], "x4"),
        ("x4", &a_top[0]),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    b.finish()
}

fn ferrocene_pentanoic_acid() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    let (top, bottom) = add_ocene(&mut b, 26, "f");
    b.set_hydrogens(&top[0], 0);
    b.set_hydrogens(&bottom[0], 0);
    for (id, h) in [("c1", 2), ("c2", 2), ("c3", 1), ("c4", 2), ("co", 0)] {
        b.atom(id, 6, h, 0);
    }
    b.atom("oxo", 8, 0, 0);
    b.atom("oh", 8, 1, 0);
    for (left, right) in [
        (&top[0][..], "c1"),
        ("c1", "c2"),
        ("c2", "c3"),
        ("c3", &bottom[0]),
        ("c3", "c4"),
        ("c4", "co"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    b.bond("co", "oxo", BondKind::Double);
    b.bond("co", "oh", BondKind::Single);
    b.finish()
}

fn benzoferrocene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("fe", 26, 0, 2);
    let cp = b.ring("cp", 5, -1);
    b.coordinate("cp-eta5", &cp, &["fe"]);
    let indenyl = b.ring("i", 5, -1);
    for index in 1..=4 {
        b.atom(&format!("bz{index}"), 6, 1, 0);
    }
    for (left, right) in [
        (&indenyl[2][..], "bz1"),
        ("bz1", "bz2"),
        ("bz2", "bz3"),
        ("bz3", "bz4"),
        ("bz4", &indenyl[3]),
    ] {
        b.bond(left, right, BondKind::Aromatic);
    }
    b.coordinate("indenyl-eta5", &indenyl, &["fe"]);
    b.finish()
}

const fn spec(name: &'static str, source: Source, kind: NameKind) -> Spec {
    Spec { name, source, kind }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-69.2.7 ocenes".into(),
    }
}
