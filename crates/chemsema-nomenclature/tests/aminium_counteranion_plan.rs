//! Independent explicit charged-atom inventories, not name-parser targets.
use chemsema_nomenclature::english::ionic_plan::{
    InorganicCounteranion, analyze_ionic_name, parse_ionic_name, plan_ionic_graph,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

fn atom(id: String, z: u8, q: i16, h: u8) -> AtomV1 {
    AtomV1 {
        id,
        atomic_number: z,
        isotope: None,
        formal_charge: q,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    }
}
fn edge(id: String, a: String, b: String, kind: BondKind) -> BondV1 {
    BondV1 {
        id,
        atoms: [a, b],
        kind,
        dative_direction: None,
    }
}
// Each branch is an actual independent all-carbon chain attached to N(+1).
// Decorating its terminal C explicitly decrements that C's H inventory.
fn target(
    branches: &[usize],
    hydrogen: bool,
    expanded: bool,
    decoration: Option<u8>,
) -> ChemicalGraphV1 {
    let mut g = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    let required = if hydrogen { 1 } else { 2 };
    for copy in 0..if expanded { required } else { 1 } {
        let n = format!("n{copy}");
        g.atoms
            .push(atom(n.clone(), 7, 1, 4 - branches.len() as u8));
        let mut ids = vec![n.clone()];
        for (arm, &length) in branches.iter().enumerate() {
            let mut prev = n.clone();
            for c in 0..length {
                let id = format!("c{copy}-{arm}-{c}");
                g.atoms
                    .push(atom(id.clone(), 6, 0, if c + 1 == length { 3 } else { 2 }));
                g.bonds.push(edge(
                    format!("b{copy}-{arm}-{c}"),
                    prev,
                    id.clone(),
                    BondKind::Single,
                ));
                ids.push(id.clone());
                prev = id;
            }
            if arm == 0 {
                if let Some(z) = decoration {
                    let carbon = g.atoms.iter_mut().find(|a| a.id == prev).unwrap();
                    carbon.implicit_hydrogens -= 1;
                    let id = format!("d{copy}");
                    g.atoms
                        .push(atom(id.clone(), z, 0, if z == 7 { 2 } else { 0 }));
                    g.bonds.push(edge(
                        format!("bd{copy}"),
                        prev,
                        id.clone(),
                        BondKind::Single,
                    ));
                    ids.push(id);
                }
            }
        }
        g.components.push(ComponentV1 {
            id: format!("cation{copy}"),
            atoms: ids,
            count: if expanded { 1 } else { required },
        });
    }
    g.atoms.push(atom("s".into(), 16, 0, 0));
    let mut ids = vec!["s".into()];
    for o in 0..4 {
        let id = format!("o{o}");
        let h = hydrogen && o == 3;
        g.atoms.push(atom(
            id.clone(),
            8,
            if o >= 2 && !h { -1 } else { 0 },
            u8::from(h),
        ));
        g.bonds.push(edge(
            format!("so{o}"),
            "s".into(),
            id.clone(),
            if o < 2 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        ));
        ids.push(id);
    }
    g.components.push(ComponentV1 {
        id: "anion".into(),
        atoms: ids,
        count: 1,
    });
    g
}
fn cases() -> Vec<(&'static str, ChemicalGraphV1)> {
    vec![
        (
            "bis(methanaminium) sulfate",
            target(&[1], false, false, None),
        ),
        (
            "bis(ethanaminium) sulfate",
            target(&[2], false, false, None),
        ),
        (
            "bis(propan-1-aminium) sulfate",
            target(&[3], false, false, None),
        ),
        (
            "bis(N-methylmethanaminium) sulfate",
            target(&[1, 1], false, false, None),
        ),
        (
            "bis(N-ethylethanaminium) sulfate",
            target(&[2, 2], false, false, None),
        ),
        (
            "bis(N,N,N-trimethylmethanaminium) sulfate",
            target(&[1, 1, 1, 1], false, false, None),
        ),
        (
            "bis(2-chloroethan-1-aminium) sulfate",
            target(&[2], false, false, Some(17)),
        ),
        (
            "bis(2-aminoethan-1-aminium) sulfate",
            target(&[2], false, false, Some(7)),
        ),
        (
            "methanaminium hydrogen sulfate",
            target(&[1], true, false, None),
        ),
        (
            "N,N-diethylethanaminium hydrogen sulfate",
            target(&[2, 2, 2], true, false, None),
        ),
        (
            "N,N,N-trimethylmethanaminium hydrogen sulfate",
            target(&[1, 1, 1, 1], true, false, None),
        ),
        (
            "N-methylpropan-1-aminium hydrogen sulfate",
            target(&[3, 1], true, false, None),
        ),
        (
            "bis[N,N-di(tridecyl)tridecan-1-aminium] sulfate",
            target(&[13, 13, 13], false, false, None),
        ),
    ]
}
fn named(g: &ChemicalGraphV1) -> String {
    structure_to_name(
        g,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap()
    .name
}
fn expanded(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut out = g.clone();
    out.atoms.clear();
    out.bonds.clear();
    out.components.clear();
    for c in &g.components {
        for copy in 0..c.count {
            let suffix = format!("-{}-{copy}", c.id);
            for a in g.atoms.iter().filter(|a| c.atoms.contains(&a.id)) {
                let mut a = a.clone();
                a.id.push_str(&suffix);
                out.atoms.push(a);
            }
            for b in g.bonds.iter().filter(|b| c.atoms.contains(&b.atoms[0])) {
                let mut b = b.clone();
                b.id.push_str(&suffix);
                for id in &mut b.atoms {
                    id.push_str(&suffix);
                }
                out.bonds.push(b);
            }
            out.components.push(ComponentV1 {
                id: format!("{}{suffix}", c.id),
                atoms: c.atoms.iter().map(|id| format!("{id}{suffix}")).collect(),
                count: 1,
            });
        }
    }
    out
}
#[test]
fn independent_cation_counteranion_joins_are_public_and_directly_interpreted() {
    let rows = cases();
    if let Ok(path) = std::env::var("CHEMSEMA_COUNTERANION_TARGET_EXPORT") {
        std::fs::write(
            path,
            serde_json::to_vec_pretty(
                &rows
                    .iter()
                    .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
                    .collect::<Vec<_>>(),
            )
            .unwrap(),
        )
        .unwrap();
    }
    for (name, g) in rows {
        g.validate().unwrap();
        let plan = plan_ionic_graph(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &g);
        let Some(InorganicCounteranion::Sulfate {
            sulfur,
            oxo,
            anionic,
            hydroxy,
        }) = plan.counteranion()
        else {
            panic!("{name}")
        };
        assert_eq!(sulfur, "s");
        assert_eq!(oxo.len(), 2);
        assert_eq!(anionic.len(), if hydroxy.is_some() { 1 } else { 2 });
        assert_eq!(
            plan.cation_components().iter().map(|(_, n)| n).sum::<u32>(),
            if hydroxy.is_some() { 1 } else { 2 }
        );
        assert_eq!(named(&g), name);
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        assert!(
            parsed
                .decisions
                .iter()
                .any(|d| d.source_section == "P-77.1.1")
        );
        assert_eq!(plan.graph(), &g);
    }
}
#[test]
fn explicit_and_compressed_cations_preserve_the_formula_unit() {
    let compressed = target(&[1, 1, 1, 1], false, false, None);
    let explicit = target(&[1, 1, 1, 1], false, true, None);
    assert_eq!(named(&compressed), named(&explicit));
    let plan = plan_ionic_graph(&explicit).unwrap().unwrap();
    assert_eq!(plan.cation_components().len(), 2);
    assert!(expanded(&compressed).is_isomorphic_to(&explicit).unwrap());
    let parsed = parse_ionic_name("bis(N,N,N-trimethylmethanaminium) sulfate")
        .unwrap()
        .unwrap();
    assert!(expanded(&parsed.graph).is_isomorphic_to(&explicit).unwrap());
    let mut scaled = compressed.clone();
    scaled.components[0].count = 4;
    scaled.components[1].count = 2;
    let scaled_plan=plan_ionic_graph(&scaled).unwrap().unwrap();
    assert_eq!(scaled_plan.graph(),&scaled);
    assert!(matches!(scaled_plan.render(NameKind::Preferred),Err(NamingFailure::Unresolved{..})));
    let general=scaled_plan.render(NameKind::Systematic).unwrap();
    assert_eq!(general.kind,NameKind::Systematic);
    assert_eq!(general.name,"tetrakis(N,N,N-trimethylmethanaminium) bis(sulfate)");
    assert_eq!(scaled.components[0].count, 4);
    assert_eq!(scaled.components[1].count, 2);
    assert!(
        structure_to_name(
            &scaled,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
}
#[test]
fn real_counteranion_roles_and_cation_selection_ignore_storage_identifiers() {
    for (name, mut g) in cases() {
        let map = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("random{}", (i * 37 + 11) % 1009)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for a in &mut g.atoms {
            a.id = map[&a.id].clone();
        }
        g.atoms.rotate_left(3);
        g.atoms.reverse();
        for b in &mut g.bonds {
            for id in &mut b.atoms {
                *id = map[id].clone();
            }
            b.atoms.reverse();
            b.id = format!("renamed-{}", b.id);
        }
        g.bonds.reverse();
        for c in &mut g.components {
            for id in &mut c.atoms {
                *id = map[id].clone();
            }
            c.atoms.reverse();
        }
        g.components.reverse();
        assert_eq!(named(&g), name);
    }
}
#[test]
fn counteranion_charge_and_connectivity_are_not_name_tags() {
    // P-77.1.1: converting one negative oxygen to OH leaves two actual
    // cations against only one negative charge. Public routes must reject it.
    let mut unbalanced = target(&[1], false, false, None);
    let oxygen = unbalanced.atoms.iter_mut().find(|a| a.id == "o3").unwrap();
    oxygen.formal_charge = 0;
    oxygen.implicit_hydrogens = 1;
    assert!(plan_ionic_graph(&unbalanced).unwrap().is_none());
    assert!(
        structure_to_name(
            &unbalanced,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );

    let mut bad = target(&[1], false, false, None);
    bad.atoms
        .iter_mut()
        .find(|a| a.id == "s")
        .unwrap()
        .atomic_number = 15;
    assert!(plan_ionic_graph(&bad).unwrap().is_none());
    let mut mixed = target(&[1], false, true, None);
    mixed
        .atoms
        .iter_mut()
        .find(|a| a.id == "c1-0-0")
        .unwrap()
        .atomic_number = 14;
    assert!(plan_ionic_graph(&mixed).unwrap().is_none());
    for name in [
        "bis(methanaminium) hydrogen sulfate",
        "tris(methanaminium) sulfate",
    ] {
        assert!(
            matches!(
                parse_ionic_name(name),
                Err(NamingFailure::InvalidInput { .. })
            ),
            "{name}"
        );
    }
    let mut charge_separated = target(&[1], false, false, None);
    charge_separated
        .atoms
        .iter_mut()
        .find(|a| a.id == "s")
        .unwrap()
        .formal_charge = 2;
    for o in 0..2 {
        charge_separated
            .atoms
            .iter_mut()
            .find(|a| a.id == format!("o{o}"))
            .unwrap()
            .formal_charge = -1;
        charge_separated
            .bonds
            .iter_mut()
            .find(|b| b.id == format!("so{o}"))
            .unwrap()
            .kind = BondKind::Single;
    }
    assert!(plan_ionic_graph(&charge_separated).unwrap().is_none());
}
#[test]
fn general_cation_words_remain_separate_from_preferred_analysis() {
    // The frozen preferred example does not prove a commercially emitted
    // omitted multiplier invalid; unavailable general grammar is Unsupported.
    assert!(matches!(
        parse_ionic_name("methanaminium sulfate"),
        Err(NamingFailure::Unsupported { .. })
    ));
    assert!(matches!(
        name_to_structure(&NameInput {
            name: "methanaminium sulfate".into(),
            language: NamingLanguage::English,
            kind: None
        }),
        Err(NamingFailure::Unsupported { .. })
    ));
    let name = "bis(dimethylazanium) sulfate";
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert_eq!(
        a.preferred.unwrap().name,
        "bis(N-methylmethanaminium) sulfate"
    );
    assert_eq!(
        a.supplied_designation,
        Some(chemsema_nomenclature::english::general::NameDesignation::GeneralSystematic)
    );
    assert!(
        a.parsed
            .graph
            .is_isomorphic_to(&target(&[1, 1], false, false, None))
            .unwrap()
    );
    assert!(
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred)
        })
        .is_err()
    );
}
