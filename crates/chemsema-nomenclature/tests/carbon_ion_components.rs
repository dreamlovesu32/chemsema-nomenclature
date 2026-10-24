//! Independent literal C/H/charge targets, never built by a tested parser.
use chemsema_nomenclature::english::ionic_plan::{
    IonicComponentAst, analyze_ionic_name, parse_ionic_name, plan_ionic_graph,
};
use chemsema_nomenclature::{graph::*, *};
fn a(z: u8, q: i16, h: u8, id: usize) -> AtomV1 {
    AtomV1 {
        id: format!("a{id}"),
        atomic_number: z,
        isotope: None,
        formal_charge: q,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    }
}
fn edge(g: &mut ChemicalGraphV1, i: usize, j: usize, k: BondKind) {
    g.bonds.push(BondV1 {
        id: format!("b{}", g.bonds.len()),
        atoms: [format!("a{i}"), format!("a{j}")],
        kind: k,
        dative_direction: None,
    });
}
fn one(atoms: Vec<AtomV1>) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: vec![],
        stereo: vec![],
        assumptions: vec![],
    }
}
fn carbon(n: usize, sites: &[(usize, i16)], halo: &[(usize, u8)]) -> ChemicalGraphV1 {
    let mut g = one((0..n)
        .map(|i| {
            a(
                6,
                0,
                if n == 1 {
                    4
                } else if i == 0 || i + 1 == n {
                    3
                } else {
                    2
                },
                i,
            )
        })
        .collect());
    for i in 1..n {
        edge(&mut g, i - 1, i, BondKind::Single);
    }
    for &(i, q) in sites {
        g.atoms[i].formal_charge = q;
        g.atoms[i].implicit_hydrogens -= 1;
    }
    for &(i, z) in halo {
        g.atoms[i].implicit_hydrogens -= 1;
        let id = g.atoms.len();
        g.atoms.push(a(z, 0, 0, id));
        edge(&mut g, i, id, BondKind::Single);
        g.components[0].atoms.push(format!("a{id}"));
    }
    g
}
fn join(parts: Vec<ChemicalGraphV1>) -> ChemicalGraphV1 {
    let mut out = one(vec![]);
    out.components.clear();
    for (i, mut g) in parts.into_iter().enumerate() {
        for a in &mut g.atoms {
            a.id = format!("{i}/{}", a.id);
        }
        for b in &mut g.bonds {
            b.id = format!("{i}/{}", b.id);
            for id in &mut b.atoms {
                *id = format!("{i}/{id}");
            }
        }
        for c in &mut g.components {
            c.id = format!("{i}/{}", c.id);
            for id in &mut c.atoms {
                *id = format!("{i}/{id}");
            }
        }
        out.atoms.extend(g.atoms);
        out.bonds.extend(g.bonds);
        out.components.extend(g.components);
    }
    out
}
fn mono(z: u8, q: i16, h: u8) -> ChemicalGraphV1 {
    one(vec![a(z, q, h, 0)])
}
fn acetate() -> ChemicalGraphV1 {
    let mut g = one(vec![
        a(6, 0, 3, 0),
        a(6, 0, 0, 1),
        a(8, 0, 0, 2),
        a(8, -1, 0, 3),
    ]);
    edge(&mut g, 0, 1, BondKind::Single);
    edge(&mut g, 1, 2, BondKind::Double);
    edge(&mut g, 1, 3, BondKind::Single);
    g
}
fn methylaminium() -> ChemicalGraphV1 {
    let mut g = one(vec![a(6, 0, 3, 0), a(7, 1, 3, 1)]);
    edge(&mut g, 0, 1, BondKind::Single);
    g
}
fn targets() -> Vec<(&'static str, ChemicalGraphV1)> {
    let mut sodium = mono(11, 1, 0);
    sodium.components[0].count = 2;
    let mut two_acetates = acetate();
    two_acetates.components[0].count = 2;
    let mut two_aminium = methylaminium();
    two_aminium.components[0].count = 2;
    vec![
        ("methylium", carbon(1, &[(0, 1)], &[])),
        ("ethylium", carbon(2, &[(0, 1)], &[])),
        ("propylium", carbon(3, &[(0, 1)], &[])),
        ("propan-2-ylium", carbon(3, &[(1, 1)], &[])),
        ("chloromethylium", carbon(1, &[(0, 1)], &[(0, 17)])),
        ("chloromethanide", carbon(1, &[(0, -1)], &[(0, 17)])),
        ("2-chloroethylium", carbon(2, &[(0, 1)], &[(1, 17)])),
        ("2-chloroethan-1-ide", carbon(2, &[(0, -1)], &[(1, 17)])),
        ("ethanide", carbon(2, &[(0, -1)], &[])),
        ("propan-1-ide", carbon(3, &[(0, -1)], &[])),
        ("propan-2-ide", carbon(3, &[(1, -1)], &[])),
        ("ethane-1,2-diide", carbon(2, &[(0, -1), (1, -1)], &[])),
        ("propane-1,3-bis(ylium)", carbon(3, &[(0, 1), (2, 1)], &[])),
        ("ethan-2-ylium-1-ide", carbon(2, &[(0, -1), (1, 1)], &[])),
        ("propan-3-ylium-1-ide", carbon(3, &[(0, -1), (2, 1)], &[])),
        ("butan-3-ylium-2-ide", carbon(4, &[(1, -1), (2, 1)], &[])),
        (
            "ethylium chloride",
            join(vec![carbon(2, &[(0, 1)], &[]), mono(17, -1, 0)]),
        ),
        (
            "ethylium acetate",
            join(vec![carbon(2, &[(0, 1)], &[]), acetate()]),
        ),
        (
            "methanaminium methanide",
            join(vec![methylaminium(), carbon(1, &[(0, -1)], &[])]),
        ),
        (
            "disodium ethane-1,2-diide",
            join(vec![sodium, carbon(2, &[(0, -1), (1, -1)], &[])]),
        ),
        (
            "propane-1,3-bis(ylium) diacetate",
            join(vec![carbon(3, &[(0, 1), (2, 1)], &[]), two_acetates]),
        ),
        (
            "bis(methanaminium) ethane-1,2-diide",
            join(vec![two_aminium, carbon(2, &[(0, -1), (1, -1)], &[])]),
        ),
    ]
}
fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
// Frozen PDF611–613/841–843: P77 acid/alcohol/organic-base domains do
// not establish these two whole-salt PINs. Keep their independent graphs
// and direct interpretation; the former unconditional Preferred was wrong.
fn unresolved_outer_pin(name: &str) -> bool {
    matches!(name, "ethylium chloride" | "disodium ethane-1,2-diide")
}
#[test]
fn carbon_charge_operations_compose_through_public_components_with_independent_graphs() {
    let rows = targets();
    if let Ok(path) = std::env::var("CHEMSEMA_CARBON_ION_TARGET_EXPORT") {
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
        let requirement = if unresolved_outer_pin(name) {
            assert!(plan.salt_pin_basis().is_none());
            assert!(matches!(
                plan.render(NameKind::Preferred),
                Err(NamingFailure::Unsupported { .. })
            ));
            assert!(matches!(
                structure_to_name(&g, &options()),
                Err(NamingFailure::Unsupported { .. })
            ));
            assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
            assert!(
                analyze_ionic_name(name)
                    .unwrap()
                    .unwrap()
                    .supplied_designation
                    .is_none()
            );
            None
        } else {
            assert_eq!(
                plan.render(NameKind::Preferred).unwrap().name,
                name,
                "{name}"
            );
            assert_eq!(structure_to_name(&g, &options()).unwrap().name, name);
            Some(NameKind::Preferred)
        };
        let parsed = name_to_structure(&input(name, requirement)).unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        let ast = parse_ionic_name(name).unwrap().unwrap();
        assert!(g.is_isomorphic_to(&ast.graph).unwrap());
        for c in plan.components() {
            for site in c.carbon_ion_sites() {
                assert!(c.atoms().contains(&site.atom));
                assert_eq!(
                    g.atoms
                        .iter()
                        .find(|a| a.id == site.atom)
                        .unwrap()
                        .formal_charge,
                    site.charge
                );
            }
        }
        for component in ast.component_asts {
            if let IonicComponentAst::Carbon { sites, atoms, .. } = component {
                for site in sites {
                    assert!(atoms.contains(&site.atom));
                    assert_eq!(
                        ast.graph
                            .atoms
                            .iter()
                            .find(|a| a.id == site.atom)
                            .unwrap()
                            .formal_charge,
                        site.charge
                    );
                }
            }
        }
    }
}
#[test]
fn ionic_priority_is_independent_of_storage_and_private_neutral_numbering() {
    for (name, mut g) in targets() {
        let map = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("x{}", (i * 37 + 11) % 10007)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for a in &mut g.atoms {
            a.id = map[&a.id].clone();
        }
        g.atoms.reverse();
        for b in &mut g.bonds {
            for id in &mut b.atoms {
                *id = map[id].clone();
            }
            b.atoms.reverse();
        }
        g.bonds.reverse();
        for c in &mut g.components {
            for id in &mut c.atoms {
                *id = map[id].clone();
            }
            c.atoms.reverse();
        }
        g.components.reverse();
        if unresolved_outer_pin(name) {
            assert!(matches!(
                structure_to_name(&g, &options()),
                Err(NamingFailure::Unsupported { .. })
            ));
        } else {
            assert_eq!(structure_to_name(&g, &options()).unwrap().name, name);
        }
    }
    // Neutral halo numbering favors Cl at1; actual anion must instead get1.
    let g = carbon(4, &[(0, -1)], &[(3, 17)]);
    assert_eq!(
        structure_to_name(&g, &options()).unwrap().name,
        "4-chlorobutan-1-ide"
    );
}
#[test]
fn graph_interpretation_and_pin_proof_are_separate_and_no_components_are_erased() {
    let general = analyze_ionic_name("ethan-1-ylium").unwrap().unwrap();
    assert_eq!(
        general.supplied_designation,
        Some(chemsema_nomenclature::english::general::NameDesignation::GeneralSystematic)
    );
    assert!(
        carbon(2, &[(0, 1)], &[])
            .is_isomorphic_to(&general.parsed.graph)
            .unwrap()
    );
    assert!(name_to_structure(&input("ethan-1-ylium", Some(NameKind::Preferred))).is_err());
    let name = "propan-3-ide";
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert!(a.supplied_designation.is_none());
    assert!(
        carbon(3, &[(2, -1)], &[])
            .is_isomorphic_to(&a.parsed.graph)
            .unwrap()
    );
    assert!(name_to_structure(&input(name, None)).is_ok());
    assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
    let zwit = carbon(2, &[(0, -1), (1, 1)], &[]);
    assert_eq!(
        plan_ionic_graph(&zwit).unwrap().unwrap().components()[0].charge(),
        0
    );
    let extra = join(vec![zwit, mono(6, 0, 4)]);
    assert!(plan_ionic_graph(&extra).unwrap().is_none());
    let mut isotope = carbon(2, &[(0, 1)], &[]);
    isotope.atoms[0].isotope = Some(13);
    assert!(plan_ionic_graph(&isotope).unwrap().is_none());
    assert!(name_to_structure(&input("propane-1,2-bis(ylium)-3,4-diide", None)).is_err());
}

#[test]
fn legacy_simple_ion_helpers_consume_actual_mapped_operations() {
    use chemsema_nomenclature::english::specialized::*;
    // P-14.3.3/.4: the old blanket terminal omission on C3 was wrong.
    let ast = SimpleSuffixNameAst {
        parent: "propane".into(),
        locant: 1,
        suffix: SimpleSuffix::AnionIde,
    };
    assert_eq!(ast.render().unwrap(), "propan-1-ide");
    let graph = ast.to_graph().unwrap();
    assert!(carbon(3, &[(0, -1)], &[]).is_isomorphic_to(&graph).unwrap());
    assert_eq!(
        name_simple_suffix_graph(&graph, SimpleSuffix::AnionIde)
            .unwrap()
            .1,
        "propan-1-ide"
    );
    assert!(
        carbon(3, &[(0, -1)], &[])
            .is_isomorphic_to(
                &parse_simple_suffix_name("propan-1-ide", SimpleSuffix::AnionIde)
                    .unwrap()
                    .graph
            )
            .unwrap()
    );
    // Applying an operation must preserve original atom IDs and storage.
    let mut parent = carbon(3, &[], &[]);
    parent.atoms.reverse();
    for atom in &mut parent.atoms {
        atom.id = format!("user-{}", atom.id);
    }
    for edge in &mut parent.bonds {
        for id in &mut edge.atoms {
            *id = format!("user-{id}");
        }
    }
    for c in &mut parent.components {
        for id in &mut c.atoms {
            *id = format!("user-{id}");
        }
    }
    let before = parent.clone();
    let changed = apply_simple_suffix(&parent, 2, SimpleSuffix::CationYlium).unwrap();
    assert_eq!(before, parent);
    assert_eq!(
        changed.atoms.iter().map(|a| &a.id).collect::<Vec<_>>(),
        parent.atoms.iter().map(|a| &a.id).collect::<Vec<_>>()
    );
    assert!(
        carbon(3, &[(1, 1)], &[])
            .is_isomorphic_to(&changed)
            .unwrap()
    );
}

#[test]
fn missing_charge_positions_are_not_invented_and_long_roots_are_not_truncated() {
    for name in ["propanide", "propanylium"] {
        assert!(
            matches!(
                name_to_structure(&input(name, None)),
                Err(NamingFailure::Ambiguous { .. })
            ),
            "{name}"
        );
    }
    for name in [
        "1-chloroethanide",
        "2-chloroethanylium",
        "propane-1,3-bis(ylium) chloride",
    ] {
        assert!(
            matches!(
                name_to_structure(&input(name, None)),
                Err(NamingFailure::Unsupported { .. })
            ),
            "{name}"
        );
    }
    for (name, n) in [("undecane-1,11-diide", 11), ("tetradecane-1,14-diide", 14)] {
        let target = carbon(n, &[(0, -1), (n - 1, -1)], &[]);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(target.is_isomorphic_to(&parsed.graph).unwrap());
        assert_eq!(structure_to_name(&target, &options()).unwrap().name, name);
    }
    // The specific terminal method and permitted equivalent C2 omission stay.
    assert!(name_to_structure(&input("propylium", Some(NameKind::Preferred))).is_ok());
    assert!(name_to_structure(&input("ethanide", Some(NameKind::Preferred))).is_ok());
}
