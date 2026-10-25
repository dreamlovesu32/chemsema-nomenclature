//! Independent explicit component graphs; no naming/parser-built target data.
use chemsema_nomenclature::english::general::NameDesignation;
use chemsema_nomenclature::english::ionic_plan::{
    IonicComponentAst, OrganicIonicSiteAst, analyze_ionic_name, parse_ionic_name, plan_ionic_graph,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};
fn empty() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    }
}
fn atom(g: &mut ChemicalGraphV1, z: u8, q: i16, h: u8) -> usize {
    let i = g.atoms.len();
    g.atoms.push(AtomV1 {
        id: format!("a{i}"),
        atomic_number: z,
        isotope: None,
        formal_charge: q,
        radical: RadicalState::None,
        implicit_hydrogens: h,
    });
    i
}
fn bond(g: &mut ChemicalGraphV1, a: usize, b: usize, kind: BondKind) {
    g.bonds.push(BondV1 {
        id: format!("b{}", g.bonds.len()),
        atoms: [format!("a{a}"), format!("a{b}")],
        kind,
        dative_direction: None,
    });
}
fn one(mut g: ChemicalGraphV1) -> ChemicalGraphV1 {
    g.components.push(ComponentV1 {
        id: "m".into(),
        atoms: g.atoms.iter().map(|a| a.id.clone()).collect(),
        count: 1,
    });
    g
}
fn cation(branches: &[usize], decorate: Option<u8>) -> ChemicalGraphV1 {
    let mut g = empty();
    let n = atom(&mut g, 7, 1, 4 - branches.len() as u8);
    for (i, &length) in branches.iter().enumerate() {
        let mut prev = n;
        for c in 0..length {
            let a = atom(&mut g, 6, 0, if c + 1 == length { 3 } else { 2 });
            bond(&mut g, prev, a, BondKind::Single);
            prev = a;
        }
        if i == 0 {
            if let Some(z) = decorate {
                g.atoms[prev].implicit_hydrogens -= 1;
                let a = atom(&mut g, z, 0, if z == 7 { 2 } else { 0 });
                bond(&mut g, prev, a, BondKind::Single);
            }
        }
    }
    one(g)
}
fn carboxy(g: &mut ChemicalGraphV1, parent: usize, negative: bool) {
    let c = atom(g, 6, 0, 0);
    bond(g, parent, c, BondKind::Single);
    let oxo = atom(g, 8, 0, 0);
    bond(g, c, oxo, BondKind::Double);
    let oxygen = atom(
        g,
        8,
        if negative { -1 } else { 0 },
        if negative { 0 } else { 1 },
    );
    bond(g, c, oxygen, BondKind::Single);
}
fn acid(n: usize, decorate: &[(usize, u8)], free: &[usize]) -> ChemicalGraphV1 {
    let mut g = empty();
    for i in 0..n {
        atom(
            &mut g,
            6,
            0,
            if i == 0 {
                if n == 1 { 1 } else { 0 }
            } else if i + 1 == n {
                3
            } else {
                2
            },
        );
    }
    for i in 1..n {
        bond(&mut g, i - 1, i, BondKind::Single);
    }
    let oxo = atom(&mut g, 8, 0, 0);
    bond(&mut g, 0, oxo, BondKind::Double);
    let neg = atom(&mut g, 8, -1, 0);
    bond(&mut g, 0, neg, BondKind::Single);
    for &(parent, z) in decorate {
        g.atoms[parent].implicit_hydrogens -= 1;
        let a = atom(
            &mut g,
            z,
            0,
            if z == 8 {
                1
            } else if z == 7 {
                2
            } else {
                0
            },
        );
        bond(&mut g, parent, a, BondKind::Single);
    }
    for &parent in free {
        g.atoms[parent].implicit_hydrogens -= 1;
        carboxy(&mut g, parent, false);
    }
    one(g)
}
fn alcohol(n: usize, hydroxy: bool) -> ChemicalGraphV1 {
    let mut g = empty();
    for i in 0..n {
        atom(
            &mut g,
            6,
            0,
            if n == 1 {
                4
            } else if i == 0 || i + 1 == n {
                3
            } else {
                2
            },
        );
    }
    for i in 1..n {
        bond(&mut g, i - 1, i, BondKind::Single);
    }
    g.atoms[0].implicit_hydrogens -= 1;
    let o = atom(&mut g, 8, -1, 0);
    bond(&mut g, 0, o, BondKind::Single);
    if hydroxy {
        g.atoms[n - 1].implicit_hydrogens -= 1;
        let o = atom(&mut g, 8, 0, 1);
        bond(&mut g, n - 1, o, BondKind::Single);
    }
    one(g)
}
fn benzoate(chloro: Option<usize>, free: Option<usize>) -> ChemicalGraphV1 {
    let mut g = empty();
    for _ in 0..6 {
        atom(&mut g, 6, 0, 1);
    }
    for i in 0..6 {
        bond(&mut g, i, (i + 1) % 6, BondKind::Aromatic);
    }
    g.atoms[0].implicit_hydrogens = 0;
    carboxy(&mut g, 0, true);
    if let Some(c) = chloro {
        g.atoms[c].implicit_hydrogens = 0;
        let cl = atom(&mut g, 17, 0, 0);
        bond(&mut g, c, cl, BondKind::Single);
    }
    if let Some(c) = free {
        g.atoms[c].implicit_hydrogens = 0;
        carboxy(&mut g, c, false);
    }
    one(g)
}
fn atomic(z: u8, q: i16, count: u32) -> ChemicalGraphV1 {
    let mut g = empty();
    atom(&mut g, z, q, if z == 7 { 4 } else { 0 });
    let mut g = one(g);
    g.components[0].count = count;
    g
}
fn join(parts: Vec<ChemicalGraphV1>) -> ChemicalGraphV1 {
    let mut out = empty();
    for (i, mut g) in parts.into_iter().enumerate() {
        let p = format!("p{i}/");
        for a in &mut g.atoms {
            a.id = format!("{p}{}", a.id);
        }
        for b in &mut g.bonds {
            b.id = format!("{p}{}", b.id);
            for id in &mut b.atoms {
                *id = format!("{p}{id}");
            }
        }
        for c in &mut g.components {
            c.id = format!("{p}{}", c.id);
            for id in &mut c.atoms {
                *id = format!("{p}{id}");
            }
        }
        out.atoms.extend(g.atoms);
        out.bonds.extend(g.bonds);
        out.components.extend(g.components);
    }
    out
}
fn multiply(mut g: ChemicalGraphV1, n: u32) -> ChemicalGraphV1 {
    g.components[0].count = n;
    g
}
fn cases() -> Vec<(&'static str, ChemicalGraphV1)> {
    vec![
        (
            "methanaminium acetate",
            join(vec![cation(&[1], None), acid(2, &[], &[])]),
        ),
        (
            "ethanaminium propanoate",
            join(vec![cation(&[2], None), acid(3, &[], &[])]),
        ),
        (
            "propan-1-aminium chloroacetate",
            join(vec![cation(&[3], None), acid(2, &[(1, 17)], &[])]),
        ),
        (
            "N-methylmethanaminium 2-hydroxypropanoate",
            join(vec![cation(&[1, 1], None), acid(3, &[(1, 8)], &[])]),
        ),
        (
            "N,N,N-trimethylmethanaminium 4-chlorobenzoate",
            join(vec![cation(&[1, 1, 1, 1], None), benzoate(Some(3), None)]),
        ),
        (
            "2-chloroethan-1-aminium acetate",
            join(vec![cation(&[2], Some(17)), acid(2, &[], &[])]),
        ),
        (
            "2-aminoethan-1-aminium 3-carboxypropanoate",
            join(vec![cation(&[2], Some(7)), acid(3, &[], &[2])]),
        ),
        (
            "methanaminium methoxide",
            join(vec![cation(&[1], None), alcohol(1, false)]),
        ),
        (
            "N-methylethanaminium 2-hydroxyethan-1-olate",
            join(vec![cation(&[2, 1], None), alcohol(2, true)]),
        ),
        (
            "N,N-diethylethanaminium 3-aminobutanoate",
            join(vec![cation(&[2, 2, 2], None), acid(4, &[(2, 7)], &[])]),
        ),
        (
            "methanaminium 4-carboxy-3-chlorobenzoate",
            join(vec![cation(&[1], None), benzoate(Some(2), Some(3))]),
        ),
        (
            "N,N,N-triethylpropan-1-aminium butanoate",
            join(vec![cation(&[2, 2, 2, 3], None), acid(4, &[], &[])]),
        ),
        (
            "potassium sodium diacetate",
            join(vec![
                atomic(19, 1, 1),
                atomic(11, 1, 1),
                multiply(acid(2, &[], &[]), 2),
            ]),
        ),
        (
            "calcium sodium triacetate",
            join(vec![
                atomic(20, 2, 1),
                atomic(11, 1, 1),
                multiply(acid(2, &[], &[]), 3),
            ]),
        ),
        (
            "ammonium potassium bis(chloroacetate)",
            join(vec![
                atomic(7, 1, 1),
                atomic(19, 1, 1),
                multiply(acid(2, &[(1, 17)], &[]), 2),
            ]),
        ),
        (
            "lithium magnesium trimethoxide",
            join(vec![
                atomic(3, 1, 1),
                atomic(12, 2, 1),
                multiply(alcohol(1, false), 3),
            ]),
        ),
        ("acetate", acid(2, &[], &[])),
        ("methoxide", alcohol(1, false)),
        ("3-carboxypropanoate", acid(3, &[], &[2])),
        ("2-hydroxyethan-1-olate", alcohol(2, true)),
        ("4-chlorobenzoate", benzoate(Some(3), None)),
    ]
}
fn preferred(g: &ChemicalGraphV1) -> String {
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
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
#[test]
fn independent_organic_sides_atomic_mixtures_and_single_anions_use_one_plan() {
    let rows = cases();
    if let Ok(path) = std::env::var("CHEMSEMA_IONIC_COMPONENT_TARGET_EXPORT") {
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
        assert_eq!(plan.components().len(), g.components.len());
        assert_eq!(
            plan.render(NameKind::Preferred).unwrap().name,
            name,
            "{name}"
        );
        assert_eq!(preferred(&g), name);
        let parsed = parse_ionic_name(name).unwrap().unwrap();
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        assert_eq!(parsed.component_asts.len(), g.components.len());
        let public = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(g.is_isomorphic_to(&public.graph).unwrap(), "{name}");
        for c in plan.components() {
            assert!(
                c.atoms()
                    .iter()
                    .all(|id| g.atoms.iter().any(|a| &a.id == id))
            );
            if let Some(site) = c.ionic_site() {
                assert!(c.atoms().contains(&site.to_owned()));
                assert_eq!(
                    g.atoms.iter().find(|a| a.id == site).unwrap().formal_charge,
                    c.charge()
                );
            }
            for child in c.nitrogen_substituents() {
                assert!(c.atoms().contains(&child.parent_atom));
                assert!(c.atoms().contains(&child.attachment_atom));
            }
            if let Some(p) = c.organic_plan() {
                assert!(p.numbering().iter().all(|e| c.atoms().contains(&e.atom)));
            }
        }
        for ast in parsed.component_asts {
            if let IonicComponentAst::Organic {
                site, atoms, count, ..
            } = ast
            {
                let sites = match site {
                    OrganicIonicSiteAst::Oxygen(id) => vec![(id, -1)],
                    OrganicIonicSiteAst::ChalcogenAcid(site)=>vec![(site.single_chalcogen,-1)],
                    OrganicIonicSiteAst::Nitrogen(id) => vec![(id, 1)],
                    OrganicIonicSiteAst::Nitrogens(ids) => ids.into_iter().map(|id|(id,1)).collect(),
                };
                for (id,q) in sites {
                    assert!(atoms.contains(&id));
                    assert_eq!(parsed.graph.atoms.iter().find(|a|a.id==id).unwrap().formal_charge,q);
                }
                assert!(
                    parsed
                        .graph
                        .components
                        .iter()
                        .any(|c| c.count == count && c.atoms == atoms)
                );
            }
        }
    }
}
#[test]
fn both_parent_maps_and_ast_bindings_survive_arbitrary_component_order_and_ids() {
    for (name, mut g) in cases() {
        let map = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("z{}", (i * 41 + 17) % 10007)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for a in &mut g.atoms {
            a.id = map[&a.id].clone();
        }
        g.atoms.rotate_left(2);
        g.atoms.reverse();
        for b in &mut g.bonds {
            b.id = format!("edge-{}", b.id);
            for id in &mut b.atoms {
                *id = map[id].clone();
            }
            b.atoms.reverse();
        }
        g.bonds.reverse();
        for c in &mut g.components {
            c.id = format!("component-{}", c.id);
            for id in &mut c.atoms {
                *id = map[id].clone();
            }
            c.atoms.reverse();
        }
        g.components.reverse();
        assert_eq!(preferred(&g), name);
        let plan = plan_ionic_graph(&g).unwrap().unwrap();
        for c in plan.components() {
            if let Some(p) = c.organic_plan() {
                assert!(p.numbering().iter().all(|v| c.atoms().contains(&v.atom)));
            }
        }
    }
}
#[test]
fn general_properties_on_either_organic_side_are_not_promoted_to_pin() {
    for (name, target) in [
        (
            "dimethylazanium acetate",
            join(vec![cation(&[1, 1], None), acid(2, &[], &[])]),
        ),
        (
            "methanaminium methanolate",
            join(vec![cation(&[1], None), alcohol(1, false)]),
        ),
        (
            "methanaminium hydrogen butanedioate",
            join(vec![cation(&[1], None), acid(3, &[], &[2])]),
        ),
    ] {
        let a = analyze_ionic_name(name).unwrap().unwrap();
        assert!(target.is_isomorphic_to(&a.parsed.graph).unwrap());
        assert_eq!(
            a.supplied_designation,
            Some(NameDesignation::GeneralSystematic)
        );
        assert_eq!(
            a.parsed
                .component_asts
                .iter()
                .filter(|a| matches!(a, IonicComponentAst::Organic { .. }))
                .count(),
            2
        );
        assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
        assert!(name_to_structure(&input(name, None)).is_ok());
    }
    let name = "methanaminium hydrogen succinate";
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert_eq!(
        a.supplied_designation,
        Some(NameDesignation::RetainedGeneral)
    );
    assert!(name_to_structure(&input(name, Some(NameKind::Retained))).is_ok());
    assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
}
#[test]
fn interpreted_mixed_coefficient_graph_does_not_require_selected_analysis() {
    // A primitive mixed-coefficient unit now has selected analysis. A scaled
    // unit still exercises the independent parse/unavailable-selection contract.
    let name = "dilithium disodium tetraacetate";
    let target = join(vec![
        atomic(3, 1, 2),
        atomic(11, 1, 2),
        multiply(acid(2, &[], &[]), 4),
    ]);
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert!(a.preferred.is_err());
    assert_eq!(a.supplied_designation,Some(NameDesignation::GeneralSystematic));
    assert!(target.is_isomorphic_to(&a.parsed.graph).unwrap());
    let public = name_to_structure(&input(name, None)).unwrap();
    assert!(target.is_isomorphic_to(&public.graph).unwrap());
    assert!(public.warnings.iter().any(|w| w.contains("unavailable")));
    assert!(name_to_structure(&input(name, Some(NameKind::Preferred))).is_err());
}
#[test]
fn component_chemistry_is_not_replaced_by_neutralization_or_ratio_reduction() {
    let g = join(vec![cation(&[1], None), alcohol(1, false)]);
    let before = g.clone();
    let plan = plan_ionic_graph(&g).unwrap().unwrap();
    assert_eq!(plan.graph(), &before);
    assert!(
        g.atoms
            .iter()
            .any(|a| a.atomic_number == 7 && a.formal_charge == 1)
    );
    assert!(
        g.atoms
            .iter()
            .any(|a| a.atomic_number == 8 && a.formal_charge == -1)
    );
    let scaled = join(vec![
        multiply(cation(&[1], None), 2),
        multiply(acid(2, &[], &[]), 2),
    ]);
    let scaled_plan=plan_ionic_graph(&scaled).unwrap().unwrap();
    assert_eq!(scaled_plan.graph(),&scaled);
    assert!(matches!(scaled_plan.render(NameKind::Preferred),Err(NamingFailure::Unresolved{..})));
    assert!(scaled_plan.render(NameKind::Systematic).is_ok());
    let mut extra = g.clone();
    let mut neutral = one(empty());
    neutral.atoms.clear();
    neutral.components.clear();
    atom(&mut neutral, 6, 0, 4);
    neutral = one(neutral);
    extra = join(vec![extra, neutral]);
    assert!(plan_ionic_graph(&extra).unwrap().is_none());
    let wrong = join(vec![cation(&[1], None), multiply(acid(2, &[], &[]), 2)]);
    assert!(plan_ionic_graph(&wrong).unwrap().is_none());
    assert!(
        structure_to_name(
            &wrong,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .is_err()
    );
    let unsorted = "sodium potassium diacetate";
    let a = analyze_ionic_name(unsorted).unwrap().unwrap();
    assert!(a.supplied_designation.is_none());
    assert_eq!(a.preferred.unwrap().name, "potassium sodium diacetate");
    assert!(name_to_structure(&input(unsorted, Some(NameKind::Preferred))).is_err());
}

#[test]
fn ordinary_neutral_functional_class_names_are_not_intercepted_as_ions() {
    // P-65.6.3.2.1: ordinary esters remain on the neutral organic AST path.
    let mut ester = acid(2, &[], &[]);
    ester.components.clear();
    let oxygen = ester
        .atoms
        .iter()
        .position(|a| a.atomic_number == 8 && a.formal_charge == -1)
        .unwrap();
    ester.atoms[oxygen].formal_charge = 0;
    let first = atom(&mut ester, 6, 0, 2);
    bond(&mut ester, oxygen, first, BondKind::Single);
    let last = atom(&mut ester, 6, 0, 3);
    bond(&mut ester, first, last, BondKind::Single);
    ester = one(ester);
    assert!(parse_ionic_name("ethyl acetate").unwrap().is_none());
    let parsed = name_to_structure(&input("ethyl acetate", None)).unwrap();
    assert!(ester.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(preferred(&ester), "ethyl acetate");
    // Every explicit copy gets its own mapping, not the representative IDs.
    let repeated = join(vec![
        atomic(19, 1, 1),
        atomic(11, 1, 1),
        acid(2, &[], &[]),
        acid(2, &[], &[]),
    ]);
    let plan = plan_ionic_graph(&repeated).unwrap().unwrap();
    assert_eq!(plan.components().len(), 4);
    assert_eq!(
        plan.render(NameKind::Preferred).unwrap().name,
        "potassium sodium diacetate"
    );
    for component in plan
        .components()
        .iter()
        .filter(|c| c.organic_plan().is_some())
    {
        assert!(
            component
                .organic_plan()
                .unwrap()
                .numbering()
                .iter()
                .all(|v| component.atoms().contains(&v.atom))
        );
    }
}

#[test]
fn standalone_retention_and_pin_properties_do_not_transfer_to_binary_salts() {
    // P-63.8.3/P-77.2.2: a remaining OH requires a substitutive anion.
    // Check the internal plan too, so public filtering cannot hide a false trace.
    let partial_polyol = alcohol(2, true);
    let partial_plan = plan_ionic_graph(&partial_polyol).unwrap().unwrap();
    assert!(partial_plan.render(NameKind::Retained).is_err());
    assert_eq!(
        partial_plan.render(NameKind::Preferred).unwrap().name,
        "2-hydroxyethan-1-olate"
    );
    // P-12.3/P-72.2.2.2.2: explicit independent structures, not parsed targets.
    let mut propan_2_olate = empty();
    let left = atom(&mut propan_2_olate, 6, 0, 3);
    let middle = atom(&mut propan_2_olate, 6, 0, 1);
    let right = atom(&mut propan_2_olate, 6, 0, 3);
    let oxygen = atom(&mut propan_2_olate, 8, -1, 0);
    for (a, b) in [(left, middle), (middle, right), (middle, oxygen)] {
        bond(&mut propan_2_olate, a, b, BondKind::Single);
    }
    let propan_2_olate = one(propan_2_olate);
    for (name, graph) in [
        ("methoxide", alcohol(1, false)),
        ("acetate", acid(2, &[], &[])),
    ] {
        for kind in [NameKind::Preferred, NameKind::Retained] {
            let named = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind,
                },
            )
            .unwrap();
            assert_eq!(named.name, name);
            assert_eq!(
                named.iupac_designation(),
                Some(NameDesignation::RetainedPreferred)
            );
            assert_eq!(named.is_retained_name(), Some(true));
            let parsed = name_to_structure(&input(name, Some(kind))).unwrap();
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
            assert_eq!(
                parsed.iupac_designation(),
                Some(NameDesignation::RetainedPreferred)
            );
        }
    }
    assert_eq!(preferred(&propan_2_olate), "propan-2-olate");
    let retained = structure_to_name(
        &propan_2_olate,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        },
    )
    .unwrap();
    assert_eq!(retained.name, "isopropoxide");
    assert_eq!(
        retained.iupac_designation(),
        Some(NameDesignation::RetainedGeneral)
    );
    assert_eq!(retained.is_retained_name(), Some(true));
    let a = analyze_ionic_name("isopropoxide").unwrap().unwrap();
    assert_eq!(
        a.supplied_designation,
        Some(NameDesignation::RetainedGeneral)
    );
    let parsed = name_to_structure(&input("isopropoxide", Some(NameKind::Retained))).unwrap();
    assert!(propan_2_olate.is_isomorphic_to(&parsed.graph).unwrap());
    // P-12.4: checking retained input identity does not replace the selected PIN.
    assert_eq!(parsed.canonical_name, "propan-2-olate");
    let a = chemsema_nomenclature::analyze_name(
        &input("isopropoxide", Some(NameKind::Retained)),
        &chemsema_nomenclature::NameAnalysisOptions::default(),
    )
    .unwrap();
    assert_eq!(
        a.supplied.designation,
        Some(NameDesignation::RetainedGeneral)
    );
    assert_eq!(a.supplied.is_retained, Some(true));
    assert!(a.input_requirement.is_ok());
    assert!(propan_2_olate.is_isomorphic_to(&a.parsed.graph).unwrap());
    assert!(name_to_structure(&input("isopropoxide", Some(NameKind::Preferred))).is_err());
    for (name, graph, designation) in [
        (
            "sodium methoxide",
            join(vec![atomic(11, 1, 1), alcohol(1, false)]),
            NameDesignation::Preferred,
        ),
        (
            "sodium isopropoxide",
            join(vec![atomic(11, 1, 1), propan_2_olate]),
            NameDesignation::GeneralSystematic,
        ),
    ] {
        let a = analyze_ionic_name(name).unwrap().unwrap();
        assert_eq!(a.supplied_designation, Some(designation));
        assert!(graph.is_isomorphic_to(&a.parsed.graph).unwrap());
        assert!(name_to_structure(&input(name, Some(NameKind::Retained))).is_err());
        assert!(
            structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Retained
                }
            )
            .is_err()
        );
        let named = structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.iupac_designation(), Some(NameDesignation::Preferred));
        assert_ne!(named.is_retained_name(), Some(true));
    }
}

#[test]
fn general_atomic_coefficients_compose_independent_species_without_ratio_reduction() {
    // P-65.6.2.1/P-14.2.1/P-16.3: explicit charge/H/count targets.
    let rows = vec![
        (
            "dilithium sodium triacetate",
            join(vec![
                atomic(3, 1, 2),
                atomic(11, 1, 1),
                multiply(acid(2, &[], &[]), 3),
            ]),
        ),
        (
            "tripotassium disodium pentaacetate",
            join(vec![
                atomic(19, 1, 3),
                atomic(11, 1, 2),
                multiply(acid(2, &[], &[]), 5),
            ]),
        ),
        (
            "dicalcium sodium pentakis(chloroacetate)",
            join(vec![
                atomic(20, 2, 2),
                atomic(11, 1, 1),
                multiply(acid(2, &[(1, 17)], &[]), 5),
            ]),
        ),
        (
            "dimagnesium sodium pentamethoxide",
            join(vec![
                atomic(12, 2, 2),
                atomic(11, 1, 1),
                multiply(alcohol(1, false), 5),
            ]),
        ),
        (
            "diammonium potassium trimethoxide",
            join(vec![
                atomic(7, 1, 2),
                atomic(19, 1, 1),
                multiply(alcohol(1, false), 3),
            ]),
        ),
        (
            "docosalithium sodium tricosaacetate",
            join(vec![
                atomic(3, 1, 22),
                atomic(11, 1, 1),
                multiply(acid(2, &[], &[]), 23),
            ]),
        ),
        (
            "hectalithium sodium henhectaacetate",
            join(vec![
                atomic(3, 1, 100),
                atomic(11, 1, 1),
                multiply(acid(2, &[], &[]), 101),
            ]),
        ),
    ];
    if let Ok(path) = std::env::var("CHEMSEMA_ATOMIC_COEFFICIENT_TARGET_EXPORT") {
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
    for (name, mut graph) in rows {
        assert_eq!(preferred(&graph), name);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        assert_eq!(parsed.iupac_designation(), Some(NameDesignation::Preferred));
        let ast = parse_ionic_name(name).unwrap().unwrap();
        assert_eq!(ast.component_asts.len(), 3);
        let before = graph.clone();
        graph.atoms.reverse();
        graph.bonds.reverse();
        graph.components.reverse();
        for c in &mut graph.components {
            c.atoms.reverse();
        }
        assert_eq!(preferred(&graph), name);
        let plan = plan_ionic_graph(&graph).unwrap().unwrap();
        assert_eq!(plan.graph(), &graph);
        assert!(before.is_isomorphic_to(plan.graph()).unwrap());
    }
    // Same real formula with separately stored copies; no instance maps vanish.
    let expanded = join(vec![
        atomic(3, 1, 1),
        atomic(3, 1, 1),
        atomic(11, 1, 1),
        acid(2, &[], &[]),
        acid(2, &[], &[]),
        acid(2, &[], &[]),
    ]);
    let plan = plan_ionic_graph(&expanded).unwrap().unwrap();
    assert_eq!(plan.components().len(), 6);
    assert_eq!(preferred(&expanded), "dilithium sodium triacetate");
    // The count-two ratio is preserved for interpretation, never reduced to PIN.
    let scaled = join(vec![
        atomic(3, 1, 2),
        atomic(11, 1, 2),
        multiply(acid(2, &[], &[]), 4),
    ]);
    let scaled_plan=plan_ionic_graph(&scaled).unwrap().unwrap();
    assert_eq!(scaled_plan.graph(),&scaled);
    assert!(matches!(scaled_plan.render(NameKind::Preferred),Err(NamingFailure::Unresolved{..})));
    assert!(scaled_plan.render(NameKind::Systematic).is_ok());
    assert!(
        name_to_structure(&input(
            "dilithium sodium diacetate",
            Some(NameKind::Preferred)
        ))
        .is_err()
    );
    let wrong = join(vec![
        atomic(3, 1, 2),
        atomic(11, 1, 1),
        multiply(acid(2, &[], &[]), 2),
    ]);
    assert!(plan_ionic_graph(&wrong).unwrap().is_none());
}

#[test]
fn general_counteranion_cannot_hide_atomic_cation_order_in_repeated_formula() {
    let expected=join(vec![atomic(3,1,2),atomic(11,1,2),multiply(alcohol(1,false),4)]);
    let good=analyze_ionic_name("dilithium disodium tetramethanolate").unwrap().unwrap();
    assert!(good.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert_eq!(good.supplied_designation,Some(NameDesignation::GeneralSystematic));
    assert!(good.preferred.is_err());
    let bad=analyze_ionic_name("disodium dilithium tetramethanolate").unwrap().unwrap();
    assert!(bad.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(bad.supplied_designation.is_none());
    assert!(!bad.parsed.whole_syntax_qualified);
}
