//! Literal molecular charge sites and counterion counts, independent of naming.
use chemsema_nomenclature::english::ionic_plan::{parse_ionic_name, plan_ionic_graph};
use chemsema_nomenclature::{graph::*, *};

#[derive(Clone, Copy)]
enum Counter {
    None,
    Halide(u8),
    Sulfate,
}
fn target(
    n: usize,
    sites: &[(usize, bool)],
    halo: &[(usize, u8)],
    kekule: bool,
    counter: Counter,
    repeat: u32,
) -> ChemicalGraphV1 {
    let size = if n == 0 { 6 } else { n };
    let mut atoms = vec![(6, 0); size];
    let mut bonds = Vec::new();
    let mut edge = |a, b, k| bonds.push((a, b, k));
    for i in 1..size {
        edge(
            i - 1,
            i,
            if n == 0 {
                if kekule {
                    if i % 2 == 1 {
                        BondKind::Double
                    } else {
                        BondKind::Single
                    }
                } else {
                    BondKind::Aromatic
                }
            } else {
                BondKind::Single
            },
        );
    }
    if n == 0 {
        edge(
            size - 1,
            0,
            if kekule {
                BondKind::Single
            } else {
                BondKind::Aromatic
            },
        );
    }
    for &(p, positive) in sites {
        edge(p - 1, atoms.len(), BondKind::Single);
        atoms.push((7, if positive { 1 } else { 0 }));
    }
    for &(p, z) in halo {
        edge(p - 1, atoms.len(), BondKind::Single);
        atoms.push((z, 0));
    }
    let organic = atoms.len();
    let q = sites.iter().filter(|(_, positive)| *positive).count() as u32 * repeat;
    let mut components = vec![(0..organic, repeat)];
    match counter {
        Counter::None => (),
        Counter::Halide(z) => {
            atoms.push((z, -1));
            components.push((organic..atoms.len(), q));
        }
        Counter::Sulfate => {
            assert_eq!(q % 2, 0);
            atoms.extend([(16, 0), (8, 0), (8, 0), (8, -1), (8, -1)]);
            for i in 1..5 {
                bonds.push((
                    organic,
                    organic + i,
                    if i < 3 {
                        BondKind::Double
                    } else {
                        BondKind::Single
                    },
                ));
            }
            components.push((organic..atoms.len(), q / 2));
        }
    }
    let atoms = atoms
        .iter()
        .enumerate()
        .map(|(i, &(z, q))| {
            let capacity = match z {
                6 => 8,
                7 => {
                    if q == 1 {
                        8
                    } else {
                        6
                    }
                }
                8 => {
                    if q == -1 {
                        2
                    } else {
                        4
                    }
                }
                16 => 12,
                _ => {
                    if q == -1 {
                        0
                    } else {
                        2
                    }
                }
            };
            let used = bonds
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => panic!("target bond"),
                })
                .sum::<u8>();
            assert!(capacity >= used && (capacity - used) % 2 == 0);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: q,
                implicit_hydrogens: (capacity - used) / 2,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        components: components
            .into_iter()
            .enumerate()
            .map(|(i, (range, count))| ComponentV1 {
                id: format!("c{i}"),
                atoms: range.map(|i| format!("a{i}")).collect(),
                count,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}
// The exact GraphV1 isomorphism API preserves stored component.count.
// This bounded independent reader expands actual instances for composition
// comparison without modifying either authoritative input or the naming plan.
fn expanded_instances(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    assert!(g.stereo.is_empty() && g.assumptions.is_empty());
    assert!(g.bonds.iter().all(|b| b.dative_direction.is_none()));
    let mut out = ChemicalGraphV1 {
        schema: g.schema.clone(),
        atoms: vec![],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    };
    for (i, c) in g.components.iter().enumerate() {
        for j in 0..c.count {
            let prefix = format!("instance-{i}-{j}-");
            let names = c
                .atoms
                .iter()
                .map(|id| (id.clone(), format!("{prefix}{id}")))
                .collect::<std::collections::BTreeMap<_, _>>();
            for a in g.atoms.iter().filter(|a| c.atoms.contains(&a.id)) {
                let mut a = a.clone();
                a.id = names[&a.id].clone();
                out.atoms.push(a);
            }
            for b in g
                .bonds
                .iter()
                .filter(|b| b.atoms.iter().all(|id| c.atoms.contains(id)))
            {
                let mut b = b.clone();
                b.id = format!("{prefix}{}", b.id);
                b.atoms = [names[&b.atoms[0]].clone(), names[&b.atoms[1]].clone()];
                out.bonds.push(b);
            }
            out.components.push(ComponentV1 {
                id: prefix,
                atoms: c.atoms.iter().map(|id| names[id].clone()).collect(),
                count: 1,
            });
        }
    }
    out.validate().unwrap();
    out
}
fn changed(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let names = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("x{}", i * 19 + seed * 7)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = names[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [names[&b.atoms[1]].clone(), names[&b.atoms[0]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|a| names[a].clone()).collect();
    }
    g.atoms.sort_by_key(|a| a.id.clone());
    let n = g.atoms.len();
    g.atoms.rotate_left(seed % n);
    g.bonds.reverse();
    g.components.reverse();
    g
}
fn cases(k: bool) -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (
            target(2, &[(1, true), (2, true)], &[], k, Counter::None, 1),
            "ethane-1,2-bis(aminium)",
        ),
        (
            target(2, &[(1, true), (2, true)], &[], k, Counter::Halide(17), 1),
            "ethane-1,2-bis(aminium) bis(chloride)",
        ),
        (
            target(3, &[(1, true), (3, true)], &[], k, Counter::Halide(35), 1),
            "propane-1,3-bis(aminium) bis(bromide)",
        ),
        (
            target(
                3,
                &[(1, true), (2, false), (3, true)],
                &[],
                k,
                Counter::Halide(53),
                1,
            ),
            "2-aminopropane-1,3-bis(aminium) bis(iodide)",
        ),
        (
            target(
                3,
                &[(1, true), (2, true), (3, true)],
                &[],
                k,
                Counter::Halide(9),
                1,
            ),
            "propane-1,2,3-tris(aminium) tris(fluoride)",
        ),
        (
            target(
                2,
                &[(1, true), (2, true)],
                &[(1, 35)],
                k,
                Counter::Halide(17),
                1,
            ),
            "1-bromoethane-1,2-bis(aminium) bis(chloride)",
        ),
        (
            target(0, &[(1, true), (2, true)], &[], k, Counter::Halide(17), 1),
            "benzene-1,2-bis(aminium) bis(chloride)",
        ),
        (
            target(2, &[(1, true), (2, true)], &[], k, Counter::Sulfate, 1),
            "ethane-1,2-bis(aminium) sulfate",
        ),
        (
            target(1, &[(1, true), (1, true)], &[], k, Counter::Halide(17), 1),
            "methane-1,1-bis(aminium) bis(chloride)",
        ),
        (
            target(
                2,
                &[(1, true), (2, true)],
                &[(1, 9), (1, 9), (2, 9), (2, 9)],
                k,
                Counter::Halide(17),
                1,
            ),
            "1,1,2,2-tetrafluoroethane-1,2-bis(aminium) bis(chloride)",
        ),
        (
            target(
                4,
                &[(1, true), (2, true), (3, true), (4, true)],
                &[],
                k,
                Counter::Halide(17),
                1,
            ),
            "butane-1,2,3,4-tetrakis(aminium) tetrakis(chloride)",
        ),
        (
            target(
                0,
                &[(1, true), (3, true), (4, false)],
                &[(5, 35)],
                k,
                Counter::Halide(17),
                1,
            ),
            "4-amino-5-bromobenzene-1,3-bis(aminium) bis(chloride)",
        ),
    ]
}

#[test]
fn actual_multiple_n_charge_sites_use_shared_parent_numbering_and_cumulative_suffix() {
    if let Ok(path) = std::env::var("CHEMSEMA_POLYAMINIUM_TARGET_EXPORT") {
        let rows=cases(false).into_iter().enumerate().map(|(i,(g,name))|
            serde_json::json!({"id":format!("p{:02}",i+1),"name":name,"graph":g})).collect::<Vec<_>>();
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &rows).unwrap();
    }
    for k in [false, true] {
        for (g, name) in cases(k) {
            g.validate().unwrap();
            let p = plan_ionic_graph(&g)
                .unwrap()
                .unwrap_or_else(|| panic!("no mapped polycation {name}"));
            let c = p.components().iter().find(|c| c.charge() > 0).unwrap();
            assert_eq!(c.nitrogen_ion_sites().len(), c.charge() as usize);
            assert!(
                c.ionic_site().is_none(),
                "no arbitrary scalar site for {name}"
            );
            for id in c.nitrogen_ion_sites() {
                let a = g.atoms.iter().find(|a| &a.id == id).unwrap();
                assert_eq!(
                    (a.atomic_number, a.formal_charge, a.implicit_hydrogens),
                    (7, 1, 3)
                );
            }
            assert_eq!(p.render(NameKind::Preferred).unwrap().name, name);
            for seed in 0..5 {
                assert_eq!(
                    structure_to_name(&changed(&g, seed), &options())
                        .unwrap()
                        .name,
                    name
                );
            }
        }
    }
}

#[test]
fn inverse_polyaminium_builds_all_real_sites_before_separate_selection() {
    for (g, name) in cases(false) {
        let p = parse_ionic_name(name)
            .unwrap()
            .unwrap_or_else(|| panic!("no inverse {name}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let public = name_to_structure(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(public.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let v2 = name_to_structure_v2(&input(name, Some(NameKind::Preferred))).unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}

#[test]
fn graph_preserving_general_adduct_gets_binary_pin_without_becoming_pin_itself() {
    let a = analyze_name(
        &input(
            "ethane-1,2-diamine dihydrochloride",
            Some(NameKind::Systematic),
        ),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(
        a.parsed
            .graph
            .is_isomorphic_to(&target(
                2,
                &[(1, true), (2, true)],
                &[],
                false,
                Counter::Halide(17),
                1
            ))
            .unwrap()
    );
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "ethane-1,2-bis(aminium) bis(chloride)"
    );
    assert!(
        name_to_structure(&input(
            "ethane-1,2-diamine dihydrochloride",
            Some(NameKind::Preferred)
        ))
        .is_err()
    );
}

#[test]
fn source_multiplier_status_does_not_follow_the_successful_selected_output() {
    let expected = target(
        2,
        &[(1, true), (2, true)],
        &[],
        false,
        Counter::Halide(17),
        1,
    );
    for name in [
        "ethane-1,2-di(aminium) bis(chloride)",
        "ethane-1,2-diaminium bis(chloride)",
    ] {
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert!(a.input_requirement.is_err(), "{name}: {:?}", a.supplied);
        assert_eq!(a.supplied.general_use, None);
        assert_eq!(
            a.requested_output.unwrap().unwrap().name,
            "ethane-1,2-bis(aminium) bis(chloride)"
        );
    }
    assert!(
        name_to_structure(&input(
            "ethane-1,2-bis(aminium) dichloride",
            Some(NameKind::Preferred)
        ))
        .is_err()
    );
    assert!(matches!(
        name_to_structure(&input("bis[ethane-1,2-bis(aminium)] tris(chloride)", None)),
        Err(NamingFailure::InvalidInput { .. })
    ));
}
#[test]
fn repeated_formula_units_and_expanded_anions_keep_charge_separate_from_count() {
    let g = target(2, &[(1, true), (2, true)], &[], false, Counter::Sulfate, 2);
    let name = "bis[ethane-1,2-bis(aminium)] bis(sulfate)";
    let general = NamingOptions {
        kind: NameKind::Systematic,
        ..options()
    };
    let result = structure_to_name(&g, &general).unwrap();
    assert_eq!(result.name, name);
    assert_eq!(result.kind, NameKind::Systematic);
    assert_eq!(
        result.iupac_designation(),
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert!(matches!(
        structure_to_name(&g, &options()),
        Err(NamingFailure::Unresolved { .. })
    ));
    assert!(
        name_to_structure(&input(name, Some(NameKind::Systematic)))
            .unwrap()
            .graph
            .is_isomorphic_to(&g)
            .unwrap()
    );
    assert!(g.components.iter().all(|c| c.count == 2));
    let folded = target(
        2,
        &[(1, true), (2, true)],
        &[],
        false,
        Counter::Halide(17),
        1,
    );
    let mut expanded = folded.clone();
    let id = expanded.components[1].atoms[0].clone();
    let mut atom = expanded.atoms.iter().find(|a| a.id == id).unwrap().clone();
    atom.id = "second-chloride".into();
    expanded.components[1].count = 1;
    expanded.components.push(ComponentV1 {
        id: "expanded-anion".into(),
        atoms: vec![atom.id.clone()],
        count: 1,
    });
    expanded.atoms.push(atom);
    assert!(
        expanded_instances(&folded)
            .is_isomorphic_to(&expanded_instances(&expanded))
            .unwrap()
    );
    let folded_plan = plan_ionic_graph(&folded).unwrap().unwrap();
    let expanded_plan = plan_ionic_graph(&expanded).unwrap().unwrap();
    assert_eq!(folded_plan.graph(), &folded);
    assert_eq!(expanded_plan.graph(), &expanded);
    assert_eq!(folded_plan.components().len(), 2);
    assert_eq!(expanded_plan.components().len(), 3);
    assert_eq!(
        structure_to_name(&expanded, &options()).unwrap().name,
        "ethane-1,2-bis(aminium) bis(chloride)"
    );
}
#[test]
fn all_720_carbon_storage_permutations_use_actual_aromatic_cycle_and_charged_set() {
    let g = target(
        0,
        &[(1, true), (3, true), (4, false)],
        &[(5, 35)],
        false,
        Counter::Halide(17),
        1,
    );
    fn permutations(prefix: &mut Vec<usize>, unused: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if unused.is_empty() {
            out.push(prefix.clone());
            return;
        }
        for i in 0..unused.len() {
            let v = unused.remove(i);
            prefix.push(v);
            permutations(prefix, unused, out);
            prefix.pop();
            unused.insert(i, v);
        }
    }
    let mut orders = Vec::new();
    permutations(&mut vec![], &mut (0..6).collect(), &mut orders);
    assert_eq!(orders.len(), 720);
    for order in orders {
        let mut p = g.clone();
        p.atoms = order
            .into_iter()
            .map(|i| g.atoms[i].clone())
            .chain(g.atoms[6..].iter().cloned())
            .collect();
        assert_eq!(
            plan_ionic_graph(&p)
                .unwrap()
                .unwrap()
                .render(NameKind::Preferred)
                .unwrap()
                .name,
            "4-amino-5-bromobenzene-1,3-bis(aminium) bis(chloride)"
        );
    }
}

#[test]
fn elided_basic_source_suffix_and_wrong_outer_frame_keep_structure_without_qualification() {
    let g = target(
        4,
        &[(1, true), (2, true), (3, true), (4, true)],
        &[],
        false,
        Counter::Halide(17),
        1,
    );
    let a = analyze_name(
        &input(
            "butane-1,2,3,4-tetraminium tetrakis(chloride)",
            Some(NameKind::Systematic),
        ),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.general_use, None);
    let a = analyze_name(
        &input(
            "bis(ethane-1,2-bis(aminium)) bis(sulfate)",
            Some(NameKind::Systematic),
        ),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(
        a.parsed
            .graph
            .is_isomorphic_to(&target(
                2,
                &[(1, true), (2, true)],
                &[],
                false,
                Counter::Sulfate,
                2
            ))
            .unwrap()
    );
    assert!(a.input_requirement.is_err());
    assert_eq!(a.supplied.general_use, None);
}

// Independent disconnected-union builder; every original atom attribute,
// bond, count and component is retained, only reference IDs are relabelled.
fn union_targets(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut result = left.clone();
    assert!(right.stereo.is_empty() && right.assumptions.is_empty());
    let rename = |id: &str| format!("right-{id}");
    result
        .atoms
        .extend(right.atoms.iter().cloned().map(|mut a| {
            a.id = rename(&a.id);
            a
        }));
    result
        .bonds
        .extend(right.bonds.iter().cloned().map(|mut b| {
            b.id = rename(&b.id);
            b.atoms = [rename(&b.atoms[0]), rename(&b.atoms[1])];
            b
        }));
    result
        .components
        .extend(right.components.iter().cloned().map(|mut c| {
            c.id = rename(&c.id);
            c.atoms = c.atoms.iter().map(|id| rename(id)).collect();
            c
        }));
    result.validate().unwrap();
    result
}

#[test]
fn mixed_aromatic_storage_forms_group_only_identical_complete_species() {
    let aromatic = target(0, &[(1, true), (2, true)], &[], false, Counter::Sulfate, 1);
    let kekule = target(0, &[(1, true), (2, true)], &[], true, Counter::Sulfate, 1);
    let general = NamingOptions {
        kind: NameKind::Systematic,
        ..options()
    };
    let expected = "bis[benzene-1,2-bis(aminium)] bis(sulfate)";
    for right in [&aromatic, &kekule] {
        let graph = union_targets(&aromatic, right);
        let plan = plan_ionic_graph(&graph)
            .unwrap()
            .expect("equivalent benzene species must share a composition group");
        assert_eq!(plan.graph(), &graph);
        assert_eq!(plan.components().len(), 4);
        assert!(plan.components().iter().all(|c| c.count() == 1));
        for seed in 0..5 {
            assert_eq!(
                structure_to_name(&changed(&graph, seed), &general)
                    .unwrap()
                    .name,
                expected
            );
        }
    }
    // Positional isomers must never become one species by aromatic perception.
    let meta = target(0, &[(1, true), (3, true)], &[], true, Counter::Sulfate, 1);
    let mixture = union_targets(&aromatic, &meta);
    if let Some(plan) = plan_ionic_graph(&mixture).unwrap() {
        assert_ne!(plan.render(NameKind::Systematic).unwrap().name, expected);
    }
}
