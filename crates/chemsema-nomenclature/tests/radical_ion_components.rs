//! P75/P77 composition tested against literal independent chemical graphs.
use chemsema_nomenclature::english::ionic_plan::{
    IonicComponentAst, analyze_ionic_name, parse_ionic_name, plan_ionic_graph,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{graph::*, *};
fn graph(rows: &[(u8, i16, u8, bool)], edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let atoms: Vec<_> = rows
        .iter()
        .enumerate()
        .map(|(i, &(z, q, h, r))| AtomV1 {
            id: format!("a{i}"),
            atomic_number: z,
            formal_charge: q,
            implicit_hydrogens: h,
            radical: if r {
                RadicalState::Doublet
            } else {
                RadicalState::None
            },
            isotope: None,
        })
        .collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "m".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("b{i}"),
                atoms: [format!("a{a}"), format!("a{b}")],
                kind: k.clone(),
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    }
}
fn aminium(count: u32) -> ChemicalGraphV1 {
    let mut g = graph(
        &[(6, 0, 3, false), (7, 1, 3, false)],
        &[(0, 1, BondKind::Single)],
    );
    g.components[0].count = count;
    g
}
fn acetate() -> ChemicalGraphV1 {
    graph(
        &[
            (6, 0, 3, false),
            (6, 0, 0, false),
            (8, 0, 0, false),
            (8, -1, 0, false),
        ],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Double),
            (1, 3, BondKind::Single),
        ],
    )
}
fn chain(rows: &[(u8, i16, u8, bool)], halo: bool) -> ChemicalGraphV1 {
    let mut e = (1..rows.len() - usize::from(halo))
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    if halo {
        e.push((rows.len() - 2, rows.len() - 1, BondKind::Single));
    }
    graph(rows, &e)
}
fn join(parts: Vec<ChemicalGraphV1>) -> ChemicalGraphV1 {
    let mut out = graph(&[], &[]);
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
fn targets() -> Vec<(&'static str, ChemicalGraphV1)> {
    vec![
        (
            "methanaminium methanidyl",
            join(vec![aminium(1), graph(&[(6, -1, 2, true)], &[])]),
        ),
        (
            "methanaminium ethan-2-id-1-yl",
            join(vec![
                aminium(1),
                chain(&[(6, 0, 2, true), (6, -1, 2, false)], false),
            ]),
        ),
        (
            "methanaminium ethan-1-id-1-yl",
            join(vec![
                aminium(1),
                chain(&[(6, -1, 1, true), (6, 0, 3, false)], false),
            ]),
        ),
        (
            "methanaminium propan-3-id-1-yl",
            join(vec![
                aminium(1),
                chain(
                    &[(6, 0, 2, true), (6, 0, 2, false), (6, -1, 2, false)],
                    false,
                ),
            ]),
        ),
        (
            "methanaminium 2-chloroethan-2-id-1-yl",
            join(vec![
                aminium(1),
                chain(
                    &[(6, 0, 2, true), (6, -1, 1, false), (17, 0, 0, false)],
                    true,
                ),
            ]),
        ),
        (
            "methanaminium 3-chloropropan-3-id-1-yl",
            join(vec![
                aminium(1),
                chain(
                    &[
                        (6, 0, 2, true),
                        (6, 0, 2, false),
                        (6, -1, 1, false),
                        (17, 0, 0, false),
                    ],
                    true,
                ),
            ]),
        ),
        (
            "bis(methanaminium) propane-1,3-diid-2-yl",
            join(vec![
                aminium(2),
                chain(
                    &[(6, -1, 2, false), (6, 0, 1, true), (6, -1, 2, false)],
                    false,
                ),
            ]),
        ),
        (
            "bis(methanaminium) propane-1,3-diid-1,3-diyl",
            join(vec![
                aminium(2),
                chain(
                    &[(6, -1, 1, true), (6, 0, 2, false), (6, -1, 1, true)],
                    false,
                ),
            ]),
        ),
        (
            "methyliumyl acetate",
            join(vec![graph(&[(6, 1, 2, true)], &[]), acetate()]),
        ),
        (
            "chloromethyliumyl acetate",
            join(vec![
                graph(
                    &[(6, 1, 1, true), (17, 0, 0, false)],
                    &[(0, 1, BondKind::Single)],
                ),
                acetate(),
            ]),
        ),
    ]
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}
fn opts(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn check_bindings(ast: &IonicComponentAst, g: &ChemicalGraphV1) {
    if let IonicComponentAst::CarbonRadicalIon {
        sites,
        radicals,
        atoms,
        count,
        ..
    } = ast
    {
        assert!(
            g.components
                .iter()
                .any(|c| c.count == *count && c.atoms == *atoms)
        );
        for s in sites {
            assert!(atoms.contains(&s.atom));
            assert_eq!(
                g.atoms
                    .iter()
                    .find(|a| a.id == s.atom)
                    .unwrap()
                    .formal_charge,
                s.charge
            );
        }
        for id in radicals {
            assert!(atoms.contains(id));
            assert_eq!(
                g.atoms.iter().find(|a| &a.id == id).unwrap().radical,
                RadicalState::Doublet
            );
        }
    }
}
#[test]
fn real_radical_ions_join_the_existing_component_ast_and_public_paths() {
    for (name, g) in targets() {
        g.validate().unwrap();
        let unchanged = g.clone();
        let plan = plan_ionic_graph(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &g);
        assert!(plan.salt_pin_basis().is_some());
        assert_eq!(
            plan.components()
                .iter()
                .map(|c| c.radical_sites().len())
                .sum::<usize>(),
            g.atoms
                .iter()
                .filter(|a| a.radical == RadicalState::Doublet)
                .count()
        );
        for c in plan.components() {
            for id in c.radical_sites() {
                assert!(c.atoms().contains(id));
            }
            for s in c.carbon_ion_sites() {
                assert!(c.atoms().contains(&s.atom));
            }
        }
        let named = structure_to_name(&g, &opts(NameKind::Preferred)).unwrap();
        assert_eq!(named.name, name);
        assert_eq!(named.kind, NameKind::Preferred);
        assert!(
            named
                .iupac_designation()
                .is_some_and(|d| d.satisfies(NameKind::Preferred))
        );
        validate_decision_trace(&named.decisions).unwrap();
        let direct = parse_ionic_name(name).unwrap().unwrap();
        assert!(direct.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert!(
            direct
                .component_asts
                .iter()
                .any(|a| matches!(a, IonicComponentAst::CarbonRadicalIon { .. }))
        );
        for ast in &direct.component_asts {
            check_bindings(ast, &direct.graph);
        }
        let p = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(p.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(p.canonical_name, name);
        validate_decision_trace(&p.decisions).unwrap();
        let v2 = name_to_structure_v2_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(
            v2.graph
                .clone()
                .try_into_v1()
                .unwrap()
                .is_isomorphic_to(&g)
                .unwrap()
        );
        assert_eq!(
            structure_v2_to_name(&v2.graph, &opts(NameKind::Preferred))
                .unwrap()
                .name,
            name
        );
        assert!(
            name_to_structure_with_context(
                &input(name, None),
                NameInterpretationContext::Substituent
            )
            .is_err()
        );
        assert!(
            name_to_structure_with_context(
                &input(name, None),
                NameInterpretationContext::Unspecified
            )
            .is_err()
        );
        assert_eq!(g, unchanged);
    }
    // Same species explicitly repeated or count-compressed: preserve each original mapping.
    let (_, compressed) = targets().remove(6);
    let anion = chain(
        &[(6, -1, 2, false), (6, 0, 1, true), (6, -1, 2, false)],
        false,
    );
    let explicit = join(vec![aminium(1), anion, aminium(1)]);
    // Exact graph isomorphism preserves stored atom count and each original
    // component coefficient. Expand only test copies to compare formula units;
    // never rewrite the authoritative input or production component maps.
    assert!(!compressed.is_isomorphic_to(&explicit).unwrap());
    assert!(
        expanded_formula_unit(&compressed)
            .is_isomorphic_to(&explicit)
            .unwrap()
    );
    let p = plan_ionic_graph(&explicit).unwrap().unwrap();
    assert_eq!(p.components().len(), 3);
    assert_eq!(
        p.render(NameKind::Preferred).unwrap().name,
        "bis(methanaminium) propane-1,3-diid-2-yl"
    );
}
fn expanded_formula_unit(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    assert!(g.stereo.is_empty());
    assert!(g.free_valence_topology().unwrap().sites.is_empty());
    let mut parts = vec![];
    for c in &g.components {
        for _ in 0..c.count {
            let mut p = g.clone();
            p.atoms.retain(|a| c.atoms.contains(&a.id));
            p.bonds
                .retain(|b| c.atoms.contains(&b.atoms[0]) && c.atoms.contains(&b.atoms[1]));
            let mut one = c.clone();
            one.count = 1;
            p.components = vec![one];
            parts.push(p);
        }
    }
    join(parts)
}
#[test]
fn whole_salt_and_component_pin_proofs_remain_separate() {
    // A source-general component spelling cannot certify an unreviewed
    // complete salt. Keep that component property in the AST only.
    let name = "ethan-1-ylium chloride";
    let expected = join(vec![
        chain(&[(6, 1, 2, false), (6, 0, 3, false)], false),
        graph(&[(17, -1, 0, false)], &[]),
    ]);
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert!(a.parsed.general_form);
    assert!(a.parsed.component_asts.iter().any(|c| matches!(
        c,
        IonicComponentAst::Carbon {
            general_form: true,
            ..
        }
    )));
    assert!(a.supplied_designation.is_none());
    assert!(a.preferred.is_err());
    let p =
        name_to_structure_with_context(&input(name, None), NameInterpretationContext::Molecular)
            .unwrap();
    assert!(p.graph.is_isomorphic_to(&expected).unwrap());
    assert!(p.iupac_designation().is_none());
    assert!(p.is_retained_name().is_none());
    assert!(
        chemsema_nomenclature::english::general::qualified_public_name_designation(
            name,
            NameKind::Preferred
        )
        .is_none()
    );
    let v2 =
        name_to_structure_v2_with_context(&input(name, None), NameInterpretationContext::Molecular)
            .unwrap();
    assert!(
        v2.graph
            .clone()
            .try_into_v1()
            .unwrap()
            .is_isomorphic_to(&expected)
            .unwrap()
    );
    assert!(v2.iupac_designation().is_none());
    assert!(p.warnings.iter().any(|w| w.contains("unavailable")));
    for kind in [
        NameKind::Preferred,
        NameKind::Systematic,
        NameKind::Retained,
    ] {
        assert!(
            name_to_structure_with_context(
                &input(name, Some(kind)),
                NameInterpretationContext::Molecular
            )
            .is_err()
        );
    }
    let anion = chain(&[(6, 0, 2, true), (6, -1, 2, false)], false);
    let g = join(vec![graph(&[(11, 1, 0, false)], &[]), anion]);
    let name = "sodium ethan-2-id-1-yl";
    let plan = plan_ionic_graph(&g).unwrap().unwrap();
    assert!(plan.salt_pin_basis().is_none());
    assert!(matches!(
        structure_to_name(&g, &opts(NameKind::Preferred)),
        Err(NamingFailure::Unsupported { .. })
    ));
    let a = analyze_ionic_name(name).unwrap().unwrap();
    assert!(a.preferred.is_err());
    assert!(a.supplied_designation.is_none());
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    let p =
        name_to_structure_with_context(&input(name, None), NameInterpretationContext::Molecular)
            .unwrap();
    assert!(p.graph.is_isomorphic_to(&g).unwrap());
    assert_ne!(p.kind, NameKind::Preferred);
    assert!(p.iupac_designation().is_none());
    assert!(!p.warnings.is_empty());
    assert!(
        name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular
        )
        .is_err()
    );
    // Actual acid salt rule is applicable, but positive C2 component PIN remains unresolved.
    let g = join(vec![
        chain(&[(6, 0, 2, true), (6, 1, 2, false)], false),
        acetate(),
    ]);
    let plan = plan_ionic_graph(&g).unwrap().unwrap();
    assert_eq!(plan.salt_pin_basis(), Some("P-77.3.1"));
    assert!(plan.render(NameKind::Preferred).is_err());
    let general = structure_to_name(&g, &opts(NameKind::Systematic)).unwrap();
    assert_eq!(general.name, "ethan-2-ylium-1-yl ethanoate");
    assert_eq!(general.kind, NameKind::Systematic);
    assert!(general.warnings.iter().any(|w| w.contains("unresolved")));
    let parsed = name_to_structure_with_context(
        &input(&general.name, Some(NameKind::Systematic)),
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(!parsed.warnings.is_empty());
}
fn permute(xs: &mut [usize], at: usize, f: &mut impl FnMut(&[usize])) {
    if at == xs.len() {
        f(xs);
        return;
    }
    for i in at..xs.len() {
        xs.swap(i, at);
        permute(xs, at + 1, f);
        xs.swap(i, at);
    }
}
#[test]
fn atom_storage_permutation_does_not_change_composed_numbering_or_components() {
    let (name, g) = targets().remove(5);
    assert_eq!(g.atoms.len(), 6);
    let mut checked = 0;
    permute(&mut [0, 1, 2, 3, 4, 5], 0, &mut |order| {
        let mut p = g.clone();
        p.atoms = order.iter().map(|&i| g.atoms[i].clone()).collect();
        let map = g
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.id.clone(), format!("x{}", 97 - i * 7)))
            .collect::<std::collections::BTreeMap<_, _>>();
        for a in &mut p.atoms {
            a.id = map[&a.id].clone();
        }
        for b in &mut p.bonds {
            for id in &mut b.atoms {
                *id = map[id].clone();
            }
            b.atoms.reverse();
        }
        p.bonds.reverse();
        for c in &mut p.components {
            for id in &mut c.atoms {
                *id = map[id].clone();
            }
            c.atoms.reverse();
        }
        if checked % 2 == 0 {
            p.components.reverse();
        }
        assert_eq!(
            structure_to_name(&p, &opts(NameKind::Preferred))
                .unwrap()
                .name,
            name
        );
        checked += 1;
    });
    assert_eq!(checked, 720);
}
#[test]
fn unsupported_component_attributes_cannot_fall_through_closed_shell_recognizers() {
    let (_, base) = targets().remove(1);
    for mode in 0..4 {
        let mut g = base.clone();
        let id = g
            .atoms
            .iter()
            .find(|a| a.radical == RadicalState::Doublet)
            .unwrap()
            .id
            .clone();
        match mode {
            0 => g.atoms.iter_mut().find(|a| a.id == id).unwrap().isotope = Some(13),
            1 => g.atoms.iter_mut().find(|a| a.id == id).unwrap().radical = RadicalState::Triplet,
            2 => {
                g.atoms
                    .iter_mut()
                    .find(|a| a.atomic_number == 7)
                    .unwrap()
                    .radical = RadicalState::Doublet;
            }
            _ => {
                g.set_free_valence_topology(FreeValenceTopologyV1 {
                    sites: vec![FreeValenceSiteV1 {
                        atom: id,
                        order: FreeValenceOrderV1::Single,
                    }],
                })
                .unwrap();
            }
        }
        assert!(plan_ionic_graph(&g).is_err() || plan_ionic_graph(&g).unwrap().is_none());
        assert!(structure_to_name(&g, &opts(NameKind::Preferred)).is_err());
    }
    let extra = join(vec![base, graph(&[(6, 0, 4, false)], &[])]);
    assert!(plan_ionic_graph(&extra).unwrap().is_none());
    assert!(structure_to_name(&extra, &opts(NameKind::Preferred)).is_err());
}
