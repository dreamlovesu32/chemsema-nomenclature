//! P-66.6.1/P-44.1.2.2: independently inventoried actual external CHO ring parents.
use chemsema_nomenclature::{graph::*, *};
fn target(
    n: usize,
    aromatic: bool,
    formyl: &[usize],
    extra: &[(usize, u8, u8)],
    long_oxo: bool,
) -> ChemicalGraphV1 {
    let mut z = vec![6; n];
    let mut edges = (0..n)
        .map(|i| {
            (
                i,
                (i + 1) % n,
                if aromatic {
                    BondKind::Aromatic
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    for &c in formyl {
        let a = z.len();
        z.extend([6, 8]);
        edges.extend([(c, a, BondKind::Single), (a, a + 1, BondKind::Double)]);
    }
    for &(c, element, mode) in extra {
        let a = z.len();
        z.push(element);
        edges.push((
            c,
            a,
            if mode == 2 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        ));
        if mode == 3 {
            let methyl = z.len();
            z.push(6);
            edges.push((a, methyl, BondKind::Single));
        }
    }
    if long_oxo {
        let mut prev = 1;
        for _ in 0..7 {
            let a = z.len();
            z.push(6);
            edges.push((prev, a, BondKind::Single));
            prev = a;
        }
        let o = z.len();
        z.push(8);
        edges.push((prev, o, BondKind::Double));
    }
    let atoms = z
        .iter()
        .enumerate()
        .map(|(i, &atomic_number)| {
            let used = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => unreachable!(),
                })
                .sum::<u8>();
            let normal = match atomic_number {
                6 => 8,
                7 => 6,
                8 => 4,
                9 | 17 | 35 | 53 => 2,
                _ => unreachable!(),
            };
            AtomV1 {
                id: format!("literal{i}"),
                atomic_number,
                implicit_hydrogens: (normal - used) / 2,
                formal_charge: 0,
                isotope: None,
                radical: RadicalState::None,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "whole".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .iter()
            .enumerate()
            .map(|(i, (a, b, k))| BondV1 {
                id: format!("edge{i}"),
                atoms: [atoms[*a].id.clone(), atoms[*b].id.clone()],
                kind: *k,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (target(6, true, &[0], &[], false), "benzaldehyde"),
        (
            target(6, true, &[0], &[(3, 17, 1)], false),
            "4-chlorobenzaldehyde",
        ),
        (
            target(6, true, &[0], &[(2, 8, 1)], false),
            "3-hydroxybenzaldehyde",
        ),
        (
            target(6, true, &[0], &[(3, 8, 3)], false),
            "4-methoxybenzaldehyde",
        ),
        (
            target(6, true, &[0, 2], &[], false),
            "benzene-1,3-dicarbaldehyde",
        ),
        (
            target(6, true, &[0], &[(3, 7, 1)], false),
            "4-aminobenzaldehyde",
        ),
        (
            target(6, false, &[0], &[], false),
            "cyclohexanecarbaldehyde",
        ),
        (
            target(6, false, &[0, 0], &[], false),
            "cyclohexane-1,1-dicarbaldehyde",
        ),
        (
            target(5, false, &[0], &[(2, 17, 1)], false),
            "3-chlorocyclopentane-1-carbaldehyde",
        ),
        (
            target(6, false, &[0], &[(3, 8, 2)], false),
            "4-oxocyclohexane-1-carbaldehyde",
        ),
        (
            target(5, false, &[0], &[], true),
            "2-(7-oxoheptyl)cyclopentane-1-carbaldehyde",
        ),
        (
            target(3, false, &[0], &[], false),
            "cyclopropanecarbaldehyde",
        ),
        (
            target(8, false, &[0, 2], &[], false),
            "cyclooctane-1,3-dicarbaldehyde",
        ),
    ]
}
#[test]
fn external_aldehyde_uses_real_ring_parent_and_composable_children() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        g.validate().unwrap();
        let Some(p) = english::plan::plan_organic_graph(&g).unwrap() else {
            missing.push(name);
            continue;
        };
        let p = p.structure.unwrap();
        assert_eq!(p.graph(), &g);
        assert_eq!(p.render().unwrap().name, name);
        let options = NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        };
        assert_eq!(structure_to_name(&g, &options).unwrap().name, name);
        assert_eq!(
            EnglishIupac2013GraphV2Engine
                .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options)
                .unwrap()
                .name,
            name
        );
    }
    assert!(
        missing.is_empty(),
        "missing actual external CHO ring plans: {missing:?}"
    );
}
#[test]
fn direct_external_aldehyde_ast_matches_literal_whole_structure() {
    let mut missing = Vec::new();
    for (g, name) in cases() {
        let Some(parsed) = english::organic_parser::parse_organic_name(name).unwrap() else {
            missing.push(name);
            continue;
        };
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred)
            })
            .unwrap()
            .graph
            .is_isomorphic_to(&g)
            .unwrap(),
            "public {name}"
        );
    }
    assert!(
        missing.is_empty(),
        "missing independent external CHO syntax: {missing:?}"
    );
}

#[test]
fn equivalent_storage_and_benzene_representations_keep_one_ring_numbering() {
    for (original, name) in cases() {
        for seed in 1..=12u64 {
            let mut g = original.clone();
            if g.bonds.iter().any(|b| b.kind == BondKind::Aromatic) && seed % 3 != 0 {
                let mut i = 0;
                for b in &mut g.bonds {
                    if b.kind == BondKind::Aromatic {
                        b.kind = if (i + seed as usize) % 2 == 0 {
                            BondKind::Double
                        } else {
                            BondKind::Single
                        };
                        i += 1;
                    }
                }
            }
            let mut state = seed;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("seed{seed}_{i}")))
                .collect::<std::collections::HashMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                for a in &mut b.atoms {
                    *a = ids[a].clone();
                }
                b.atoms.reverse();
            }
            g.bonds.reverse();
            for c in &mut g.components {
                for a in &mut c.atoms {
                    *a = ids[a].clone();
                }
                c.atoms.reverse();
            }
            let named = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|e| panic!("{name}/seed{seed}: {e:?}"));
            assert_eq!(named.name, name);
            rules::validate_decision_trace(&named.decisions).unwrap();
        }
    }
}
#[test]
fn potentially_senior_acyclic_suffix_candidate_cannot_lose_to_first_ring_success() {
    let mut g = target(5, false, &[0], &[], false);
    g.atoms[1].implicit_hydrogens -= 1;
    for (id, z, h) in [
        ("branch", 6, 1),
        ("cho_a", 6, 1),
        ("o_a", 8, 0),
        ("cho_b", 6, 1),
        ("o_b", 8, 0),
    ] {
        g.atoms.push(AtomV1 {
            id: id.into(),
            atomic_number: z,
            implicit_hydrogens: h,
            formal_charge: 0,
            isotope: None,
            radical: RadicalState::None,
        });
        g.components[0].atoms.push(id.into());
    }
    for (i, (a, b, kind)) in [
        ("literal1", "branch", BondKind::Single),
        ("branch", "cho_a", BondKind::Single),
        ("cho_a", "o_a", BondKind::Double),
        ("branch", "cho_b", BondKind::Single),
        ("cho_b", "o_b", BondKind::Double),
    ]
    .into_iter()
    .enumerate()
    {
        g.bonds.push(BondV1 {
            id: format!("independent{i}"),
            atoms: [a.into(), b.into()],
            kind,
            dative_direction: None,
        });
    }
    g.validate().unwrap();
    // P-44.1.1: the formerly unrepresented side chain now wins on
    // two actual CHO suffixes. Preserve the independently constructed graph.
    let name="2-(2-formylcyclopentyl)propanedial";
    assert_eq!(structure_to_name(&g,&NamingOptions {language:NamingLanguage::English,kind:NameKind::Preferred}).unwrap().name,name);
    assert!(name_to_structure(&NameInput {name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).unwrap().graph.is_isomorphic_to(&g).unwrap());
}
#[test]
fn retained_general_ring_source_and_systematic_form_have_independent_properties() {
    for (name, index, designation, retained) in [
        (
            "benzenecarbaldehyde",
            0,
            english::general::NameDesignation::GeneralSystematic,
            false,
        ),
        (
            "isophthalaldehyde",
            4,
            english::general::NameDesignation::RetainedGeneral,
            true,
        ),
        (
            "3-chlorocyclopentanecarbaldehyde",
            8,
            english::general::NameDesignation::GeneralSystematic,
            false,
        ),
    ] {
        let (g, pin) = cases().remove(index);
        let input = NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        };
        let a = analyze_name(
            &input,
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.designation, Some(designation));
        assert_eq!(a.supplied.is_retained, Some(retained));
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(name_to_structure(&NameInput {
            kind: Some(NameKind::Preferred),
            ..input.clone()
        })
        .is_err());
        if retained {
            assert!(name_to_structure(&NameInput {
                kind: Some(NameKind::Retained),
                ..input
            })
            .unwrap()
            .graph
            .is_isomorphic_to(&g)
            .unwrap());
        }
    }
    let a = analyze_name(
        &NameInput {
            name: "5-chlorobenzaldehyde".into(),
            language: NamingLanguage::English,
            kind: None,
        },
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(a
        .parsed
        .graph
        .is_isomorphic_to(&target(6, true, &[0], &[(2, 17, 1)], false))
        .unwrap());
    assert_eq!(a.supplied.designation, None);
}

#[test]
fn actual_ring_chalcogen_source_keeps_general_and_preferred_properties_separate() {
    // P-66.6.3/Table 6.4/P-14.3.3: independently inventoried ring,
    // methyl, bromine and CH=Se; no name parser constructs this target.
    let mut g = target(6, false, &[0], &[(1, 6, 1), (2, 35, 1)], false);
    let oxygen = g.atoms.iter_mut().find(|a| a.atomic_number == 8).unwrap();
    oxygen.atomic_number = 34;
    g.validate().unwrap();
    let pin = "3-bromo-2-methylcyclohexane-1-carboselenaldehyde";
    let general = NameInput {
        name: "3-bromo-2-methylcyclohexanecarboselenaldehyde".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Systematic),
    };
    let a = analyze_name(
        &general,
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.supplied.designation,
        Some(english::general::NameDesignation::GeneralSystematic)
    );
    assert_eq!(a.supplied.is_retained, Some(false));
    assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
    assert!(name_to_structure(&NameInput {
        kind: Some(NameKind::Preferred),
        ..general
    })
    .is_err());
    let parsed = name_to_structure(&NameInput {
        name: pin.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(
        structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            }
        )
        .unwrap()
        .name,
        pin
    );
}

#[test]
fn oxygen_helper_keeps_external_carbonyl_sites() {
    use chemsema_nomenclature::english::{OxygenFunctionClass,parse_oxygen_name};
    for (target,name) in cases() {
        let result = parse_oxygen_name(name).unwrap_or_else(|e| panic!("{name} {e:?}"));
        assert_eq!(result.class,OxygenFunctionClass::Aldehyde,"{name}");
        let sites = match name {
            "cyclohexane-1,1-dicarbaldehyde" => vec![1,1],
            "benzene-1,3-dicarbaldehyde" | "cyclooctane-1,3-dicarbaldehyde" => vec![1,3],
            _ => vec![1],
        };
        assert_eq!(result.locants,sites,"{name}");
        assert_eq!(result.carbon_count,target.atoms.iter().filter(|a|a.atomic_number==6).count());
        assert!(target.is_isomorphic_to(&result.graph).unwrap(),"{name}");
    }
    for name in ["4-methoxybenzonitrile","4-methoxybenzamide","cyclohexanecarbonitrile"] {
        assert!(parse_oxygen_name(name).is_err(),"{name}");
    }
}
