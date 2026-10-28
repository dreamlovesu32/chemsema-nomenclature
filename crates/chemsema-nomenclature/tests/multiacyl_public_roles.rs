use chemsema_nomenclature::{graph::*, *};
#[path = "support/polyacid_targets.rs"]
mod polyacid_targets;

#[path = "support/multiacyl_targets.rs"]
mod multiacyl_targets;
use multiacyl_targets::target;

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn input(name: &str, kind: Option<NameKind>) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
    }
}

#[test]
fn all_actual_acyl_sites_use_the_same_acid_plan_in_both_public_roles() {
    for (name, n, sites, external, extra) in [
        ("oxalyl", 2, vec![1, 2], false, vec![]),
        ("propanedioyl", 3, vec![1, 3], false, vec![]),
        ("decanedioyl", 10, vec![1, 10], false, vec![]),
        ("hexane-2,3,5-tricarbonyl", 6, vec![2, 3, 5], true, vec![]),
        ("2-hydroxybutanedioyl", 4, vec![1, 4], false, vec![(2, 8)]),
        ("pentane-1,3,5-tricarbonyl", 5, vec![1, 3, 5], true, vec![]),
        (
            "ethane-1,1,2,2-tetracarbonyl",
            2,
            vec![1, 1, 2, 2],
            true,
            vec![],
        ),
        (
            "pentane-1,1,2,3,4,5,5-heptacarbonyl",
            5,
            vec![1, 1, 2, 3, 4, 5, 5],
            true,
            vec![],
        ),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let (g, acid) = target(
                n,
                &sites,
                external,
                &extra,
                context == NameInterpretationContext::Molecular,
            );
            let plan = english::acyl_role::plan_acyl_role(&g, false)
                .unwrap()
                .unwrap_or_else(|| panic!("missing actual plan: {name}/{context:?}"));
            assert_eq!(plan.graph(), &g);
            assert!(
                plan.acid_reference()
                    .graph()
                    .is_isomorphic_to(&acid)
                    .unwrap()
            );
            assert_eq!(plan.sites().len(), sites.len());
            assert_eq!(plan.carbon(), None);
            assert_eq!(plan.oxygen(), None);
            let named =
                structure_to_name_with_context(&g, &options(NameKind::Preferred), context).unwrap();
            assert_eq!(named.name, name);
            let parsed =
                name_to_structure_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(
                parsed.graph.is_isomorphic_to(&g).unwrap(),
                "{name}/{context:?}"
            );
            let v2 =
                name_to_structure_v2_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(
                v2.graph
                    .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                    .unwrap()
            );
        }
    }
}

#[test]
fn diacyl_retained_roots_do_not_promote_general_source_names() {
    use english::general::NameDesignation as D;
    for (word, n, pin, designation) in [
        ("oxalyl", 2, "oxalyl", D::RetainedPreferred),
        ("malonyl", 3, "propanedioyl", D::RetainedGeneral),
        ("succinyl", 4, "butanedioyl", D::RetainedGeneral),
        ("glutaryl", 5, "pentanedioyl", D::RetainedGeneral),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let (g, _) = target(
                n,
                &[1, n],
                false,
                &[],
                context == NameInterpretationContext::Molecular,
            );
            let a = analyze_name(
                &input(word, Some(NameKind::Retained)),
                &NameAnalysisOptions {
                    context,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert!(a.input_requirement.is_ok());
            assert_eq!(a.supplied.designation, Some(designation));
            assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
            assert_eq!(
                structure_to_name_with_context(&g, &options(NameKind::Retained), context)
                    .unwrap()
                    .name,
                word
            );
            if designation == D::RetainedGeneral {
                assert!(
                    name_to_structure_with_context(
                        &input(word, Some(NameKind::Preferred)),
                        context
                    )
                    .is_err()
                );
            }
        }
    }
}

#[test]
fn arbitrary_ids_and_storage_preserve_every_role_site() {
    use std::collections::BTreeMap;
    for molecular in [false, true] {
        let (base, _) = target(5, &[1, 3, 5], true, &[], molecular);
        let context = if molecular {
            NameInterpretationContext::Molecular
        } else {
            NameInterpretationContext::Substituent
        };
        for seed in 1..=12 {
            let mut g = base.clone();
            let ids = base
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("z{seed}-{}", base.atoms.len() - i)))
                .collect::<BTreeMap<_, _>>();
            let mut topology = g.free_valence_topology().unwrap();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
                c.atoms.reverse();
            }
            for site in &mut topology.sites {
                site.atom = ids[&site.atom].clone();
            }
            topology.sites.reverse();
            g.set_free_valence_topology(topology).unwrap();
            let mut state = seed as u64;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, (state % (i + 1) as u64) as usize);
            }
            g.bonds.reverse();
            assert!(g.is_isomorphic_to(&base).unwrap());
            let plan = english::acyl_role::plan_acyl_role(&g, false)
                .unwrap()
                .unwrap();
            assert_eq!(plan.sites().len(), 3);
            for (c, o) in plan.sites() {
                assert!(g.bonds.iter().any(|b| b.kind == BondKind::Double
                    && b.atoms.contains(c)
                    && b.atoms.contains(o)));
            }
            assert_eq!(
                structure_to_name_with_context(&g, &options(NameKind::Preferred), context)
                    .unwrap()
                    .name,
                "pentane-1,3,5-tricarbonyl"
            );
        }
    }
}

#[test]
fn unspecified_or_incomplete_mixed_roles_are_not_silently_completed() {
    for word in ["oxalyl", "pentane-1,3,5-tricarbonyl"] {
        assert!(matches!(
            name_to_structure_with_context(
                &input(word, None),
                NameInterpretationContext::Unspecified
            ),
            Err(NamingFailure::Ambiguous { .. })
        ));
    }
    let (mut g, _) = target(4, &[1, 4], false, &[], false);
    let free = g.free_valence_topology().unwrap();
    g.atoms
        .iter_mut()
        .find(|a| a.id == free.sites[0].atom)
        .unwrap()
        .radical = RadicalState::Doublet;
    assert!(
        english::acyl_role::plan_acyl_role(&g, true)
            .unwrap()
            .is_none()
    );
    let legacy = name_to_structure_with_context(
        &input("butanedioyl", Some(NameKind::Preferred)),
        NameInterpretationContext::Legacy,
    )
    .unwrap();
    assert_eq!(legacy.graph.free_valence_topology().unwrap().sites.len(), 2);
    assert_eq!(
        legacy
            .graph
            .atoms
            .iter()
            .filter(|a| a.radical == RadicalState::Doublet)
            .count(),
        2
    );
    assert!(!legacy.warnings.is_empty());
    assert!(
        english::acyl_role::plan_acyl_role(&legacy.graph, false)
            .unwrap()
            .is_none()
    );
    assert!(
        english::acyl_role::plan_acyl_role(&legacy.graph, true)
            .unwrap()
            .is_some()
    );
}

#[test]
fn common_amino_diacyl_retains_general_permission_without_a_fabricated_pin() {
    for context in [
        NameInterpretationContext::Molecular,
        NameInterpretationContext::Substituent,
    ] {
        let (g, _) = target(
            5,
            &[1, 5],
            false,
            &[(2, 7)],
            context == NameInterpretationContext::Molecular,
        );
        let name = "2-aminopentanedioyl";
        let n =
            structure_to_name_with_context(&g, &options(NameKind::Systematic), context).unwrap();
        assert_eq!(n.name, name);
        assert_eq!(n.iupac_designation(),Some(english::general::NameDesignation::GeneralSystematic));
        assert!(matches!(
            structure_to_name_with_context(&g, &options(NameKind::Preferred), context),
            Err(NamingFailure::Unresolved { .. })
        ));
        let a = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.general_use, Some(true));
        assert_eq!(a.canonical.general_use, Some(true));
        assert_eq!(a.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
        assert!(matches!(
            a.supplied.qualification_issue,
            Some(NamingFailure::Unresolved { .. })
        ));
        assert!(matches!(
            a.requested_output.unwrap(),
            Err(NamingFailure::Unresolved { .. })
        ));
    }
}

#[test]
fn systematic_diacyl_alias_keeps_source_properties_and_complete_structure() {
    for context in [
        NameInterpretationContext::Molecular,
        NameInterpretationContext::Substituent,
    ] {
        let (g, _) = target(
            2,
            &[1, 2],
            false,
            &[],
            context == NameInterpretationContext::Molecular,
        );
        let a = analyze_name(
            &input("ethanedioyl", Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context,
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
        assert_eq!(a.requested_output.unwrap().unwrap().name, "oxalyl");
        assert!(
            name_to_structure_with_context(
                &input("ethanedioyl", Some(NameKind::Retained)),
                context
            )
            .is_err()
        );
    }
}
