use chemsema_nomenclature::{graph::*, *};

#[path = "support/polyacid_targets.rs"]
mod polyacid_targets;
use polyacid_targets::target;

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
fn all_principal_acids_share_the_actual_mapped_parent_and_inverse_ast() {
    use english::plan::{GroupRole, plan_organic_graph};
    for (name, n, sites, external, extra) in [
        ("oxalic acid", 2, vec![1, 2], false, vec![]),
        ("propanedioic acid", 3, vec![1, 3], false, vec![]),
        (
            "chloropropanedioic acid",
            3,
            vec![1, 3],
            false,
            vec![(2, 17)],
        ),
        ("methanetricarboxylic acid", 1, vec![1, 1, 1], true, vec![]),
        (
            "2-hydroxybutanedioic acid",
            4,
            vec![1, 4],
            false,
            vec![(2, 8)],
        ),
        (
            "2-bromo-3-hydroxypentanedioic acid",
            5,
            vec![1, 5],
            false,
            vec![(2, 35), (3, 8)],
        ),
        (
            "pentane-1,3,5-tricarboxylic acid",
            5,
            vec![1, 3, 5],
            true,
            vec![],
        ),
        (
            "ethane-1,1,2,2-tetracarboxylic acid",
            2,
            vec![1, 1, 2, 2],
            true,
            vec![],
        ),
    ] {
        let g = target(n, &sites, external, &extra);
        let p = plan_organic_graph(&g)
            .unwrap()
            .unwrap_or_else(|| panic!("missing mapped plan: {name}"));
        let p = p.structure.unwrap();
        assert_eq!(p.graph(), &g);
        assert_eq!(
            p.groups()
                .iter()
                .filter(|g| g.role == GroupRole::PrincipalAcid)
                .count(),
            sites.len()
        );
        let named = structure_to_name_with_context(
            &g,
            &options(NameKind::Preferred),
            NameInterpretationContext::Molecular,
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(named.name, name);
        // Require the migrated direct AST itself, not an old public fallback.
        let direct = english::organic_parser::parse_organic_name(name)
            .unwrap()
            .unwrap();
        assert!(matches!(
            direct.ast.principal,
            english::organic_parser::OrganicPrincipalAst::Polyacid { .. }
        ));
        let Some(english::organic_parser::OrganicPrincipalGroupAtoms::Polyacid { sites: bindings }) =
            direct.principal_group
        else {
            panic!("missing acid bindings: {name}")
        };
        assert_eq!(bindings.len(), sites.len());
        assert!(direct.graph.is_isomorphic_to(&g).unwrap());
        for (c, o, h) in bindings {
            assert_eq!(
                direct
                    .graph
                    .atoms
                    .iter()
                    .find(|a| a.id == c)
                    .unwrap()
                    .implicit_hydrogens,
                0
            );
            assert_eq!(
                direct
                    .graph
                    .atoms
                    .iter()
                    .find(|a| a.id == h)
                    .unwrap()
                    .implicit_hydrogens,
                1
            );
            assert!(direct.graph.bonds.iter().any(|b| b.kind == BondKind::Double
                && b.atoms.contains(&c)
                && b.atoms.contains(&o)));
            assert!(direct.graph.bonds.iter().any(|b| b.kind == BondKind::Single
                && b.atoms.contains(&c)
                && b.atoms.contains(&h)));
        }
        let parsed = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let v2 = name_to_structure_v2_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}

// Independently replace acid OH by chlorine, retaining every other actual atom.
// Ordinary alcoholic OH is distinguished by the neighboring carbonyl bond.
fn acid_chloride(mut acid: ChemicalGraphV1) -> ChemicalGraphV1 {
    let sites = acid
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 8 && a.implicit_hydrogens == 1)
        .filter(|a| {
            acid.bonds
                .iter()
                .filter(|b| b.atoms.contains(&a.id))
                .any(|b| {
                    let c = b.atoms.iter().find(|id| **id != a.id).unwrap();
                    acid.bonds.iter().any(|d| {
                        d.kind == BondKind::Double
                            && d.atoms.contains(c)
                            && d.atoms.iter().any(|id| {
                                acid.atoms
                                    .iter()
                                    .any(|o| &o.id == id && o.atomic_number == 8)
                            })
                    })
                })
        })
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    for a in &mut acid.atoms {
        if sites.contains(&a.id) {
            a.atomic_number = 17;
            a.implicit_hydrogens = 0;
        }
    }
    acid.validate().unwrap();
    acid
}

#[test]
fn actual_polyacid_reference_composes_all_acyl_sites_and_preserves_other_groups() {
    use english::acyl_class_plan::{AcylParentAst, parse_acyl_class_structure, plan_acyl_class};
    use english::plan::GroupRole;
    for (name, n, sites, external, extra) in [
        (
            "2-hydroxybutanedioyl dichloride",
            4,
            vec![1, 4],
            false,
            vec![(2, 8)],
        ),
        (
            "2-bromo-3-hydroxypentanedioyl dichloride",
            5,
            vec![1, 5],
            false,
            vec![(2, 35), (3, 8)],
        ),
        (
            "methanetricarbonyl trichloride",
            1,
            vec![1, 1, 1],
            true,
            vec![],
        ),
        (
            "pentane-1,3,5-tricarbonyl trichloride",
            5,
            vec![1, 3, 5],
            true,
            vec![],
        ),
        (
            "ethane-1,1,2,2-tetracarbonyl tetrachloride",
            2,
            vec![1, 1, 2, 2],
            true,
            vec![],
        ),
        (
            "pentane-1,1,2,3,4,5,5-heptacarbonyl heptachloride",
            5,
            vec![1, 1, 2, 3, 4, 5, 5],
            true,
            vec![],
        ),
        (
            "tetrachlorobutanedioyl dichloride",
            4,
            vec![1, 4],
            false,
            vec![(2, 17), (2, 17), (3, 17), (3, 17)],
        ),
    ] {
        let acid = target(n, &sites, external, &extra);
        let g = acid_chloride(acid.clone());
        let plan = plan_acyl_class(&g).unwrap().unwrap();
        assert_eq!(plan.graph(), &g);
        assert!(plan.parent().graph().is_isomorphic_to(&acid).unwrap());
        assert_eq!(
            plan.parent()
                .groups()
                .iter()
                .filter(|g| g.role == GroupRole::PrincipalAcid)
                .count(),
            sites.len()
        );
        assert_eq!(plan.occurrences().len(), sites.len());
        assert_eq!(
            structure_to_name_with_context(
                &g,
                &options(NameKind::Preferred),
                NameInterpretationContext::Molecular
            )
            .unwrap()
            .name,
            name
        );
        let direct = parse_acyl_class_structure(name).unwrap().unwrap();
        assert!(matches!(direct.parent_ast, AcylParentAst::Polyacid(_)));
        assert_eq!(direct.occurrences.len(), sites.len());
        assert!(direct.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let parsed = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let v2 = name_to_structure_v2_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
    }
}

#[test]
fn amino_diacid_general_construction_does_not_claim_unresolved_preference() {
    let g = target(5, &[1, 5], false, &[(2, 7)]);
    let name = "2-aminopentanedioic acid";
    let general = structure_to_name_with_context(
        &g,
        &options(NameKind::Systematic),
        NameInterpretationContext::Molecular,
    )
    .unwrap();
    assert_eq!(general.name, name);
    assert_eq!(general.iupac_designation(), None);
    assert!(matches!(
        structure_to_name_with_context(
            &g,
            &options(NameKind::Preferred),
            NameInterpretationContext::Molecular
        ),
        Err(NamingFailure::Unresolved { .. })
    ));
    let analysis = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(analysis.input_requirement.is_ok());
    assert_eq!(analysis.supplied.general_use, Some(true));
    assert_eq!(analysis.supplied.designation, None);
    assert!(matches!(
        analysis.supplied.qualification_issue,
        Some(NamingFailure::Unresolved { .. })
    ));
    assert!(matches!(
        analysis.requested_output.unwrap(),
        Err(NamingFailure::Unresolved { .. })
    ));
}

#[test]
fn mapped_polyacid_and_acyl_selection_ignore_storage_and_identifiers() {
    use std::collections::BTreeMap;
    for base in [
        target(5, &[1, 5], false, &[(2, 35), (3, 8)]),
        acid_chloride(target(2, &[1, 1, 2, 2], true, &[])),
    ] {
        let expected = structure_to_name_with_context(
            &base,
            &options(NameKind::Preferred),
            NameInterpretationContext::Molecular,
        )
        .unwrap()
        .name;
        for seed in 1..=16 {
            let mut g = base.clone();
            let ids = base
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("v{seed}-{}", base.atoms.len() - i)))
                .collect::<BTreeMap<_, _>>();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for (i, b) in g.bonds.iter_mut().enumerate() {
                b.id = format!("e{seed}-{i}");
                b.atoms = [ids[&b.atoms[1]].clone(), ids[&b.atoms[0]].clone()];
            }
            for c in &mut g.components {
                for id in &mut c.atoms {
                    *id = ids[id].clone();
                }
                c.atoms.reverse();
            }
            let mut state = seed as u64;
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, (state % (i + 1) as u64) as usize);
            }
            g.bonds.reverse();
            assert!(g.is_isomorphic_to(&base).unwrap());
            assert_eq!(
                structure_to_name_with_context(
                    &g,
                    &options(NameKind::Preferred),
                    NameInterpretationContext::Molecular
                )
                .unwrap()
                .name,
                expected
            );
        }
    }
}

#[test]
fn source_retained_status_and_explicit_class_counts_are_independent_of_renaming() {
    use english::general::NameDesignation;
    let g = target(4, &[1, 4], false, &[]);
    let a = analyze_name(
        &input("succinic acid", Some(NameKind::Retained)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert_eq!(
        a.supplied.designation,
        Some(NameDesignation::RetainedGeneral)
    );
    assert!(a.input_requirement.is_ok());
    assert_eq!(
        a.requested_output.unwrap().unwrap().name,
        "butanedioic acid"
    );
    // P-65.5.1: an explicit class count must fill every actual acyl site.
    assert!(matches!(
        english::acyl_class_plan::parse_acyl_class_structure(
            "ethane-1,1,2,2-tetracarbonyl trichloride"
        ),
        Err(NamingFailure::InvalidInput { .. })
    ));
    assert!(matches!(
        english::acyl_class_plan::parse_acyl_class_structure(
            "pentane-1,1,2,3,4,5,5-heptacarbonyl hexachloride"
        ),
        Err(NamingFailure::InvalidInput { .. })
    ));
}
