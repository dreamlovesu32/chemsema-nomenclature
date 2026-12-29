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

#[test]
fn mapped_acids_and_acyl_prefixes_survive_without_source_rows() {
    for (sm, word) in [
        ("CCCC(=O)O", "butanoic acid"),
        ("CCCCCCCCCC(=O)O", "decanoic acid"),
        ("O=C(O)CCCCCCCCCCC(=O)O", "dodecanedioic acid"),
        (
            "O=C(O)COCCOCCOCCOCCC",
            "3,6,9,12-tetraoxapentadecan-1-oic acid",
        ),
        (
            "CCOCCOCCOCCOCCC(=O)O",
            "3,6,9,12-tetraoxapentadecan-15-oic acid",
        ),
        (
            "O=C(O)CCC(C(=O)O)CCC(=O)O",
            "pentane-1,3,5-tricarboxylic acid",
        ),
        (
            "C(C(=O)O)(C(=O)O)C(C(=O)O)(C(=O)O)",
            "ethane-1,1,2,2-tetracarboxylic acid",
        ),
        ("O=C(O)C1CCCC1", "cyclopentanecarboxylic acid"),
        (
            "O=C(O)CC(CC(=O)O)CCCC(=O)O",
            "3-(carboxymethyl)heptanedioic acid",
        ),
        ("O=C(O)C(=CC)CCCCCC", "2-ethylideneoctanoic acid"),
        ("CC(=O)CCCC(=O)O", "5-oxohexanoic acid"),
        ("NCCCCC(=O)O", "5-aminopentanoic acid"),
        (
            "O=C(O)c1cc(Br)c(O)c(Br)c1",
            "3,5-dibromo-4-hydroxybenzoic acid",
        ),
        (
            "O=C(O)C(O)C(C(=O)O)C(=O)C(=O)O",
            "1-hydroxy-3-oxopropane-1,2,3-tricarboxylic acid",
        ),
        ("O=C(O)C(OCCO)OCCO", "bis(2-hydroxyethoxy)acetic acid"),
        (
            "O=C(O)C=CC(O)=CC(=O)CC(=O)O",
            "4-hydroxy-6-oxoocta-2,4-dienedioic acid",
        ),
        ("CC(=O)c1ccccc1C(=O)O", "2-acetylbenzoic acid"),
        (
            "O=C(O)COc1c(Cl)c(Cl)c(C(=O)C(=C)CC)cc1",
            "[2,3-dichloro-4-(2-methylidenebutanoyl)phenoxy]acetic acid",
        ),
        ("CCC(=O)c1cccc(C(=O)O)c1", "3-propanoylbenzoic acid"),
        ("NC(=O)C(=O)Br", "oxamoyl bromide"),
        ("NC(=O)C(=O)Cl", "oxamoyl chloride"),
        ("CC1CC(=O)OC1=O", "3-methyloxolane-2,5-dione"),
        ("O=C(O)C(OCCCO)OCCCO", "bis(3-hydroxypropoxy)acetic acid"),
        ("O=C(O)C(=CC)CCCCC", "2-ethylideneheptanoic acid"),
        (
            "O=C(O)C(O)C(C(=O)O)CC(=O)C(=O)O",
            "1-hydroxy-4-oxobutane-1,2,4-tricarboxylic acid",
        ),
        (
            "O=C(O)CC(CC(=O)O)CCCCC(=O)O",
            "3-(carboxymethyl)octanedioic acid",
        ),
        ("O=C(O)CCCCCCCCCC(=O)O", "undecanedioic acid"),
        (
            "O=C(O)CC(CC(=O)O)CCC(=O)O",
            "3-(carboxymethyl)hexanedioic acid",
        ),
        (
            "O=C(O)COCCOCCOCCOCC",
            "3,6,9,12-tetraoxatetradecan-1-oic acid",
        ),
        (
            "COCCOCCOCCOCC(=O)O",
            "2,5,8,11-tetraoxatridecan-13-oic acid",
        ),
        (
            "O=C(O)COCCOCCOCCOCCOCCC",
            "3,6,9,12,15-pentaoxaoctadecan-1-oic acid",
        ),
        (
            "O=C(O)COCOCCOCCCOCC",
            "3,5,8,12-tetraoxatetradecan-1-oic acid",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let src = input(word, Some(NameKind::Preferred));
        let a = analyze_name(&src, &Default::default()).unwrap_or_else(|e| panic!("{word} {e:?}"));
        assert!(a.input_requirement.is_ok(), "{word}");
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
        let v2 = name_to_structure_v2(&src).unwrap();
        assert!(
            v2.graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap()
        );
        for _ in 0..2 {
            let n = structure_to_name(&g, &options(NameKind::Preferred)).unwrap();
            assert_eq!(n.name, word, "{sm}");
            if word == "2-acetylbenzoic acid" || word == "3-propanoylbenzoic acid" {
                assert!(n.decisions.iter().any(|d| d.source_section == "P-65.4.1"));
            }
            if word.contains("oxa") && word.ends_with("-oic acid") {
                let parsed = english::parse_oxygen_name(word).unwrap();
                assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
                assert_eq!(
                    parsed.locants,
                    [word.rsplit('-').nth(1).unwrap().parse::<usize>().unwrap()]
                );
                assert_eq!(english::name_oxygen_compound(&g).unwrap().name, word);
                assert_eq!(english::name_organic(&g).unwrap().name, word);
                assert!(
                    a.parsed
                        .decisions
                        .iter()
                        .any(|d| d.source_section == "P-59.2.2")
                );
                for section in ["P-51.4.1.2", "P-59.2.2", "P-65.1.2.1"] {
                    assert!(n.decisions.iter().any(|d| d.source_section == section));
                }
            }
            g.atoms.rotate_left(3);
            g.bonds.reverse();
            for b in &mut g.bonds {
                b.atoms.reverse();
            }
        }
    }
}
#[test]
fn skeletal_oxygen_numbering_and_suffix_orientation_have_separate_roles() {
    for (word, sm) in [
        (
            "4,7,10,13-tetraoxapentadecan-1-oic acid",
            "CCOCCOCCOCCOCCC(=O)O",
        ),
        (
            "3,6,9,12-tetraoxatetradecan-14-oic acid",
            "O=C(O)COCCOCCOCCOCC",
        ),
        (
            "3,6,9,12-tetraoxapentadecan-01-oic acid",
            "O=C(O)COCCOCCOCCOCCC",
        ),
    ] {
        let src = input(word, Some(NameKind::Preferred));
        let a = analyze_name(&src, &Default::default()).unwrap();
        assert!(
            a.parsed
                .graph
                .is_isomorphic_to(&smiles::parse_smiles(sm).unwrap())
                .unwrap()
        );
        assert!(a.input_requirement.is_err(), "{word}");
        assert!(name_to_structure(&src).is_err(), "{word}");
    }
    for name in [
        "3,6,9,12-tetraoxapentadecan-2-oic acid",
        "3,6,9,9-tetraoxapentadecan-1-oic acid",
        "3,6,9,12-trioxapentadecan-1-oic acid",
    ] {
        assert!(name_to_structure(&input(name, None)).is_err(), "{name}");
    }
}
