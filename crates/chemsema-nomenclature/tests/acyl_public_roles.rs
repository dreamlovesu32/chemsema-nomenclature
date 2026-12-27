use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::*;
#[path = "support/acyl_n_targets.rs"]
mod acyl_targets;

fn target(c: usize, ring: bool, extra: &[(usize, u8)], molecular: bool) -> ChemicalGraphV1 {
    let mut g = acyl_targets::target(c, ring, extra);
    let n = if ring { 7 } else { c };
    let nitrogen = format!("a{}", n + 1);
    g.atoms.retain(|a| a.id != nitrogen);
    g.bonds.retain(|b| !b.atoms.contains(&nitrogen));
    g.components[0].atoms.retain(|a| a != &nitrogen);
    g.atoms.iter_mut().find(|a| a.id == "a0").unwrap().radical = if molecular {
        RadicalState::Doublet
    } else {
        RadicalState::None
    };
    if !molecular {
        g.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "a0".into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
    }
    g.validate().unwrap();
    g
}
fn input(s: &str, k: Option<NameKind>) -> NameInput {
    NameInput {
        name: s.into(),
        language: NamingLanguage::English,
        kind: k,
    }
}
fn opts(k: NameKind) -> NamingOptions {
    NamingOptions {
        kind: k,
        language: NamingLanguage::English,
    }
}

#[test]
fn the_same_mapped_acyl_operation_has_distinct_actual_public_roles() {
    for (name, c, ring, extra) in [
        ("formyl", 1, false, vec![]),
        ("acetyl", 2, false, vec![]),
        ("bromo(chloro)acetyl", 2, false, vec![(1, 35), (1, 17)]),
        ("hexanoyl", 6, false, vec![]),
        ("benzoyl", 7, true, vec![]),
        ("3-bromopropanoyl", 3, false, vec![(2, 35)]),
        ("2-hydroxybutanoyl", 4, false, vec![(1, 8)]),
        ("4-aminobenzoyl", 7, true, vec![(4, 7)]),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let expected = target(
                c,
                ring,
                &extra,
                context == NameInterpretationContext::Molecular,
            );
            let named =
                structure_to_name_with_context(&expected, &opts(NameKind::Preferred), context)
                    .unwrap_or_else(|e| panic!("{name}/{context:?}: {e:?}"));
            assert_eq!(named.name, name);
            let parsed =
                name_to_structure_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(
                parsed.graph.is_isomorphic_to(&expected).unwrap(),
                "{name}/{context:?}"
            );
            let v2 =
                name_to_structure_v2_with_context(&input(name, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(
                v2.graph
                    .is_isomorphic_to(&ChemicalGraphV2::from_v1(&expected))
                    .unwrap()
            );
        }
    }
}

#[test]
fn source_aliases_do_not_change_role_or_claim_pin() {
    for (alias, pin, c, ring) in [
        ("ethanoyl", "acetyl", 2, false),
        ("propionyl", "propanoyl", 3, false),
        ("benzenecarbonyl", "benzoyl", 7, true),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let result = analyze_name(
                &input(alias, Some(NameKind::Systematic)),
                &NameAnalysisOptions {
                    context,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap();
            assert!(result.input_requirement.is_ok());
            assert_eq!(result.supplied.general_use, Some(true));
            assert_eq!(
                result.supplied.designation,
                Some(if alias == "propionyl" {
                    english::general::NameDesignation::RetainedGeneral
                } else {
                    english::general::NameDesignation::GeneralSystematic
                })
            );
            assert!(
                result
                    .parsed
                    .graph
                    .is_isomorphic_to(&target(
                        c,
                        ring,
                        &[],
                        context == NameInterpretationContext::Molecular
                    ))
                    .unwrap()
            );
            assert_eq!(result.requested_output.unwrap().unwrap().name, pin);
        }
    }
    assert!(matches!(
        name_to_structure_with_context(
            &input("acetyl", None),
            NameInterpretationContext::Unspecified
        ),
        Err(NamingFailure::Ambiguous { .. })
    ));
}

#[test]
fn actual_maps_survive_storage_and_id_changes_in_both_roles() {
    for molecular in [false, true] {
        let original = target(4, false, &[(1, 8), (3, 17)], molecular);
        for seed in 0..6 {
            let mut g = original.clone();
            let ids = g
                .atoms
                .iter()
                .enumerate()
                .map(|(i, a)| (a.id.clone(), format!("r{seed}/{}", 53 - i * 3)))
                .collect::<std::collections::BTreeMap<_, _>>();
            let free = g.free_valence_topology().unwrap();
            for a in &mut g.atoms {
                a.id = ids[&a.id].clone();
            }
            for b in &mut g.bonds {
                b.atoms = b.atoms.clone().map(|s| ids[&s].clone());
                b.atoms.reverse();
                b.id = format!("r{seed}/{}", b.id);
            }
            for c in &mut g.components {
                c.atoms = c.atoms.iter().rev().map(|s| ids[s].clone()).collect();
            }
            g.set_free_valence_topology(FreeValenceTopologyV1 {
                sites: free
                    .sites
                    .into_iter()
                    .map(|mut s| {
                        s.atom = ids[&s.atom].clone();
                        s
                    })
                    .collect(),
            })
            .unwrap();
            g.atoms.rotate_left(seed);
            g.bonds.reverse();
            let plan = english::acyl_role::plan_acyl_role(&g, false)
                .unwrap()
                .unwrap();
            assert_eq!(plan.graph(), &g);
            assert_eq!(plan.carbon(), Some(ids["a0"].as_str()));
            assert_eq!(plan.oxygen(), Some(ids["a4"].as_str()));
            let context = if molecular {
                NameInterpretationContext::Molecular
            } else {
                NameInterpretationContext::Substituent
            };
            assert_eq!(
                structure_to_name_with_context(&g, &opts(NameKind::Preferred), context)
                    .unwrap()
                    .name,
                "4-chloro-2-hydroxybutanoyl"
            );
        }
    }
}

#[test]
fn unresolved_amino_acyl_preference_keeps_general_name_and_real_structure() {
    for context in [
        NameInterpretationContext::Molecular,
        NameInterpretationContext::Substituent,
    ] {
        let g = target(
            3,
            false,
            &[(1, 7)],
            context == NameInterpretationContext::Molecular,
        );
        let n = structure_to_name_with_context(&g, &opts(NameKind::Systematic), context).unwrap();
        assert_eq!(n.name, "2-aminopropanoyl");
        assert_eq!(
            n.iupac_designation(),
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert!(matches!(
            structure_to_name_with_context(&g, &opts(NameKind::Preferred), context),
            Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
        ));
        let a = analyze_name(
            &input("2-aminopropanoyl", Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(a.input_requirement.is_ok());
        assert_eq!(a.supplied.general_use, Some(true));
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(a.canonical.general_use, Some(true));
        assert_eq!(
            a.canonical.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert!(matches!(
            a.supplied.qualification_issue,
            Some(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
        ));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(matches!(
            a.requested_output.unwrap(),
            Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
        ));
    }
}

#[test]
fn incompatible_roles_are_rejected_and_legacy_carrier_is_explicit() {
    let mut legacy = target(2, false, &[], false);
    legacy
        .atoms
        .iter_mut()
        .find(|a| a.id == "a0")
        .unwrap()
        .radical = RadicalState::Doublet;
    for context in [
        NameInterpretationContext::Molecular,
        NameInterpretationContext::Substituent,
    ] {
        assert!(
            structure_to_name_with_context(&legacy, &opts(NameKind::Preferred), context).is_err()
        );
    }
    assert!(
        english::acyl_role::plan_acyl_role(&legacy, false)
            .unwrap()
            .is_none()
    );
    let p = name_to_structure_with_context(
        &input("acetyl", Some(NameKind::Preferred)),
        NameInterpretationContext::Legacy,
    )
    .unwrap();
    assert!(p.graph.is_isomorphic_to(&legacy).unwrap());
    assert!(!p.warnings.is_empty());
    let mut isotope = target(2, false, &[], true);
    isotope.atoms[0].isotope = Some(13);
    assert!(
        english::acyl_role::plan_acyl_role(&isotope, false)
            .unwrap()
            .is_none()
    );
    let mut triplet = target(2, false, &[], true);
    triplet.atoms[0].radical = RadicalState::Triplet;
    assert!(
        english::acyl_role::plan_acyl_role(&triplet, false)
            .unwrap()
            .is_none()
    );
}

#[test]
fn bare_retained_roots_keep_their_own_preferred_or_general_properties() {
    use english::general::NameDesignation as D;
    for (name, pin, c, ring, status) in [
        ("formyl", "formyl", 1, false, D::RetainedPreferred),
        ("acetyl", "acetyl", 2, false, D::RetainedPreferred),
        ("benzoyl", "benzoyl", 7, true, D::RetainedPreferred),
        ("propionyl", "propanoyl", 3, false, D::RetainedGeneral),
        ("butyryl", "butanoyl", 4, false, D::RetainedGeneral),
    ] {
        for context in [
            NameInterpretationContext::Molecular,
            NameInterpretationContext::Substituent,
        ] {
            let g = target(
                c,
                ring,
                &[],
                context == NameInterpretationContext::Molecular,
            );
            let result = analyze_name(
                &input(name, Some(NameKind::Retained)),
                &NameAnalysisOptions {
                    context,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap();
            assert!(result.input_requirement.is_ok());
            assert_eq!(result.supplied.designation, Some(status));
            assert_eq!(result.supplied.is_retained, Some(true));
            assert!(result.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(result.requested_output.unwrap().unwrap().name, pin);
            let retained =
                structure_to_name_with_context(&g, &opts(NameKind::Retained), context).unwrap();
            assert_eq!(retained.name, name);
            assert_eq!(retained.iupac_designation(), Some(status));
            assert_eq!(retained.is_retained_name(), Some(true));
            if status == D::RetainedPreferred {
                assert!(
                    name_to_structure_with_context(
                        &input(name, Some(NameKind::Preferred)),
                        context
                    )
                    .is_ok()
                );
            } else {
                assert!(
                    name_to_structure_with_context(
                        &input(name, Some(NameKind::Preferred)),
                        context
                    )
                    .is_err()
                );
            }
        }
    }
}

#[test]
fn partial_oxalyl_sites_preserve_halogen_and_one_open_carbonyl() {
    use NameInterpretationContext::{Molecular, Substituent};
    for (z, prefix) in [(9, "fluoro"), (17, "chloro"), (35, "bromo"), (53, "iodo")] {
        let pin = format!("{prefix}(oxo)acetyl");
        for context in [Substituent, Molecular] {
            // Start with X-CH2-CO and replace two H on C2 by a double-bonded O.
            let mut g = target(2, false, &[(1, z), (1, 8)], context == Molecular);
            for atom in &mut g.atoms {
                if atom.id == "a1" || atom.id == "a5" {
                    atom.implicit_hydrogens = 0;
                }
            }
            g.bonds
                .iter_mut()
                .find(|b| b.atoms[1] == "a5")
                .unwrap()
                .kind = BondKind::Double;
            g.atoms.rotate_left(2);
            g.bonds.reverse();
            g.validate().unwrap();
            let named = structure_to_name_with_context(&g, &opts(NameKind::Preferred), context)
                .unwrap_or_else(|e| panic!("{prefix}/{context:?}: {e:?}"));
            assert_eq!(named.name, pin);
            let parsed =
                name_to_structure_with_context(&input(&pin, Some(NameKind::Preferred)), context)
                    .unwrap();
            assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{pin}");
            let alias = format!("{prefix}oxalyl");
            let a = analyze_name(
                &input(&alias, Some(NameKind::Preferred)),
                &NameAnalysisOptions {
                    context,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap_or_else(|e| panic!("{alias}: {e:?}"));
            assert!(a.input_requirement.is_err());
            assert_eq!(a.supplied.general_use, Some(true));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{alias}");
            assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        }
    }
}

#[test]
fn incorporated_acid_halides_keep_both_oxo_and_halogen() {
    for (sm, pin) in [
        ("ClC(=O)C(=O)O", "chloro(oxo)acetic acid"),
        ("ClC(=O)CC(=O)O", "3-chloro-3-oxopropanoic acid"),
        ("BrC(=O)CCC(=O)O", "4-bromo-4-oxobutanoic acid"),
    ] {
        let g = smiles::parse_smiles(sm).unwrap();
        let n = structure_to_name(&g, &opts(NameKind::Preferred))
            .unwrap_or_else(|e| panic!("{pin}: {e:?}"));
        assert_eq!(n.name, pin);
        let a = name_to_structure(&input(pin, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{pin}: {e:?}"));
        assert!(a.graph.is_isomorphic_to(&g).unwrap(), "{pin}");
    }
}

#[test]
fn heteroatom_ports_keep_the_site_and_distinguish_an_open_valence_from_spin() {
    use NameInterpretationContext::{Molecular, Substituent};
    for (sm, pin, alias) in [
        ("O=C(O)C(=O)O", "oxalooxy", "(carboxycarbonyl)oxy"),
        ("O=C(O)C(=O)N", "oxaloamino", "(carboxycarbonyl)amino"),
        ("O=CO", "formyloxy", ""),
        ("CC(=O)O", "acetyloxy", "acetoxy"),
        ("CCC(=O)O", "propanoyloxy", ""),
        ("ClCCC(=O)O", "(3-chloropropanoyl)oxy", ""),
        ("c1ccccc1C(=O)O", "benzoyloxy", ""),
        ("CC(=O)N", "acetamido", "acetylamino"),
        ("CCC(=O)N", "propanamido", "propanoylamino"),
        ("ClCCC(=O)N", "3-chloropropanamido", ""),
        ("c1ccccc1C(=O)N", "benzamido", "benzoylamino"),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let a = g.atoms.last_mut().unwrap();
        a.implicit_hydrogens -= 1;
        g.set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: g.atoms.last().unwrap().id.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .unwrap();
        g.atoms.rotate_left(1);
        g.bonds.reverse();
        let n = structure_to_name_with_context(&g, &opts(NameKind::Preferred), Substituent)
            .unwrap_or_else(|e| panic!("{pin}: {e:?}"));
        assert_eq!(n.name, pin);
        for word in [pin, alias].into_iter().filter(|s| !s.is_empty()) {
            let a = analyze_name(
                &input(word, Some(NameKind::Preferred)),
                &NameAnalysisOptions {
                    context: Substituent,
                    output_request: Some(NameKind::Preferred),
                },
            )
            .unwrap_or_else(|e| panic!("{word}: {e:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{word}");
            assert_eq!(a.input_requirement.is_ok(), word == pin, "{word}");
            assert_eq!(a.supplied.general_use, Some(true), "{word}");
            assert_eq!(a.parsed.canonical_name, pin);
            assert!(
                name_to_structure_with_context(&input(word, Some(NameKind::Preferred)), Molecular)
                    .is_err(),
                "{word}"
            );
        }
    }
}

#[test]
fn substitutive_acyl_names_place_every_double_bond_on_the_written_open_sites() {
    use NameInterpretationContext::Substituent;
    for (sm, indices, alias, pin) in [
        ("CCCCC=O", vec![4], "1-oxopentyl", "pentanoyl"),
        ("CCCCCC=N", vec![5], "1-iminohexyl", "hexanimidoyl"),
        (
            "CCCC=NN",
            vec![3],
            "1-hydrazinylidenebutyl",
            "butanehydrazonoyl",
        ),
        (
            "C=CC=NN",
            vec![2],
            "1-hydrazinylideneprop-2-en-1-yl",
            "prop-2-enehydrazonoyl",
        ),
        (
            "C=C(C)C=O",
            vec![3],
            "2-methyl-1-oxoprop-2-en-1-yl",
            "2-methylprop-2-enoyl",
        ),
        (
            "O=CCCCCC=O",
            vec![1, 6],
            "1,6-dioxohexane-1,6-diyl",
            "hexanedioyl",
        ),
        (
            "N=CCCCC=N",
            vec![1, 5],
            "1,5-diiminopentane-1,5-diyl",
            "pentanediimidoyl",
        ),
        (
            "O=Cc1cccc(C=O)c1",
            vec![1, 7],
            "1,3-phenylenebis(oxomethylene)",
            "benzene-1,3-dicarbonyl",
        ),
        (
            "C1CCCCCC1C=O",
            vec![7],
            "cycloheptylcarbonyl",
            "cycloheptanecarbonyl",
        ),
        (
            "C1CCCCC1C=N",
            vec![6],
            "cyclohexyl(imino)methyl",
            "cyclohexanecarboximidoyl",
        ),
        (
            "CC(C=O)C(C=O)CC(C=O)C",
            vec![2, 5, 9],
            "hexane-2,3,5-triyltris(carbonyl)",
            "hexane-2,3,5-tricarbonyl",
        ),
    ] {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let sites = indices
            .into_iter()
            .map(|i| {
                let a = &mut g.atoms[i];
                assert_eq!(a.atomic_number, 6);
                a.implicit_hydrogens -= 1;
                FreeValenceSiteV1 {
                    atom: a.id.clone(),
                    order: FreeValenceOrderV1::Single,
                }
            })
            .collect();
        g.set_free_valence_topology(FreeValenceTopologyV1 { sites })
            .unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        let a = analyze_name(
            &input(alias, Some(NameKind::Preferred)),
            &NameAnalysisOptions {
                context: Substituent,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap_or_else(|e| panic!("{alias}: {e:?}"));
        assert!(a.input_requirement.is_err(), "{alias}");
        assert_eq!(a.supplied.general_use, Some(true), "{alias}");
        assert_eq!(a.parsed.canonical_name, pin, "{alias}");
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{alias}");
        assert_eq!(
            structure_to_name_with_context(&g, &opts(NameKind::Preferred), Substituent)
                .unwrap()
                .name,
            pin
        );
    }
    for word in ["2-oxopropyl", "2-iminobutyl", "1,4-dioxohexane-1,6-diyl"] {
        assert!(
            english::functional_acyl::parse_functional_acyl_structure(word)
                .unwrap()
                .is_none(),
            "{word}"
        );
    }
    let one = english::functional_acyl::parse_functional_acyl_structure("1-oxopropyl")
        .unwrap()
        .unwrap();
    assert!(
        one.graph()
            .is_isomorphic_to(&target(3, false, &[], false))
            .unwrap()
    );
}
