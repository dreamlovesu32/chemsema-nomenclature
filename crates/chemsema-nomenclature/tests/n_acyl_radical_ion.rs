//! Independent actual atom/H/charge/spin targets, never made by a name parser.
use chemsema_nomenclature::{graph::*, *};

#[path = "support/acyl_n_targets.rs"]
mod acyl_targets;
use acyl_targets::target;

fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (target(1, false, &[]), "formylazanidyl"),
        (target(2, false, &[]), "acetylazanidyl"),
        (target(3, false, &[]), "propanoylazanidyl"),
        (target(4, false, &[]), "butanoylazanidyl"),
        (target(0, true, &[]), "benzoylazanidyl"),
        (target(2, false, &[(1, 17)]), "(chloroacetyl)azanidyl"),
        (target(3, false, &[(2, 35)]), "(3-bromopropanoyl)azanidyl"),
        (target(2, false, &[(1, 8)]), "(hydroxyacetyl)azanidyl"),
        (target(4, false, &[(1, 7)]), "(2-aminobutanoyl)azanidyl"),
        (target(0, true, &[(4, 17)]), "(4-chlorobenzoyl)azanidyl"),
    ]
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
fn changed(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut x = g.clone();
    let rename = |id: &str| format!("seed{seed}-{id}");
    x.atoms.reverse();
    let len = x.atoms.len();
    x.atoms.rotate_left(seed % len);
    for a in &mut x.atoms {
        a.id = rename(&a.id);
    }
    x.bonds.reverse();
    for b in &mut x.bonds {
        b.id = rename(&b.id);
        b.atoms = [rename(&b.atoms[1]), rename(&b.atoms[0])];
    }
    for c in &mut x.components {
        c.id = rename(&c.id);
        c.atoms.reverse();
        for id in &mut c.atoms {
            *id = rename(id);
        }
    }
    x
}

#[test]
fn real_n_radical_anion_composes_the_existing_acid_parent_and_acyl_child() {
    for (g, name) in cases() {
        g.validate().unwrap();
        for seed in 0..3 {
            let result = structure_to_name_with_context(
                &changed(&g, seed),
                &options(),
                NameInterpretationContext::Molecular,
            )
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(result.name, name);
            chemsema_nomenclature::rules::validate_decision_trace(&result.decisions).unwrap();
            assert!(
                result
                    .decisions
                    .iter()
                    .any(|d| d.source_section == "P-75.3.2")
            );
        }
    }
}

#[test]
fn inverse_uses_real_acyl_attachment_and_n_spin_not_a_name_roundtrip() {
    for (g, name) in cases() {
        let parsed = name_to_structure_with_context(
            &input(name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert_eq!(
            parsed
                .graph
                .atoms
                .iter()
                .filter(|a| a.formal_charge == -1
                    && a.radical == RadicalState::Doublet
                    && a.implicit_hydrogens == 0)
                .count(),
            1
        );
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
fn the_same_mapped_child_composes_an_amide_anion_without_a_radical() {
    for (mut g, radical_name) in cases() {
        let nitrogen = g.atoms.iter_mut().find(|a| a.formal_charge == -1).unwrap();
        nitrogen.radical = RadicalState::None;
        nitrogen.implicit_hydrogens = 1;
        let name = radical_name.strip_suffix("azanidyl").unwrap().to_owned() + "azanide";
        let named =
            structure_to_name_with_context(&g, &options(), NameInterpretationContext::Molecular)
                .unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|d| d.source_section == "P-72.2.2.2.4")
        );
        assert!(
            !named
                .decisions
                .iter()
                .any(|d| d.source_section.starts_with("P-75"))
        );
        let parsed = name_to_structure_with_context(
            &input(&name, Some(NameKind::Preferred)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
    }
}

#[test]
fn source_general_prefixes_and_bad_frames_cannot_borrow_selected_pin() {
    for (name, g, canonical) in [
        ("methanoylazanidyl", target(1, false, &[]), "formylazanidyl"),
        ("ethanoylazanidyl", target(2, false, &[]), "acetylazanidyl"),
        (
            "benzenecarbonylazanidyl",
            target(0, true, &[]),
            "benzoylazanidyl",
        ),
        (
            "propionylazanidyl",
            target(3, false, &[]),
            "propanoylazanidyl",
        ),
        (
            "palmitoylazanidyl",
            target(16, false, &[]),
            "hexadecanoylazanidyl",
        ),
    ] {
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
        assert_eq!(
            analysis.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert_eq!(analysis.requested_output.unwrap().unwrap().name, canonical);
        assert!(
            name_to_structure_with_context(
                &input(name, Some(NameKind::Preferred)),
                NameInterpretationContext::Molecular
            )
            .is_err()
        );
        assert!(
            name_to_structure_v2_with_context(
                &input(name, Some(NameKind::Preferred)),
                NameInterpretationContext::Molecular
            )
            .is_err()
        );
    }
    for (name, g) in [
        ("(ethanoyl)azanidyl", target(2, false, &[])),
        ("[3-bromopropanoyl]azanidyl", target(3, false, &[(2, 35)])),
        ("chloroacetylazanidyl", target(2, false, &[(1, 17)])),
    ] {
        let analysis = analyze_name(
            &input(name, Some(NameKind::Systematic)),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(NameKind::Preferred),
            },
        )
        .unwrap();
        assert!(analysis.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(analysis.input_requirement.is_err());
        assert_eq!(analysis.supplied.designation, None);
        assert!(analysis.requested_output.unwrap().is_ok());
    }
}

#[test]
fn unresolved_retained_amino_acyl_profile_keeps_general_structure_and_counts() {
    let graph = target(3, false, &[(1, 7)]);
    let name = "(2-aminopropanoyl)azanidyl";
    let general = NamingOptions {
        kind: NameKind::Systematic,
        ..options()
    };
    let result =
        structure_to_name_with_context(&graph, &general, NameInterpretationContext::Molecular)
            .unwrap();
    assert_eq!(result.name, name);
    // P-12.1/.4: a proved General construction does not settle its PIN
    // status. Keep permission separately while preserving its verified General designation.
    assert_eq!(result.kind, NameKind::Systematic);
    assert_eq!(result.iupac_designation(),Some(english::general::NameDesignation::GeneralSystematic));
    assert!(matches!(
        structure_to_name_with_context(&graph, &options(), NameInterpretationContext::Molecular),
        Err(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
    ));
    let analysis = analyze_name(
        &input(name, Some(NameKind::Systematic)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&graph).unwrap());
    assert!(analysis.input_requirement.is_ok());
    assert_eq!(analysis.supplied.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert_eq!(analysis.supplied.general_use, Some(true));
    assert_eq!(analysis.canonical.general_use, Some(true));
    assert_eq!(analysis.canonical.designation,Some(english::general::NameDesignation::GeneralSystematic));
    assert!(matches!(
        analysis.supplied.qualification_issue,
        Some(NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")
    ));
    assert!(analysis.requested_output.unwrap().is_err());
}

#[test]
fn original_ion_and_acyl_maps_survive_component_planning_without_salt_pin_guess() {
    use english::{acyl_nitrogen::plan_acyl_nitrogen, ionic_plan::plan_ionic_graph};
    let original = target(3, false, &[(2, 17)]);
    let mut tagged = original.clone();
    tagged.assumptions.push(GraphAssumptionV1 {
        code: "nonchemical-source".into(),
        detail: Some("acetylazanidyl".into()),
    });
    assert_eq!(
        structure_to_name_with_context(&tagged, &options(), NameInterpretationContext::Molecular)
            .unwrap()
            .name,
        "(3-chloropropanoyl)azanidyl"
    );
    let p = plan_acyl_nitrogen(&original).unwrap().unwrap();
    assert_eq!(p.graph(), &original);
    assert_eq!(p.acyl_fragment().atoms.len() + 1, original.atoms.len());
    let free = p.acyl_fragment().free_valence_topology().unwrap();
    assert_eq!(free.sites.len(), 1);
    assert_eq!(free.sites[0].atom, p.acyl_carbon());
    for a in &p.acyl_fragment().atoms {
        assert!(original.atoms.contains(a));
    }
    for mapped in p.acid_reference().numbering() {
        assert!(original.atoms.iter().any(|a| a.id == mapped.atom));
    }
    let mut salt = original.clone();
    salt.atoms.push(AtomV1 {
        id: "sodium".into(),
        atomic_number: 11,
        isotope: None,
        formal_charge: 1,
        implicit_hydrogens: 0,
        radical: RadicalState::None,
    });
    salt.components.push(ComponentV1 {
        id: "cation".into(),
        atoms: vec!["sodium".into()],
        count: 1,
    });
    let plan = plan_ionic_graph(&salt).unwrap().unwrap();
    assert_eq!(plan.graph(), &salt);
    let ion = plan
        .components()
        .iter()
        .find_map(|c| c.acyl_nitrogen())
        .unwrap();
    assert_eq!(ion.nitrogen(), p.nitrogen());
    assert_eq!(ion.radical_sites(), p.radical_sites());
    for kind in [NameKind::Preferred, NameKind::Systematic] {
        assert!(matches!(
            plan.render(kind),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
    for change in 0..4 {
        let mut bad = original.clone();
        let n = bad
            .atoms
            .iter_mut()
            .find(|a| a.formal_charge == -1)
            .unwrap();
        match change {
            0 => n.implicit_hydrogens = 2,
            1 => n.radical = RadicalState::Triplet,
            2 => n.formal_charge = 1,
            _ => n.isotope = Some(15),
        }
        assert!(!matches!(plan_acyl_nitrogen(&bad), Ok(Some(_))));
    }
}

#[test]
fn n_electronic_parent_outweighs_a_retained_real_carboxy_group() {
    // Frozen P41 Table4.1/P72.2.2.2.4/P75.3.2: the N electronic
    // parent is senior to COOH, which remains on the mapped benzoyl child.
    // The former negative assertion predated the shared acyl composition.
    for site in [2,3,4] {for radical in [false,true] {
    let mut expected = target(0, true, &[]);
    expected.atoms[site].implicit_hydrogens -= 1;
    if !radical {let n=expected.atoms.iter_mut().find(|a|a.formal_charge==-1).unwrap();n.radical=RadicalState::None;n.implicit_hydrogens=1;}
    expected.atoms.extend([
        AtomV1 {
            id: "acid-carbon".into(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        },
        AtomV1 {
            id: "acid-oxo".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        },
        AtomV1 {
            id: "acid-oh".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 1,
            radical: RadicalState::None,
        },
    ]);
    let site_atom=format!("a{site}");
    for (i, left, right, kind) in [
        (0, site_atom.as_str(), "acid-carbon", BondKind::Single),
        (1, "acid-carbon", "acid-oxo", BondKind::Double),
        (2, "acid-carbon", "acid-oh", BondKind::Single),
    ] {
        expected.bonds.push(BondV1 {
            id: format!("acid-b{i}"),
            atoms: [left.into(), right.into()],
            kind,
            dative_direction: None,
        });
    }
    expected.components[0].atoms.extend([
        "acid-carbon".into(),
        "acid-oxo".into(),
        "acid-oh".into(),
    ]);
    expected.validate().unwrap();
    let word=format!("({site}-carboxybenzoyl){}",if radical{"azanidyl"}else{"azanide"});
    let analysis = analyze_name(
        &input(&word, Some(NameKind::Preferred)),
        &NameAnalysisOptions {
            context: NameInterpretationContext::Molecular,
            output_request: Some(NameKind::Preferred),
        },
    )
    .unwrap();
    assert!(analysis.parsed.graph.is_isomorphic_to(&expected).unwrap());
    let named=analysis.requested_output.unwrap().unwrap();assert_eq!(named.name,word);
    assert!(named.decisions.iter().any(|d|d.source_section.contains("P-41")));
    assert_eq!(analysis.supplied.designation,Some(english::general::NameDesignation::Preferred));assert!(analysis.input_requirement.is_ok());
    let parsed=name_to_structure_with_context(&input(&word,Some(NameKind::Preferred)),NameInterpretationContext::Molecular).unwrap();assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
    let mut shuffled=changed(&expected,31);let atoms=shuffled.atoms.clone();let len=atoms.len();shuffled.atoms=(0..len).step_by(2).chain((1..len).step_by(2)).map(|i|atoms[i].clone()).collect();
    assert_eq!(structure_to_name_with_context(&shuffled,&options(),NameInterpretationContext::Molecular).unwrap().name,word);
    }}
}

#[test]
fn recursive_amino_child_stays_on_acyl_carbon_not_the_ionic_nitrogen() {
    for (carbons, name, kind) in [
        (
            3,
            "[3-(dimethylamino)propanoyl]azanidyl",
            NameKind::Systematic,
        ),
        (
            4,
            "[4-(dimethylamino)butanoyl]azanidyl",
            NameKind::Preferred,
        ),
    ] {
        let mut graph = target(carbons, false, &[(carbons - 1, 7)]);
        let child_n = graph
            .atoms
            .iter()
            .find(|a| a.atomic_number == 7 && a.formal_charge == 0)
            .unwrap()
            .id
            .clone();
        graph
            .atoms
            .iter_mut()
            .find(|a| a.id == child_n)
            .unwrap()
            .implicit_hydrogens = 0;
        for i in 0..2 {
            let id = format!("child-methyl-{i}");
            graph.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: 3,
                radical: RadicalState::None,
            });
            graph.bonds.push(BondV1 {
                id: format!("child-bond-{i}"),
                atoms: [child_n.clone(), id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            graph.components[0].atoms.push(id);
        }
        let selected_options = NamingOptions { kind, ..options() };
        for seed in 0..4 {
            let g = changed(&graph, seed);
            let result = structure_to_name_with_context(
                &g,
                &selected_options,
                NameInterpretationContext::Molecular,
            )
            .unwrap();
            assert_eq!(result.name, name);
            let plan = english::acyl_nitrogen::plan_acyl_nitrogen(&g)
                .unwrap()
                .unwrap();
            let neutral_n = g
                .atoms
                .iter()
                .find(|a| a.atomic_number == 7 && a.formal_charge == 0)
                .unwrap();
            let charged_n = g.atoms.iter().find(|a| a.id == plan.nitrogen()).unwrap();
            assert_eq!(
                (charged_n.formal_charge, charged_n.implicit_hydrogens),
                (-1, 0)
            );
            assert_eq!(charged_n.radical, RadicalState::Doublet);
            assert_ne!(plan.nitrogen(), neutral_n.id);
            assert!(plan.acid_reference().substituents().iter().any(|s|matches!(&s.structure,
            english::plan::SubstituentStructure::SubstitutedAmino {nitrogen,children} if nitrogen==&neutral_n.id && children.len()==2)));
            assert_eq!(plan.graph(), &g);
        }
        let parsed = name_to_structure_with_context(
            &input(name, Some(kind)),
            NameInterpretationContext::Molecular,
        )
        .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
        let analysis = analyze_name(
            &input(
                &format!(
                    "({})azanidyl",
                    name.strip_prefix('[')
                        .unwrap()
                        .strip_suffix("]azanidyl")
                        .unwrap()
                ),
                Some(NameKind::Systematic),
            ),
            &NameAnalysisOptions {
                context: NameInterpretationContext::Molecular,
                output_request: Some(kind),
            },
        )
        .unwrap();
        assert!(analysis.parsed.graph.is_isomorphic_to(&graph).unwrap());
        assert!(analysis.input_requirement.is_err());
        assert_eq!(analysis.requested_output.unwrap().unwrap().name, name);
    }
}
