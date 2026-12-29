//! Actual C/N/H/halogen connectivity, independently specified without a name parser.
use chemsema_nomenclature::english::{
    amine_plan::plan_neutral_amine_graph, organic_parser::parse_organic_name,
};
use chemsema_nomenclature::{graph::*, *};

fn target(
    chains: &[usize],
    rings: usize,
    halos: &[(usize, usize, u8)],
    charge: i16,
    kekule: bool,
) -> ChemicalGraphV1 {
    let mut atoms = vec![AtomV1 {
        id: "n".into(),
        atomic_number: 7,
        isotope: None,
        formal_charge: charge,
        implicit_hydrogens: ((if charge == 0 { 3 } else { 4 }) - chains.len() - rings) as u8,
        radical: RadicalState::None,
    }];
    let mut bonds = vec![];
    for (arm, &length) in chains.iter().enumerate() {
        let mut previous = "n".to_owned();
        for i in 0..length {
            let id = format!("chain{arm}-{i}");
            atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: if i + 1 == length { 3 } else { 2 },
                radical: RadicalState::None,
            });
            bonds.push(BondV1 {
                id: format!("chain-b{arm}-{i}"),
                atoms: [previous, id.clone()],
                kind: BondKind::Single,
                dative_direction: None,
            });
            previous = id;
        }
    }
    for ring in 0..rings {
        for i in 0..6 {
            let id = format!("ring{ring}-{i}");
            atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                implicit_hydrogens: if i == 0
                    || halos.iter().any(|(r, p, _)| *r == ring && *p == i + 1)
                {
                    0
                } else {
                    1
                },
                radical: RadicalState::None,
            });
            bonds.push(BondV1 {
                id: format!("ring-b{ring}-{i}"),
                atoms: [id, format!("ring{ring}-{}", (i + 1) % 6)],
                kind: if kekule {
                    if i % 2 == 0 {
                        BondKind::Double
                    } else {
                        BondKind::Single
                    }
                } else {
                    BondKind::Aromatic
                },
                dative_direction: None,
            });
        }
        bonds.push(BondV1 {
            id: format!("ring-n{ring}"),
            atoms: ["n".into(), format!("ring{ring}-0")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    for (index, &(ring, position, z)) in halos.iter().enumerate() {
        let id = format!("halo{index}");
        atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: z,
            isotope: None,
            formal_charge: 0,
            implicit_hydrogens: 0,
            radical: RadicalState::None,
        });
        bonds.push(BondV1 {
            id: format!("halo-b{index}"),
            atoms: [format!("ring{ring}-{}", position - 1), id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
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
fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}
fn permute(g: &ChemicalGraphV1, seed: usize) -> ChemicalGraphV1 {
    let mut g = g.clone();
    let ids = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            (
                a.id.clone(),
                format!("changed-{}", (i * 37 + seed * 19) % 997),
            )
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut g.atoms {
        a.id = ids[&a.id].clone();
    }
    for b in &mut g.bonds {
        b.atoms = [ids[&b.atoms[0]].clone(), ids[&b.atoms[1]].clone()];
    }
    for c in &mut g.components {
        c.atoms = c.atoms.iter().rev().map(|id| ids[id].clone()).collect();
    }
    let n = g.atoms.len();
    g.atoms.sort_by_key(|a| a.id.clone());
    g.atoms.rotate_left(seed % n);
    g.bonds.reverse();
    g
}
#[test]
fn neutral_secondary_tertiary_and_identical_aromatic_residues_share_the_actual_plan() {
    for (chains, rings, halos, name) in [
        (vec![1, 2], 0, vec![], "N-methylethanamine"),
        (vec![1, 2, 4], 0, vec![], "N-ethyl-N-methylbutan-1-amine"),
        (vec![2, 2, 2], 0, vec![], "N,N-diethylethanamine"),
        (vec![1], 1, vec![], "N-methylaniline"),
        (vec![1, 1], 1, vec![], "N,N-dimethylaniline"),
        (vec![2], 1, vec![(0, 4, 9)], "N-ethyl-4-fluoroaniline"),
        (
            vec![1, 1],
            1,
            vec![(0, 4, 17)],
            "4-chloro-N,N-dimethylaniline",
        ),
        (vec![], 2, vec![], "N-phenylaniline"),
        (vec![], 3, vec![], "N,N-diphenylaniline"),
        (vec![1], 2, vec![], "N-methyl-N-phenylaniline"),
        (vec![20], 1, vec![], "N-icosylaniline"),
    ] {
        let expected = target(&chains, rings, &halos, 0, false);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|d| d.source_section == "P-62.2.2"),
            "{name}"
        );
        assert!(
            parsed.graph.is_isomorphic_to(&expected).unwrap(),
            "independent graph {name}"
        );
        for k in [false, true] {
            let g = target(&chains, rings, &halos, 0, k);
            for seed in 0..8 {
                for kind in [NameKind::Preferred, NameKind::Systematic] {
                    let named = structure_to_name(&permute(&g, seed), &options(kind))
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    assert_eq!(named.name, name);
                }
            }
            assert_eq!(
                structure_v2_to_name(&ChemicalGraphV2::from_v1(&g), &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                name
            );
        }
    }
}
#[test]
fn shared_cation_factory_keeps_aromatic_children_and_real_zero_h_nitrogen() {
    for (chains, rings, name) in [
        (vec![], 2, "N-phenylanilinium"),
        (vec![1], 3, "N-methyl-N,N-diphenylanilinium"),
        (vec![1, 1], 2, "N,N-dimethyl-N-phenylanilinium"),
    ] {
        let expected = target(&chains, rings, &[], 1, false);
        let parsed = name_to_structure(&input(name, Some(NameKind::Preferred)))
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap(), "{name}");
        for k in [false, true] {
            let g = target(&chains, rings, &[], 1, k);
            assert_eq!(
                structure_to_name(&permute(&g, 7), &options(NameKind::Preferred))
                    .unwrap()
                    .name,
                name
            );
        }
    }
}
#[test]
fn general_polyphenyl_azanium_and_quaternary_ammonium_construct_real_independent_graphs() {
    for (general, rings, pin) in [
        ("diphenylazanium", 2, "N-phenylanilinium"),
        ("triphenylazanium", 3, "N,N-diphenylanilinium"),
        ("tetraphenylammonium", 4, "N,N,N-triphenylanilinium"),
    ] {
        let g = target(&[], rings, &[], 1, false);
        let a = analyze_name(
            &input(general, Some(NameKind::Systematic)),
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
        assert_eq!(a.requested_output.unwrap().unwrap().name, pin);
        assert!(name_to_structure(&input(general, Some(NameKind::Preferred))).is_err());
    }
}
#[test]
fn original_neutral_site_and_n_child_maps_are_separate_from_the_private_reference() {
    let g = target(&[1], 2, &[], 0, false);
    let p = plan_neutral_amine_graph(&g).unwrap().unwrap();
    assert_eq!(p.graph(), &g);
    assert_eq!(
        g.atoms
            .iter()
            .find(|a| a.id == p.nitrogen())
            .unwrap()
            .implicit_hydrogens,
        0
    );
    assert_eq!(
        p.parent()
            .graph()
            .atoms
            .iter()
            .find(|a| a.id == p.nitrogen())
            .unwrap()
            .implicit_hydrogens,
        2
    );
    let mut accounted = p
        .parent()
        .graph()
        .atoms
        .iter()
        .map(|a| a.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    for child in p.nitrogen_children() {
        assert_eq!(child.parent_atom, p.nitrogen());
        assert!(
            g.bonds.iter().any(|b| b.atoms.contains(&child.parent_atom)
                && b.atoms.contains(&child.attachment_atom))
        );
        match &child.structure {
            english::plan::SubstituentStructure::Phenyl { atoms }
            | english::plan::SubstituentStructure::Hydrocarbyl { atoms, .. } => {
                accounted.extend(atoms.iter().cloned())
            }
            _ => panic!("unexpected residue"),
        }
    }
    assert_eq!(accounted, g.atoms.iter().map(|a| a.id.clone()).collect());
}
#[test]
fn supplied_neutral_reference_is_parsed_without_requiring_the_same_selected_parent() {
    let expected = target(&[2], 1, &[], 0, false);
    let source = "N-phenylethanamine";
    let direct = parse_organic_name(source).unwrap().unwrap();
    assert!(direct.graph.is_isomorphic_to(&expected).unwrap());
    let a = analyze_name(
        &input(source, Some(NameKind::Preferred)),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&expected).unwrap());
    assert!(a.input_requirement.is_err());
    assert_eq!(a.parsed.canonical_name, "N-ethylaniline");
}
#[test]
fn decorated_aromatic_candidates_keep_complete_children_and_apply_real_prefix_comparison() {
    let g = target(&[], 2, &[(0, 4, 17)], 0, false);
    // P-62.2.2.2/P-45.2.1: a chlorinated aniline reference has
    // two prefixes (chloro, N-phenyl); the unsubstituted reference has one
    // compound N-(chlorophenyl) prefix. The complete losing R is preserved.
    let named=structure_to_name(&g,&options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name,"4-chloro-N-phenylaniline");
    let a = analyze_name(
        &input("4-chloro-N-phenylaniline", None),
        &NameAnalysisOptions::default(),
    )
    .unwrap();
    assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
    assert!(a.canonical.qualification_issue.is_none());
    let strict=name_to_structure(&input("4-chloro-N-phenylaniline",Some(NameKind::Preferred))).unwrap();
    assert!(strict.graph.is_isomorphic_to(&g).unwrap());
}

// P-62.2.2.2 (V3 pp.512-513), P-44.2.1.6, P-44.4.1.
// Compare attached cyclic parents, not the length of an N-alkyl arm.
#[test]
fn saturated_n_rings_compete_by_size_before_unsaturation() {
    for (sm,word,criterion) in [
        ("CCCCNC1CC1","N-butylcyclopropanamine","P-62.2.2.2"),
        ("CCCCCCCN(C)C1CCC1","N-heptyl-N-methylcyclobutanamine","P-62.2.2.2"),
        ("c1ccccc1NC1CCCCC1","N-cyclohexylaniline","P-44.4.1.1"),
        ("C1CCCCC1NC2CCC2","N-cyclobutylcyclohexanamine","P-44.2.1.6"),
        ("C1CCCCCC1Nc2ccccc2","N-phenylcycloheptanamine","P-44.2.1.6"),
        ("C1CCC1NC2CCC2","N-cyclobutylcyclobutanamine","P-44.2.1.6"),
        ("CCCCNC1CCC(Cl)CC1","N-butyl-4-chlorocyclohexan-1-amine","P-62.2.2.2")
    ]{
        let g=smiles::parse_smiles(sm).unwrap();
        for seed in [1,5]{
            let mapped=permute(&g,seed);
            let n=structure_to_name(&mapped,&options(NameKind::Preferred)).unwrap_or_else(|e|panic!("{sm} {e:?}"));
            assert_eq!(n.name,word);
            assert!(n.decisions.iter().any(|d|d.source_section==criterion),"{word} {:?}",n.decisions);
            rules::validate_decision_trace(&n.decisions).unwrap();
        }
        let p=name_to_structure(&input(word,Some(NameKind::Preferred))).unwrap_or_else(|e|panic!("{word} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap());
    }
}

// P-62.2.1/.2/.6: the neutral organic grammar itself must interpret the
// supplied general method. A later whole-name route cannot prove this.
#[test]
fn printed_amine_methods_use_direct_grammar_and_independent_graphs() {
    use english::general::NameDesignation as D;
    for (sm,pin,words) in [
        ("Nc1ccccc1","aniline",&["benzenamine"][..]),
        ("CNc1ccccc1","N-methylaniline",&["N-methylbenzenamine"][..]),
        ("Nc1ccc(Cl)cc1","4-chloroaniline",&["4-chlorobenzenamine"][..]),
        ("Nc1ccc(C)cc1","4-methylaniline",&["4-methylbenzenamine"][..]),
        ("CN","methanamine",&["methylazane", "methylamine"][..]),
        ("CC(C)CN","2-methylpropan-1-amine",&["(2-methylpropyl)azane", "(2-methylpropyl)amine"][..]),
        ("CC1CCCCC1N","2-methylcyclohexan-1-amine",&["(2-methylcyclohexyl)azane", "(2-methylcyclohexyl)amine"][..]),
        ("ClCCN","2-chloroethan-1-amine",&["(2-chloroethyl)azane", "(2-chloroethyl)amine"][..]),
        ("c1ccccc1Nc2ccccc2","N-phenylaniline",&["diphenylazane", "(diphenyl)amine"][..]),
        ("CCN(CC)CC","N,N-diethylethanamine",&["triethylazane", "(triethyl)amine"][..]),
        ("ClCCNCCCl","2-chloro-N-(2-chloroethyl)ethan-1-amine",&["bis(2-chloroethyl)azane", "bis(2-chloroethyl)amine"][..]),
        ("ClCCNCCC","N-(2-chloroethyl)propan-1-amine",&["(2-chloroethyl)(propyl)azane", "(2-chloroethyl)(propyl)amine"][..]),
        ("CCCCN(CC)CCC","N-ethyl-N-propylbutan-1-amine",&["butyl(ethyl)(propyl)azane", "butyl(ethyl)(propyl)amine"][..]),
        ("C=C(C)C#CCN(CCC)CCC","4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",&["(4-methylpent-4-en-2-yn-1-yl)di(propyl)azane", "(4-methylpent-4-en-2-yn-1-yl)di(propyl)amine"][..]),
        ("C#CC(N(C)C)CC","N,N-dimethylpent-1-yn-3-amine",&["dimethyl(pent-1-yn-3-yl)azane", "dimethyl(pent-1-yn-3-yl)amine"][..]),
        ("C=CNCCCC","N-ethenylbutan-1-amine",&["butyl(ethenyl)azane", "butyl(ethenyl)amine"][..]),
        ("CC(C)(C)CN(CC(C)=C)CC(C)=C","N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",&["(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)azane", "(2,2-dimethylpropyl)bis(2-methylprop-2-en-1-yl)amine"][..]),
        ("C1CCCCC1Nc2ccccc2","N-cyclohexylaniline",&["cyclohexyl(phenyl)azane", "cyclohexyl(phenyl)amine"][..]),
        ("CCCCNC1CC1","N-butylcyclopropanamine",&["butyl(cyclopropyl)azane", "butyl(cyclopropyl)amine"][..]),
        ("C=CCN","prop-2-en-1-amine",&["(prop-2-en-1-yl)azane", "allylamine"][..]),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        let selected=structure_to_name(&g,&options(NameKind::Preferred)).unwrap();
        assert_eq!(selected.name,pin);
        let canonical=name_to_structure(&input(pin,Some(NameKind::Preferred))).unwrap_or_else(|e|panic!("{pin} {e:?}"));
        assert!(canonical.graph.is_isomorphic_to(&g).unwrap());
        for &word in words {
            let direct=parse_organic_name(word).unwrap_or_else(|e|panic!("{word} {e:?}")).unwrap_or_else(||panic!("no direct AST: {word}"));
            assert!(direct.graph.is_isomorphic_to(&g).unwrap(),"{word}");
            let a=analyze_name(&input(word,Some(NameKind::Systematic)),&Default::default()).unwrap_or_else(|e|panic!("{word} {e:?}"));
            assert_eq!(a.supplied.designation,Some(D::GeneralSystematic),"{word}");
            assert!(a.input_requirement.is_ok(),"{word}");
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{word}");
            assert!(name_to_structure(&input(word,Some(NameKind::Preferred))).is_err(),"{word}");
        }
    }
}
