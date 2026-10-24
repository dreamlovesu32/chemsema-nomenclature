//! Independent atom/edge targets for the P-61/P-67 compulsory-prefix operation.
use chemsema_nomenclature::english::organic_parser::parse_organic_name;
use chemsema_nomenclature::english::plan::plan_organic_graph;
use chemsema_nomenclature::english::{
    name_p61_3_2_hetero_halogen, name_p67_1_4_5_halogen_prefix_benzene,
    parse_p61_3_2_hetero_halogen, parse_p67_1_4_5_halogen_prefix_benzene,
};
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn make(elements: &[u8], edges: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let units = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => panic!("target bond"),
                })
                .sum::<u8>();
            let hydrogens = match z {
                6 => {
                    assert!(units <= 8);
                    (8 - units) / 2
                }
                7 => {
                    assert!(units <= 6);
                    (6 - units) / 2
                }
                8 | 16 | 34 | 52 => {
                    assert!(units <= 4);
                    (4 - units) / 2
                }
                9 | 17 | 35 | 53 => 0, // Explicit neutral high-valence X, never inferred O-H.
                _ => panic!("target element"),
            };
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: hydrogens,
            }
        })
        .collect::<Vec<_>>();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        bonds: edges
            .into_iter()
            .enumerate()
            .map(|(i, (a, b, kind))| BondV1 {
                id: format!("b{i}"),
                atoms: [atoms[a].id.clone(), atoms[b].id.clone()],
                kind,
                dative_direction: None,
            })
            .collect(),
        atoms,
        stereo: vec![],
        assumptions: vec![],
    };
    graph.validate().unwrap();
    graph
}
fn attach_x(
    elements: &mut Vec<u8>,
    edges: &mut Vec<(usize, usize, BondKind)>,
    carbon: usize,
    x: u8,
    ligands: &[u8],
) {
    let center = elements.len();
    elements.push(x);
    edges.push((carbon, center, BondKind::Single));
    for &ch in ligands {
        edges.push((center, elements.len(), BondKind::Double));
        elements.push(ch);
    }
}
fn benzene(x: u8, ligands: &[u8], kekule: bool, acid: bool) -> ChemicalGraphV1 {
    let mut elements = vec![6; 6];
    let mut edges = (0..6)
        .map(|i| {
            (
                i,
                (i + 1) % 6,
                if !kekule {
                    BondKind::Aromatic
                } else if i % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
            )
        })
        .collect::<Vec<_>>();
    attach_x(
        &mut elements,
        &mut edges,
        if acid { 3 } else { 0 },
        x,
        ligands,
    );
    if acid {
        let c = elements.len();
        elements.push(6);
        edges.push((0, c, BondKind::Single));
        edges.push((c, elements.len(), BondKind::Double));
        elements.push(8);
        edges.push((c, elements.len(), BondKind::Single));
        elements.push(8);
    }
    make(&elements, edges)
}
fn chain(
    n: usize,
    acid: bool,
    ester: bool,
    groups: &[(usize, u8)],
    xs: &[(usize, u8, &[u8])],
) -> ChemicalGraphV1 {
    let mut elements = vec![6; n];
    let mut edges = (1..n)
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    for &(c, z) in groups {
        edges.push((c, elements.len(), BondKind::Single));
        elements.push(z);
    }
    for &(c, x, ch) in xs {
        attach_x(&mut elements, &mut edges, c, x, ch);
    }
    if acid {
        edges.push((n - 1, elements.len(), BondKind::Double));
        elements.push(8);
        let o = elements.len();
        edges.push((n - 1, o, BondKind::Single));
        elements.push(8);
        if ester {
            edges.push((o, elements.len(), BondKind::Single));
            elements.push(6);
        }
    }
    make(&elements, edges)
}
fn shuffled(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut result = g.clone();
    for (i, a) in result.atoms.iter_mut().enumerate() {
        let old = a.id.clone();
        a.id = format!("z{}", 100 - i);
        for b in &mut result.bonds {
            for id in &mut b.atoms {
                if *id == old {
                    *id = a.id.clone();
                }
            }
        }
        for c in &mut result.components {
            for id in &mut c.atoms {
                if *id == old {
                    *id = a.id.clone();
                }
            }
        }
    }
    result.atoms.sort_by_key(|a| {
        a.id.bytes()
            .fold(0u32, |n, b| n.wrapping_mul(131).wrapping_add(u32::from(b)))
            % 17
    });
    result.bonds.reverse();
    result
}

#[test]
fn structural_halogen_prefix_decomposition_reuses_local_atoms_and_real_cycle() {
    for (x, stem) in [(9, "fluor"), (17, "chlor"), (35, "brom"), (53, "iod")] {
        for (ligands, prefix) in [
            (&[8][..], format!("{stem}osyl")),
            (&[8, 8][..], format!("{stem}yl")),
            (&[8, 8, 8][..], format!("per{stem}yl")),
            (&[16][..], format!("thio{stem}osyl")),
            (&[8, 34][..], format!("seleno{stem}yl")),
            (&[16, 52][..], format!("tellurothio{stem}yl")),
        ] {
            let printed = format!("{prefix}benzene");
            let target = benzene(x, ligands, false, false);
            for graph in [
                target.clone(),
                shuffled(&target),
                benzene(x, ligands, true, false),
            ] {
                assert_eq!(
                    name_p67_1_4_5_halogen_prefix_benzene(&graph).unwrap(),
                    printed
                );
                let named = name_p61_3_2_hetero_halogen(&graph).unwrap();
                chemsema_nomenclature::rules::validate_decision_trace(&named.decisions).unwrap();
                assert_eq!(named.name, printed);
            }
            for parsed in [
                parse_p67_1_4_5_halogen_prefix_benzene(&printed).unwrap(),
                parse_p61_3_2_hetero_halogen(&printed).unwrap().graph,
            ] {
                assert!(target.is_isomorphic_to(&parsed).unwrap(), "{printed}");
            }
        }
    }
    let mut marked = benzene(35, &[8], false, false);
    marked.assumptions.push(GraphAssumptionV1 {
        code: "iupac-p8-isotope-label".into(),
        detail: None,
    });
    assert!(name_p61_3_2_hetero_halogen(&marked).is_err());
    let mut labelled = benzene(35, &[8], false, false);
    labelled.atoms[0].isotope = Some(13);
    assert!(name_p67_1_4_5_halogen_prefix_benzene(&labelled).is_err());
    // Two disconnected three-cycles have six degree-two carbon vertices but
    // do not constitute one benzene parent, even if placed in one component list.
    let mut malformed = benzene(35, &[8], false, false);
    malformed.bonds[2].atoms = ["a2".into(), "a0".into()];
    malformed.bonds[5].atoms = ["a5".into(), "a3".into()];
    assert!(name_p67_1_4_5_halogen_prefix_benzene(&malformed).is_err());
    // P-67.1.2.3.5: the superseded ordering cannot be accepted as a PIN
    // merely because an earlier generator and parser agreed on it.
    assert!(parse_p67_1_4_5_halogen_prefix_benzene("thiotellurobromylbenzene").is_err());
}

#[test]
fn compulsory_prefix_joins_the_existing_mapped_organic_kernel_and_direct_ast() {
    let cases = [
        (
            "perchlorylmethane",
            chain(1, false, false, &[], &[(0, 17, &[8, 8, 8])]),
        ),
        (
            "2-iodosylethan-1-ol",
            chain(2, false, false, &[(0, 8)], &[(1, 53, &[8])]),
        ),
        (
            "3-perchlorylpropanoic acid",
            chain(3, true, false, &[], &[(0, 17, &[8, 8, 8])]),
        ),
        (
            "methyl 3-amino-2-hydroxy-4-iodosylbutanoate",
            chain(4, true, true, &[(1, 7), (2, 8)], &[(0, 53, &[8])]),
        ),
        ("4-bromylbenzoic acid", benzene(35, &[8, 8], false, true)),
        (
            "3-thiochlorylpropanoic acid",
            chain(3, true, false, &[], &[(0, 17, &[8, 16])]),
        ),
        (
            "1,2-dichlorosylethane",
            chain(2, false, false, &[], &[(0, 17, &[8]), (1, 17, &[8])]),
        ),
    ];
    // Optional development export ties external reference checks to these
    // exact independent targets. Default tests have no filesystem side effect.
    if let Ok(path) = std::env::var("CHEMSEMA_HALOGEN_TARGET_EXPORT") {
        let targets = cases
            .iter()
            .map(|(name, graph)| serde_json::json!({"name":name,"graph":graph}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&targets).unwrap()).unwrap();
    }
    // Optional offline transfer check. The existing graph SMILES adapter
    // does not call either name parser. Full attributed isomorphism is a
    // representation/transfer check, not RDKit valence or PIN validation.
    if let Ok(root) = std::env::var("CHEMSEMA_HALOGEN_REFERENCE_ROOT") {
        let root = std::path::Path::new(&root);
        let inputs: serde_json::Value =
            serde_json::from_slice(&std::fs::read(root.join("input-manifest.json")).unwrap())
                .unwrap();
        let outputs: serde_json::Value =
            serde_json::from_slice(&std::fs::read(root.join("outputs/results.json")).unwrap())
                .unwrap();
        let mut checks = vec![];
        assert_eq!(inputs["cases"].as_array().unwrap().len(), cases.len());
        assert_eq!(outputs["cases"].as_array().unwrap().len(), cases.len());
        for input in inputs["cases"].as_array().unwrap() {
            let target = &cases
                .iter()
                .find(|(name, _)| *name == input["kernel_expected"].as_str().unwrap())
                .unwrap()
                .1;
            let response = outputs["cases"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["id"] == input["id"])
                .unwrap();
            // Independently specified Kekule target for the one aromatic case.
            // No charges, isotope fields, hydrogens or non-ring bonds change.
            let kekule =
                (input["id"] == "bromyl_aromatic_acid").then(|| benzene(35, &[8, 8], true, true));
            for (stage, text) in [
                ("input", input["smiles"].as_str().unwrap()),
                ("returned", response["smiles"].as_str().unwrap()),
            ] {
                let parsed = chemsema_nomenclature::smiles::parse_smiles(text).unwrap();
                let same = target.is_isomorphic_to(&parsed).unwrap()
                    || kekule
                        .as_ref()
                        .is_some_and(|g| g.is_isomorphic_to(&parsed).unwrap());
                checks.push(serde_json::json!({"id":input["id"],"stage":stage,"full_attributed_graph_equal":same}));
                assert!(same, "transfer {} {stage}", input["id"]);
            }
        }
        std::fs::write(root.join("rust-attributed-transfer.json"),serde_json::to_vec_pretty(&serde_json::json!({
            "scope":"Existing independent SMILES adapter and exact attributed graph isomorphism; aromatic/Kekule target witnesses only; no charge/resonance normalization or naming admission; not independent valence or PIN proof",
            "checks":checks,
        })).unwrap()).unwrap();
    }
    for (name, target) in cases {
        for graph in [target.clone(), shuffled(&target)] {
            let plan = plan_organic_graph(&graph)
                .unwrap()
                .unwrap_or_else(|| panic!("missing shared plan: {name}"));
            assert_eq!(plan.structure.unwrap().render().unwrap().name, name);
        }
        let parsed = parse_organic_name(name)
            .unwrap()
            .unwrap_or_else(|| panic!("missing direct AST: {name}"));
        assert!(target.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            target.is_isomorphic_to(&public.graph).unwrap(),
            "public {name}"
        );
        assert_eq!(
            structure_to_name(
                &target,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred
                }
            )
            .unwrap()
            .name,
            name
        );
    }
}

#[test]
fn mapped_halogen_prefixes_preserve_composition_and_reject_ambiguous_multiplication() {
    let target = chain(3, true, false, &[], &[(0, 17, &[8, 8, 8])]);
    let mut isotopic = target.clone();
    isotopic
        .atoms
        .iter_mut()
        .find(|a| a.atomic_number == 17)
        .unwrap()
        .isotope = Some(37);
    assert!(
        plan_organic_graph(&isotopic).unwrap().is_none(),
        "isotope must not become an unmodified plan"
    );
    let mut broken = target.clone();
    let x = broken
        .atoms
        .iter()
        .find(|a| a.atomic_number == 17)
        .unwrap()
        .id
        .clone();
    broken
        .bonds
        .iter_mut()
        .find(|b| b.atoms.contains(&x) && b.kind == BondKind::Double)
        .unwrap()
        .kind = BondKind::Single;
    assert!(
        plan_organic_graph(&broken).unwrap().is_none(),
        "underbonded neutral oxo must not be accounted for as a valid prefix"
    );
    let mut open = target.clone();
    open.set_free_valence_topology(FreeValenceTopologyV1 {
        sites: vec![FreeValenceSiteV1 {
            atom: "a0".into(),
            order: FreeValenceOrderV1::Single,
        }],
    })
    .unwrap();
    assert!(plan_organic_graph(&open).unwrap().is_none());

    // P-16.3.2/.6: two separate thiochloryl groups cannot be rendered as
    // dithiochloryl, which already denotes a single Cl(=S)2 group.
    let repeated = chain(
        2,
        false,
        false,
        &[],
        &[(0, 17, &[8, 16]), (1, 17, &[8, 16])],
    );
    assert_eq!(
        plan_organic_graph(&repeated)
            .unwrap()
            .unwrap()
            .structure
            .unwrap()
            .render()
            .unwrap()
            .name,
        "1,2-bis(thiochloryl)ethane"
    );
    assert!(
        parse_organic_name("1,2-dithiochlorylethane").is_err(),
        "internal replacement count is not the number of attached groups"
    );
    assert!(
        parse_organic_name("3-thiotellurochlorylpropanoic acid")
            .unwrap()
            .is_none(),
        "noncanonical internal ordering is not silently repaired"
    );
}

#[test]
fn enclosed_multipliers_keep_group_count_separate_from_ligand_count() {
    for (name, target) in [
        (
            "1,2-bis(thiochloryl)ethane",
            chain(
                2,
                false,
                false,
                &[],
                &[(0, 17, &[8, 16]), (1, 17, &[8, 16])],
            ),
        ),
        (
            "1,2-di(dithiochloryl)ethane",
            chain(
                2,
                false,
                false,
                &[],
                &[(0, 17, &[16, 16]), (1, 17, &[16, 16])],
            ),
        ),
        (
            "bis(thiochloryl)methane",
            chain(
                1,
                false,
                false,
                &[],
                &[(0, 17, &[8, 16]), (0, 17, &[8, 16])],
            ),
        ),
        (
            "2,3-bis(thiochloryl)propanoic acid",
            chain(3, true, false, &[], &[(0, 17, &[8, 16]), (1, 17, &[8, 16])]),
        ),
    ] {
        let plan = plan_organic_graph(&target).unwrap().unwrap();
        assert_eq!(plan.structure.unwrap().render().unwrap().name, name);
        let parsed = parse_organic_name(name).unwrap().unwrap();
        assert!(target.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        let named = structure_to_name(
            &target,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named.name, name);
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            target.is_isomorphic_to(&parsed.graph).unwrap(),
            "public {name}"
        );
    }
}
