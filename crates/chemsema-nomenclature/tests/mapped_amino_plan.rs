//! Independent structures for P-41/P-62.2.1/P-62.2.3 composition.
use chemsema_nomenclature::english::organic_parser::parse_organic_name;
use chemsema_nomenclature::english::plan::plan_organic_graph;
use chemsema_nomenclature::graph::*;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn make(elements: &[u8], edges: Vec<(usize, usize, BondKind)>) -> ChemicalGraphV1 {
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let bond_units = edges
                .iter()
                .filter(|(a, b, _)| *a == i || *b == i)
                .map(|(_, _, k)| match k {
                    BondKind::Single => 2,
                    BondKind::Double => 4,
                    BondKind::Aromatic => 3,
                    _ => panic!("outside independent target"),
                })
                .sum::<u8>();
            let standard = match z {
                6 | 14 => 8,
                7 => 6,
                8 => 4,
                _ => 2,
            };
            assert!(standard >= bond_units && (standard - bond_units) % 2 == 0);
            AtomV1 {
                id: format!("a{i}"),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (standard - bond_units) / 2,
            }
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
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
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        stereo: vec![],
        assumptions: vec![],
    }
}
// All connectivity is specified here, never supplied by either nomenclature direction.
fn chain(n: usize, acid: bool, methyl_ester: bool, attachments: &[(usize, u8)]) -> ChemicalGraphV1 {
    let mut elements = vec![6; n];
    let mut edges = (1..n)
        .map(|i| (i - 1, i, BondKind::Single))
        .collect::<Vec<_>>();
    for &(carbon, z) in attachments {
        edges.push((carbon, elements.len(), BondKind::Single));
        elements.push(z);
    }
    if acid {
        edges.push((n - 1, elements.len(), BondKind::Double));
        elements.push(8);
        let oxygen = elements.len();
        edges.push((n - 1, oxygen, BondKind::Single));
        elements.push(8);
        if methyl_ester {
            edges.push((oxygen, elements.len(), BondKind::Single));
            elements.push(6);
        }
    }
    make(&elements, edges)
}
fn aromatic_amino_acid() -> ChemicalGraphV1 {
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    edges.extend([
        (0, 6, BondKind::Single),
        (6, 7, BondKind::Double),
        (6, 8, BondKind::Single),
        (3, 9, BondKind::Single),
        (2, 10, BondKind::Single),
    ]);
    make(&[6, 6, 6, 6, 6, 6, 6, 8, 8, 7, 17], edges)
}
fn cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (chain(1, false, false, &[(0, 7)]), "methanamine"),
        (
            chain(2, false, false, &[(0, 7), (1, 17)]),
            "2-chloroethan-1-amine",
        ),
        (chain(4, false, false, &[(1, 7)]), "butan-2-amine"),
        (
            chain(2, false, false, &[(0, 7), (1, 8)]),
            "2-aminoethan-1-ol",
        ),
        (chain(3, true, false, &[(1, 7)]), "alanine"),
        (
            chain(3, true, false, &[(0, 7), (1, 8)]),
            "3-amino-2-hydroxypropanoic acid",
        ),
        (
            chain(3, true, false, &[(0, 7), (1, 7)]),
            "2,3-diaminopropanoic acid",
        ),
        (chain(4, true, true, &[(1, 7)]), "methyl 3-aminobutanoate"),
        (
            chain(3, false, false, &[(0, 7), (1, 8), (2, 17)]),
            "1-amino-3-chloropropan-2-ol",
        ),
        (aromatic_amino_acid(), "4-amino-3-chlorobenzoic acid"),
    ]
}
fn permute(g: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut shuffled = g.clone();
    shuffled.atoms.rotate_left(2 % g.atoms.len());
    shuffled.atoms.reverse();
    shuffled.bonds.reverse();
    let ids = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id.clone(), format!("renamed-{}", 31 * i + 7)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for a in &mut shuffled.atoms {
        a.id = ids[&a.id].clone();
    }
    for b in &mut shuffled.bonds {
        b.atoms = [ids[&b.atoms[0]].clone(), ids[&b.atoms[1]].clone()];
    }
    for c in &mut shuffled.components {
        for a in &mut c.atoms {
            *a = ids[a].clone();
        }
    }
    shuffled
}
#[test]
fn amino_roles_compose_through_one_atom_mapped_plan() {
    for (target, name) in cases() {
        for input in [&target, &permute(&target)] {
            let plan = plan_organic_graph(input)
                .unwrap()
                .unwrap_or_else(|| panic!("no shared plan for {name}"));
            let mapped = plan.structure.unwrap();
            assert!(mapped.graph().is_isomorphic_to(&target).unwrap());
            // P-100: strict mapped rendering retains the edition issue;
            // the public General request below realizes the complete parent.
            if name.ends_with("alanine")||name.ends_with("alaninate") {
                assert!(matches!(mapped.render(),Err(chemsema_nomenclature::NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
            }else{assert_eq!(mapped.render().unwrap().name,name);}
            assert_eq!(
                structure_to_name(
                    input,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: if name=="alanine" {NameKind::Systematic}else{NameKind::Preferred}
                    }
                )
                .unwrap()
                .name,
                name
            );
        }
    }
    // Explicit developer export only: keep independent tested targets tied to
    // offline provider evidence. Default tests have no filesystem side effect.
    if let Some(path) = std::env::var_os("CHEMSEMA_TEST_TARGET_EXPORT") {
        let targets = cases()
            .into_iter()
            .map(|(graph, name)| serde_json::json!({"name":name,"graph":graph}))
            .collect::<Vec<_>>();
        std::fs::write(path, serde_json::to_vec_pretty(&targets).unwrap()).unwrap();
    }
}
#[test]
fn amino_inverse_ast_matches_independent_targets_before_pin_generation() {
    for (target, name) in cases() {
        let direct = parse_organic_name(name)
            .unwrap()
            .unwrap_or_else(|| panic!("missing direct grammar for {name}"));
        assert!(
            target.is_isomorphic_to(&direct.graph).unwrap(),
            "direct {name}"
        );
        let public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(if name=="alanine" {NameKind::Systematic}else{NameKind::Preferred}),
        })
        .unwrap();
        assert!(
            target.is_isomorphic_to(&public.graph).unwrap(),
            "public {name}"
        );
    }
}

#[test]
fn local_nh2_facts_do_not_classify_an_entire_amide_as_an_amine() {
    use chemsema_nomenclature::chemistry::{FunctionalOccurrence, functional_occurrences};
    let amide = make(
        &[6, 6, 7, 8],
        vec![
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (1, 3, BondKind::Double),
        ],
    );
    let facts = functional_occurrences(&amide).unwrap();
    assert!(facts.iter().any(|f|matches!(f,FunctionalOccurrence::Amino {attached_atom,nitrogen} if attached_atom=="a1" && nitrogen=="a2")));
    // P-41/P-66.1.1.1: this former unmigrated boundary now has a real
    // amide role. The local NH2 fact must still never select an amine suffix.
    let plan=plan_organic_graph(&amide).unwrap().unwrap().structure.unwrap();
    assert!(plan.groups().iter().any(|g|g.role==chemsema_nomenclature::english::plan::GroupRole::PrincipalAmide));
    assert!(!plan.groups().iter().any(|g|g.role==chemsema_nomenclature::english::plan::GroupRole::PrincipalAmine));
    assert_eq!(plan.render().unwrap().name,"acetamide");
    let carbamic = chain(1, true, false, &[(0, 7)]);
    assert!(
        plan_organic_graph(&carbamic).unwrap().is_none(),
        "carbamic acid is a different functional parent"
    );
    let silicon = make(
        &[14, 7, 6, 6, 6],
        vec![
            (0, 1, BondKind::Single),
            (0, 2, BondKind::Single),
            (0, 3, BondKind::Single),
            (0, 4, BondKind::Single),
        ],
    );
    assert!(
        functional_occurrences(&silicon).unwrap().iter().any(
            |f| matches!(f,FunctionalOccurrence::Amino{attached_atom,..} if attached_atom=="a0")
        )
    );
    assert!(
        plan_organic_graph(&silicon).unwrap().is_none(),
        "a real NH2 fact does not complete a silicon parent algorithm"
    );
}
#[test]
fn shared_ast_does_not_misclassify_an_amine_as_an_oxygen_acid() {
    use chemsema_nomenclature::english::{OxygenFunctionClass, parse_oxygen_name};
    assert!(parse_oxygen_name("methanamine").is_err());
    let parsed = parse_oxygen_name("2-aminoethan-1-ol").unwrap();
    assert_eq!(parsed.class, OxygenFunctionClass::Alcohol);
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&chain(2, false, false, &[(0, 7), (1, 8)]))
            .unwrap()
    );
}

#[test]
fn explicit_open_attachment_is_not_a_closed_amino_molecule() {
    let mut open = chain(1, false, false, &[(0, 7)]);
    open.atoms[0].implicit_hydrogens -= 1;
    open.set_free_valence_topology(FreeValenceTopologyV1 {
        sites: vec![FreeValenceSiteV1 {
            atom: "a0".into(),
            order: FreeValenceOrderV1::Single,
        }],
    })
    .unwrap();
    open.validate().unwrap();
    assert!(plan_organic_graph(&open).unwrap().is_none());
    assert_eq!(open.free_valence_topology().unwrap().sites.len(), 1);
}

// Independently graft literal C/halogen edges onto each original NH2.
// Size0 denotes an independently built real phenyl ring.
fn n_residues(g: ChemicalGraphV1, arms: &[Vec<(usize, Vec<(usize, u8)>)>]) -> ChemicalGraphV1 {
    let mut elements = g.atoms.iter().map(|a| a.atomic_number).collect::<Vec<_>>();
    let mut edges = g
        .bonds
        .iter()
        .map(|b| {
            (
                g.atoms.iter().position(|a| a.id == b.atoms[0]).unwrap(),
                g.atoms.iter().position(|a| a.id == b.atoms[1]).unwrap(),
                b.kind,
            )
        })
        .collect::<Vec<_>>();
    let nitrogens = g
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.atomic_number == 7)
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    assert_eq!(nitrogens.len(), arms.len());
    for (nitrogen, children) in nitrogens.into_iter().zip(arms) {
        for (n, halo) in children {
            let start = elements.len();
            let size = if *n == 0 { 6 } else { *n };
            elements.extend(vec![6; size]);
            edges.push((nitrogen, start, BondKind::Single));
            for i in 1..size {
                edges.push((
                    start + i - 1,
                    start + i,
                    if *n == 0 {
                        BondKind::Aromatic
                    } else {
                        BondKind::Single
                    },
                ));
            }
            if *n == 0 {
                edges.push((start + 5, start, BondKind::Aromatic));
            }
            for &(position, z) in halo {
                edges.push((start + position - 1, elements.len(), BondKind::Single));
                elements.push(z);
            }
        }
    }
    make(&elements, edges)
}
fn independent_anilino_acid() -> ChemicalGraphV1 {
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    edges.extend([
        (0, 6, BondKind::Single),
        (6, 7, BondKind::Double),
        (6, 8, BondKind::Single),
        (2, 9, BondKind::Single),
    ]);
    n_residues(
        make(&[6, 6, 6, 6, 6, 6, 6, 8, 8, 7], edges),
        &[vec![(0, vec![])]],
    )
}
fn independent_citation_tie_acid() -> ChemicalGraphV1 {
    let mut edges = (0..6)
        .map(|i| (i, (i + 1) % 6, BondKind::Aromatic))
        .collect::<Vec<_>>();
    edges.extend([
        (0, 6, BondKind::Single),
        (6, 7, BondKind::Double),
        (6, 8, BondKind::Single),
        (4, 9, BondKind::Single),
        (2, 10, BondKind::Single),
    ]);
    n_residues(
        make(&[6, 6, 6, 6, 6, 6, 6, 8, 8, 7, 17], edges),
        &[vec![(0, vec![]), (1, vec![])]],
    )
}
fn substituted_cases() -> Vec<(ChemicalGraphV1, &'static str)> {
    vec![
        (
            n_residues(chain(3, true, false, &[(1, 7)]), &[vec![(1, vec![])]]),
            "N-methylalanine",
        ),
        (
            n_residues(
                chain(3, true, false, &[(1, 7)]),
                &[vec![(1, vec![]), (1, vec![])]],
            ),
            "N,N-dimethylalanine",
        ),
        (
            n_residues(
                chain(3, true, false, &[(1, 7)]),
                &[vec![(2, vec![]), (1, vec![])]],
            ),
            "N-ethyl-N-methylalanine",
        ),
        (
            n_residues(
                chain(3, true, false, &[(1, 7)]),
                &[vec![(2, vec![(2, 17)]), (1, vec![])]],
            ),
            "N-(2-chloroethyl)-N-methylalanine",
        ),
        (
            n_residues(
                chain(4, true, false, &[(0, 7), (0, 7)]),
                &[vec![(1, vec![])], vec![(1, vec![])]],
            ),
            "4,4-bis(methylamino)butanoic acid",
        ),
        (
            n_residues(
                chain(3, true, true, &[(1, 7)]),
                &[vec![(1, vec![]), (1, vec![])]],
            ),
            "methyl N,N-dimethylalaninate",
        ),
        (
            n_residues(
                chain(3, false, false, &[(0, 7), (1, 8)]),
                &[vec![(2, vec![])]],
            ),
            "1-(ethylamino)propan-2-ol",
        ),
        (
            n_residues(aromatic_amino_acid(), &[vec![(1, vec![])]]),
            "3-chloro-4-(methylamino)benzoic acid",
        ),
        (independent_anilino_acid(), "3-anilinobenzoic acid"),
        (
            independent_citation_tie_acid(),
            "3-chloro-5-(N-methylanilino)benzoic acid",
        ),
        (
            n_residues(aromatic_amino_acid(), &[vec![(0, vec![]), (1, vec![])]]),
            "3-chloro-4-(N-methylanilino)benzoic acid",
        ),
        (
            n_residues(
                chain(3, true, false, &[(1, 7)]),
                &[vec![(0, vec![]), (1, vec![])]],
            ),
            "N-methyl-N-phenylalanine",
        ),
    ]
}
#[test]
fn substituted_amino_children_join_the_same_real_mother_plan() {
    use chemsema_nomenclature::english::plan::SubstituentStructure;
    for (g, name) in substituted_cases() {
        // Preserve every former systematic-source target after adding the
        // real retained alanine parent; P100 changes qualification, not graph.
        let alias=match name {
            "N-methylalanine"=>"2-(methylamino)propanoic acid",
            "N,N-dimethylalanine"=>"2-(dimethylamino)propanoic acid",
            "N-ethyl-N-methylalanine"=>"2-[ethyl(methyl)amino]propanoic acid",
            "N-(2-chloroethyl)-N-methylalanine"=>"2-[(2-chloroethyl)(methyl)amino]propanoic acid",
            "methyl N,N-dimethylalaninate"=>"methyl 2-(dimethylamino)propanoate",
            "N-methyl-N-phenylalanine"=>"2-(N-methylanilino)propanoic acid",
            other=>other,
        };
        if alias!=name {
            let a=chemsema_nomenclature::analyze_name(&NameInput {name:alias.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)},&Default::default()).unwrap();
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{alias}");
            assert_eq!(a.supplied.designation,Some(chemsema_nomenclature::english::general::NameDesignation::GeneralSystematic));
            assert!(a.input_requirement.is_ok());
        }
        let direct = parse_organic_name(name)
            .unwrap_or_else(|e| panic!("direct {name}: {e:?}"))
            .unwrap_or_else(|| panic!("direct {name}"));
        assert!(
            direct.graph.is_isomorphic_to(&g).unwrap(),
            "actual target {name}"
        );
        for graph in [&g, &permute(&g)] {
            let plan = plan_organic_graph(graph)
                .unwrap()
                .unwrap_or_else(|| panic!("mapped {name}"));
            let mapped = plan.structure.unwrap();
            assert!(
                mapped
                    .substituents()
                    .iter()
                    .any(|s| matches!(s.structure, SubstituentStructure::SubstitutedAmino { .. }))
            );
            assert_eq!(mapped.graph(), graph);
            // P-100: strict mapped rendering retains the edition issue;
            // the public General request below realizes the complete parent.
            if name.ends_with("alanine")||name.ends_with("alaninate") {
                assert!(matches!(mapped.render(),Err(chemsema_nomenclature::NamingFailure::Unsupported {rule_area,..}) if rule_area.contains("P-100")));
            }else{assert_eq!(mapped.render().unwrap().name,name);}
            assert_eq!(
                structure_to_name(
                    graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: if name.ends_with("alanine")||name.ends_with("alaninate") {NameKind::Systematic}else{NameKind::Preferred}
                    }
                )
                .unwrap()
                .name,
                name
            );
            assert_eq!(
                chemsema_nomenclature::structure_v2_to_name(
                    &chemsema_nomenclature::ChemicalGraphV2::from_v1(graph),
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: if name.ends_with("alanine")||name.ends_with("alaninate") {NameKind::Systematic}else{NameKind::Preferred}
                    }
                )
                .unwrap()
                .name,
                name
            );
        }
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(if name.ends_with("alanine")||name.ends_with("alaninate") {NameKind::Systematic}else{NameKind::Preferred}),
        })
        .unwrap();
        assert!(
            parsed.graph.is_isomorphic_to(&g).unwrap(),
            "public target {name}"
        );
    }
}
#[test]
fn substituted_amino_source_status_does_not_depend_on_parent_alias_or_multiplier() {
    use chemsema_nomenclature::{NameAnalysisOptions, analyze_name};
    for (name, target, qualified) in [
        (
            "3-azanylpropanoic acid",
            chain(3, true, false, &[(0, 7)]),
            true,
        ),
        (
            "2-(ethyl(methyl)amino)propanoic acid",
            n_residues(
                chain(3, true, false, &[(1, 7)]),
                &[vec![(2, vec![]), (1, vec![])]],
            ),
            false,
        ),
        (
            "3-(phenylamino)benzoic acid",
            independent_anilino_acid(),
            true,
        ),
        (
            "4,4-bis(methylazanyl)butanoic acid",
            n_residues(
                chain(4, true, false, &[(0, 7), (0, 7)]),
                &[vec![(1, vec![])], vec![(1, vec![])]],
            ),
            true,
        ),
        (
            "4,4-di(methylamino)butanoic acid",
            n_residues(
                chain(4, true, false, &[(0, 7), (0, 7)]),
                &[vec![(1, vec![])], vec![(1, vec![])]],
            ),
            false,
        ),
    ] {
        let a = analyze_name(
            &NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Systematic),
            },
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap(), "{name}");
        assert_eq!(a.input_requirement.is_ok(), qualified, "{name}");
    }
}

#[test]
fn actual_substituted_n_facts_do_not_erase_amide_or_cyclic_connectivity() {
    use chemsema_nomenclature::chemistry::{FunctionalOccurrence, functional_occurrences};
    for g in [
        make(
            &[6, 6, 8, 8, 7, 6, 6],
            vec![
                (0, 1, BondKind::Single),
                (0, 2, BondKind::Single),
                (1, 3, BondKind::Double),
                (1, 4, BondKind::Single),
                (4, 5, BondKind::Single),
                (4, 6, BondKind::Single),
            ],
        ),
        make(
            &[6, 6, 6, 7, 8],
            vec![
                (0, 1, BondKind::Single),
                (1, 2, BondKind::Single),
                (0, 3, BondKind::Single),
                (2, 3, BondKind::Single),
                (1, 4, BondKind::Single),
            ],
        ),
    ] {
        assert!(
            functional_occurrences(&g)
                .unwrap()
                .iter()
                .any(|f| matches!(f, FunctionalOccurrence::SubstitutedAmino { .. }))
        );
        assert!(plan_organic_graph(&g).unwrap().is_none());
    }
}
