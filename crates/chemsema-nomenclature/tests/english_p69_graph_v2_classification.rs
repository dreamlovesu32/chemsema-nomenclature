use chemsema_nomenclature::english::specialized::{
    P69OrganometallicGraphRoute, P6922CoordinationTerm, classify_p69_organometallic_graph_v2,
    p69_2_2_anionic_ligand_name, p69_2_2_coordination_number, p69_2_2_coordination_term_rules,
    p69_2_2_exceptional_neutral_ligand_name, p69_2_2_p29_substituent_ligand_name,
    render_p69_2_2_linear_formula,
};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, RadicalState,
};
use chemsema_nomenclature::graph_v2::{
    CHEMICAL_GRAPH_V2_SCHEMA, ChemicalGraphV2, InteractionCenterV2, InteractionKindV2,
    InteractionRoleV2, MultiCenterInteractionV2,
};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn atom(id: &str, atomic_number: u8, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn graph_v2(
    atoms: Vec<AtomV1>,
    bonds: Vec<BondV1>,
    interactions: Vec<MultiCenterInteractionV2>,
) -> ChemicalGraphV2 {
    ChemicalGraphV2 {
        schema: CHEMICAL_GRAPH_V2_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds,
        stereo: vec![],
        assumptions: vec![],
        interactions,
    }
}

fn bond(id: &str, left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: id.into(),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
    }
}

#[test]
fn p69_2_3_detects_metal_carbon_single_bond_and_p69_3_group_1_2_case() {
    let graph = graph_v2(
        vec![atom("li", 3, 0), atom("c1", 6, 3)],
        vec![bond("b1", "li", "c1", BondKind::Single)],
        vec![],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::Group1Group2Organometallic
    );
    assert_eq!(class.source_sections, vec!["P-69.2.3", "P-69.3"]);
    assert_eq!(class.evidence_atom_ids, vec!["c1", "li"]);
}

#[test]
fn p69_0_and_p69_1_detect_main_group_organometallic_carbon_bond_evidence() {
    let graph = graph_v2(
        vec![atom("al", 13, 0), atom("c1", 6, 3)],
        vec![bond("b1", "al", "c1", BondKind::Single)],
        vec![],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::MainGroupOrganometallic
    );
    assert_eq!(class.source_sections, vec!["P-69.0", "P-69.1", "P-69.2.3"]);
}

#[test]
fn p69_2_2_coordination_definitions_are_exposed_for_graph_classifiers_and_renderers() {
    let rules = p69_2_2_coordination_term_rules();
    let terms = rules.iter().map(|rule| rule.term).collect::<Vec<_>>();
    assert_eq!(rules.len(), 15);
    assert!(terms.contains(&P6922CoordinationTerm::CoordinationEntity));
    assert!(terms.contains(&P6922CoordinationTerm::CentralAtom));
    assert!(terms.contains(&P6922CoordinationTerm::Ligand));
    assert!(terms.contains(&P6922CoordinationTerm::CoordinationNumber));
    assert!(terms.contains(&P6922CoordinationTerm::MultidentateLigand));
    assert!(terms.contains(&P6922CoordinationTerm::ChelateLigand));
    assert!(terms.contains(&P6922CoordinationTerm::BridgingGroup));
    assert!(terms.contains(&P6922CoordinationTerm::PolynuclearEntity));
    assert!(terms.contains(&P6922CoordinationTerm::LinearFormulaOrdering));
    assert!(terms.contains(&P6922CoordinationTerm::CoordinationFormulaBrackets));
    assert!(terms.contains(&P6922CoordinationTerm::CoordinationNameOrdering));
    assert!(terms.contains(&P6922CoordinationTerm::AnionicLigandOEnding));
    assert!(terms.contains(&P6922CoordinationTerm::SubstituentGroupLigandName));
    assert!(terms.contains(&P6922CoordinationTerm::NeutralOrCationicLigandName));
    assert!(terms.contains(&P6922CoordinationTerm::ExceptionalNeutralLigandName));
    assert!(rules.iter().all(|rule| rule.source_section == "P-69.2.2"));
}

#[test]
fn p69_2_2_exceptional_neutral_ligand_names_are_closed() {
    assert_eq!(p69_2_2_exceptional_neutral_ligand_name("H2O"), Some("aqua"));
    assert_eq!(
        p69_2_2_exceptional_neutral_ligand_name("NH3"),
        Some("ammine")
    );
    assert_eq!(
        p69_2_2_exceptional_neutral_ligand_name("CO"),
        Some("carbonyl")
    );
    assert_eq!(
        p69_2_2_exceptional_neutral_ligand_name("NO"),
        Some("nitrosyl")
    );
    assert_eq!(p69_2_2_exceptional_neutral_ligand_name("CH3NH2"), None);
}

#[test]
fn p69_2_4_detects_multicenter_carbon_coordination_in_v2() {
    let graph = graph_v2(
        vec![atom("c1", 6, 1), atom("c2", 6, 1), atom("fe", 26, 0)],
        vec![bond("b1", "c1", "c2", BondKind::Double)],
        vec![MultiCenterInteractionV2 {
            id: "i1".into(),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: vec!["c1".into(), "c2".into()],
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["fe".into()],
                },
            ],
        }],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::MulticenterCarbonBonding
    );
    assert_eq!(class.source_sections, vec!["P-69.2.4"]);
}

#[test]
fn p69_2_5_detects_bridging_multicenter_carbon_coordination() {
    let graph = graph_v2(
        vec![
            atom("c1", 6, 1),
            atom("c2", 6, 1),
            atom("fe1", 26, 0),
            atom("fe2", 26, 0),
        ],
        vec![bond("b1", "c1", "c2", BondKind::Double)],
        vec![MultiCenterInteractionV2 {
            id: "i1".into(),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: vec!["c1".into(), "c2".into()],
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["fe1".into()],
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["fe2".into()],
                },
            ],
        }],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::BridgingMulticenterCarbonBonding
    );
    assert_eq!(class.source_sections, vec!["P-69.2.5"]);
}

#[test]
fn p69_2_6_and_p69_2_7_detect_eta_five_ocene_style_coordination() {
    let atoms = vec![
        atom("c1", 6, 1),
        atom("c2", 6, 1),
        atom("c3", 6, 1),
        atom("c4", 6, 1),
        atom("c5", 6, 1),
        atom("fe", 26, 0),
    ];
    let bonds = vec![
        bond("b1", "c1", "c2", BondKind::Aromatic),
        bond("b2", "c2", "c3", BondKind::Aromatic),
        bond("b3", "c3", "c4", BondKind::Aromatic),
        bond("b4", "c4", "c5", BondKind::Aromatic),
        bond("b5", "c5", "c1", BondKind::Aromatic),
    ];
    let graph = graph_v2(
        atoms,
        bonds,
        vec![MultiCenterInteractionV2 {
            id: "i1".into(),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: vec![
                        "c1".into(),
                        "c2".into(),
                        "c3".into(),
                        "c4".into(),
                        "c5".into(),
                    ],
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["fe".into()],
                },
            ],
        }],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::UnsaturatedLigandOrOcene
    );
    assert_eq!(class.source_sections, vec!["P-69.2.6", "P-69.2.7"]);
}

#[test]
fn p69_4_detects_metal_carbon_bond_inside_a_cycle() {
    let graph = graph_v2(
        vec![
            atom("fe", 26, 0),
            atom("c1", 6, 2),
            atom("c2", 6, 2),
            atom("c3", 6, 2),
        ],
        vec![
            bond("b1", "fe", "c1", BondKind::Single),
            bond("b2", "c1", "c2", BondKind::Single),
            bond("b3", "c2", "c3", BondKind::Single),
            bond("b4", "c3", "fe", BondKind::Single),
        ],
        vec![],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(class.route, P69OrganometallicGraphRoute::Metallacycle);
    assert_eq!(class.source_sections, vec!["P-69.2.3", "P-69.4"]);
}

#[test]
fn p69_5_detects_multiple_metals_after_pairwise_metal_carbon_evidence() {
    let graph = graph_v2(
        vec![atom("li", 3, 0), atom("c1", 6, 2), atom("na", 11, 0)],
        vec![
            bond("b1", "li", "c1", BondKind::Single),
            bond("b2", "c1", "na", BondKind::Single),
        ],
        vec![],
    );

    let class = classify_p69_organometallic_graph_v2(&graph)
        .unwrap()
        .unwrap();
    assert_eq!(
        class.route,
        P69OrganometallicGraphRoute::MultiMetalSeniority
    );
    assert_eq!(
        class.source_sections,
        vec!["P-69.2.3", "P-69.5.1", "P-69.5.2", "P-69.5.3"]
    );
}

#[test]
fn p69_graph_classifier_does_not_promote_nonmetal_organic_graphs() {
    let ethane: ChemicalGraphV1 = parse_smiles("CC").unwrap();
    let graph = ChemicalGraphV2::from_v1(&ethane);

    assert!(
        classify_p69_organometallic_graph_v2(&graph)
            .unwrap()
            .is_none()
    );
}

#[test]
fn p69_2_2_executes_the_printed_anion_to_ligand_endings() {
    for (anion, ligand) in [
        ("methanide", "methanido"),
        ("benzenide", "benzenido"),
        ("dimethylarsanide", "dimethylarsanido"),
        ("acetate", "acetato"),
        ("chlorite", "chlorito"),
    ] {
        assert_eq!(p69_2_2_anionic_ligand_name(anion).unwrap(), ligand);
    }
    assert!(p69_2_2_anionic_ligand_name("methyl").is_err());
}

#[test]
fn p69_2_2_reuses_only_real_p29_substituent_names_as_ligands() {
    for name in ["methyl", "phenyl", "trimethylsilyl"] {
        assert_eq!(p69_2_2_p29_substituent_ligand_name(name).unwrap(), name);
    }
    assert!(p69_2_2_p29_substituent_ligand_name("inventedyl").is_err());
}

#[test]
fn p69_2_2_coordination_number_counts_pairwise_and_multihapto_atoms_once() {
    let graph = graph_v2(
        vec![
            atom("fe", 26, 0),
            atom("n", 7, 3),
            atom("c1", 6, 1),
            atom("c2", 6, 1),
            atom("c3", 6, 1),
        ],
        vec![
            bond("b1", "fe", "n", BondKind::Single),
            bond("b2", "c1", "c2", BondKind::Aromatic),
            bond("b3", "c2", "c3", BondKind::Aromatic),
        ],
        vec![MultiCenterInteractionV2 {
            id: "eta3".into(),
            kind: InteractionKindV2::Coordination,
            centers: vec![
                InteractionCenterV2 {
                    role: InteractionRoleV2::Donor,
                    atoms: vec!["c1".into(), "c2".into(), "c3".into()],
                },
                InteractionCenterV2 {
                    role: InteractionRoleV2::Acceptor,
                    atoms: vec!["fe".into()],
                },
            ],
        }],
    );

    assert_eq!(p69_2_2_coordination_number(&graph, "fe").unwrap(), 4);
    assert!(p69_2_2_coordination_number(&graph, "missing").is_err());
}

#[test]
fn p69_2_2_trimethylsilyl_ligand_is_backed_by_the_public_p29_graph_path() {
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "trimethylsilyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .expect("P-69.2.2 imports a real P-29 trimethylsilyl prefix");
    let silicon = parsed
        .graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 14)
        .expect("trimethylsilyl has a silicon free-valence center");
    assert_eq!(
        parsed.graph.free_valence_topology().unwrap().sites[0].atom,
        silicon.id
    );

    let named = EnglishIupac2013Engine
        .name_graph(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .expect("P-29 trimethylsilyl graph names through the public engine");
    assert_eq!(named.name, "trimethylsilyl");
}

#[test]
fn p69_2_2_linear_formula_places_central_atom_then_sorted_ligands() {
    assert_eq!(
        render_p69_2_2_linear_formula("Pt", &["(PEt3)2", "C(O)CH3", "CH3"], false).unwrap(),
        "[Pt(PEt3)2C(O)CH3CH3]"
    );
    assert_eq!(
        render_p69_2_2_linear_formula("Pt", &["CH3", "Cl2"], true).unwrap(),
        "PtCH3Cl2"
    );
    assert!(render_p69_2_2_linear_formula("", &["Cl"], false).is_err());
}
