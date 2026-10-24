use chemsema_nomenclature::english::{
    name_p69_3_graph_v2, p69_3_is_polymeric, p69_3_source_names, parse_p69_3_name_v2,
};

#[test]
fn p69_3_every_printed_name_has_a_valid_inverse_structure() {
    for name in p69_3_source_names() {
        // P-69.3: indefinite association is not a finite graph plus a marker.
        if name.starts_with("poly(") || name.starts_with("poly[") {
            assert!(matches!(
                parse_p69_3_name_v2(name),
                Err(chemsema_nomenclature::NamingFailure::Unsupported { .. })
            ));
            assert!(matches!(
                chemsema_nomenclature::name_to_structure_v2(&chemsema_nomenclature::NameInput {
                    name: name.into(),
                    language: chemsema_nomenclature::NamingLanguage::English,
                    kind: None,
                }),
                Err(chemsema_nomenclature::NamingFailure::Unsupported { .. })
            ));
            continue;
        }
        let parsed = parse_p69_3_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        parsed
            .graph
            .validate()
            .unwrap_or_else(|error| panic!("invalid graph for {name}: {error}"));
        name_p69_3_graph_v2(&parsed.graph)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
    }
}

#[test]
fn p69_3_does_not_collapse_monomer_tetramer_and_polymer() {
    let monomer = parse_p69_3_name_v2("methyllithium").unwrap().graph;
    let tetramer = parse_p69_3_name_v2("tetra-μ₃-methyl-tetralithium")
        .unwrap()
        .graph;
    assert!(matches!(
        parse_p69_3_name_v2("poly(methyllithium)"),
        Err(chemsema_nomenclature::NamingFailure::Unsupported { .. })
    ));
    assert_eq!(monomer.atoms.len(), 2);
    assert_eq!(tetramer.atoms.len(), 8);
    assert_eq!(tetramer.interactions.len(), 4);
    assert!(!p69_3_is_polymeric(&monomer));
    assert!(!p69_3_is_polymeric(&tetramer));
    assert!(!monomer.is_isomorphic_to(&tetramer).unwrap());
    let independent = independent_lithium_methyl();
    assert!(monomer.is_isomorphic_to(&independent).unwrap());
    // The rejected polymer cases remain tested above and at the public V2 API;
    // no missing repeat topology is replaced by a self-generated target.
}

#[test]
fn p69_3_generates_group1_and_group2_stoichiometric_names() {
    // P-69.3, PDF p. 780: organic ligands and hydrido are alphabetized before
    // the metal; association and solvent do not alter this composition name.
    for name in [
        "methylpotassium",
        "ethylcaesium",
        "hydridomethylmagnesium",
        "ethylhydridocalcium",
        "propylfrancium",
        "butylhydridoradium",
        "icosylcaesium",
        "dodecylhydridobarium",
        "hydridoicosylmagnesium",
    ] {
        let parsed = parse_p69_3_name_v2(name)
            .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"));
        let named = name_p69_3_graph_v2(&parsed.graph)
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.rule_id == "en.iupac2013.p-69.3.stoichiometric")
        );
    }
}

// Independent finite atom/bond input: no nomenclature parser creates the target.
fn independent_lithium_methyl() -> chemsema_nomenclature::graph_v2::ChemicalGraphV2 {
    use chemsema_nomenclature::graph::*;
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: [("li", 3, 0), ("c", 6, 3)]
            .into_iter()
            .map(|(id, z, h)| AtomV1 {
                id: id.into(),
                atomic_number: z,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: h,
            })
            .collect(),
        bonds: vec![BondV1 {
            id: "edge".into(),
            atoms: ["li".into(), "c".into()],
            kind: BondKind::Single,
            dative_direction: None,
        }],
        components: vec![ComponentV1 {
            id: "molecule".into(),
            atoms: vec!["li".into(), "c".into()],
            count: 1,
        }],
        stereo: vec![],
        assumptions: vec![],
    };
    chemsema_nomenclature::graph_v2::ChemicalGraphV2::from_v1(&graph)
}

#[test]
fn finite_marker_cannot_supply_polymer_semantics() {
    use chemsema_nomenclature::graph::GraphAssumptionV1;
    use chemsema_nomenclature::{
        NameKind, NamingFailure, NamingLanguage, NamingOptions, structure_v2_to_name,
    };
    let finite = independent_lithium_methyl();
    assert_eq!(
        name_p69_3_graph_v2(&finite).unwrap().name,
        "methanidolithium"
    );
    for detail in [
        None,
        Some("indefinite associated repeat composition: LiMe".into()),
        Some("wrong composition".into()),
    ] {
        let mut marked = finite.clone();
        marked.assumptions.push(GraphAssumptionV1 {
            code: chemsema_nomenclature::english::P69_POLYMER_REPEAT_V1_CODE.into(),
            detail,
        });
        assert!(matches!(
            name_p69_3_graph_v2(&marked),
            Err(NamingFailure::Unsupported { .. })
        ));
        assert!(matches!(
            structure_v2_to_name(
                &marked,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                }
            ),
            Err(NamingFailure::Unsupported { .. })
        ));
    }
}
