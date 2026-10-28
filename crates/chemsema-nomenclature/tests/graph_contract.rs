use chemsema_nomenclature::classifier::classify_graph_v1;
use chemsema_nomenclature::engine::audit_english_graph_routes;
use chemsema_nomenclature::graph::{
    BondKind, DoubleBondRelationV1, GraphAssumptionV1, StereoElementV1, StereoReferenceV1,
};
use chemsema_nomenclature::smiles::{parse_smiles, to_smiles};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameKind, NamingFailure, NamingLanguage, NomenclatureEngine,
    SmilesNamingRequest,
};

#[test]
fn exact_isomorphism_ignores_representation_order_but_preserves_attributes() {
    let first = parse_smiles("CC(C)C").expect("isobutane");
    let second = parse_smiles("C(C)(C)C").expect("equivalent isobutane");
    assert!(first.is_isomorphic_to(&second).expect("isomorphism"));

    let ethane = parse_smiles("CC").expect("ethane");
    let ethene = parse_smiles("C=C").expect("ethene");
    assert!(
        !ethane
            .is_isomorphic_to(&ethene)
            .expect("attribute mismatch")
    );

    let mut different_count = ethane.clone();
    different_count.components[0].count = 2;
    assert!(
        !ethane
            .is_isomorphic_to(&different_count)
            .expect("component count mismatch")
    );
}

#[test]
fn graph_validation_rejects_direction_on_nondative_bonds() {
    let mut graph = parse_smiles("CC").expect("ethane");
    graph.bonds[0].dative_direction = Some("a1->a2".into());
    assert!(graph.validate().is_err());

    graph.bonds[0].kind = BondKind::Dative;
    assert!(graph.validate().is_ok());
    graph.bonds[0].dative_direction = None;
    assert!(graph.validate().is_err());
}

#[test]
fn dative_direction_must_use_the_bond_endpoints() {
    let mut graph = parse_smiles("CN").unwrap();
    graph.bonds[0].kind = BondKind::Dative;
    graph.bonds[0].dative_direction = Some("a1->missing".into());
    assert!(graph.validate().unwrap_err().contains("two endpoints"));
}

#[test]
fn reversing_a_dative_direction_changes_graph_identity() {
    let mut donor_to_acceptor = parse_smiles("CN").unwrap();
    donor_to_acceptor.bonds[0].kind = BondKind::Dative;
    donor_to_acceptor.bonds[0].dative_direction = Some("a1->a2".into());
    let mut acceptor_to_donor = donor_to_acceptor.clone();
    acceptor_to_donor.bonds[0].dative_direction = Some("a2->a1".into());
    assert!(
        !donor_to_acceptor
            .is_isomorphic_to(&acceptor_to_donor)
            .unwrap()
    );
}

#[test]
fn graph_isomorphism_ignores_non_structural_assumptions() {
    let mut left = parse_smiles("CI").expect("iodomethane graph");
    let mut right = left.clone();
    right.assumptions.push(GraphAssumptionV1 {
        code: "different-parser-provenance".into(),
        detail: Some("assumptions are audit metadata, not graph topology".into()),
    });
    left.assumptions.clear();
    assert!(left.is_isomorphic_to(&right).expect("isomorphism"));
}

#[test]
fn smiles_adapter_rejects_unclosed_or_overvalent_inputs() {
    for invalid in ["C1CC", "C((C)", "C-----C", "C#C#C"] {
        assert!(parse_smiles(invalid).is_err(), "accepted {invalid}");
    }
}

#[test]
fn neutral_nitrogen_and_chalcogen_smiles_roundtrip_as_graphs() {
    for input in ["CN", "CS", "CSe", "CTe", "CSSC"] {
        let graph = parse_smiles(input).expect("supported main-group SMILES");
        let serialized = to_smiles(&graph).expect("serialize supported graph");
        let reparsed = parse_smiles(&serialized).expect("reparse supported graph");
        assert!(graph.is_isomorphic_to(&reparsed).expect("isomorphism"));
    }
}

#[test]
fn independent_smiles_parser_accepts_aromatic_and_bracket_semantics() {
    let benzene = parse_smiles("c1ccccc1").expect("aromatic SMILES");
    assert_eq!(benzene.atoms.len(), 6);
    assert_eq!(benzene.bonds.len(), 6);
    assert_eq!(
        benzene
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Aromatic)
            .count(),
        6
    );
    assert!(
        benzene
            .assumptions
            .iter()
            .any(|item| item.code == "smiles-aromatic-bonds-preserved")
    );

    let ammonium = parse_smiles("[NH4+]").expect("bracket atom");
    assert_eq!(ammonium.atoms[0].atomic_number, 7);
    assert_eq!(ammonium.atoms[0].formal_charge, 1);
    assert_eq!(ammonium.atoms[0].implicit_hydrogens, 4);
}

#[test]
fn independent_smiles_parser_preserves_components_isotopes_dative_and_stereo() {
    let salt = parse_smiles("[13CH3-].[Na+]").expect("salt isotope SMILES");
    assert_eq!(salt.components.len(), 2);
    assert!(salt.atoms.iter().any(|atom| atom.isotope == Some(13)));
    assert!(salt.atoms.iter().any(|atom| atom.formal_charge == -1));
    assert!(salt.atoms.iter().any(|atom| atom.formal_charge == 1));

    let complex = parse_smiles("N->[Fe+2]<-N").expect("dative SMILES");
    assert_eq!(
        complex
            .bonds
            .iter()
            .filter(|bond| bond.kind == BondKind::Dative)
            .count(),
        2
    );
    assert!(complex.bonds.iter().all(|bond| {
        bond.kind != BondKind::Dative
            || bond
                .dative_direction
                .as_deref()
                .is_some_and(|value| value.contains("->"))
    }));

    let alkene = parse_smiles("F/C=C/F").expect("E/Z SMILES");
    assert!(alkene.stereo.iter().any(|item| {
        matches!(
            item,
            StereoElementV1::DoubleBond {
                relation: DoubleBondRelationV1::Opposite,
                ..
            }
        )
    }));

    let chiral = parse_smiles("N[C@@H](C)C(=O)O").expect("tetrahedral SMILES");
    assert!(chiral.stereo.iter().any(|item| {
        matches!(
            item,
            StereoElementV1::Tetrahedral { references, .. }
                if references.iter().any(|reference| *reference == StereoReferenceV1::ImplicitHydrogen)
        )
    }));
}

#[test]
fn independent_smiles_parser_accepts_rdkit_hypervalent_main_group_forms() {
    for smiles in [
        "NCC(=O)COP(=O)(O)O",
        "O=P(O)(O)OC1C(O)C(O)C(O)C(O)C1O",
        "NC(CS(=O)O)C(=O)O",
        "CS(=O)(=O)C",
    ] {
        let graph = parse_smiles(smiles).expect("RDKit-style high-valence SMILES should parse");
        assert!(graph.validate().is_ok());
        assert!(graph.assumptions.iter().any(|assumption| {
            assumption.code == "smiles-valence-exceeds-default-no-implicit-hydrogen"
        }));
    }
}

#[test]
fn name_smiles_preserves_supported_retained_aromatic_name_properties() {
    let result = EnglishIupac2013Engine.name_smiles(&SmilesNamingRequest {
        smiles: "c1ccccc1".into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
    });
    // P-12.1/.3: benzene is an already supported retained PIN. A
    // general-use request must not manufacture an Unsupported boundary.
    let result=result.expect("supported aromatic molecular naming");
    assert_eq!(result.name,"benzene");
    assert!(result.iupac_designation().unwrap().satisfies(NameKind::Preferred));

    let retained = EnglishIupac2013Engine
        .name_smiles(&SmilesNamingRequest {
            smiles: "c1ccccc1".into(),
            language: NamingLanguage::English,
            kind: NameKind::Retained,
        })
        .expect("aromatic benzene retained naming");
    assert_eq!(retained.name, "benzene");
    assert!(retained.iupac_designation().unwrap().satisfies(NameKind::Retained));
}

#[test]
fn aromatic_benzene_polyol_smiles_names_from_graph() {
    let graph = parse_smiles("Oc1cc(O)c(O)c(O)c1").expect("aromatic phenol-like SMILES parses");
    assert!(graph.validate().is_ok());
    let result = EnglishIupac2013Engine
        .name_graph(
            &graph,
            &chemsema_nomenclature::NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .expect("benzene polyol naming");
    assert_eq!(result.name, "benzene-1,2,3,5-tetrol");
    assert_eq!(result.kind, NameKind::Preferred);

    let phenol = EnglishIupac2013Engine
        .name_graph(
            &parse_smiles("Oc1ccccc1").expect("phenol SMILES parses"),
            &chemsema_nomenclature::NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Retained,
            },
        )
        .expect("phenol retained naming");
    assert_eq!(phenol.name, "phenol");
    // P-63.1.1.1: the retained identity and PIN status coexist, regardless
    // of which legacy category the winning route used.
    assert_eq!(
        phenol.iupac_designation(),
        Some(chemsema_nomenclature::english::general::NameDesignation::RetainedPreferred)
    );
    assert_eq!(phenol.is_retained_name(), Some(true));
}

#[test]
fn graph_classifier_and_route_audit_are_machine_readable() {
    let graph = parse_smiles("Oc1cc(O)c(O)c(O)c1").expect("aromatic oxygen graph");
    let classification = classify_graph_v1(&graph);
    assert_eq!(classification.family, "aromatic-oxygen-functional");
    assert!(classification.features.contains(&"aromatic".into()));
    assert!(classification.features.contains(&"oxygen".into()));

    let audit = audit_english_graph_routes(&graph, NameKind::Preferred);
    assert_eq!(audit.requested_kind, "preferred");
    assert_eq!(audit.classification.family, "aromatic-oxygen-functional");
    assert!(
        audit
            .attempts
            .iter()
            .any(|attempt| attempt.route.contains("organic-primary")
                && attempt.status == "selected"
                && attempt.selected_name.as_deref() == Some("benzene-1,2,3,5-tetrol")),
        "audit should preserve route-level selection evidence: {audit:?}"
    );
}
