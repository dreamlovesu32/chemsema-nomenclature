use chemsema_nomenclature::graph::BondKind;
use chemsema_nomenclature::smiles::{parse_smiles, to_smiles};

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
