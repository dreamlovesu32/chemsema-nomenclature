use chemsema_nomenclature::english::{name_halogen_compound, parse_halogen_name};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::{parse_smiles, to_smiles};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameKind, NamingLanguage, NomenclatureEngine, SmilesNamingRequest,
};

#[test]
fn p61_3_1_preferred_substitutive_slice_is_bidirectional() {
    for (smiles, name) in [
        ("CI", "iodomethane"),
        ("BrCCBr", "1,2-dibromoethane"),
        ("CCCCC(Cl)C", "2-chlorohexane"),
        ("BrCCCl", "1-bromo-2-chloroethane"),
        ("CC(C)(Cl)C", "2-chloro-2-methylpropane"),
    ] {
        let source = parse_smiles(smiles).unwrap();
        let named = name_halogen_compound(&source).unwrap();
        assert_eq!(named.name, name);
        validate_decision_trace(&named.decisions).unwrap();

        let parsed = parse_halogen_name(name).unwrap();
        assert!(source.is_isomorphic_to(&parsed.graph).unwrap());
        assert_eq!(parsed.canonical_name, name);

        let serialized = to_smiles(&parsed.graph).unwrap();
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles(&serialized).unwrap())
                .unwrap()
        );
    }
}

#[test]
fn public_engine_dispatches_standard_valence_halogen_smiles() {
    let result = EnglishIupac2013Engine
        .name_smiles(&SmilesNamingRequest {
            smiles: "BrCCBr".into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        })
        .unwrap();
    assert_eq!(result.name, "1,2-dibromoethane");
}

#[test]
fn noncanonical_numbering_is_rejected() {
    assert!(parse_halogen_name("5-chlorohexane").is_err());
    assert!(parse_halogen_name("2-chloroethane").is_err());
}

#[test]
fn branched_haloalkane_name_is_representation_invariant() {
    let first = parse_smiles("CC(C)(Cl)C").unwrap();
    let second = parse_smiles("ClC(C)(C)C").unwrap();
    assert!(first.is_isomorphic_to(&second).unwrap());
    assert_eq!(
        name_halogen_compound(&first).unwrap().name,
        name_halogen_compound(&second).unwrap().name
    );
}

#[test]
fn retained_haloforms_are_requested_and_parsed_as_a_distinct_name_kind() {
    for (smiles, retained) in [
        ("C(Br)(Br)Br", "bromoform"),
        ("C(Cl)(Cl)Cl", "chloroform"),
        ("C(I)(I)I", "iodoform"),
    ] {
        let result = EnglishIupac2013Engine
            .name_smiles(&SmilesNamingRequest {
                smiles: smiles.into(),
                language: NamingLanguage::English,
                kind: NameKind::Retained,
            })
            .unwrap();
        assert_eq!(result.name, retained);
        assert_eq!(result.kind, NameKind::Retained);
        let parsed = parse_halogen_name(retained).unwrap();
        assert_eq!(parsed.kind, NameKind::Retained);
        assert!(
            parsed
                .graph
                .is_isomorphic_to(&parse_smiles(smiles).unwrap())
                .unwrap()
        );
    }
}
