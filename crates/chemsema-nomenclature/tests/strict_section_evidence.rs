//! Evidence-v2 tests. Each test is owned by exactly one Blue Book leaf.

use chemsema_nomenclature::english::{
    name_haloform_retained, name_halogen_compound, parse_halogen_name,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

#[test]
fn evidence_v2_p_61_3_4() {
    // Blue Book 2013 V3 PDF page 504, P-61.3.4: three haloform names are retained for
    // general nomenclature, while their substitutive names remain the PINs.
    let record = rule_record("en.iupac2013.p61.3.4.haloform-retained").unwrap();
    assert_eq!(record.source_section, "P-61.3.4");
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);

    for (smiles, retained, preferred) in [
        ("C(Br)(Br)Br", "bromoform", "tribromomethane"),
        ("C(Cl)(Cl)Cl", "chloroform", "trichloromethane"),
        ("C(I)(I)I", "iodoform", "triiodomethane"),
    ] {
        let graph = parse_smiles(smiles).unwrap();
        assert_eq!(name_haloform_retained(&graph).unwrap().name, retained);
        assert_eq!(name_halogen_compound(&graph).unwrap().name, preferred);

        let parsed = name_to_structure(&NameInput {
            name: retained.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Retained),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, retained);
        assert_eq!(parsed.kind, NameKind::Retained);
        assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

        let renamed = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Retained,
            },
        )
        .unwrap();
        assert_eq!(renamed.name, retained);
    }

    // P-61.3.4 lists no retained "fluoroform"; the preferred substitutive name remains available.
    let fluoroform = parse_smiles("C(F)(F)F").unwrap();
    assert!(name_haloform_retained(&fluoroform).is_err());
    assert_eq!(
        name_halogen_compound(&fluoroform).unwrap().name,
        "trifluoromethane"
    );
    assert!(parse_halogen_name("fluoroform").is_err());

    // Removing the required hydrogen leaves tetrabromomethane, outside the retained-name domain.
    let no_hydrogen = parse_smiles("C(Br)(Br)(Br)Br").unwrap();
    assert!(name_haloform_retained(&no_hydrogen).is_err());

    // Atom traversal and branch order cannot affect either name category.
    let reordered = parse_smiles("BrC(Br)(Br)").unwrap();
    let canonical = parse_smiles("C(Br)(Br)Br").unwrap();
    assert!(canonical.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_haloform_retained(&canonical).unwrap().name,
        name_haloform_retained(&reordered).unwrap().name
    );
}
