use chemsema_nomenclature::{
    NameInput, NameKind, NamingFailure, NamingLanguage, name_to_structure,
};

fn assert_public_name_unsupported(section: &str, name: &str) {
    let error = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .expect_err("gap activation probe must remain unsupported until the whole leaf is implemented");
    match error {
        NamingFailure::Unsupported { .. } => {}
        NamingFailure::InvalidInput { message } => {
            panic!("{section} probe {name:?} was invalid rather than unsupported: {message}")
        }
        other @ (NamingFailure::Unresolved { .. } | NamingFailure::ResourceLimit { .. } | NamingFailure::Internal { .. }) => panic!("{section} probe {name:?} had a distinct failure: {other:?}"),
        NamingFailure::Ambiguous { message } => {
            panic!("{section} probe {name:?} was ambiguous rather than unsupported: {message}")
        }
    }
}

#[test]
fn p61_3_3_hypervalent_iodine_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.3.3", "phenyliodine dihydroxide");
}

#[test]
fn p61_5_2_heteroatom_attached_nitro_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.5.2", "N-nitroaziridine");
}

#[test]
fn p61_5_3_aci_nitro_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.5.3", "aci-nitromethane");
}

#[test]
fn p61_6_heterone_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.6", "phosphane oxide");
}

#[test]
fn p61_10_fulminate_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.10", "methyl fulminate");
}

#[test]
fn p62_2_3_amino_prefix_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.2.3", "2-aminopropanoic acid");
}

#[test]
fn p62_2_5_multiplicative_nomenclature_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.2.5", "methylenedimethanamine");
}
