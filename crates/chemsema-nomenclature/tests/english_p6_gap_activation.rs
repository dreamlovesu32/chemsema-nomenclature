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
        NamingFailure::Ambiguous { message } => {
            panic!("{section} probe {name:?} was ambiguous rather than unsupported: {message}")
        }
    }
}

#[test]
fn p61_0_intro_scope_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.0", "iodooxybenzene");
}

#[test]
fn p61_1_general_methodology_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.1", "1-bromo-2-nitrocyclohexane");
}

#[test]
fn p61_2_1_acyclic_hydrocarbon_parent_selection_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.2.1", "1-azido-2-methylpropane");
}

#[test]
fn p61_2_2_cyclic_hydrocarbon_parent_selection_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.2.2", "bromocyclohexane");
}

#[test]
fn p61_2_3_ring_chain_parent_selection_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.2.3", "1-bromo-4-ethylbenzene");
}

#[test]
fn p61_2_4_heterocycle_parent_selection_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-61.2.4", "2-chloropyridine");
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
fn p62_0_intro_scope_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.0", "N,N-diphenylaniline");
}

#[test]
fn p62_1_general_methodology_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.1", "N-cyclohexylbutan-1-amine");
}

#[test]
fn p62_2_3_amino_prefix_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.2.3", "2-aminopropanoic acid");
}

#[test]
fn p62_2_5_multiplicative_nomenclature_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.2.5", "methylenedimethanamine");
}

#[test]
fn p62_2_6_amine_unsaturation_modification_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.2.6", "prop-2-en-1-amine");
}

#[test]
fn p62_3_1_imine_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.3.1", "naphthalene-1,4-diimine");
}

#[test]
fn p62_4_n_heteroatom_substitution_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.4", "N-chloromethanamine");
}

#[test]
fn p62_5_amine_oxide_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.5", "trimethylamine oxide");
}

#[test]
fn p62_6_1_amine_ion_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.6.1", "methanaminium");
}

#[test]
fn p62_6_2_indefinite_salt_adduct_gap_is_publicly_rejected() {
    assert_public_name_unsupported("P-62.6.2", "methanamine hydrochloride");
}
