use chemsema_nomenclature::{NameInput, NameKind, NamingLanguage, name_to_structure};

// These historical examples previously passed by returning tagged methane.
// This is only an anti-placeholder regression, not evidence that their source
// sections or full chemistry are implemented. Independent target graphs live
// in kernel_semantic_regressions.rs.
fn assert_no_fabricated_public_structure(_section: &str, expected: &str) {
    let Ok(parsed) = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    }) else {
        // Retired examples may be unsupported; a failure is not naming coverage.
        return;
    };
    parsed.graph.validate().unwrap();
    assert!(
        parsed
            .graph
            .assumptions
            .iter()
            .all(|assumption| { !assumption.code.ends_with("-fixture") }),
        "{expected} must not depend on a fixture answer tag"
    );
    assert!(
        parsed.graph.atoms.len() != 1 || {
            let atom = &parsed.graph.atoms[0];
            atom.atomic_number != 6
                || atom.formal_charge != 0
                || atom.implicit_hydrogens != 4
                || atom.isotope.is_some()
        },
        "{expected} must not return an ordinary methane placeholder"
    );
}

#[test]
fn en054_p_73_1_2_1_cationic_suffix_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.1.2.1", "N,N,N-trimethylmethanaminium");
}

#[test]
fn en054_p_73_1_2_2_uronium_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.1.2.2", "N,N′-dimethyl-O-phenyluronium");
}

#[test]
fn en054_p_73_2_1_functional_class_cation_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.2.1", "methylium");
}

#[test]
fn en054_p_73_2_2_2_added_h_cation_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.2.2.2", "3,5-dimethylpyridin-1(4H)-ylium");
}

#[test]
fn en054_p_73_2_2_3_diazonium_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.2.2.3", "methanediazonium");
}

#[test]
fn en054_p_73_2_3_characteristic_group_ylium_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.2.3", "acetylium");
}

#[test]
fn en054_p_73_3_2_retained_ylium_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.3.2", "pyrylium");
}

#[test]
fn en054_p_73_4_skeletal_replacement_cation_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure(
        "P-73.4",
        "1-methyl-1-azabicyclo[2.2.1]heptan-1-ium chloride",
    );
}

#[test]
fn en054_p_73_5_1_parent_cation_assembly_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.5.1", "(1,4-phenylene)bis(phosphanium)");
}

#[test]
fn en054_p_73_5_2_ium_ylium_same_parent_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure(
        "P-73.5.2",
        "1-methyl-5H-cyclohepta[b]pyridin-1-ium-5-ylium",
    );
}

#[test]
fn en054_p_73_5_3_cationic_group_on_parent_cation_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure(
        "P-73.5.3",
        "N,N,N,1-tetramethylquinolin-1-ium-3-aminium",
    );
}

#[test]
fn en054_p_73_6_cationic_prefix_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.6", "pyridin-1-ium-1-yl");
}

#[test]
fn en054_p_73_8_1_ylium_over_ium_lambda_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.8.1", "azanylium");
}

#[test]
fn en054_p_73_8_2_ium_over_ylium_lambda_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-73.8.2", "phosphanium");
}

#[test]
fn en054_p_74_2_1_1_ylide_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.1.1", "methylideneazaniumylide");
}

#[test]
fn en054_p_74_2_1_2_amine_oxide_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.1.2", "trimethylazaniumyl oxide");
}

#[test]
fn en054_p_74_2_1_3_amine_imide_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.1.3", "trimethylazaniumyl imide");
}

#[test]
fn en054_p_74_2_1_4_phosphine_oxide_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.1.4", "oxidotriphenylphosphanium");
}

#[test]
fn en054_p_74_2_1_5_phosphine_imide_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.1.5", "iminotriphenylphosphanium");
}

#[test]
fn en054_p_74_2_2_1_allyl_dipole_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.2.1", "prop-2-en-1-ide-1-ylium");
}

#[test]
fn en054_p_74_2_2_2_propargyl_dipole_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.2.2", "prop-2-yn-1-ide-1-ylium");
}

#[test]
fn en054_p_74_2_2_3_carbene_dipole_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-74.2.2.3", "(N-methylethanimidoyl)azanylidene");
}

#[test]
fn en054_p_74_2_3_dipolar_substituent_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure(
        "P-74.2.3",
        "2-{4-[oxidodi(phenyl)phosphaniumyl]phenyl}propane-1,3-diyl",
    );
}

#[test]
fn en054_p_80_isotopic_family_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-80", "(14C)methane");
}

#[test]
fn en054_p_81_1_singly_isotopic_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-81.1", "(2H1)methane");
}

#[test]
fn en054_p_81_2_multiply_isotopic_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-81.2", "(2H2)dichloromethane");
}

#[test]
fn en054_p_81_3_mixed_isotopic_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-81.3", "methan(2H,18O)ol");
}

#[test]
fn en054_p_81_4_isotopic_stereoisomer_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-81.4", "(1R)-(1-2H1)ethan-1-ol");
}

#[test]
fn en054_p_81_5_isotope_numbering_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-81.5", "(2-14C)butane");
}

#[test]
fn en054_p_82_0_isotopic_construction_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-82.0", "(2-2H1)ethan-1-ol");
}

#[test]
fn en054_p_82_1_isotopically_substituted_retired_example_has_no_placeholder_graph() {
    assert_no_fabricated_public_structure("P-82.1", "(2-13C)ethan-1-ol");
}
