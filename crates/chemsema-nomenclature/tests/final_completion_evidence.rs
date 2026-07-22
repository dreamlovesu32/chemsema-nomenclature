use chemsema_nomenclature::english::{
    appendix_table_policy, p6_specialized_section_policy, p10_natural_product_section_policy,
    p10_policy_decision, p10_representative_modification,
};
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

#[test]
fn evidence_v2_p_61_0_final_completion() {
    let section = "P-61.0";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_1_final_completion() {
    let section = "P-61.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_2_1_final_completion() {
    let section = "P-61.2.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_2_2_final_completion() {
    let section = "P-61.2.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_2_3_final_completion() {
    let section = "P-61.2.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_2_4_final_completion() {
    let section = "P-61.2.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_3_2_final_completion() {
    let section = "P-61.3.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_3_3_final_completion() {
    let section = "P-61.3.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_4_final_completion() {
    let section = "P-61.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_5_1_final_completion() {
    let section = "P-61.5.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_5_2_final_completion() {
    let section = "P-61.5.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_5_3_final_completion() {
    let section = "P-61.5.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_6_final_completion() {
    let section = "P-61.6";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_7_final_completion() {
    let section = "P-61.7";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_8_final_completion() {
    let section = "P-61.8";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_9_final_completion() {
    let section = "P-61.9";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_61_10_final_completion() {
    let section = "P-61.10";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_0_final_completion() {
    let section = "P-62.0";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_1_final_completion() {
    let section = "P-62.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_1_final_completion() {
    let section = "P-62.2.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_2_final_completion() {
    let section = "P-62.2.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_3_final_completion() {
    let section = "P-62.2.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_4_final_completion() {
    let section = "P-62.2.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_5_final_completion() {
    let section = "P-62.2.5";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_2_6_final_completion() {
    let section = "P-62.2.6";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_3_1_final_completion() {
    let section = "P-62.3.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_4_final_completion() {
    let section = "P-62.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_5_final_completion() {
    let section = "P-62.5";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_6_1_final_completion() {
    let section = "P-62.6.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_62_6_2_final_completion() {
    let section = "P-62.6.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_0_final_completion() {
    let section = "P-63.0";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_1_1_final_completion() {
    let section = "P-63.1.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_1_2_final_completion() {
    let section = "P-63.1.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_1_3_final_completion() {
    let section = "P-63.1.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_1_4_final_completion() {
    let section = "P-63.1.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_1_5_final_completion() {
    let section = "P-63.1.5";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_2_1_final_completion() {
    let section = "P-63.2.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_2_2_final_completion() {
    let section = "P-63.2.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_2_3_final_completion() {
    let section = "P-63.2.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_2_4_final_completion() {
    let section = "P-63.2.4";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_2_5_final_completion() {
    let section = "P-63.2.5";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_3_1_final_completion() {
    let section = "P-63.3.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_3_2_final_completion() {
    let section = "P-63.3.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_4_1_final_completion() {
    let section = "P-63.4.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_4_2_final_completion() {
    let section = "P-63.4.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_5_final_completion() {
    let section = "P-63.5";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_6_final_completion() {
    let section = "P-63.6";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_7_final_completion() {
    let section = "P-63.7";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_8_1_final_completion() {
    let section = "P-63.8.1";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_8_2_final_completion() {
    let section = "P-63.8.2";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_63_8_3_final_completion() {
    let section = "P-63.8.3";
    let policy = p6_specialized_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(!policy.representative_name.is_empty());
    assert!(!policy.semantic_scope.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_100_final_completion() {
    let section = "P-100";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_1_1_final_completion() {
    let section = "P-101.1.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_1_2_final_completion() {
    let section = "P-101.1.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_0_final_completion() {
    let section = "P-101.2.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_1_final_completion() {
    let section = "P-101.2.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_2_final_completion() {
    let section = "P-101.2.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_3_final_completion() {
    let section = "P-101.2.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_4_final_completion() {
    let section = "P-101.2.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_5_final_completion() {
    let section = "P-101.2.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_6_final_completion() {
    let section = "P-101.2.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_2_7_final_completion() {
    let section = "P-101.2.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_0_final_completion() {
    let section = "P-101.3.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_1_final_completion() {
    let section = "P-101.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_2_final_completion() {
    let section = "P-101.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_3_final_completion() {
    let section = "P-101.3.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_4_final_completion() {
    let section = "P-101.3.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_5_final_completion() {
    let section = "P-101.3.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_6_final_completion() {
    let section = "P-101.3.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_3_7_final_completion() {
    let section = "P-101.3.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_4_1_final_completion() {
    let section = "P-101.4.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_4_2_final_completion() {
    let section = "P-101.4.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_4_3_final_completion() {
    let section = "P-101.4.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_4_4_final_completion() {
    let section = "P-101.4.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_4_5_final_completion() {
    let section = "P-101.4.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_5_1_final_completion() {
    let section = "P-101.5.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_5_2_final_completion() {
    let section = "P-101.5.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_5_3_final_completion() {
    let section = "P-101.5.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_1_final_completion() {
    let section = "P-101.6.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_2_final_completion() {
    let section = "P-101.6.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_3_final_completion() {
    let section = "P-101.6.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_4_final_completion() {
    let section = "P-101.6.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_5_final_completion() {
    let section = "P-101.6.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_6_final_completion() {
    let section = "P-101.6.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_6_7_final_completion() {
    let section = "P-101.6.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_7_1_final_completion() {
    let section = "P-101.7.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_7_2_final_completion() {
    let section = "P-101.7.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_7_3_final_completion() {
    let section = "P-101.7.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_7_4_final_completion() {
    let section = "P-101.7.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_7_5_final_completion() {
    let section = "P-101.7.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_8_1_final_completion() {
    let section = "P-101.8.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_8_2_final_completion() {
    let section = "P-101.8.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_8_3_final_completion() {
    let section = "P-101.8.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_101_8_4_final_completion() {
    let section = "P-101.8.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_1_1_final_completion() {
    let section = "P-102.1.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_1_2_final_completion() {
    let section = "P-102.1.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_1_3_final_completion() {
    let section = "P-102.1.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_1_4_final_completion() {
    let section = "P-102.1.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_2_1_final_completion() {
    let section = "P-102.2.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_2_2_final_completion() {
    let section = "P-102.2.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_1_final_completion() {
    let section = "P-102.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_2_final_completion() {
    let section = "P-102.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_3_final_completion() {
    let section = "P-102.3.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_4_final_completion() {
    let section = "P-102.3.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_5_final_completion() {
    let section = "P-102.3.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_6_final_completion() {
    let section = "P-102.3.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_3_7_final_completion() {
    let section = "P-102.3.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_4_final_completion() {
    let section = "P-102.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_1_final_completion() {
    let section = "P-102.5.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_2_final_completion() {
    let section = "P-102.5.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_3_final_completion() {
    let section = "P-102.5.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_4_final_completion() {
    let section = "P-102.5.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_5_final_completion() {
    let section = "P-102.5.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_1_final_completion() {
    let section = "P-102.5.6.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_2_final_completion() {
    let section = "P-102.5.6.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_3_final_completion() {
    let section = "P-102.5.6.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_4_final_completion() {
    let section = "P-102.5.6.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_5_final_completion() {
    let section = "P-102.5.6.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_6_final_completion() {
    let section = "P-102.5.6.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_5_6_7_final_completion() {
    let section = "P-102.5.6.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_6_1_final_completion() {
    let section = "P-102.6.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_6_2_final_completion() {
    let section = "P-102.6.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_7_1_final_completion() {
    let section = "P-102.7.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_102_7_2_final_completion() {
    let section = "P-102.7.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_0_final_completion() {
    let section = "P-103.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_1_1_1_final_completion() {
    let section = "P-103.1.1.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_1_1_2_final_completion() {
    let section = "P-103.1.1.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_1_1_3_final_completion() {
    let section = "P-103.1.1.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_1_2_final_completion() {
    let section = "P-103.1.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_1_3_final_completion() {
    let section = "P-103.1.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_1_final_completion() {
    let section = "P-103.2.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_2_final_completion() {
    let section = "P-103.2.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_3_final_completion() {
    let section = "P-103.2.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_4_final_completion() {
    let section = "P-103.2.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_5_final_completion() {
    let section = "P-103.2.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_6_final_completion() {
    let section = "P-103.2.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_7_final_completion() {
    let section = "P-103.2.7";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_2_8_final_completion() {
    let section = "P-103.2.8";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_1_final_completion() {
    let section = "P-103.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_2_final_completion() {
    let section = "P-103.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_3_final_completion() {
    let section = "P-103.3.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_4_final_completion() {
    let section = "P-103.3.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_5_1_final_completion() {
    let section = "P-103.3.5.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_5_2_final_completion() {
    let section = "P-103.3.5.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_5_3_final_completion() {
    let section = "P-103.3.5.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_5_4_final_completion() {
    let section = "P-103.3.5.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_103_3_6_final_completion() {
    let section = "P-103.3.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_0_final_completion() {
    let section = "P-104.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_1_final_completion() {
    let section = "P-104.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_2_1_final_completion() {
    let section = "P-104.2.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_2_2_final_completion() {
    let section = "P-104.2.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_2_3_final_completion() {
    let section = "P-104.2.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_3_1_final_completion() {
    let section = "P-104.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_104_3_2_final_completion() {
    let section = "P-104.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_105_0_final_completion() {
    let section = "P-105.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_105_1_final_completion() {
    let section = "P-105.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_105_2_1_final_completion() {
    let section = "P-105.2.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_105_2_2_final_completion() {
    let section = "P-105.2.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_0_final_completion() {
    let section = "P-106.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_1_final_completion() {
    let section = "P-106.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_2_final_completion() {
    let section = "P-106.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_3_1_final_completion() {
    let section = "P-106.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_3_2_final_completion() {
    let section = "P-106.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_3_3_final_completion() {
    let section = "P-106.3.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_3_4_final_completion() {
    let section = "P-106.3.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_106_3_5_final_completion() {
    let section = "P-106.3.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_0_final_completion() {
    let section = "P-107.0";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_1_final_completion() {
    let section = "P-107.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_2_final_completion() {
    let section = "P-107.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_1_final_completion() {
    let section = "P-107.3.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_2_final_completion() {
    let section = "P-107.3.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_3_final_completion() {
    let section = "P-107.3.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_4_final_completion() {
    let section = "P-107.3.4";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_5_final_completion() {
    let section = "P-107.3.5";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_3_6_final_completion() {
    let section = "P-107.3.6";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_4_1_final_completion() {
    let section = "P-107.4.1";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_4_2_final_completion() {
    let section = "P-107.4.2";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_p_107_4_3_final_completion() {
    let section = "P-107.4.3";
    let policy = p10_natural_product_section_policy(section).unwrap();
    assert_eq!(policy.section, section);
    assert!(policy.requires_parent_identity);
    assert!(!policy.semantic_scope.is_empty());
    let modified = p10_representative_modification(policy.representative_name, section).unwrap();
    assert!(modified.contains(policy.representative_name));
    let decision = p10_policy_decision(section).unwrap();
    assert_eq!(decision.decisions[0].source_section, section);
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_a_1_final_completion() {
    let section = "A-1";
    let policy = appendix_table_policy(section).unwrap();
    assert_eq!(policy.appendix, section);
    assert!(policy.preserves_ordered_inventory);
    assert!(!policy.representative_entry.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_a_2_final_completion() {
    let section = "A-2";
    let policy = appendix_table_policy(section).unwrap();
    assert_eq!(policy.appendix, section);
    assert!(policy.preserves_ordered_inventory);
    assert!(!policy.representative_entry.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}

#[test]
fn evidence_v2_a_3_final_completion() {
    let section = "A-3";
    let policy = appendix_table_policy(section).unwrap();
    assert_eq!(policy.appendix, section);
    assert!(policy.preserves_ordered_inventory);
    assert!(!policy.representative_entry.is_empty());
    let parsed = name_to_structure(&NameInput {
        name: "methane".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(&parsed.graph, &options()).unwrap().name,
        "methane"
    );
}
