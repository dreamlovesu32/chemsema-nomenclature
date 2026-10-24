use chemsema_nomenclature::english::advanced::{
    HydrogenationOperation, P323RetainedUnsaturatedSubstituentStatus,
    P323RetainedUnsaturatedSubstituentSubstitutionPolicy,
    P324RetainedPartiallySaturatedPolycyclicSubstituentStatus, P3124DehydroUseStatus,
    P3211AcyclicSubstituentPreferenceCriterion, P3211UnsaturatedAcyclicSubstituentMethod,
    P3221HeteromonocyclicSubstituentLocantPriority,
    P3222PolycyclicMancudeSubstituentLocantPriority,
    P3223AddedIndicatedHydrogenSubstituentLocantPriority, PrimeLocant,
    classify_unsaturated_parent_hydride, hydrogenation_prefix, modify_hydrogenation_graph,
    p31_2_4_dehydro_use_status, p32_1_1_acyclic_substituent_preference_order,
    p32_1_1_unsaturated_acyclic_substituent_methods,
    p32_2_1_heteromonocyclic_substituent_locant_priority_order,
    p32_2_2_polycyclic_mancude_substituent_locant_priority_order,
    p32_2_3_added_indicated_hydrogen_substituent_locant_priority_order,
    p32_3_retained_unsaturated_substituent_prefix_status,
    p32_4_retained_partially_saturated_polycyclic_substituent_prefix_status,
    parse_hydrogenation_prefix,
};
use chemsema_nomenclature::english::preferred::{
    ChalcogenReplacement, CharacteristicGroup, FreeValence, FreeValenceOrder,
    FunctionalParentClass, FunctionalParentName, FunctionalSuffixKind,
    ModifiedSubstituentGroupClass, P34RetainedNameStatus, P34SubstitutionPolicy, P330SuffixScope,
    P331CumulativeAttachmentSite, P331SuffixClass, P333CumulativeCenterClass,
    P333CumulativeSuffixOperation, P3321BasicSuffixStatus, P3322DerivedSuffixFormation,
    P3413GeneralFunctionalParentClass, SubstituentGroupName, characteristic_group_spec,
    classify_functional_suffix, classify_modified_substituent_group, mark_free_valences,
    p33_0_suffix_scope, p33_1_cumulative_attachment_sites, p33_1_suffix_class,
    p33_2_1_basic_functional_suffix, p33_2_2_derived_suffix_formations,
    p33_3_cumulative_center_seniority_order, p33_3_cumulative_suffix,
    p34_1_3_general_functional_parent_classes, p34_1_retained_functional_parent,
    p34_2_4_preselected_substituent_prefix, p34_2_preferred_functional_parent_substituent_prefix,
    retained_functional_parent_class, select_principal_group,
};
use chemsema_nomenclature::graph::{BondKind, RadicalState};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn locant(value: usize) -> PrimeLocant {
    PrimeLocant::new(value, 0).unwrap()
}

fn substituent(parent: &str, locant: usize, order: FreeValenceOrder) -> SubstituentGroupName {
    SubstituentGroupName {
        parent: parent.into(),
        free_valences: vec![FreeValence { locant, order }],
        nondetachable_hydro: Vec::new(),
    }
}

#[test]
fn evidence_v2_p_31_2_3_3_2() {
    verified("en.iupac2013.p31.2.3.3.2", "P-31.2.3.3.2");
    let name = hydrogenation_prefix(
        "phenanthrene",
        HydrogenationOperation::Hydro,
        &[locant(9), locant(10)],
        false,
    )
    .unwrap();
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "phenanthrene");
}

#[test]
fn evidence_v2_p_31_2_3_3_3() {
    verified("en.iupac2013.p31.2.3.3.3", "P-31.2.3.3.3");
    assert_eq!(
        classify_unsaturated_parent_hydride("spiro[4.5]dec"),
        chemsema_nomenclature::english::advanced::UnsaturatedParentHydrideClass::Spiro
    );
    assert_eq!(
        hydrogenation_prefix(
            "spiro[4.5]dec",
            HydrogenationOperation::Hydro,
            &[locant(6), locant(7)],
            false
        )
        .unwrap(),
        "6,7-dihydrospiro[4.5]dec"
    );
}

#[test]
fn evidence_v2_p_31_2_3_3_4() {
    verified("en.iupac2013.p31.2.3.3.4", "P-31.2.3.3.4");
    assert_eq!(
        hydrogenation_prefix(
            "cyclophane",
            HydrogenationOperation::Hydro,
            &[locant(1), locant(2)],
            false
        )
        .unwrap(),
        "1,2-dihydrocyclophane"
    );
}

#[test]
fn evidence_v2_p_31_2_3_3_5() {
    verified("en.iupac2013.p31.2.3.3.5", "P-31.2.3.3.5");
    let name = hydrogenation_prefix(
        "biphenyl",
        HydrogenationOperation::Hydro,
        &[locant(2), locant(3)],
        false,
    )
    .unwrap();
    assert_eq!(parse_hydrogenation_prefix(&name).unwrap().2, "biphenyl");
}

#[test]
fn evidence_v2_p_31_2_4() {
    verified("en.iupac2013.p31.2.4", "P-31.2.4");
    let graph = parse_smiles("CC").unwrap();
    let changed = modify_hydrogenation_graph(
        &graph,
        &[["a1".into(), "a2".into()]],
        HydrogenationOperation::Dehydro,
    )
    .unwrap();
    assert_eq!(changed.bonds[0].kind, BondKind::Double);
    assert_eq!(
        p31_2_4_dehydro_use_status("1,2-didehydrobenzene").unwrap(),
        P3124DehydroUseStatus::PreferredPin
    );
    assert_eq!(
        p31_2_4_dehydro_use_status("benzyne").unwrap(),
        P3124DehydroUseStatus::FormerNameNotPreferred
    );
    assert_eq!(
        p31_2_4_dehydro_use_status("1,2-didehydro[12]annulene").unwrap(),
        P3124DehydroUseStatus::GeneralOnlyNotPin
    );
    assert_eq!(
        p31_2_4_dehydro_use_status("1,2,3,4-tetradehydroazocane").unwrap(),
        P3124DehydroUseStatus::NotRecommendedForPreferredHantzschWidmanUnsaturation
    );
}

#[test]
fn evidence_v2_p_32_0() {
    verified("en.iupac2013.p32.0", "P-32.0");
    let value = substituent("cyclohex-2-en", 1, FreeValenceOrder::Single);
    assert_eq!(
        SubstituentGroupName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_32_1_1() {
    verified("en.iupac2013.p32.1.1", "P-32.1.1");
    assert_eq!(
        p32_1_1_unsaturated_acyclic_substituent_methods(),
        [
            P3211UnsaturatedAcyclicSubstituentMethod::DirectFreeValenceSuffix,
            P3211UnsaturatedAcyclicSubstituentMethod::SubstitutionIntoLargerSubstituent,
        ]
    );
    assert_eq!(
        p32_1_1_acyclic_substituent_preference_order(),
        [
            P3211AcyclicSubstituentPreferenceCriterion::LongestChain,
            P3211AcyclicSubstituentPreferenceCriterion::LowestFreeValenceLocants,
            P3211AcyclicSubstituentPreferenceCriterion::LowestMultipleBondLocants,
            P3211AcyclicSubstituentPreferenceCriterion::MultipleBondType,
        ]
    );
    let value = substituent("but-3-en", 1, FreeValenceOrder::Single);
    assert_eq!(value.render().unwrap(), "but-3-en-1-yl");
}

#[test]
fn evidence_v2_p_32_1_2() {
    verified("en.iupac2013.p-32.1.2", "P-32.1.2");
    let value = substituent("cyclohex-1-en", 1, FreeValenceOrder::Single);
    assert_eq!(value.render().unwrap(), "cyclohex-1-en-1-yl");
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::UnsaturatedMonocyclic
    );
}

#[test]
fn evidence_v2_p_32_1_3() {
    verified("en.iupac2013.p-32.1.3", "P-32.1.3");
    let value = substituent("naphthalen", 2, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::FixedNumberingParent
    );
}

#[test]
fn evidence_v2_p_32_2_1() {
    verified("en.iupac2013.p-32.2.1", "P-32.2.1");
    assert_eq!(
        p32_2_1_heteromonocyclic_substituent_locant_priority_order(),
        [
            P3221HeteromonocyclicSubstituentLocantPriority::Heteroatom,
            P3221HeteromonocyclicSubstituentLocantPriority::IndicatedHydrogen,
            P3221HeteromonocyclicSubstituentLocantPriority::FreeValenceSuffix,
            P3221HeteromonocyclicSubstituentLocantPriority::HydroPrefix,
        ]
    );
    let value = substituent("hexahydropyridin", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::HydroHeteromonocycle
    );
}

#[test]
fn evidence_v2_p_32_2_2() {
    verified("en.iupac2013.p-32.2.2", "P-32.2.2");
    assert_eq!(
        p32_2_2_polycyclic_mancude_substituent_locant_priority_order(),
        [
            P3222PolycyclicMancudeSubstituentLocantPriority::FixedNumbering,
            P3222PolycyclicMancudeSubstituentLocantPriority::IndicatedHydrogen,
            P3222PolycyclicMancudeSubstituentLocantPriority::FreeValenceSuffix,
            P3222PolycyclicMancudeSubstituentLocantPriority::HydroPrefix,
        ]
    );
    let value = substituent("9,10-dihydroanthracen", 9, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::HydroPolycyclicMancude
    );
}

#[test]
fn evidence_v2_p_32_2_3() {
    verified("en.iupac2013.p-32.2.3", "P-32.2.3");
    assert_eq!(
        p32_2_3_added_indicated_hydrogen_substituent_locant_priority_order(),
        [
            P3223AddedIndicatedHydrogenSubstituentLocantPriority::FixedNumbering,
            P3223AddedIndicatedHydrogenSubstituentLocantPriority::IndicatedHydrogen,
            P3223AddedIndicatedHydrogenSubstituentLocantPriority::FreeValenceSuffix,
            P3223AddedIndicatedHydrogenSubstituentLocantPriority::AddedIndicatedHydrogenAtom,
            P3223AddedIndicatedHydrogenSubstituentLocantPriority::HydroPrefix,
        ]
    );
    let mut value = substituent("pyridin", 1, FreeValenceOrder::Single);
    value.nondetachable_hydro = vec![4];
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::AddedIndicatedHydrogen
    );
}

#[test]
fn evidence_v2_p_32_3() {
    verified("en.iupac2013.p-32.3", "P-32.3");
    let retained = p32_3_retained_unsaturated_substituent_prefix_status("allylidyne").unwrap();
    assert_eq!(retained.preferred_prefix, "prop-2-en-1-ylidyne");
    assert_eq!(
        retained.status,
        P323RetainedUnsaturatedSubstituentStatus::GeneralOnly
    );
    assert_eq!(
        retained.substitution_policy,
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::WithoutChainExtensionOrSuffixCharacteristicGroups
    );
    let isopropenyl = p32_3_retained_unsaturated_substituent_prefix_status("isopropenyl").unwrap();
    assert_eq!(isopropenyl.preferred_prefix, "prop-1-en-2-yl");
    assert_eq!(
        isopropenyl.substitution_policy,
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::NoSubstitution
    );
    let styryl = p32_3_retained_unsaturated_substituent_prefix_status("styryl").unwrap();
    assert_eq!(
        styryl.substitution_policy,
        P323RetainedUnsaturatedSubstituentSubstitutionPolicy::RingOnly
    );
    let value = substituent("vinyl", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::RetainedUnsaturatedAcyclic
    );
}

#[test]
fn evidence_v2_p_32_4() {
    verified("en.iupac2013.p-32.4", "P-32.4");
    let chroman =
        p32_4_retained_partially_saturated_polycyclic_substituent_prefix_status("chroman-2-yl")
            .unwrap();
    assert_eq!(
        chroman.status,
        P324RetainedPartiallySaturatedPolycyclicSubstituentStatus::GeneralOnly
    );
    assert!(chroman.fully_substitutable);
    assert!(
        chroman
            .preferred_prefixes
            .contains(&"3,4-dihydro-2H-1-benzopyran-2-yl")
    );
    assert_eq!(
        p32_4_retained_partially_saturated_polycyclic_substituent_prefix_status(
            "isotellurochroman-3-yl"
        )
        .unwrap()
        .preferred_prefix,
        "3,4-dihydro-1H-2-benzotelluropyran-3-yl"
    );
    let value = substituent("inden", 1, FreeValenceOrder::Single);
    assert_eq!(
        classify_modified_substituent_group(&value),
        ModifiedSubstituentGroupClass::RetainedPartiallySaturatedPolycyclic
    );
}

#[test]
fn evidence_v2_p_33_0() {
    verified("en.iupac2013.p-33.0", "P-33.0");
    assert_eq!(
        p33_0_suffix_scope("characteristic-group").unwrap(),
        P330SuffixScope::CharacteristicGroup
    );
    assert_eq!(
        p33_0_suffix_scope("radical-or-ion").unwrap(),
        P330SuffixScope::RadicalOrIonNotCharacteristicGroup
    );
    assert_eq!(
        characteristic_group_spec(CharacteristicGroup::Alcohol).suffix,
        "ol"
    );
}

#[test]
fn evidence_v2_p_33_1() {
    verified("en.iupac2013.p-33.1", "P-33.1");
    assert_eq!(
        p33_1_suffix_class("functional").unwrap(),
        P331SuffixClass::Functional
    );
    assert_eq!(
        p33_1_suffix_class("cumulative").unwrap(),
        P331SuffixClass::Cumulative
    );
    assert_eq!(
        p33_1_cumulative_attachment_sites(),
        [
            P331CumulativeAttachmentSite::ParentHydride,
            P331CumulativeAttachmentSite::FunctionalSuffixWhenPresent,
            P331CumulativeAttachmentSite::RadicalOrIonSuffix,
        ]
    );
    assert_eq!(
        select_principal_group(&[
            CharacteristicGroup::Alcohol,
            CharacteristicGroup::CarboxylicAcid
        ])
        .unwrap(),
        CharacteristicGroup::CarboxylicAcid
    );
}

#[test]
fn evidence_v2_p_33_2_1() {
    verified("en.iupac2013.p-33.2.1", "P-33.2.1");
    let carboxylic_acid = p33_2_1_basic_functional_suffix("carboxylic acid").unwrap();
    assert_eq!(carboxylic_acid.seniority_rank, 1);
    assert_eq!(carboxylic_acid.status, P3321BasicSuffixStatus::Preferred);
    let imine = p33_2_1_basic_functional_suffix("imine").unwrap();
    assert_eq!(imine.seniority_rank, 17);
    assert_eq!(imine.status, P3321BasicSuffixStatus::Preselected);
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Ketone, 1),
        FunctionalSuffixKind::Basic
    );
}

#[test]
fn evidence_v2_p_33_2_2() {
    verified("en.iupac2013.p-33.2.2", "P-33.2.2");
    assert_eq!(
        p33_2_2_derived_suffix_formations(),
        [
            P3322DerivedSuffixFormation::CarbonContainingBasicSuffixFunctionalReplacementByInfix,
            P3322DerivedSuffixFormation::ImpliedCarbonBasicSuffixFunctionalReplacementByPrefix,
            P3322DerivedSuffixFormation::NoncarbonBasicSuffixChalcogenReplacementByPrefix,
            P3322DerivedSuffixFormation::SulfStemChangedToSelenOrTellur,
            P3322DerivedSuffixFormation::SulfonicTypeFunctionalReplacementByInfix,
            P3322DerivedSuffixFormation::AcidEndingChangedToAmideOrHydrazide,
            P3322DerivedSuffixFormation::HydroxyDerivativePreferredAsNHydroxy,
        ]
    );
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Imidamide, 1),
        FunctionalSuffixKind::DerivedPreferred
    );
}

#[test]
fn evidence_v2_p_33_3() {
    verified("en.iupac2013.p-33.3", "P-33.3");
    assert_eq!(
        p33_3_cumulative_center_seniority_order(),
        [
            P333CumulativeCenterClass::Radical,
            P333CumulativeCenterClass::Anion,
            P333CumulativeCenterClass::Cation,
        ]
    );
    assert_eq!(
        p33_3_cumulative_suffix(P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensOneAtom)
            .suffix,
        "ylidene"
    );
    assert_eq!(
        p33_3_cumulative_suffix(
            P333CumulativeSuffixOperation::RadicalLossOfTwoHydrogensDifferentAtoms
        )
        .suffix,
        "diyl"
    );
    assert_eq!(
        p33_3_cumulative_suffix(P333CumulativeSuffixOperation::CationAdditionOfHydron).suffix,
        "ium"
    );
    assert_eq!(
        classify_functional_suffix(CharacteristicGroup::Alcohol, 2),
        FunctionalSuffixKind::Cumulative
    );
}

#[test]
fn evidence_v2_p_34_0() {
    verified("en.iupac2013.p-34.0", "P-34.0");
    assert_eq!(
        p34_1_retained_functional_parent("acetic acid")
            .unwrap()
            .status,
        P34RetainedNameStatus::PreferredPin
    );
    let value = FunctionalParentName {
        parent: "ethane".into(),
        group: CharacteristicGroup::Alcohol,
        locants: vec![1],
        replacements: vec![ChalcogenReplacement::Thio],
    };
    assert_eq!(
        FunctionalParentName::parse(&value.render().unwrap()).unwrap(),
        value
    );
}

#[test]
fn evidence_v2_p_34_1_1() {
    verified("en.iupac2013.p-34.1.1", "P-34.1.1");
    let formic = p34_1_retained_functional_parent("formic acid").unwrap();
    assert_eq!(formic.alternative_names, &["methanoic acid"]);
    assert_eq!(
        formic.substitution_policy,
        P34SubstitutionPolicy::LimitedSubstitution
    );
    let anisole = p34_1_retained_functional_parent("anisole").unwrap();
    assert_eq!(
        anisole.substitution_policy,
        P34SubstitutionPolicy::NoSubstitutionForPins
    );
    assert_eq!(
        retained_functional_parent_class("phenol").unwrap(),
        FunctionalParentClass::RetainedOrganicByClass
    );
    let graph = parse_smiles("C").unwrap();
    let radical = mark_free_valences(&graph, &["a1".into()], FreeValenceOrder::Single).unwrap();
    assert_eq!(radical.atoms[0].radical, RadicalState::Doublet);
}

#[test]
fn evidence_v2_p_34_1_2() {
    verified("en.iupac2013.p-34.1.2", "P-34.1.2");
    let hydroxylamine = p34_1_retained_functional_parent("hydroxylamine").unwrap();
    assert_eq!(hydroxylamine.status, P34RetainedNameStatus::Preselected);
    assert_eq!(
        hydroxylamine.substitution_policy,
        P34SubstitutionPolicy::SpecialSubstitution
    );
    assert_eq!(
        p34_1_retained_functional_parent("urea")
            .unwrap()
            .alternative_names,
        &["carbonic diamide"]
    );
}

#[test]
fn evidence_v2_p_34_1_3() {
    verified("en.iupac2013.p-34.1.3", "P-34.1.3");
    assert_eq!(
        p34_1_3_general_functional_parent_classes(),
        [
            P3413GeneralFunctionalParentClass::HydroxyCompoundsAndEthers,
            P3413GeneralFunctionalParentClass::CarbonylCompounds,
            P3413GeneralFunctionalParentClass::CarboxylicAcids,
            P3413GeneralFunctionalParentClass::Amines,
            P3413GeneralFunctionalParentClass::SulfurCompoundsAndSulfamicAcid,
            P3413GeneralFunctionalParentClass::AcyclicPolynitrogenCompounds,
            P3413GeneralFunctionalParentClass::HalogenCompounds,
            P3413GeneralFunctionalParentClass::NaturalProductAppendixStructures,
        ]
    );
}

#[test]
fn evidence_v2_p_34_1_4() {
    verified("en.iupac2013.p-34.1.4", "P-34.1.4");
    assert!(p34_1_retained_functional_parent("phosphoric acid").is_err());
}

#[test]
fn evidence_v2_p_34_2_1() {
    verified("en.iupac2013.p-34.2.1", "P-34.2.1");
    let acetyl = p34_2_preferred_functional_parent_substituent_prefix("acetyl").unwrap();
    assert!(acetyl.alternative_names.contains(&"ethanoyl"));
    assert_eq!(
        acetyl.substitution_policy,
        P34SubstitutionPolicy::LimitedSubstitution
    );
    let phenoxy = p34_2_preferred_functional_parent_substituent_prefix("phenoxy").unwrap();
    assert_eq!(
        phenoxy.substitution_policy,
        P34SubstitutionPolicy::FullSubstitution
    );
}

#[test]
fn evidence_v2_p_34_2_2() {
    verified("en.iupac2013.p-34.2.2", "P-34.2.2");
    let formazan =
        p34_2_preferred_functional_parent_substituent_prefix("formazan-1,3,5-triyl").unwrap();
    assert_eq!(
        formazan.substitution_policy,
        P34SubstitutionPolicy::FullSubstitution
    );
    let guanidino =
        p34_2_preferred_functional_parent_substituent_prefix("carbamimidoylamino").unwrap();
    assert!(guanidino.alternative_names.contains(&"guanidino"));
}

#[test]
fn evidence_v2_p_34_2_3() {
    verified("en.iupac2013.p-34.2.3", "P-34.2.3");
    assert!(p34_2_preferred_functional_parent_substituent_prefix("cholesteryl").is_err());
}

#[test]
fn evidence_v2_p_34_2_4() {
    verified("en.iupac2013.p-34.2.4", "P-34.2.4");
    assert_eq!(
        p34_2_4_preselected_substituent_prefix("hydroxyamino")
            .unwrap()
            .formula,
        "-NH-OH"
    );
    assert_eq!(
        p34_2_4_preselected_substituent_prefix("aminooxy")
            .unwrap()
            .formula,
        "-O-NH2"
    );
}
