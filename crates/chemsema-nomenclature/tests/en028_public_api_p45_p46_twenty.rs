use std::cmp::Ordering;

use chemsema_nomenclature::english::preferred::{
    LocantAssignmentClass, ParentCandidate, ParentCriterion, SubstitutiveComponent,
    classify_locant_assignment, compare_locant_sets, select_senior_parent,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};

fn verified(rule_id: &str, section: &str) {
    let record = rule_record(rule_id).expect("rule exists");
    assert_eq!(record.source_section, section);
    assert_eq!(record.status, RuleStatus::Verified);
    assert_eq!(record.direction, RuleDirection::Both);
}

fn parent(
    name: &str,
    atoms: usize,
    unsaturation: Vec<usize>,
    suffix: Vec<usize>,
) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups: 1,
        rings: 0,
        skeletal_atoms: atoms,
        heteroatoms: Vec::new(),
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: Vec::new(),
        replacement_locants: Vec::new(),
        suffix_locants: suffix,
        attachment_locants: Vec::new(),
        unsaturation_locants: unsaturation,
        isotope_locants: Vec::new(),
        stereogenic_units: 0,
    }
}

#[test]
fn evidence_v2_p_45_1_2() {
    verified("en.iupac2013.p-45.1.2", "P-45.1.2");
    assert_eq!(
        classify_locant_assignment(&[], SubstitutiveComponent::PrefixLocantSet, true).unwrap(),
        LocantAssignmentClass::OmissibleWhenUnambiguous
    );
}

#[test]
fn evidence_v2_p_45_3_1() {
    verified("en.iupac2013.p-45.3.1", "P-45.3.1");
    assert_eq!(
        classify_locant_assignment(&[1, 3], SubstitutiveComponent::LocantSet, false).unwrap(),
        LocantAssignmentClass::LowestLocantSet
    );
}

#[test]
fn evidence_v2_p_45_3_2() {
    verified("en.iupac2013.p-45.3.2", "P-45.3.2");
    assert_eq!(compare_locant_sets(&[1, 4], &[2, 3]), Ordering::Less);
}

#[test]
fn evidence_v2_p_45_4_1() {
    verified("en.iupac2013.p-45.4.1", "P-45.4.1");
    assert_eq!(
        classify_locant_assignment(&[2], SubstitutiveComponent::PrefixLocantSet, false).unwrap(),
        LocantAssignmentClass::PrefixLocant
    );
}

#[test]
fn evidence_v2_p_45_4_2() {
    verified("en.iupac2013.p-45.4.2", "P-45.4.2");
    assert_eq!(
        classify_locant_assignment(&[1], SubstitutiveComponent::SuffixLocant, false).unwrap(),
        LocantAssignmentClass::SuffixLocant
    );
}

#[test]
fn evidence_v2_p_45_4_3() {
    verified("en.iupac2013.p-45.4.3", "P-45.4.3");
    assert_eq!(
        classify_locant_assignment(&[1], SubstitutiveComponent::Unsaturation, false).unwrap(),
        LocantAssignmentClass::UnsaturationLocant
    );
}

#[test]
fn evidence_v2_p_45_5_2() {
    verified("en.iupac2013.p-45.5.2", "P-45.5.2");
    assert_eq!(
        classify_locant_assignment(&[1, 1], SubstitutiveComponent::MultiplicativeAffix, false)
            .unwrap(),
        LocantAssignmentClass::MultiplicativeLocant
    );
}

#[test]
fn evidence_v2_p_45_6_1() {
    verified("en.iupac2013.p-45.6.1", "P-45.6.1");
    assert_eq!(
        classify_locant_assignment(&[2], SubstitutiveComponent::PrefixStereochemicalUnit, false)
            .unwrap(),
        LocantAssignmentClass::StereochemicalLocant
    );
}

#[test]
fn evidence_v2_p_45_6_2() {
    verified("en.iupac2013.p-45.6.2", "P-45.6.2");
    assert!(classify_locant_assignment(&[], SubstitutiveComponent::SuffixLocant, false).is_err());
}

#[test]
fn evidence_v2_p_45_6_3() {
    verified("en.iupac2013.p-45.6.3", "P-45.6.3");
    assert!(
        classify_locant_assignment(&[0], SubstitutiveComponent::PrefixLocantSet, false).is_err()
    );
}

#[test]
fn evidence_v2_p_45_6_4() {
    verified("en.iupac2013.p-45.6.4", "P-45.6.4");
    assert_eq!(
        classify_locant_assignment(&[4], SubstitutiveComponent::PrefixReplacement, false).unwrap(),
        LocantAssignmentClass::ExplicitRequired
    );
}

#[test]
fn evidence_v2_p_46_0() {
    verified("en.iupac2013.p-46.0", "P-46.0");
    let short = parent("butane", 4, Vec::new(), Vec::new());
    let long = parent("pentane", 5, Vec::new(), Vec::new());
    assert_eq!(
        select_senior_parent(&[short, long], &[ParentCriterion::SkeletalAtoms])
            .unwrap()
            .name,
        "pentane"
    );
}

#[test]
fn evidence_v2_p_46_1_1() {
    verified("en.iupac2013.p-46.1.1", "P-46.1.1");
    let a = parent("chain-a", 6, Vec::new(), Vec::new());
    let b = parent("chain-b", 5, vec![1], Vec::new());
    assert_eq!(
        select_senior_parent(&[b, a], &[ParentCriterion::SkeletalAtoms])
            .unwrap()
            .name,
        "chain-a"
    );
}

#[test]
fn evidence_v2_p_46_1_3() {
    verified("en.iupac2013.p-46.1.3", "P-46.1.3");
    let a = parent("hex-1-ene", 6, vec![1], Vec::new());
    let b = parent("hex-2-ene", 6, vec![2], Vec::new());
    assert_eq!(
        select_senior_parent(
            &[b, a],
            &[
                ParentCriterion::SkeletalAtoms,
                ParentCriterion::UnsaturationLocants
            ]
        )
        .unwrap()
        .name,
        "hex-1-ene"
    );
}

#[test]
fn evidence_v2_p_46_1_5() {
    verified("en.iupac2013.p-46.1.5", "P-46.1.5");
    let a = parent("hex-1-ol", 6, Vec::new(), vec![1]);
    let b = parent("hex-2-ol", 6, Vec::new(), vec![2]);
    assert_eq!(
        select_senior_parent(
            &[b, a],
            &[
                ParentCriterion::SkeletalAtoms,
                ParentCriterion::SuffixLocants
            ]
        )
        .unwrap()
        .name,
        "hex-1-ol"
    );
}

#[test]
fn evidence_v2_p_46_1_6() {
    verified("en.iupac2013.p-46.1.6", "P-46.1.6");
    let a = parent("lower-unsaturation", 6, vec![1, 3], Vec::new());
    let b = parent("higher-unsaturation", 6, vec![2, 4], Vec::new());
    assert_eq!(
        select_senior_parent(
            &[b, a],
            &[
                ParentCriterion::SkeletalAtoms,
                ParentCriterion::UnsaturationLocants
            ]
        )
        .unwrap()
        .name,
        "lower-unsaturation"
    );
}

#[test]
fn evidence_v2_p_46_1_7() {
    verified("en.iupac2013.p-46.1.7", "P-46.1.7");
    let a = parent("lower-suffix", 6, Vec::new(), vec![1, 4]);
    let b = parent("higher-suffix", 6, Vec::new(), vec![2, 3]);
    assert_eq!(
        select_senior_parent(
            &[b, a],
            &[
                ParentCriterion::SkeletalAtoms,
                ParentCriterion::SuffixLocants
            ]
        )
        .unwrap()
        .name,
        "lower-suffix"
    );
}

#[test]
fn evidence_v2_p_46_1_10() {
    verified("en.iupac2013.p-46.1.10", "P-46.1.10");
    let a = parent("alpha", 6, Vec::new(), Vec::new());
    let b = parent("beta", 6, Vec::new(), Vec::new());
    assert_eq!(
        select_senior_parent(&[b, a], &[ParentCriterion::SkeletalAtoms])
            .unwrap()
            .name,
        "alpha"
    );
}

#[test]
fn evidence_v2_p_46_2_1() {
    verified("en.iupac2013.p-46.2.1", "P-46.2.1");
    let a = parent("suffix-chain", 5, Vec::new(), vec![1]);
    let mut b = parent("unsaturation-chain", 5, vec![1], Vec::new());
    b.principal_groups = 0;
    assert_eq!(
        select_senior_parent(&[b, a], &[ParentCriterion::PrincipalGroups])
            .unwrap()
            .name,
        "suffix-chain"
    );
}

#[test]
fn evidence_v2_p_46_2_2() {
    verified("en.iupac2013.p-46.2.2", "P-46.2.2");
    assert!(select_senior_parent(&[], &[ParentCriterion::SkeletalAtoms]).is_err());
}
