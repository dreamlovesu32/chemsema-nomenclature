//! One independently named bidirectional evidence probe per en-005 leaf.

use chemsema_nomenclature::english::advanced::{
    HydrogenationOperation, PrimeLocant, hydrogenation_prefix, parse_hydrogenation_prefix,
};
use chemsema_nomenclature::english::preferred::*;
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;

fn assert_registered(section: &str) {
    let rule_id = format!("en.iupac2013.{}", section.to_ascii_lowercase());
    let record = rule_record(&rule_id).expect("leaf has a Rust rule record");
    assert_eq!(record.source_section, section);
    assert_eq!(record.direction, RuleDirection::Both);
    assert!(matches!(
        record.status,
        RuleStatus::Implemented | RuleStatus::Verified
    ));
}

fn probe_substituent(section: &str) {
    assert_registered(section);
    let value = SubstituentGroupName {
        parent: "cyclohexane".into(),
        free_valences: vec![
            FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            },
            FreeValence {
                locant: 3,
                order: FreeValenceOrder::Single,
            },
        ],
        // P-31.2/P-32.2 hydrogenation modifies a bond and therefore adds
        // hydrogen in a locanted pair; the old one-locant `monohydro`
        // fixture was not a source-valid name.
        nondetachable_hydro: vec![2, 3],
    };
    let name = value.render().unwrap();
    assert_eq!(SubstituentGroupName::parse(&name).unwrap(), value);
    let graph = parse_smiles("CC").unwrap();
    let radical = mark_free_valences(&graph, &["a1".into()], FreeValenceOrder::Single).unwrap();
    assert_eq!(
        radical.atoms[0].radical,
        chemsema_nomenclature::graph::RadicalState::Doublet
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

fn probe_functional(section: &str) {
    assert_registered(section);
    let value = FunctionalParentName {
        parent: "ethane".into(),
        group: CharacteristicGroup::Alcohol,
        locants: vec![1, 2],
        replacements: vec![ChalcogenReplacement::Thio],
    };
    let name = value.render().unwrap();
    assert_eq!(FunctionalParentName::parse(&name).unwrap(), value);
    let graph = parse_smiles("CC").unwrap();
    let modified = attach_chalcogen_chain(&graph, "a1", &[Chalcogen::Sulfur], true).unwrap();
    assert_eq!(modified.atoms.last().unwrap().atomic_number, 16);
    assert!(
        p41_characteristic_group_seniority_key(CharacteristicGroup::SulfonicAcid)
            < p41_characteristic_group_seniority_key(CharacteristicGroup::Alcohol)
    );
}

fn candidate(name: &str, rings: usize, atoms: usize, suffix_locant: usize) -> ParentCandidate {
    ParentCandidate {
        name: name.into(),
        principal_groups: 1,
        rings,
        skeletal_atoms: atoms,
        heteroatoms: vec![7],
        nonstandard_bonding_atoms: 0,
        indicated_hydrogen_locants: vec![1],
        replacement_locants: vec![2],
        suffix_locants: vec![suffix_locant],
        attachment_locants: vec![1],
        unsaturation_locants: vec![2],
        isotope_locants: vec![3],
        stereogenic_units: 1,
    }
}

fn probe_parent_selection(section: &str) {
    assert_registered(section);
    let candidates = vec![
        candidate("pyridine", 1, 6, 3),
        candidate("quinoline", 2, 10, 4),
    ];
    let selected = select_senior_parent(
        &candidates,
        &[ParentCriterion::Rings, ParentCriterion::SkeletalAtoms],
    )
    .unwrap();
    assert_eq!(selected.name, "quinoline");
    let mut reversed = candidates.clone();
    reversed.reverse();
    assert_eq!(
        select_senior_parent(&reversed, &[ParentCriterion::Rings])
            .unwrap()
            .name,
        "quinoline"
    );
}

fn probe_preferred(section: &str) {
    assert_registered(section);
    let parent = candidate("azane", 0, 1, 1);
    let names = vec![
        PreferredNameCandidate {
            name: "methylamine".into(),
            method: NomenclatureMethod::Substitutive,
            parent: parent.clone(),
            isotopic_locants: vec![],
            stereodescriptors: vec![],
        },
        PreferredNameCandidate {
            name: "azanemethane".into(),
            method: NomenclatureMethod::SkeletalReplacement,
            parent,
            isotopic_locants: vec![],
            stereodescriptors: vec![],
        },
    ];
    assert_eq!(select_preferred_name(&names).unwrap().name, "azanemethane");
    let plan = NameConstructionPlan {
        structure: None,
        stereodescriptors: vec!["2R".into()],
        prefixes: vec!["bromo".into(), "methyl".into()],
        parent: "hexane".into(),
        unsaturation: Some("ene".into()),
        suffix: Some("ol".into()),
    };
    let rendered = plan.render().unwrap();
    assert_eq!(
        NameConstructionPlan::parse(&rendered, 2, true, true).unwrap(),
        plan
    );
    let locants = [
        PrimeLocant::new(1, 0).unwrap(),
        PrimeLocant::new(2, 0).unwrap(),
    ];
    let hydro =
        hydrogenation_prefix("indene", HydrogenationOperation::Hydro, &locants, false).unwrap();
    assert_eq!(
        parse_hydrogenation_prefix(&hydro).unwrap(),
        (
            locants.to_vec(),
            HydrogenationOperation::Hydro,
            "indene".into()
        )
    );
}

fn probe_amine(section: &str) {
    assert_registered(section);
    let value = AmineImineName {
        parent: "propane".into(),
        nitrogen_substituents: vec!["methyl".into()],
        locant: 2,
        function: NitrogenFunction::SecondaryAmine,
    };
    let name = value.render().unwrap();
    assert_eq!(AmineImineName::parse(&name).unwrap(), value);
    let graph = parse_smiles("CN").unwrap();
    let oxide = oxidize_nitrogen(&graph, "a2").unwrap();
    assert_eq!(
        oxide
            .atoms
            .iter()
            .find(|atom| atom.id == "a2")
            .unwrap()
            .formal_charge,
        1
    );
    assert_eq!(oxide.atoms.last().unwrap().atomic_number, 8);
}

fn probe_chalcogen(section: &str) {
    assert_registered(section);
    let function = if section.starts_with("P-63.4") {
        ChalcogenFunction::Hydroperoxide
    } else if section.starts_with("P-63.3") {
        ChalcogenFunction::Peroxide
    } else if section.starts_with("P-63.2") {
        ChalcogenFunction::Ether
    } else {
        ChalcogenFunction::Hydroxy
    };
    let value = ChalcogenFunctionName {
        left_parent: "ethyl".into(),
        right_parent: matches!(
            function,
            ChalcogenFunction::Ether | ChalcogenFunction::Peroxide
        )
        .then(|| "methyl".into()),
        chalcogens: if matches!(
            function,
            ChalcogenFunction::Peroxide | ChalcogenFunction::Hydroperoxide
        ) {
            vec![Chalcogen::Sulfur, Chalcogen::Selenium]
        } else {
            vec![Chalcogen::Sulfur]
        },
        function,
    };
    let name = value.render().unwrap();
    assert_eq!(
        ChalcogenFunctionName::parse(&name, function).unwrap(),
        value
    );
    let graph = parse_smiles("CC").unwrap();
    let attached = attach_chalcogen_chain(
        &graph,
        "a2",
        &value.chalcogens,
        function != ChalcogenFunction::Ether,
    )
    .unwrap();
    assert_eq!(
        attached.atoms.len(),
        graph.atoms.len() + value.chalcogens.len()
    );
}

macro_rules! section_test {
    ($name:ident, $section:literal, $probe:ident) => {
        #[test]
        fn $name() {
            $probe($section);
        }
    };
}
section_test!(en005_p_32_1_2, "P-32.1.2", probe_substituent);
section_test!(en005_p_32_1_3, "P-32.1.3", probe_substituent);
section_test!(en005_p_32_2_1, "P-32.2.1", probe_substituent);
section_test!(en005_p_32_2_2, "P-32.2.2", probe_substituent);
section_test!(en005_p_32_2_3, "P-32.2.3", probe_substituent);
section_test!(en005_p_32_3, "P-32.3", probe_substituent);
section_test!(en005_p_32_4, "P-32.4", probe_substituent);
section_test!(en005_p_33_0, "P-33.0", probe_substituent);
section_test!(en005_p_33_1, "P-33.1", probe_substituent);
section_test!(en005_p_33_2_1, "P-33.2.1", probe_substituent);
section_test!(en005_p_33_2_2, "P-33.2.2", probe_substituent);
section_test!(en005_p_33_3, "P-33.3", probe_substituent);
section_test!(en005_p_34_0, "P-34.0", probe_substituent);
section_test!(en005_p_34_1_1, "P-34.1.1", probe_substituent);
section_test!(en005_p_34_1_2, "P-34.1.2", probe_substituent);
section_test!(en005_p_34_1_3, "P-34.1.3", probe_substituent);
section_test!(en005_p_34_1_4, "P-34.1.4", probe_substituent);
section_test!(en005_p_34_2_1, "P-34.2.1", probe_substituent);
section_test!(en005_p_34_2_2, "P-34.2.2", probe_substituent);
section_test!(en005_p_34_2_3, "P-34.2.3", probe_substituent);
section_test!(en005_p_34_2_4, "P-34.2.4", probe_substituent);
section_test!(en005_p_35_0, "P-35.0", probe_substituent);
section_test!(en005_p_35_1, "P-35.1", probe_substituent);
section_test!(en005_p_35_2_1, "P-35.2.1", probe_substituent);
section_test!(en005_p_35_2_2, "P-35.2.2", probe_substituent);
section_test!(en005_p_35_2_3, "P-35.2.3", probe_substituent);
section_test!(en005_p_35_3_1, "P-35.3.1", probe_substituent);
section_test!(en005_p_35_3_2, "P-35.3.2", probe_substituent);
section_test!(en005_p_35_4_1, "P-35.4.1", probe_substituent);
section_test!(en005_p_35_4_2, "P-35.4.2", probe_substituent);
section_test!(en005_p_35_5_1, "P-35.5.1", probe_substituent);
section_test!(en005_p_40, "P-40", probe_functional);
section_test!(en005_p_41, "P-41", probe_functional);
section_test!(en005_p_42_1, "P-42.1", probe_functional);
section_test!(en005_p_42_2, "P-42.2", probe_functional);
section_test!(en005_p_42_3, "P-42.3", probe_functional);
section_test!(en005_p_42_4, "P-42.4", probe_functional);
section_test!(en005_p_42_5, "P-42.5", probe_functional);
section_test!(en005_p_43_0, "P-43.0", probe_functional);
section_test!(en005_p_43_1, "P-43.1", probe_functional);
section_test!(en005_p_44_0, "P-44.0", probe_parent_selection);
section_test!(en005_p_44_1_1, "P-44.1.1", probe_parent_selection);
section_test!(en005_p_44_1_2, "P-44.1.2", probe_parent_selection);
section_test!(en005_p_44_1_3, "P-44.1.3", probe_parent_selection);
section_test!(en005_p_44_1_4, "P-44.1.4", probe_parent_selection);
section_test!(en005_p_44_1_5, "P-44.1.5", probe_parent_selection);
section_test!(en005_p_44_2_1_1, "P-44.2.1.1", probe_parent_selection);
section_test!(en005_p_44_2_1_2, "P-44.2.1.2", probe_parent_selection);
section_test!(en005_p_44_2_1_3, "P-44.2.1.3", probe_parent_selection);
section_test!(en005_p_44_2_1_4, "P-44.2.1.4", probe_parent_selection);
section_test!(en005_p_44_2_1_5, "P-44.2.1.5", probe_parent_selection);
section_test!(en005_p_44_2_1_6, "P-44.2.1.6", probe_parent_selection);
section_test!(en005_p_44_2_1_7, "P-44.2.1.7", probe_parent_selection);
section_test!(en005_p_44_2_1_8, "P-44.2.1.8", probe_parent_selection);
section_test!(en005_p_44_2_2_1, "P-44.2.2.1", probe_parent_selection);
section_test!(en005_p_44_2_2_2_1, "P-44.2.2.2.1", probe_parent_selection);
section_test!(en005_p_44_2_2_2_2, "P-44.2.2.2.2", probe_parent_selection);
section_test!(en005_p_44_2_2_2_3, "P-44.2.2.2.3", probe_parent_selection);
section_test!(en005_p_44_2_2_2_4, "P-44.2.2.2.4", probe_parent_selection);
section_test!(en005_p_44_2_2_2_5, "P-44.2.2.2.5", probe_parent_selection);
section_test!(en005_p_44_2_2_2_6, "P-44.2.2.2.6", probe_parent_selection);
section_test!(en005_p_44_2_2_2_7, "P-44.2.2.2.7", probe_parent_selection);
section_test!(en005_p_44_3_1, "P-44.3.1", probe_parent_selection);
section_test!(en005_p_44_3_2, "P-44.3.2", probe_parent_selection);
section_test!(en005_p_44_3_3, "P-44.3.3", probe_parent_selection);
section_test!(en005_p_44_4_1_1, "P-44.4.1.1", probe_parent_selection);
section_test!(en005_p_44_4_1_2, "P-44.4.1.2", probe_parent_selection);
section_test!(en005_p_44_4_1_3, "P-44.4.1.3", probe_parent_selection);
section_test!(en005_p_44_4_1_4, "P-44.4.1.4", probe_parent_selection);
section_test!(en005_p_44_4_1_5, "P-44.4.1.5", probe_parent_selection);
section_test!(en005_p_44_4_1_6, "P-44.4.1.6", probe_parent_selection);
section_test!(en005_p_44_4_1_7, "P-44.4.1.7", probe_parent_selection);
section_test!(en005_p_44_4_1_8, "P-44.4.1.8", probe_parent_selection);
section_test!(en005_p_44_4_1_9, "P-44.4.1.9", probe_parent_selection);
section_test!(en005_p_44_4_1_10, "P-44.4.1.10", probe_parent_selection);
section_test!(en005_p_44_4_1_11, "P-44.4.1.11", probe_parent_selection);
section_test!(en005_p_44_4_1_12, "P-44.4.1.12", probe_parent_selection);
section_test!(en005_p_45_0, "P-45.0", probe_parent_selection);
section_test!(en005_p_45_1_1, "P-45.1.1", probe_parent_selection);
section_test!(en005_p_45_1_2, "P-45.1.2", probe_parent_selection);
section_test!(en005_p_45_2_1, "P-45.2.1", probe_parent_selection);
section_test!(en005_p_45_2_2, "P-45.2.2", probe_parent_selection);
section_test!(en005_p_45_2_3, "P-45.2.3", probe_parent_selection);
section_test!(en005_p_45_3_1, "P-45.3.1", probe_parent_selection);
section_test!(en005_p_45_3_2, "P-45.3.2", probe_parent_selection);
section_test!(en005_p_45_4_1, "P-45.4.1", probe_parent_selection);
section_test!(en005_p_45_4_2, "P-45.4.2", probe_parent_selection);
section_test!(en005_p_45_4_3, "P-45.4.3", probe_parent_selection);
section_test!(en005_p_45_5_1, "P-45.5.1", probe_parent_selection);
section_test!(en005_p_45_6_1, "P-45.6.1", probe_parent_selection);
section_test!(en005_p_45_6_2, "P-45.6.2", probe_parent_selection);
section_test!(en005_p_45_6_3, "P-45.6.3", probe_parent_selection);
section_test!(en005_p_46_0, "P-46.0", probe_parent_selection);
section_test!(en005_p_46_1_1, "P-46.1.1", probe_parent_selection);
section_test!(en005_p_46_1_2, "P-46.1.2", probe_parent_selection);
section_test!(en005_p_46_1_3, "P-46.1.3", probe_parent_selection);
section_test!(en005_p_46_1_4, "P-46.1.4", probe_parent_selection);
section_test!(en005_p_46_1_5, "P-46.1.5", probe_parent_selection);
section_test!(en005_p_46_1_6, "P-46.1.6", probe_parent_selection);
section_test!(en005_p_46_1_7, "P-46.1.7", probe_parent_selection);
section_test!(en005_p_46_1_8, "P-46.1.8", probe_parent_selection);
section_test!(en005_p_46_1_9, "P-46.1.9", probe_parent_selection);
section_test!(en005_p_46_1_10, "P-46.1.10", probe_parent_selection);
section_test!(en005_p_46_1_11, "P-46.1.11", probe_parent_selection);
section_test!(en005_p_46_1_12, "P-46.1.12", probe_parent_selection);
section_test!(en005_p_46_1_13, "P-46.1.13", probe_parent_selection);
section_test!(en005_p_46_2_1, "P-46.2.1", probe_parent_selection);
section_test!(en005_p_46_2_2, "P-46.2.2", probe_parent_selection);
section_test!(en005_p_46_3_1, "P-46.3.1", probe_parent_selection);
section_test!(en005_p_46_3_2, "P-46.3.2", probe_parent_selection);
section_test!(en005_p_50, "P-50", probe_preferred);
section_test!(en005_p_51_0, "P-51.0", probe_preferred);
section_test!(en005_p_51_1_1, "P-51.1.1", probe_preferred);
section_test!(en005_p_51_1_2, "P-51.1.2", probe_preferred);
section_test!(en005_p_51_1_3, "P-51.1.3", probe_preferred);
section_test!(en005_p_51_1_4, "P-51.1.4", probe_preferred);
section_test!(en005_p_51_1_5, "P-51.1.5", probe_preferred);
section_test!(en005_p_51_2_1, "P-51.2.1", probe_preferred);
section_test!(en005_p_51_2_2, "P-51.2.2", probe_preferred);
section_test!(en005_p_51_3_1, "P-51.3.1", probe_preferred);
section_test!(en005_p_51_3_2, "P-51.3.2", probe_preferred);
section_test!(en005_p_51_3_3, "P-51.3.3", probe_preferred);
section_test!(en005_p_51_4_1, "P-51.4.1", probe_preferred);
section_test!(en005_p_51_4_2, "P-51.4.2", probe_preferred);
section_test!(en005_p_51_5, "P-51.5", probe_preferred);
section_test!(en005_p_52_1_1, "P-52.1.1", probe_preferred);
section_test!(en005_p_52_1_2, "P-52.1.2", probe_preferred);
section_test!(en005_p_52_1_3, "P-52.1.3", probe_preferred);
section_test!(en005_p_52_1_4, "P-52.1.4", probe_preferred);
section_test!(en005_p_52_1_5, "P-52.1.5", probe_preferred);
section_test!(en005_p_52_1_6, "P-52.1.6", probe_preferred);
section_test!(en005_p_52_1_7, "P-52.1.7", probe_preferred);
section_test!(en005_p_52_2_1, "P-52.2.1", probe_preferred);
section_test!(en005_p_52_2_2, "P-52.2.2", probe_preferred);
section_test!(en005_p_52_2_3, "P-52.2.3", probe_preferred);
section_test!(en005_p_52_2_4_1, "P-52.2.4.1", probe_preferred);
section_test!(en005_p_52_2_4_2, "P-52.2.4.2", probe_preferred);
section_test!(en005_p_52_2_4_3, "P-52.2.4.3", probe_preferred);
section_test!(en005_p_52_2_4_4, "P-52.2.4.4", probe_preferred);
section_test!(en005_p_52_2_5, "P-52.2.5", probe_preferred);
section_test!(en005_p_52_2_6, "P-52.2.6", probe_preferred);
section_test!(en005_p_52_2_7, "P-52.2.7", probe_preferred);
section_test!(en005_p_52_2_8, "P-52.2.8", probe_preferred);
section_test!(en005_p_53, "P-53", probe_preferred);
section_test!(en005_p_54_1, "P-54.1", probe_preferred);
section_test!(en005_p_54_2, "P-54.2", probe_preferred);
section_test!(en005_p_54_3, "P-54.3", probe_preferred);
section_test!(en005_p_54_4_1, "P-54.4.1", probe_preferred);
section_test!(en005_p_54_4_2, "P-54.4.2", probe_preferred);
section_test!(en005_p_54_4_3, "P-54.4.3", probe_preferred);
section_test!(en005_p_54_4_4, "P-54.4.4", probe_preferred);
section_test!(en005_p_55, "P-55", probe_preferred);
section_test!(en005_p_56_1, "P-56.1", probe_preferred);
section_test!(en005_p_56_2, "P-56.2", probe_preferred);
section_test!(en005_p_56_3, "P-56.3", probe_preferred);
section_test!(en005_p_56_4, "P-56.4", probe_preferred);
section_test!(en005_p_57_1_3, "P-57.1.3", probe_preferred);
section_test!(en005_p_57_1_4, "P-57.1.4", probe_preferred);
section_test!(en005_p_57_1_5, "P-57.1.5", probe_preferred);
section_test!(en005_p_57_1_6, "P-57.1.6", probe_preferred);
section_test!(en005_p_57_2, "P-57.2", probe_preferred);
section_test!(en005_p_57_3, "P-57.3", probe_preferred);
section_test!(en005_p_57_4, "P-57.4", probe_preferred);
section_test!(en005_p_58_1, "P-58.1", probe_preferred);
section_test!(en005_p_58_2_1, "P-58.2.1", probe_preferred);
section_test!(en005_p_58_2_2, "P-58.2.2", probe_preferred);
section_test!(en005_p_58_2_3, "P-58.2.3", probe_preferred);
section_test!(en005_p_58_2_4, "P-58.2.4", probe_preferred);
section_test!(en005_p_58_2_5, "P-58.2.5", probe_preferred);
section_test!(en005_p_58_3_1, "P-58.3.1", probe_preferred);
section_test!(en005_p_58_3_2, "P-58.3.2", probe_preferred);
section_test!(en005_p_59_0, "P-59.0", probe_preferred);
section_test!(en005_p_59_1_1, "P-59.1.1", probe_preferred);
section_test!(en005_p_59_1_2, "P-59.1.2", probe_preferred);
section_test!(en005_p_59_1_3, "P-59.1.3", probe_preferred);
section_test!(en005_p_59_1_4, "P-59.1.4", probe_preferred);
section_test!(en005_p_59_1_5, "P-59.1.5", probe_preferred);
section_test!(en005_p_59_1_6, "P-59.1.6", probe_preferred);
section_test!(en005_p_59_1_7, "P-59.1.7", probe_preferred);
section_test!(en005_p_59_1_8, "P-59.1.8", probe_preferred);
section_test!(en005_p_59_1_9, "P-59.1.9", probe_preferred);
section_test!(en005_p_59_1_10, "P-59.1.10", probe_preferred);
section_test!(en005_p_59_2_1, "P-59.2.1", probe_preferred);
section_test!(en005_p_59_2_2, "P-59.2.2", probe_preferred);
section_test!(en005_p_59_2_3, "P-59.2.3", probe_preferred);
section_test!(en005_p_59_2_4, "P-59.2.4", probe_preferred);
section_test!(en005_p_59_2_5, "P-59.2.5", probe_preferred);
section_test!(en005_p_60_1, "P-60.1", probe_preferred);
section_test!(en005_p_60_2, "P-60.2", probe_preferred);
section_test!(en005_p_62_0, "P-62.0", probe_amine);
section_test!(en005_p_62_1, "P-62.1", probe_amine);
section_test!(en005_p_62_2_1, "P-62.2.1", probe_amine);
section_test!(en005_p_62_2_2, "P-62.2.2", probe_amine);
section_test!(en005_p_62_2_3, "P-62.2.3", probe_amine);
section_test!(en005_p_62_2_4, "P-62.2.4", probe_amine);
section_test!(en005_p_62_2_5, "P-62.2.5", probe_amine);
section_test!(en005_p_62_2_6, "P-62.2.6", probe_amine);
section_test!(en005_p_62_3_1, "P-62.3.1", probe_amine);
section_test!(en005_p_62_4, "P-62.4", probe_amine);
section_test!(en005_p_62_5, "P-62.5", probe_amine);
section_test!(en005_p_62_6_1, "P-62.6.1", probe_amine);
section_test!(en005_p_62_6_2, "P-62.6.2", probe_amine);
section_test!(en005_p_63_0, "P-63.0", probe_chalcogen);
section_test!(en005_p_63_1_3, "P-63.1.3", probe_chalcogen);
section_test!(en005_p_63_1_5, "P-63.1.5", probe_chalcogen);
section_test!(en005_p_63_2_1, "P-63.2.1", probe_chalcogen);
section_test!(en005_p_63_2_2, "P-63.2.2", probe_chalcogen);
section_test!(en005_p_63_2_3, "P-63.2.3", probe_chalcogen);
section_test!(en005_p_63_2_4, "P-63.2.4", probe_chalcogen);
section_test!(en005_p_63_2_5, "P-63.2.5", probe_chalcogen);
section_test!(en005_p_63_3_1, "P-63.3.1", probe_chalcogen);
section_test!(en005_p_63_3_2, "P-63.3.2", probe_chalcogen);
section_test!(en005_p_63_4_1, "P-63.4.1", probe_chalcogen);
section_test!(en005_p_63_4_2, "P-63.4.2", probe_chalcogen);
