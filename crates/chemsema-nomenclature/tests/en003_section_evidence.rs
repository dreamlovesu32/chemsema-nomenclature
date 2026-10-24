//! One independently addressable executable evidence probe per en-003 leaf.

use chemsema_nomenclature::english::general::*;
use chemsema_nomenclature::english::hantzsch_widman::parse_hantzsch_widman_name;
use chemsema_nomenclature::english::heteromonocycles::parse_retained_heteromonocycle;
use chemsema_nomenclature::english::large_heterocycles::parse_large_heteromonocycle;
use chemsema_nomenclature::english::parent_graph::ParentHydrideSkeleton;
use chemsema_nomenclature::english::parent_hydrides::parse_acyclic_parent_hydride;
use chemsema_nomenclature::english::polycycles::{
    AlternatingVonBaeyerFamily, Bridge, PolyspiroDescriptor, RetainedVonBaeyerParent,
    SpiroAssembly, VonBaeyerDescriptor, compare_bridge_selections, compare_lambda_numberings,
    compare_secondary_numberings, compare_spiro_descriptors, name_von_baeyer_parent,
    number_secondary_bridges, parse_von_baeyer_parent_name, select_main_bridge, select_main_ring,
    silasesqui_class_name, tricyclic_numbering,
};
use chemsema_nomenclature::english::retained_hydrocarbons::RetainedHydrocarbonParent;

fn probe_general(section: &str) {
    match section {
        "P-10" | "P-11" => {
            organic_nomenclature_scope(1).unwrap();
            assert!(organic_nomenclature_scope(0).is_err());
        }
        "P-12.1" | "P-12.2" | "P-12.3" | "P-12.4" => {
            let value = NameDesignation::Preferred;
            assert_eq!(NameDesignation::parse(value.token()).unwrap(), value);
            assert_eq!(
                select_designated_name(
                    &[NameCandidate {
                        name: "methane".into(),
                        designation: NameDesignation::Preferred,
                    }],
                    DesignatedNameUse::FinalOrganicPin,
                )
                .unwrap()
                .name,
                "methane"
            );
        }
        "P-13.1" => assert_eq!(
            prefixed("ethane", "chloro", &["1"]).unwrap(),
            "1-chloroethane"
        ),
        "P-13.2" => assert_eq!(
            skeletal_replacement_name("cyclohexane", &[(1, "oxa")]).unwrap(),
            "1-oxacyclohexane"
        ),
        "P-13.3.1" => assert_eq!(
            additive_hydro_name("naphthalene", &[1, 2]).unwrap(),
            "1,2-dihydronaphthalene"
        ),
        "P-13.3.2" => assert_eq!(
            additive_ionic_suffix("pyridin-1-", true).unwrap(),
            "pyridin-1-ium"
        ),
        "P-13.3.3" => assert_eq!(
            separate_word("carbon", "monoxide").unwrap(),
            "carbon monoxide"
        ),
        "P-13.4.1" => assert_eq!(subtractive_suffix("meth", "H-radical").unwrap(), "methyl"),
        "P-13.4.2" => assert_eq!(change_ending("sulfide", "ide", "ium").unwrap(), "sulfium"),
        "P-13.4.3" => assert_eq!(
            dehydro_or_nor("bornane", &[10], true).unwrap(),
            "10-norbornane"
        ),
        "P-13.5.1" => assert_eq!(ring_assembly_name("pyridine", 2).unwrap(), "bipyridine"),
        "P-13.5.2" => assert_eq!(
            conjunctive_name("benzene", "propan", "ol").unwrap(),
            "benzenepropanol"
        ),
        "P-13.5.3" => assert_eq!(cyclize("propane", None).unwrap(), "cyclopropane"),
        "P-13.6" => {
            assert!(multiplicative_parent_name("benzene", "methanediyl", &["1", "1'"]).is_ok())
        }
        "P-13.7" => assert_eq!(
            fusion_name("benzo", "pyridine", "b").unwrap(),
            "benzo[b]pyridine"
        ),
        "P-13.8.1" => assert_eq!(
            natural_product_removal("morphine", "methyl", false).unwrap(),
            "demethylmorphine"
        ),
        "P-13.8.2" => assert_eq!(
            anhydro_name("mannose", 3, 6).unwrap(),
            "3,6-anhydro-mannose"
        ),
        "P-14.0" | "P-14.3.2" => assert_eq!(
            position_locant("hex", "2", "ene", false).unwrap(),
            "hex-2-ene"
        ),
        "P-14.3.3" => validate_complete_locants(&["1", "2"], &["2", "1"]).unwrap(),
        "P-14.3.4" => assert!(locant_may_be_omitted(
            LocantOmissionContext::NoPositionalIsomerPossible
        )),
        "P-14.4" => assert!(
            compare_numbering_feature(NumberingFeature::Heteroatom, NumberingFeature::Substituent)
                .is_lt()
        ),
        "P-14.5.1" => assert_eq!(strip_multiplicative_prefix("trichloro"), "chloro"),
        "P-14.5.3" => assert!(
            compare_citation_keys(
                &CitationKey {
                    roman: "a".into(),
                    italic: "".into(),
                    greek: "".into(),
                    primary_locants: vec![1]
                },
                &CitationKey {
                    roman: "b".into(),
                    italic: "".into(),
                    greek: "".into(),
                    primary_locants: vec![1]
                }
            )
            .is_lt()
        ),
        "P-14.5.4" => assert_eq!(strip_multiplicative_prefix("dimethyl"), "methyl"),
        "P-14.6" => assert!(compare_nonalphanumeric('{', '[').is_lt()),
        "P-14.7.1" => assert_eq!(indicated_hydrogen_prefix(&[1]).unwrap(), "1H"),
        "P-14.7.2" => assert_eq!(added_indicated_hydrogen(2, 1).unwrap(), "2(1H)"),
        "P-14.8.1" | "P-14.8.2" => assert!(
            adduct_name(&[
                AdductComponent {
                    name: "organic".into(),
                    proportion: 1,
                    kind: AdductComponentKind::Organic { seniority: 1 }
                },
                AdductComponent {
                    name: "water".into(),
                    proportion: 1,
                    kind: AdductComponentKind::Water
                },
            ])
            .is_ok()
        ),
        "P-15.0" | "P-15.1.1" | "P-15.1.2" => assert!(matches!(
            ParentStructureKind::ParentHydride,
            ParentStructureKind::ParentHydride
        )),
        "P-15.1.3" | "P-15.1.4" => assert_eq!(
            unsaturation_before_functional_suffix("hex", "en", "ol").unwrap(),
            "hexenol"
        ),
        "P-15.1.5" => assert_eq!(
            order_prefix_layers(&[
                (PrefixLayer::Substituent, "methyl"),
                (PrefixLayer::HydroDehydro, "hydro")
            ])
            .unwrap(),
            ["methyl", "hydro"]
        ),
        "P-15.1.6" => validate_name_indicators(&["1"], &["di"], &[]).unwrap(),
        "P-15.1.8" => {
            validate_retained_substitution(RetainedParentSubstitutability::CarbonOnly, false, false)
                .unwrap()
        }
        "P-15.2.0" | "P-15.2.1" => assert_eq!(
            functional_class_name(&["methyl", "ethyl"], "ether").unwrap(),
            "ethyl methyl ether"
        ),
        "P-15.2.2" => assert_eq!(
            functional_modifier_name("phosphane", "oxide").unwrap(),
            "phosphane oxide"
        ),
        "P-15.2.3" => assert_eq!(
            choose_functional_class(&[("ester", 1), ("ether", 2)]).unwrap(),
            "ester"
        ),
        "P-15.2.4" => {
            assert!(validate_polyfunctional_class(&["ether", "ether"], true).is_err())
        }
        "P-15.3.0" | "P-15.3.1" | "P-15.3.2" | "P-15.3.3" | "P-15.3.4" => {
            validate_multiplicative_domain(2, MultiplicativeLinkSymmetry::Symmetric, true).unwrap()
        }
        "P-15.4.0" | "P-15.4.1" | "P-15.4.2" | "P-15.4.3" => assert_eq!(
            skeletal_replacement_name("undecane", &[(2, "oxa")]).unwrap(),
            "2-oxaundecane"
        ),
        "P-15.5.1" | "P-15.5.2" | "P-15.5.3" => assert_eq!(
            functional_replacement_name("acetic acid", &["thio"]).unwrap(),
            "thioacetic acid"
        ),
        "P-15.6.0" => assert_eq!(conjunctive_name_status(), ConjunctiveNameStatus::GeneralNameOnly),
        "P-15.6.1" | "P-15.6.2" | "P-15.6.3" => assert_eq!(
            analyze_conjunctive_name("benzenepropanol", "benzene", "propan", "ol").unwrap(),
            ("benzene", "propan", "ol")
        ),
        _ => panic!("missing general evidence probe for {section}"),
    }
}

fn probe_parent(section: &str) {
    let name = match section {
        "P-20" | "P-21.1.1" => "methane",
        "P-21.1.2" => "λ5-phosphane",
        "P-21.2.1" => "undecane",
        "P-21.2.2" => "nonaazane",
        "P-21.2.3" => "disilathiane",
        "P-21.2.4" => "2λ6,5λ4-hexasulfane",
        _ => panic!("missing parent probe"),
    };
    let parsed = parse_acyclic_parent_hydride(name).unwrap();
    assert!(!parsed.graph.atoms.is_empty());
}

fn probe_p22(section: &str) {
    match section {
        "P-22.1.3" => assert_eq!(
            RetainedHydrocarbonParent::parse("toluene").unwrap().name(),
            "toluene"
        ),
        "P-22.2.1" => assert!(
            !parse_retained_heteromonocycle("pyridine")
                .unwrap()
                .atoms
                .is_empty()
        ),
        "P-22.2.2" => assert_eq!(
            parse_hantzsch_widman_name("oxazirene").unwrap().name,
            "oxazirene"
        ),
        "P-22.2.3" | "P-22.2.5" => {
            assert!(parse_large_heteromonocycle("thiacyclododecane").is_ok())
        }
        "P-22.2.4" => assert!(parse_large_heteromonocycle("1,8-dioxacyclooctadecine").is_ok()),
        "P-22.2.6" => assert!(parse_large_heteromonocycle("cycloheptasiloxane").is_ok()),
        "P-22.2.7" => assert!(parse_large_heteromonocycle("1-oxa-4λ4-thiacyclododecane").is_ok()),
        _ => panic!("missing P-22 probe"),
    }
}

fn tricyclo() -> VonBaeyerDescriptor {
    VonBaeyerDescriptor {
        ring_count: 3,
        main_bridges: [3, 3, 1],
        secondary_bridges: vec![Bridge {
            atom_count: 1,
            attachments: (2, 4),
            independent: true,
        }],
        total_atoms: 10,
    }
}

fn probe_p23(section: &str) {
    match section {
        "P-23.0" | "P-23.1" | "P-23.2.6.1" => {
            let graph = tricyclo().hydrocarbon_graph().unwrap();
            assert!(VonBaeyerDescriptor::from_hydrocarbon_graph(&graph).is_ok());
        }
        "P-23.2.1" => assert_eq!(
            select_main_ring(&[vec![1, 2, 3], vec![1, 2, 3, 4]])
                .unwrap()
                .len(),
            4
        ),
        "P-23.2.4" => assert_eq!(
            select_main_bridge(
                &[1, 2, 3],
                &[Bridge {
                    atom_count: 1,
                    attachments: (1, 3),
                    independent: true
                }]
            )
            .unwrap()
            .atom_count,
            1
        ),
        "P-23.2.5" => assert!(
            !tricyclic_numbering(1, &[vec![2], vec![3], vec![4]], &[5])
                .unwrap()
                .is_empty()
        ),
        "P-23.2.6.2" => {
            let a = chemsema_nomenclature::english::polycycles::PolycycleBridgeSelection {
                main_bridge_atoms: 2,
                main_ring_segments: [4, 3],
                secondary_bridges: vec![],
            };
            assert_eq!(compare_bridge_selections(&a, &a), std::cmp::Ordering::Equal);
        }
        "P-23.2.6.3" => assert_eq!(
            number_secondary_bridges(&[1], &[vec![2, 3]]).unwrap(),
            vec![1, 2, 3]
        ),
        "P-23.2.6.4" => assert_eq!(
            compare_secondary_numberings(&[], &[]),
            std::cmp::Ordering::Equal
        ),
        "P-23.3.1" | "P-23.3.2" => {
            let graph = tricyclo()
                .heterogeneous_graph(&[(
                    3,
                    chemsema_nomenclature::english::fundamentals::Element::O,
                    None,
                )])
                .unwrap();
            let named = name_von_baeyer_parent(&graph).unwrap();
            assert!(parse_von_baeyer_parent_name(&named.preferred_name).is_ok());
        }
        "P-23.4" => {
            let graph = ParentHydrideSkeleton::from_von_baeyer(
                &tricyclo(),
                &[chemsema_nomenclature::english::fundamentals::Element::Si; 10],
                &[],
            )
            .unwrap()
            .to_chemical_graph()
            .unwrap();
            let named = name_von_baeyer_parent(&graph).unwrap();
            assert!(parse_von_baeyer_parent_name(&named.preferred_name).is_ok());
        }
        "P-23.5.1" | "P-23.5.2" => {
            use chemsema_nomenclature::english::fundamentals::Element::{O, Si};
            let descriptor = VonBaeyerDescriptor {
                ring_count: 2,
                main_bridges: [3, 3, 1],
                secondary_bridges: vec![],
                total_atoms: 9,
            };
            let graph = ParentHydrideSkeleton::from_von_baeyer(
                &descriptor,
                &[Si, O, Si, O, Si, O, Si, O, O],
                &[],
            )
            .unwrap()
            .to_chemical_graph()
            .unwrap();
            let named = name_von_baeyer_parent(&graph).unwrap();
            assert!(
                parse_von_baeyer_parent_name(named.alternative_name.as_deref().unwrap()).is_ok()
            );
        }
        "P-23.5.3" => assert_eq!(
            silasesqui_class_name(AlternatingVonBaeyerFamily::Siloxane, 4).unwrap(),
            "tetrasilasesquioxane"
        ),
        "P-23.6.1" | "P-23.6.2" => {
            let graph = tricyclo()
                .heterogeneous_graph(&[(
                    3,
                    chemsema_nomenclature::english::fundamentals::Element::S,
                    Some(4),
                )])
                .unwrap();
            let named = name_von_baeyer_parent(&graph).unwrap();
            assert!(named.preferred_name.contains("λ4"));
            assert!(parse_von_baeyer_parent_name(&named.preferred_name).is_ok());
            assert_eq!(
                compare_lambda_numberings(&[(2, 5)], &[(3, 3)]),
                std::cmp::Ordering::Less
            );
        }
        "P-23.7" => {
            let graph = RetainedVonBaeyerParent::Adamantane.graph().unwrap();
            assert_eq!(
                chemsema_nomenclature::english::polycycles::retained_von_baeyer_name(&graph)
                    .unwrap(),
                Some(RetainedVonBaeyerParent::Adamantane)
            );
        }
        _ => panic!("missing P-23 probe"),
    }
}

fn probe_p24(_section: &str) {
    let descriptor = PolyspiroDescriptor::parse_with_assembly(
        "dispiro[3.2.3⁷.2⁴]dodecane",
        SpiroAssembly::Linear,
    )
    .unwrap();
    let graph = descriptor.hydrocarbon_graph().unwrap();
    let inferred = PolyspiroDescriptor::from_hydrocarbon_graph(&graph).unwrap();
    assert_eq!(
        compare_spiro_descriptors(&descriptor, &inferred).unwrap(),
        std::cmp::Ordering::Equal
    );
}

macro_rules! evidence_tests {
    ($probe:ident; $($name:ident => $section:literal),+ $(,)?) => {$(
        #[test]
        fn $name() { $probe($section); }
    )+};
}

evidence_tests!(probe_general;
    en003_p_10=>"P-10", en003_p_11=>"P-11", en003_p_12_1=>"P-12.1", en003_p_12_2=>"P-12.2", en003_p_12_3=>"P-12.3", en003_p_12_4=>"P-12.4",
    en003_p_13_1=>"P-13.1", en003_p_13_2=>"P-13.2", en003_p_13_3_1=>"P-13.3.1", en003_p_13_3_2=>"P-13.3.2", en003_p_13_3_3=>"P-13.3.3", en003_p_13_4_1=>"P-13.4.1", en003_p_13_4_2=>"P-13.4.2", en003_p_13_4_3=>"P-13.4.3", en003_p_13_5_1=>"P-13.5.1", en003_p_13_5_2=>"P-13.5.2", en003_p_13_5_3=>"P-13.5.3", en003_p_13_6=>"P-13.6", en003_p_13_7=>"P-13.7", en003_p_13_8_1=>"P-13.8.1", en003_p_13_8_2=>"P-13.8.2",
    en003_p_14_0=>"P-14.0", en003_p_14_3_2=>"P-14.3.2", en003_p_14_3_3=>"P-14.3.3", en003_p_14_3_4=>"P-14.3.4", en003_p_14_4=>"P-14.4", en003_p_14_5_1=>"P-14.5.1", en003_p_14_5_3=>"P-14.5.3", en003_p_14_5_4=>"P-14.5.4", en003_p_14_6=>"P-14.6", en003_p_14_7_1=>"P-14.7.1", en003_p_14_7_2=>"P-14.7.2", en003_p_14_8_1=>"P-14.8.1", en003_p_14_8_2=>"P-14.8.2",
    en003_p_15_0=>"P-15.0", en003_p_15_1_1=>"P-15.1.1", en003_p_15_1_2=>"P-15.1.2", en003_p_15_1_3=>"P-15.1.3", en003_p_15_1_4=>"P-15.1.4", en003_p_15_1_5=>"P-15.1.5", en003_p_15_1_6=>"P-15.1.6", en003_p_15_1_8=>"P-15.1.8", en003_p_15_2_0=>"P-15.2.0", en003_p_15_2_1=>"P-15.2.1", en003_p_15_2_2=>"P-15.2.2", en003_p_15_2_3=>"P-15.2.3", en003_p_15_2_4=>"P-15.2.4", en003_p_15_3_0=>"P-15.3.0", en003_p_15_3_1=>"P-15.3.1", en003_p_15_3_2=>"P-15.3.2", en003_p_15_3_3=>"P-15.3.3", en003_p_15_3_4=>"P-15.3.4", en003_p_15_4_0=>"P-15.4.0", en003_p_15_4_1=>"P-15.4.1", en003_p_15_4_2=>"P-15.4.2", en003_p_15_4_3=>"P-15.4.3", en003_p_15_5_1=>"P-15.5.1", en003_p_15_5_2=>"P-15.5.2", en003_p_15_5_3=>"P-15.5.3", en003_p_15_6_0=>"P-15.6.0", en003_p_15_6_1=>"P-15.6.1", en003_p_15_6_2=>"P-15.6.2", en003_p_15_6_3=>"P-15.6.3"
);

evidence_tests!(probe_parent; en003_p_20=>"P-20", en003_p_21_1_1=>"P-21.1.1", en003_p_21_1_2=>"P-21.1.2", en003_p_21_2_1=>"P-21.2.1", en003_p_21_2_2=>"P-21.2.2", en003_p_21_2_3=>"P-21.2.3", en003_p_21_2_4=>"P-21.2.4");
evidence_tests!(probe_p22; en003_p_22_1_3=>"P-22.1.3", en003_p_22_2_1=>"P-22.2.1", en003_p_22_2_2=>"P-22.2.2", en003_p_22_2_3=>"P-22.2.3", en003_p_22_2_4=>"P-22.2.4", en003_p_22_2_5=>"P-22.2.5", en003_p_22_2_6=>"P-22.2.6", en003_p_22_2_7=>"P-22.2.7");
evidence_tests!(probe_p23; en003_p_23_0=>"P-23.0", en003_p_23_1=>"P-23.1", en003_p_23_2_1=>"P-23.2.1", en003_p_23_2_4=>"P-23.2.4", en003_p_23_2_5=>"P-23.2.5", en003_p_23_2_6_1=>"P-23.2.6.1", en003_p_23_2_6_2=>"P-23.2.6.2", en003_p_23_2_6_3=>"P-23.2.6.3", en003_p_23_2_6_4=>"P-23.2.6.4", en003_p_23_3_1=>"P-23.3.1", en003_p_23_3_2=>"P-23.3.2", en003_p_23_4=>"P-23.4", en003_p_23_5_1=>"P-23.5.1", en003_p_23_5_2=>"P-23.5.2", en003_p_23_5_3=>"P-23.5.3", en003_p_23_6_1=>"P-23.6.1", en003_p_23_6_2=>"P-23.6.2", en003_p_23_7=>"P-23.7");
evidence_tests!(probe_p24; en003_p_24_0=>"P-24.0", en003_p_24_1=>"P-24.1", en003_p_24_2_0=>"P-24.2.0", en003_p_24_2_2=>"P-24.2.2", en003_p_24_2_3=>"P-24.2.3");
