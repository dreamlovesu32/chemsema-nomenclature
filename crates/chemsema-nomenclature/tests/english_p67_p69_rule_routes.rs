use chemsema_nomenclature::english::specialized::{
    P67NoncarbonOxoacidRoute, P67ReviewedDecision, P68OrganoelementRoute, P69OrganometallicRoute,
    P671MononuclearAcidMode, P680NamingFramework, P6723AcidDerivativeKind, P6724NitrogenDerivative,
    P6725DerivativeMode, P6726PolyacidPrefixMethod, P6731Construction, P6731PrincipalClass,
    P6813HydrogenationOperation, P6814BoronAcid, P6815CharacteristicExpression,
    P6816LewisDrawingRoute, P6820Framework, P6824SilicicDerivativeRoute, P67123ReplacementFamily,
    p67_1_2_3_replacement_token, p67_1_mononuclear_acid_mode, p67_2_3_acid_derivative_priority,
    p67_2_4_nitrogen_derivative, p67_2_4_nitrogen_locant, p67_2_5_anion_name,
    p67_2_5_derivative_mode, p67_2_6_polyacid_prefix_method, p67_2_6_prefer_parent_substituent,
    p67_3_1_construction, p67_3_1_principal_class_rank, p67_3_2_disulfurous_dilemma_name,
    p67_noncarbon_oxoacid_route, p67_reviewed_decision, p68_0_naming_framework,
    p68_1_1_acyclic_parent, p68_1_1_mononuclear_hydride, p68_1_2_parent_hydride_prefix,
    p68_1_3_hydrogenation_operation, p68_1_4_boron_acid, p68_1_4_boron_acid_prefix,
    p68_1_5_bridging_prefix, p68_1_5_characteristic_expression, p68_1_6_adduct_ratio,
    p68_1_6_donor_acceptor_pair, p68_1_6_lewis_drawing_route, p68_2_0_framework,
    p68_2_1_parent_hydride, p68_2_2_parent_hydride_prefix, p68_2_4_silicic_derivative_route,
    p68_2_5_use_suffix, p68_2_6_group14_element_rank, p68_organoelement_route,
    p69_organometallic_route,
};
use std::fs;
use std::path::PathBuf;

#[test]
fn p67_noncarbon_oxoacid_routes_are_section_specific() {
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.1").unwrap(),
        P67NoncarbonOxoacidRoute::PreselectedMononuclearAcid
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.2.4").unwrap(),
        P67NoncarbonOxoacidRoute::FunctionalReplacementInfix
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.2.2").unwrap(),
        P67NoncarbonOxoacidRoute::FunctionalReplacementPrefix
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.2.5").unwrap(),
        P67NoncarbonOxoacidRoute::AcidHalideOrPseudohalide
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.2.6").unwrap(),
        P67NoncarbonOxoacidRoute::AmideHydrazideOrAmidineDerivative
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.3").unwrap(),
        P67NoncarbonOxoacidRoute::SaltEsterOrAnhydride
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.4.4").unwrap(),
        P67NoncarbonOxoacidRoute::SubstituentPrefix
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.1.6").unwrap(),
        P67NoncarbonOxoacidRoute::SeniorityOrAciNitro
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.2.1").unwrap(),
        P67NoncarbonOxoacidRoute::PolynuclearAcid
    );
    assert_eq!(
        p67_noncarbon_oxoacid_route("P-67.3.2").unwrap(),
        P67NoncarbonOxoacidRoute::PolyacidNameDilemma
    );
    assert!(p67_noncarbon_oxoacid_route("P-67.9").is_err());
}

#[test]
fn p67_first_twenty_sections_expose_parent_replacement_and_derivative_decisions() {
    assert_eq!(
        p67_1_mononuclear_acid_mode("phosphoric acid").unwrap(),
        P671MononuclearAcidMode::FunctionalReplacementInfix
    );
    assert_eq!(
        p67_1_mononuclear_acid_mode("nitric acid").unwrap(),
        P671MononuclearAcidMode::FunctionalReplacementPrefix
    );
    assert!(p67_1_mononuclear_acid_mode("orthosilicic acid").is_err());

    let chlorido = p67_1_2_3_replacement_token("chlorido").unwrap();
    assert_eq!(chlorido.family, P67123ReplacementFamily::Halide);
    assert_eq!(chlorido.seniority_rank, 1);
    assert!(chlorido.is_infix);
    let cyano = p67_1_2_3_replacement_token("cyano").unwrap();
    assert_eq!(cyano.family, P67123ReplacementFamily::Pseudohalide);
    assert_eq!(cyano.seniority_rank, 2);
    assert!(!cyano.is_infix);
    assert_eq!(
        p67_1_2_3_replacement_token("hydrazono")
            .unwrap()
            .seniority_rank,
        7
    );

    for (token, expected) in [
        (
            "retained oxoacid with remaining OH",
            P67ReviewedDecision::AcidWhileHydroxyRemains,
        ),
        (
            "cyanatosilicic acid",
            P67ReviewedDecision::CyanatoAnhydrideAcidRoute,
        ),
        (
            "methylazonic dichloride",
            P67ReviewedDecision::AcidNamePlusHalideClass,
        ),
        (
            "phosphoryl triisocyanate",
            P67ReviewedDecision::TraditionalAcylPlusClass,
        ),
        (
            "trichloro(methyl)silane",
            P67ReviewedDecision::BoraneOrSilaneSubstitutive,
        ),
        (
            "hexamethylphosphoric triamide",
            P67ReviewedDecision::AcidNamePlusAmideOrHydrazide,
        ),
        (
            "boranetriamine",
            P67ReviewedDecision::BoraneOrSilaneAmineHydrazine,
        ),
        (
            "dipropylnitrous amide",
            P67ReviewedDecision::NitricOrNitrousSpecialAmide,
        ),
        ("disodium methylphosphonite", P67ReviewedDecision::SaltAnion),
        (
            "trimethyl phosphate",
            P67ReviewedDecision::EsterFunctionalClass,
        ),
        (
            "boric cyanic trianhydride",
            P67ReviewedDecision::AnhydrideFunctionalClass,
        ),
        ("phosphoryl", P67ReviewedDecision::PreselectedAcylPrefix),
        (
            "hydrophosphoryl",
            P67ReviewedDecision::HydroPrefixGeneralOnly,
        ),
        (
            "(phosphonooxy)acetic acid",
            P67ReviewedDecision::CompoundOrComplexPrefix,
        ),
        ("boranyl", P67ReviewedDecision::BoraneOrSilanePrefix),
        (
            "nitramido",
            P67ReviewedDecision::NitricOrNitrousDerivedPrefix,
        ),
        ("sulfonothioyl", P67ReviewedDecision::ChalcogenAcidPrefix),
        (
            "perchloryl",
            P67ReviewedDecision::HalogenAcidCompulsoryPrefix,
        ),
        (
            "methylideneazinic acid",
            P67ReviewedDecision::AciNitroAzinicAcid,
        ),
        (
            "diphosphoric acid",
            P67ReviewedDecision::PolynuclearPreselectedParent,
        ),
        (
            "1-thiodiphosphoric S1-acid",
            P67ReviewedDecision::PolynuclearReplacementPrefix,
        ),
    ] {
        assert_eq!(p67_reviewed_decision(token).unwrap(), expected, "{token}");
    }
    assert!(p67_reviewed_decision("informal phosphorus acid shortcut").is_err());
}

#[test]
fn p67_final_six_sections_implement_polyacid_derivative_and_dilemma_rules() {
    let bromide = p67_2_3_acid_derivative_priority("bromide").unwrap();
    let chloride = p67_2_3_acid_derivative_priority("chloride").unwrap();
    let isocyanate = p67_2_3_acid_derivative_priority("isocyanate").unwrap();
    assert_eq!(bromide.kind, P6723AcidDerivativeKind::Halide);
    assert!(bromide.rank < chloride.rank);
    assert_eq!(isocyanate.kind, P6723AcidDerivativeKind::Pseudohalide);
    assert!(chloride.rank < isocyanate.rank);
    assert!(p67_2_3_acid_derivative_priority("thiocyanide").is_err());

    assert_eq!(
        p67_2_4_nitrogen_derivative("NH2").unwrap(),
        (P6724NitrogenDerivative::Amide, "amide", 1)
    );
    assert_eq!(
        p67_2_4_nitrogen_derivative("NHNH2").unwrap(),
        (P6724NitrogenDerivative::Hydrazide, "hydrazide", 2)
    );
    assert_eq!(p67_2_4_nitrogen_locant(false, Some(1), 0).unwrap(), "N^1");
    assert_eq!(p67_2_4_nitrogen_locant(true, Some(2), 0).unwrap(), "2");
    assert!(p67_2_4_nitrogen_locant(true, None, 0).is_err());

    assert_eq!(
        p67_2_5_anion_name("diphosphoric acid").unwrap(),
        "diphosphate"
    );
    assert_eq!(p67_2_5_anion_name("dithionous acid").unwrap(), "dithionite");
    assert_eq!(
        p67_2_5_derivative_mode(false, false, 0),
        P6725DerivativeMode::NeutralSalt
    );
    assert_eq!(
        p67_2_5_derivative_mode(false, false, 1),
        P6725DerivativeMode::AcidSalt
    );
    assert_eq!(
        p67_2_5_derivative_mode(true, false, 0),
        P6725DerivativeMode::FullEster
    );
    assert_eq!(
        p67_2_5_derivative_mode(true, false, 1),
        P6725DerivativeMode::AcidEster
    );
    assert_eq!(
        p67_2_5_derivative_mode(false, true, 0),
        P6725DerivativeMode::NeutralAnhydride
    );
    assert_eq!(
        p67_2_5_derivative_mode(false, true, 1),
        P6725DerivativeMode::AcidicAnhydride
    );

    assert_eq!(
        p67_2_6_polyacid_prefix_method(1).unwrap(),
        P6726PolyacidPrefixMethod::AcylCombination
    );
    assert_eq!(
        p67_2_6_polyacid_prefix_method(2).unwrap(),
        P6726PolyacidPrefixMethod::LargestCentralAtomParent
    );
    assert_eq!(
        p67_2_6_polyacid_prefix_method(3).unwrap(),
        P6726PolyacidPrefixMethod::SkeletalReplacement
    );
    assert!(p67_2_6_polyacid_prefix_method(4).is_err());
    assert_eq!(
        p67_2_6_prefer_parent_substituent(("beta", 3), ("alpha", 2)),
        ("beta", 3)
    );
    assert_eq!(
        p67_2_6_prefer_parent_substituent(("beta", 2), ("alpha", 2)),
        ("alpha", 2)
    );

    assert!(
        p67_3_1_principal_class_rank(P6731PrincipalClass::Acid)
            < p67_3_1_principal_class_rank(P6731PrincipalClass::AcidHalide)
    );
    assert!(
        p67_3_1_principal_class_rank(P6731PrincipalClass::Isocyanate)
            < p67_3_1_principal_class_rank(P6731PrincipalClass::Isothiocyanate)
    );
    assert!(
        p67_3_1_principal_class_rank(P6731PrincipalClass::Amide)
            < p67_3_1_principal_class_rank(P6731PrincipalClass::Hydrazide)
    );
    assert_eq!(
        p67_3_1_construction(true),
        P6731Construction::AnhydrideClassPreferred
    );
    assert_eq!(
        p67_3_1_construction(false),
        P6731Construction::SubstitutionOfPreferredAcid
    );

    let homogeneous = p67_3_2_disulfurous_dilemma_name("HO-S(O)-O-S(O)-OH").unwrap();
    assert_eq!(
        homogeneous.0,
        "1,3-dihydroxy-1lambda4,3lambda4-dithioxane-1,3-dione"
    );
    assert!(homogeneous.1);
    let reported = p67_3_2_disulfurous_dilemma_name("HO-S(O)-S(O)2-OH").unwrap();
    assert_eq!(reported, ("disulfurous acid", false));
    assert!(p67_3_2_disulfurous_dilemma_name("HO-S-S-OH").is_err());
}

#[test]
fn p68_organoelement_routes_are_section_specific() {
    assert_eq!(
        p68_organoelement_route("P-68.1.1").unwrap(),
        P68OrganoelementRoute::BoronParentHydride
    );
    assert_eq!(
        p68_organoelement_route("P-68.1.6.2").unwrap(),
        P68OrganoelementRoute::BoronFunctionalParentOrLewisAdduct
    );
    assert_eq!(
        p68_organoelement_route("P-68.2.1").unwrap(),
        P68OrganoelementRoute::Group14ParentHydride
    );
    assert_eq!(
        p68_organoelement_route("P-68.2.5").unwrap(),
        P68OrganoelementRoute::Group14FunctionalOrSubstitutive
    );
    assert_eq!(
        p68_organoelement_route("P-68.3.1.3.2").unwrap(),
        P68OrganoelementRoute::NitrogenHydrideFamily
    );
    assert_eq!(
        p68_organoelement_route("P-68.3.2.3").unwrap(),
        P68OrganoelementRoute::PhosphorusArsenicAntimonyBismuthFamily
    );
    assert_eq!(
        p68_organoelement_route("P-68.4.3.6").unwrap(),
        P68OrganoelementRoute::ChalcogenChainOrFunctionalFamily
    );
    assert_eq!(
        p68_organoelement_route("P-68.5.3").unwrap(),
        P68OrganoelementRoute::HalogenOrganicCompound
    );
    assert!(p68_organoelement_route("P-68.9").is_err());
}

#[test]
fn p68_group13_sections_apply_parent_acid_prefix_and_adduct_rules() {
    assert_eq!(
        p68_0_naming_framework(true, true),
        P680NamingFramework::OrganicSubstitutivePin
    );
    assert_eq!(
        p68_0_naming_framework(false, true),
        P680NamingFramework::PreselectedParentHydride
    );
    assert_eq!(
        p68_0_naming_framework(true, false),
        P680NamingFramework::InorganicOrCoordination
    );

    let borane = p68_1_1_mononuclear_hydride(5).unwrap();
    assert_eq!(borane.name, "borane");
    assert_eq!(borane.standard_bonding_number, 3);
    assert!(borane.is_preselected);
    assert_eq!(p68_1_1_mononuclear_hydride(49).unwrap().name, "indigane");
    assert!(p68_1_1_mononuclear_hydride(6).is_err());
    assert_eq!(
        p68_1_1_acyclic_parent("borane", 2, Some(6)).unwrap(),
        "diborane(6)"
    );

    assert_eq!(p68_1_2_parent_hydride_prefix("-BH2").unwrap(), "boranyl");
    assert_eq!(
        p68_1_2_parent_hydride_prefix("=BH").unwrap(),
        "boranylidene"
    );
    assert!(p68_1_2_parent_hydride_prefix("boryl").is_err());
    assert_eq!(
        p68_1_3_hydrogenation_operation("double-bond").unwrap(),
        (P6813HydrogenationOperation::EneEnding, false)
    );
    assert_eq!(
        p68_1_3_hydrogenation_operation("mancude-saturation").unwrap(),
        (P6813HydrogenationOperation::HydroDetachablePrefix, false)
    );

    assert_eq!(
        p68_1_4_boron_acid("HB(OH)2").unwrap(),
        (P6814BoronAcid::Boronic, "boronic acid")
    );
    assert!(p68_1_4_boron_acid("HAl(OH)2").is_err());
    assert_eq!(p68_1_4_boron_acid_prefix("(HO)2B-").unwrap(), "borono");
    assert_eq!(
        p68_1_4_boron_acid_prefix("(HS)BH-").unwrap(),
        "sulfanylboranyl"
    );

    assert_eq!(
        p68_1_5_characteristic_expression(true, true),
        P6815CharacteristicExpression::CarbonSuffixPin
    );
    assert_eq!(
        p68_1_5_characteristic_expression(false, false),
        P6815CharacteristicExpression::PrefixOnlyWhenRequired
    );
    assert_eq!(
        p68_1_5_bridging_prefix("methyl", 2).unwrap(),
        "di-mu-methyl"
    );
    assert_eq!(
        p68_1_5_bridging_prefix("(propan-2-yl)", 2).unwrap(),
        "bis-mu-(propan-2-yl)"
    );

    assert_eq!(
        p68_1_6_lewis_drawing_route("dative-arrow").unwrap(),
        P6816LewisDrawingRoute::DativeAdductName
    );
    assert_eq!(
        p68_1_6_lewis_drawing_route("formal-charges").unwrap(),
        P6816LewisDrawingRoute::ZwitterionicName
    );
    assert_eq!(p68_1_6_adduct_ratio(&[1, 2]).unwrap(), "(1/2)");
    assert!(p68_1_6_adduct_ratio(&[1, 0]).is_err());
    assert_eq!(p68_1_6_donor_acceptor_pair("N", "B", false).unwrap(), "N-B");
    assert_eq!(
        p68_1_6_donor_acceptor_pair("O", "B", true).unwrap(),
        "(O-B)"
    );
}

#[test]
fn p68_group14_sections_apply_substitutive_silicic_and_seniority_rules() {
    assert_eq!(
        p68_2_0_framework(14, true, false, true).unwrap(),
        P6820Framework::SilicicAcidFunctionalParent
    );
    assert_eq!(
        p68_2_0_framework(32, false, false, true).unwrap(),
        P6820Framework::Coordination
    );
    assert_eq!(
        p68_2_0_framework(50, false, true, true).unwrap(),
        P6820Framework::Substitutive
    );
    assert_eq!(p68_2_1_parent_hydride(82).unwrap(), "plumbane");
    assert_eq!(
        p68_2_2_parent_hydride_prefix("-GeH2-").unwrap(),
        "germanediyl"
    );
    assert_eq!(
        p68_2_2_parent_hydride_prefix("SnH#").unwrap(),
        "stannylidyne"
    );
    assert!(p68_2_2_parent_hydride_prefix("stannylene").is_err());
    assert_eq!(
        p68_2_4_silicic_derivative_route("amide").unwrap(),
        P6824SilicicDerivativeRoute::SilaneAmine
    );
    assert_eq!(
        p68_2_4_silicic_derivative_route("hydrazide").unwrap(),
        P6824SilicicDerivativeRoute::HydrazineDerivative
    );
    assert!(p68_2_4_silicic_derivative_route("halide").is_err());
    assert!(p68_2_5_use_suffix(true));
    assert!(p68_2_6_group14_element_rank(14).unwrap() < p68_2_6_group14_element_rank(32).unwrap());
}

#[test]
fn p69_organometallic_routes_are_section_specific() {
    assert_eq!(
        p69_organometallic_route("P-69.1").unwrap(),
        P69OrganometallicRoute::MainGroupOrganometallic
    );
    assert_eq!(
        p69_organometallic_route("P-69.2.1").unwrap(),
        P69OrganometallicRoute::CoordinationNomenclature
    );
    assert_eq!(
        p69_organometallic_route("P-69.2.3").unwrap(),
        P69OrganometallicRoute::MetalCarbonSingleBond
    );
    assert_eq!(
        p69_organometallic_route("P-69.2.5").unwrap(),
        P69OrganometallicRoute::MulticenterOrBridgingBonding
    );
    assert_eq!(
        p69_organometallic_route("P-69.2.7").unwrap(),
        P69OrganometallicRoute::UnsaturatedLigandOrOcene
    );
    assert_eq!(
        p69_organometallic_route("P-69.3").unwrap(),
        P69OrganometallicRoute::Group1Group2Organometallic
    );
    assert_eq!(
        p69_organometallic_route("P-69.4").unwrap(),
        P69OrganometallicRoute::Metallacycle
    );
    assert_eq!(
        p69_organometallic_route("P-69.5.2").unwrap(),
        P69OrganometallicRoute::MultiMetalSeniority
    );
    assert!(p69_organometallic_route("P-69.9").is_err());
}

#[test]
fn p67_p69_direct_review_manifest_lists_every_leaf_section() {
    let crate_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let section_dir = crate_dir.join("../../rules/en/iupac-blue-book-2013-v3/sections/P-06");
    let manifest = fs::read_to_string(section_dir.join("P-67-P-69.direct-review.md")).unwrap();

    let mut missing = Vec::new();
    for entry in fs::read_dir(section_dir).unwrap() {
        let entry = entry.unwrap();
        let file_name = entry.file_name();
        let file_name = file_name.to_string_lossy();
        if !file_name.ends_with(".md") || file_name.ends_with(".rule-atoms.md") {
            continue;
        }
        let section = file_name.trim_end_matches(".md");
        if !section.starts_with("P-67.")
            && !section.starts_with("P-68.")
            && !section.starts_with("P-69.")
        {
            continue;
        }
        if !manifest.contains(&format!("| {section} |")) {
            missing.push(section.to_string());
        }
    }

    assert!(
        missing.is_empty(),
        "direct-review manifest is missing leaf sections: {missing:?}"
    );
}
