use chemsema_nomenclature::english::advanced::{
    FreeValence, P5711ParentHydrideKind, P5711ParentHydridePrefixStyle,
    P5712RetainedPreferredPrefix, PrimeLocant, RetainedSubstituentPrefixStatus, SubstituentPrefix,
    p57_1_1_parent_hydride_prefix_style, p57_1_1_preferred_prefix,
    p57_1_2_retained_preferred_prefix, retained_substituent_prefix_status,
    validate_p57_1_2_retained_preferred_prefix_use,
};

fn prefix(parent: &str, locant: usize, free_valence: FreeValence) -> SubstituentPrefix {
    SubstituentPrefix {
        parent: parent.into(),
        free_valence_locants: vec![PrimeLocant::new(locant, 0).expect("one-based locant")],
        free_valence,
        substituents: Vec::new(),
    }
}

#[test]
fn evidence_v2_p_57_1_1_selects_alkyl_alkanyl_and_methylene_prefix_styles() {
    let section = "P-57.1.1";
    let p57_locant: PrimeLocant = PrimeLocant::new(1, 0).expect(section);
    assert_eq!(p57_locant.number, 1);
    let methanyl: SubstituentPrefix = prefix("methan", 1, FreeValence::Yl);
    let phosphanyl: SubstituentPrefix = prefix("phosphan", 1, FreeValence::Yl);
    let propan_2_yl: SubstituentPrefix = prefix("propan-2-", 2, FreeValence::Yl);
    let methanylidene: SubstituentPrefix = prefix("methan", 1, FreeValence::Ylidene);

    assert_eq!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::Carbon,
            &methanyl.free_valence_locants,
            methanyl.free_valence,
            true,
            false,
        ),
        Ok(P5711ParentHydridePrefixStyle::AlkylType),
        "{section}: carbon position-1 prefixes use alkyl type"
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanyl, P5711ParentHydrideKind::Carbon, true, false),
        Ok("methyl".into())
    );
    assert_eq!(
        p57_1_1_preferred_prefix(
            &phosphanyl,
            P5711ParentHydrideKind::OtherMononuclear,
            true,
            false,
        ),
        Ok("phosphanyl".into()),
        "{section}: other mononuclear hydrides keep alkanyl type"
    );
    assert_eq!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::AcyclicHydrocarbon,
            &propan_2_yl.free_valence_locants,
            propan_2_yl.free_valence,
            true,
            false,
        ),
        Ok(P5711ParentHydridePrefixStyle::AlkanylType)
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanylidene, P5711ParentHydrideKind::Carbon, true, false,),
        Ok("methylene".into()),
        "{section}: methylene is retained unless it would create a carbon chain"
    );
    assert_eq!(
        p57_1_1_preferred_prefix(&methanylidene, P5711ParentHydrideKind::Carbon, true, true,),
        Ok("methylidene".into())
    );
    assert!(
        p57_1_1_parent_hydride_prefix_style(
            P5711ParentHydrideKind::Carbon,
            &[],
            FreeValence::Yl,
            true,
            false,
        )
        .is_err()
    );
}

#[test]
fn evidence_v2_p_57_1_2_registers_retained_preferred_prefixes_without_substitution() {
    let section = "P-57.1.2";
    let benzyl: P5712RetainedPreferredPrefix =
        p57_1_2_retained_preferred_prefix("benzyl").expect(section);
    assert_eq!(benzyl.name(), "benzyl");
    assert_eq!(benzyl.systematic_alternative(), "phenylmethyl");
    assert_eq!(
        p57_1_2_retained_preferred_prefix("tert-butyl"),
        Ok(P5712RetainedPreferredPrefix::TertButyl)
    );
    assert_eq!(
        p57_1_2_retained_preferred_prefix("benzylidene"),
        Ok(P5712RetainedPreferredPrefix::Benzylidene)
    );
    assert_eq!(
        p57_1_2_retained_preferred_prefix("benzylidyne"),
        Ok(P5712RetainedPreferredPrefix::Benzylidyne)
    );
    assert_eq!(
        validate_p57_1_2_retained_preferred_prefix_use("benzyl", false),
        Ok(P5712RetainedPreferredPrefix::Benzyl)
    );
    assert!(
        validate_p57_1_2_retained_preferred_prefix_use("benzyl", true).is_err(),
        "{section}: substituted retained benzyl names are not recommended as preferred prefixes"
    );
    assert_eq!(
        retained_substituent_prefix_status("benzylidyne"),
        Ok(RetainedSubstituentPrefixStatus::Preferred)
    );
    assert!(p57_1_2_retained_preferred_prefix("isopropyl").is_err());
}
