use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn parse(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .graph
}

#[test]
fn p65634_all_preferred_source_names_are_publicly_bidirectional() {
    for name in [
        "trimethylsilyl acetate",
        "trimethylsilyl propanoate",
        "trimethylgermyl butanoate",
        "trimethylstannyl pentanoate",
        "trimethylplumbyl hexanoate",
        "S-(trimethylgermyl) ethanesulfonothioate",
        "borinan-1-yl acetate",
        "phosphinan-1-yl benzoate",
        // Conflicting V3 pair checked independently below.
        "acetic phosphinous anhydride",
        "1-[(dimethylamino)oxy]ethan-1-one",
        "acetic dimethylphosphinous anhydride",
        "[1-(methylperoxy)sulfanyl]butan-1-one",
    ] {
        let graph = parse(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.starts_with("P-65.6.3.4")),
            "{name}: {:?}",named.decisions.iter().map(|d|d.source_section.as_str()).collect::<Vec<_>>()
        );
    }
}

#[test]
fn p656341_hydroxylamine_general_name_shares_the_preferred_graph() {
    let preferred = parse("1-[(dimethylamino)oxy]ethan-1-one", NameKind::Preferred);
    let general = parse("O-acetyl-N,N-dimethylhydroxylamine", NameKind::Systematic);
    assert!(preferred.is_isomorphic_to(&general).unwrap());
}

#[test]
fn p656342_group16_ester_like_name_is_rejected() {
    assert!(
        EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: "S-methylperoxyl butanethioate".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err()
    );
}

#[test]
fn boric_bridge_multiplicity_conflict_is_not_a_route_order_choice() {
    use chemsema_nomenclature::{smiles,name_to_structure,structure_to_name,NamingFailure};
    let mut g=smiles::parse_smiles("CC(=O)OB(OC(C)=O)OC(C)=O").unwrap();
    g.atoms.rotate_left(4);
    g.bonds.reverse();
    let mut options=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    assert!(matches!(structure_to_name(&g,&options),Err(NamingFailure::Unresolved{..})));
    options.kind=NameKind::Systematic;
    let named=structure_to_name(&g,&options).unwrap();
    assert_eq!(named.kind,NameKind::Systematic);
    assert_eq!(named.name,"acetic boric trianhydride");
    for name in ["acetic boric trianhydride","triacetic boric trianhydride"] {
        let mut input=NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        assert!(name_to_structure(&input).unwrap().graph.is_isomorphic_to(&g).unwrap());
        input.kind=Some(NameKind::Preferred);
        assert!(matches!(name_to_structure(&input),Err(NamingFailure::Unresolved{..})));
    }
}

#[test]
fn neutral_bridge_class_keeps_acid_identity_and_multiplicity() {
    use chemsema_nomenclature::{smiles,structure_to_name,name_to_structure};
    let opt=NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred};
    for (sm,name) in [
        ("CCC(=O)OB(OC(=O)CC)OC(=O)CC","boric propanoic trianhydride"),
        ("CC(=O)OP(=O)(OC(=O)C)OC(=O)C","acetic phosphoric trianhydride"),
        ("CC(=O)OS(=O)(=O)OC(=O)C","acetic sulfuric dianhydride"),
    ] {
        let g=smiles::parse_smiles(sm).unwrap();
        assert_eq!(structure_to_name(&g,&opt).unwrap().name,name);
        assert!(parse(name,NameKind::Preferred).is_isomorphic_to(&g).unwrap());
    }
    let mixed=smiles::parse_smiles("CCC(=O)OB(OC(=O)C)OC(=O)C").unwrap();
    assert!(chemsema_nomenclature::english::name_p67_1_3_mixed_anhydride(&mixed).is_err());
    for name in ["acetic boric dianhydride","triacetic phosphoric trianhydride","boric triacetic trianhydride"] {
        assert!(name_to_structure(&NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Preferred)}).is_err());
    }
}
