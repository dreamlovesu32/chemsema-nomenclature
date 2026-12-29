use chemsema_nomenclature::english::{name_p62_amine, parse_p62_amine};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure,
    structure_to_name,
};

#[test]
fn p62_2_3_amino_prefix_carboxylic_acid_slice_is_bidirectional() {
    assert_p62_2_3_roundtrip("3-aminopropanoic acid");
}

#[test]
fn p62_2_3_source_examples_are_bidirectional() {
    for name in [
        "2-(aminomethyl)propane-1,3-diamine",
        "3-anilinobenzoic acid",
        "3-(N-methylanilino)phenol",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "4,4-bis(methylamino)butanoic acid",
    ] {
        assert_p62_2_3_roundtrip(name);
    }
}

#[test]
fn p62_2_3_rejects_azanyl_general_alternative_in_preferred_slice() {
    assert!(parse_p62_amine("3-azanylpropanoic acid").is_err());
    assert!(parse_p62_amine("2-aminopropanoic acid").is_err());
    assert!(parse_p62_amine("2-(azanylmethyl)propane-1,3-diamine").is_err());
    assert!(parse_p62_amine("3-(phenylamino)benzoic acid").is_err());
    assert!(parse_p62_amine("3-[methyl(phenyl)amino]phenol").is_err());
    assert!(parse_p62_amine("3-amino-2-thioxo-1,3-thiazolidin-4-one").is_err());
    assert!(parse_p62_amine("4,4-bis(methylazanyl)butanoic acid").is_err());
    assert!(parse_p62_amine("(disilylamino)acetic acid").is_err());
    assert!(parse_p62_amine("(disilylazanyl)acetic acid").is_err());
    assert!(parse_p62_amine("(disilazan-2-yl)acetic acid").is_err());
    assert!(parse_p62_amine("(silylamino)silyl").is_err());
    assert!(parse_p62_amine("(silylazanyl)silyl").is_err());
    assert!(parse_p62_amine("disilazan-1-yl").is_err());
}

#[test]
fn p62_2_3_amino_prefix_structure_to_name_is_storage_order_invariant() {
    let graph = parse_p62_amine("3-aminopropanoic acid").unwrap().graph;
    let reordered = reversed_storage_order(graph.clone());
    assert!(graph.is_isomorphic_to(&reordered).unwrap());
    assert_eq!(
        name_p62_amine(&reordered).unwrap().name,
        "3-aminopropanoic acid"
    );
}

#[test]
fn p62_2_3_strict_evidence_v2_exercises_public_and_domain_symbols() {
    for name in [
        "3-aminopropanoic acid",
        "2-(aminomethyl)propane-1,3-diamine",
        "3-anilinobenzoic acid",
        "3-(N-methylanilino)phenol",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "4,4-bis(methylamino)butanoic acid",
    ] {
        let parsed_direct = parse_p62_amine(name).unwrap();
        let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
        assert_eq!(named_direct.name, name);
        assert!(
            named_direct
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-62.2.3")
        );

        let parsed_public = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert!(
            parsed_public
                .graph
                .is_isomorphic_to(&parsed_direct.graph)
                .unwrap()
        );

        let named_public = structure_to_name(
            &parsed_public.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
        assert_eq!(named_public.name, name);

        let reordered = reversed_storage_order(parsed_direct.graph.clone());
        assert!(reordered.is_isomorphic_to(&parsed_direct.graph).unwrap());
        assert_eq!(name_p62_amine(&reordered).unwrap().name, name);
    }

    for rejected in [
        "3-azanylpropanoic acid",
        "3-(phenylamino)benzoic acid",
        "3-[methyl(phenyl)amino]phenol",
        "(disilylazanyl)acetic acid",
    ] {
        assert!(parse_p62_amine(rejected).is_err());
    }
}

fn assert_p62_2_3_roundtrip(name: &str) {
    let parsed_direct = parse_p62_amine(name).unwrap();
    assert_eq!(parsed_direct.canonical_name, name);

    let named_direct = name_p62_amine(&parsed_direct.graph).unwrap();
    assert_eq!(named_direct.name, name);
    assert!(
        named_direct
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-62.2.3")
    );
    validate_decision_trace(&named_direct.decisions).unwrap();

    let parsed_public = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed_public.canonical_name, name);
    assert!(
        parsed_public
            .graph
            .is_isomorphic_to(&parsed_direct.graph)
            .unwrap()
    );

    let named_public = structure_to_name(
        &parsed_public.graph,
        &NamingOptions {
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
        },
    )
    .unwrap();
    assert_eq!(named_public.name, name);
}

fn reversed_storage_order(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.atoms.reverse();
    graph.bonds.reverse();
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}

// P-62.2.3 p.514 prints three permitted spellings without a PIN label.
// Preserve both SiH3 branches through the shared N residue grammar.
#[test]
fn terminal_silicon_children_preserve_each_actual_nitrogen_bond() {
    use chemsema_nomenclature::{analyze_name, smiles, english::general::NameDesignation as D};
    for (sm, retained, amino, azanyl) in [
        ("O=C(O)CN([SiH3])[SiH3]", "N,N-disilylglycine", "(disilylamino)acetic acid", "(disilylazanyl)acetic acid"),
        ("O=C(O)CN[SiH3]", "N-silylglycine", "(silylamino)acetic acid", "(silylazanyl)acetic acid"),
        ("O=C(O)CN(C)[SiH3]", "N-methyl-N-silylglycine", "[methyl(silyl)amino]acetic acid", "[methyl(silyl)azanyl]acetic acid"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_left(2);
        g.bonds.reverse();
        let opts=NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
        assert!(structure_to_name(&g,&opts).is_err(),"{sm}");
        assert!(name_p62_amine(&g).is_err());
        let named=structure_to_name(&g,&NamingOptions {kind:NameKind::Retained,..opts}).unwrap_or_else(|err|panic!("{sm}: {err:?}"));
        assert_eq!(named.name,retained);
        assert_eq!(named.iupac_designation(),Some(D::RetainedGeneral));
        for (source,d) in [(retained,D::RetainedGeneral),(amino,D::GeneralSystematic),(azanyl,D::GeneralSystematic)] {
            let input=NameInput { name:source.into(),language:opts.language,kind:Some(NameKind::Systematic) };
            let a=analyze_name(&input,&Default::default()).unwrap_or_else(|err|panic!("{source}: {err:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(),"{source}");
            assert_eq!(a.supplied.designation,Some(d),"{source}");
            assert!(a.input_requirement.is_ok(),"{source} {:?}",a.input_requirement);
            assert!(a.supplied.check(Some(NameKind::Preferred)).is_err());
            assert!(parse_p62_amine(source).is_err());
        }
    }
    let wrong=smiles::parse_smiles("O=C(O)CN[SiH2][SiH3]").unwrap();
    assert!(chemsema_nomenclature::english::plan::plan_organic_graph(&wrong).unwrap().is_none());
}

#[test]
fn mapped_silicon_children_below_a_ring_nitrile_use_the_actual_locants() {
    use chemsema_nomenclature::{analyze_name, smiles, english::{general::NameDesignation as D,plan::plan_organic_graph}};
    for (sm, locant, parent) in [
        ("N#CC1CCC(N([SiH3])[SiH3])CC1",4,"cyclohexane"),
        ("N#CC1CC(N([SiH3])[SiH3])CC1",3,"cyclopentane"),
        ("N#CC1C(N([SiH3])[SiH3])CCCC1",2,"cyclohexane"),
    ] {
        let mut g=smiles::parse_smiles(sm).unwrap();
        g.atoms.rotate_right(3);
        g.bonds.reverse();
        let preferred=format!("{locant}-(disilylamino){parent}-1-carbonitrile");
        let general=format!("{locant}-[bis(silanyl)amino]{parent}-1-carbonitrile");
        let plan=plan_organic_graph(&g).unwrap().unwrap_or_else(||panic!("{sm}"));
        assert_eq!(plan.structure.unwrap().render().unwrap().name,preferred);
        let opts=NamingOptions { language:NamingLanguage::English, kind:NameKind::Preferred };
        assert_eq!(structure_to_name(&g,&opts).unwrap().name,preferred);
        use chemsema_nomenclature::english::{name_p68_2_group14_systematic,parse_p68_2_group14};
        assert_eq!(name_p68_2_group14_systematic(&g).unwrap().name,general);
        for (name,d) in [(preferred,D::Preferred),(general,D::GeneralSystematic)] {
            let direct=parse_p68_2_group14(&name).unwrap();
            assert!(direct.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(direct.canonical_name,name);
            let input=NameInput {name,language:opts.language,kind:Some(NameKind::Systematic)};
            let a=analyze_name(&input,&Default::default()).unwrap_or_else(|err|panic!("{input:?} {err:?}"));
            assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
            assert_eq!(a.supplied.designation,Some(d),"{input:?}");
            assert!(a.input_requirement.is_ok(),"{input:?}");
            assert_eq!(a.supplied.check(Some(NameKind::Preferred)).is_ok(),d==D::Preferred);
        }
    }
}
