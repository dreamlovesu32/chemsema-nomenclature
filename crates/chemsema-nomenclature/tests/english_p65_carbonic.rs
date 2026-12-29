use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6521_functional_replacement_uses_the_public_bidirectional_graph_path() {
    // P-65.2.1.1-.4: the selection exercises retained carbamic wording,
    // chalcogen infixes and acid locants, peroxy replacement, =NH
    // replacement, and halide/pseudohalide replacement.
    for (name,smiles) in [
        ("carbamic acid","NC(=O)O"),
        ("carbamothioic O-acid","NC(=S)O"),
        ("carbonodiselenoic Se,Se-acid","[SeH]C(=O)[SeH]"),
        ("carbonodiperoxoic acid","OOC(=O)OO"),
        ("carbonohydrazonic acid","NN=C(O)O"),
        ("carbonochloridic acid","OC(=O)Cl"),
        ("carbonocyanidic acid","OC(=O)C#N"),
        ("carbonoazidic acid","OC(=O)N=[N+]=[N-]"),
        ("carbonisothiocyanatidic acid","OC(=O)N=C=S"),
        ("hydrazinecarboxylic acid","NNC(=O)O"),
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        let independent=chemsema_nomenclature::smiles::parse_smiles(smiles).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&independent).unwrap(),"{name}");
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.split('/').any(|s|s.starts_with("P-65.2.1."))),
            "{name}: {:?}",
            parsed.decisions
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &independent,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn p6521_acyl_and_ylidene_prefixes_keep_distinct_free_valence_topology() {
    for name in [
        "carbonyl",
        "carbonothioyl",
        "carbonohydrazonoyl",
        "carbamothioyl",
        "carbonochloridoyl",
        "carbonocyanidoyl",
        "carbonobromidothioyl",
        "carbonoperoxoyl",
        "oxomethylidene",
        "sulfanylidenemethylidene",
        "iminomethylidene",
        "hydrazinylidenemethylidene",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section.split('/').any(|s|matches!(s,"P-65.2.1.5"|"P-65.2.1.8"))),
            "{name}: {:?}",
            parsed.decisions
        );
        let ports=parsed.graph.free_valence_topology().unwrap().sites;
        let expected=match name {
            "carbonyl"|"carbonothioyl"|"carbonohydrazonoyl"=>vec![1,1],
            _ if name.ends_with("methylidene")=>vec![2],
            _=>vec![1],
        };
        assert_eq!(ports.iter().map(|p|p.order.bond_order()).collect::<Vec<_>>(),expected,"{name}");
        assert!(ports.iter().all(|p|parsed.graph.atoms.iter().any(|a|a.id==p.atom&&a.atomic_number==6)),"{name}");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
    }

    let carbonyl = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "carbonyl".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    let oxomethylidene = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "oxomethylidene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    assert!(
        !carbonyl
            .graph
            .is_isomorphic_to(&oxomethylidene.graph)
            .unwrap()
    );
}
