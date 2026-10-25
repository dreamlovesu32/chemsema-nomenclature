use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

#[test]
fn p6617_all_displayed_pins_are_publicly_bidirectional() {
    for name in [
        "1-(dinitromethyl)hydrazine-1,2-dicarboxamide",
        "N-[({[(acetamidomethyl)nitramido]methyl}nitramido)methyl]prop-2-enamide",
        "2-(1-aminopropan-2-ylidene)hydrazine-1-carboxamide",
        // P-66.1.7 PDF658/P-66.1.1.3.1.1: the only amide uses N,
        // not the former stored N4 answer. Keep this positive obligation;
        // Unsupported does not complete the missing functionalized N join.
        "4-[(2-hydroxyethyl)amino]-N-{2-[(2-hydroxyethyl)amino]ethyl}butanamide",
        "2-amino-N-(2,3-dihydroxypropyl)-N-methylacetamide",
    ] {
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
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
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.1.7")
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-41"))
        );
    }
}

#[test]
fn p6617_linear_amino_hydroxy_amides_inherit_acid_numbering() {
    for (smiles, expected) in [
        ("CC(O)C(N)C(=O)N", "2-amino-3-hydroxybutanamide"),
        ("OCC(O)C(=O)N", "2,3-dihydroxypropanamide"),
        ("NC(CO)C(=O)N", "2-amino-3-hydroxypropanamide"),
    ] {
        let input = chemsema_nomenclature::smiles::parse_smiles(smiles)
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        let named = EnglishIupac2013Engine
            .name_graph(
                &input,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{smiles}: {error:?}"));
        assert_eq!(named.name, expected, "{smiles}");
        let parsed = EnglishIupac2013Engine
            .parse_name(&NameInput {
                name: expected.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert!(parsed.graph.is_isomorphic_to(&input).unwrap());
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-66.1.7")
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section.contains("P-41"))
        );
    }
}

#[test]
fn p6617_composes_n_substituent_prefixes_with_the_acid_derived_parent() {
    // P-66.1.7, PDF p. 658: the fifth example combines carbon-bound amino
    // substitution with two different amide-N substituents. Exercise the
    // general composition rule on a different graph, not another source-name
    // lookup entry.
    let input = chemsema_nomenclature::smiles::parse_smiles("NCC(=O)N(C)CCO").unwrap();
    let named = EnglishIupac2013Engine
        .name_graph(
            &input,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap();
    assert_eq!(named.name, "2-amino-N-(2-hydroxyethyl)-N-methylacetamide");
    let parsed = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: named.name.clone(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
    assert!(parsed.graph.is_isomorphic_to(&input).unwrap());
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-66.1.7")
    );
}
