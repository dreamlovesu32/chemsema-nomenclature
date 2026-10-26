use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

fn graph(name: &str, kind: NameKind) -> chemsema_nomenclature::ChemicalGraphV1 {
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
fn p661141_p661142_source_pins_are_publicly_bidirectional() {
    for name in [
        "3-(dimethylcarbamoyl)pentanedioic acid",
        "5-(2-amino-2-oxoethyl)furan-2-carboxylic acid",
        "3-carbamoylnaphthalene-2-carboxylic acid",
        "2-carbamoylbenzoic acid",
        "6-carbamoylnaphthalene-2-sulfonic acid",
        "5-methyl-2-[methyl(phenyl)carbamoyl]benzoic acid",
        "4-amino-3,4-dioxobutanoic acid",
        "2-oxamoylpyridine-3-carboxylic acid",
        "2-(dimethylsulfamoyl)benzene-1-sulfonic acid",
        "methyl 3-(phenylsulfamoyl)propanoate",
        "6-[(methylamino)sulfinyl]naphthalene-2-carboxylic acid",
    ] {
        let parsed = graph(name, NameKind::Preferred);
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed,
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
fn p661141_p661142_general_prefixes_reconstruct_the_pin_graph() {
    for (preferred, general) in [
        (
            "3-(dimethylcarbamoyl)pentanedioic acid",
            "3-[(dimethylamino)carbonyl]pentanedioic acid",
        ),
        (
            "5-(2-amino-2-oxoethyl)furan-2-carboxylic acid",
            "5-(carbamoylmethyl)furan-2-carboxylic acid",
        ),
        (
            "3-carbamoylnaphthalene-2-carboxylic acid",
            "3-(aminocarbonyl)naphthalene-2-carboxylic acid",
        ),
        ("2-carbamoylbenzoic acid", "phthalamic acid"),
        ("4-amino-3,4-dioxobutanoic acid", "oxamoylacetic acid"),
        (
            "2-oxamoylpyridine-3-carboxylic acid",
            "2-(aminooxalyl)pyridine-3-carboxylic acid",
        ),
        (
            "2-(dimethylsulfamoyl)benzene-1-sulfonic acid",
            "2-[(dimethylamino)sulfonyl]benzene-1-sulfonic acid",
        ),
        (
            "methyl 3-(phenylsulfamoyl)propanoate",
            "methyl 3-(anilinosulfonyl)propanoate",
        ),
        (
            "6-[(methylamino)sulfinyl]naphthalene-2-carboxylic acid",
            "6-[(methylamino)sulfinyl]-2-naphthoic acid",
        ),
    ] {
        // P-12.4: direct aromatic and legacy alternating-bond benzene
        // representations preserve the same complete chemical structure.
        assert!(chemsema_nomenclature::chemistry::same_benzene_core_representation(
            &graph(preferred, NameKind::Preferred),&graph(general, NameKind::Systematic)
        ).unwrap(),"{preferred} / {general}");
    }
}

#[test]
fn p661141_p661142_generated_acyl_fragments_are_publicly_bidirectional() {
    // P-66.1.1.4.1-.2 enumerates both carbon/oxalyl methods and every
    // sulfur, selenium, and tellurium oxidation-state analogue.  One table
    // drives the same public parse/name/isomorphism contract for each member.
    for (preferred, general) in [
        ("carbamoyl", "aminocarbonyl"),
        ("oxamoyl", "aminooxalyl"),
        ("sulfamoyl", "aminosulfonyl"),
        ("aminosulfinyl", "aminosulfinyl"),
        ("aminoselenonyl", "aminoselenonyl"),
        ("aminoseleninyl", "aminoseleninyl"),
        ("aminotelluronyl", "aminotelluronyl"),
        ("aminotellurinyl", "aminotellurinyl"),
    ] {
        let preferred_graph = graph(preferred, NameKind::Preferred);
        let preferred_named = EnglishIupac2013Engine
            .name_graph(
                &preferred_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap_or_else(|error| panic!("{preferred}: {error:?}"));
        assert_eq!(preferred_named.name, preferred);

        let general_graph = graph(general, NameKind::Systematic);
        let general_named = EnglishIupac2013Engine
            .name_graph(
                &general_graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("{general}: {error:?}"));
        // P-12.1/.3: a general request permits a PIN too. A shared
        // preferred acyl operation need not manufacture a non-PIN synonym.
        // The explicit general source above must still preserve its graph.
        assert!(general_named.name==general||general_named.name==preferred,"{general}: {}",general_named.name);
        assert!(
            preferred_graph.is_isomorphic_to(&general_graph).unwrap(),
            "{preferred} / {general} reconstructed different fragment graphs: preferred={preferred_graph:?}; general={general_graph:?}"
        );
    }
}
