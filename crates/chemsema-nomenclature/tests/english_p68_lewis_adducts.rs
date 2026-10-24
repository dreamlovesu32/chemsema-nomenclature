use chemsema_nomenclature::english::{P6816LewisRepresentation, p68_1_6_lewis_representation};
use chemsema_nomenclature::{
    EnglishIupac2013Engine, NameInput, NameKind, NamingLanguage, NamingOptions, NomenclatureEngine,
};

const CANONICAL_NAMES: &[&str] = &[
    "trifluoroborane—water (1/2)",
    "N,N-dimethylmethanamine—trichloroborane (1/1)",
    "(ethylsulfanyl)ethane—methylborane (1/1)",
    "ethane-1,2-diamine—borane (1/2)",
    "ethanamine(N—B2)(N—B4)pentaborane(9) (2/1)",
    "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    "O-methylhydroxylamine(N—B)borane (1/1)",
    "N,N-dimethylphosphoramidous difluoride(P—B)tetraborane(8) (1/1)",
    "N-phenylurea(N′—B)borane (1/1)",
    "2,2′-bipyridine(N1,N1′—B)-10H-phenoxaborin-10-ylium perchlorate",
    "N,N,N′,N′-tetramethylguanidine(N′′—Ga)gallane (1/1)",
    "(N—B)-2-aminoethyl dimethylborinate",
    "(O—B)-2-nitrophenyl borodichloridate",
    "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    "(O—B)-N-[(difluoroboranyl)oxy]-N-nitrosomethanamine",
    "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    "[2(O—B)]bis[(4-oxopent-2-en-2-yl)oxy]boranylium chloride",
    "2,4-di-tert-butyl-6-[({2-[({(N—Ga)-3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)amino]ethyl}imino)methyl]phenol",
    "N1,N2-bis({3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)-2(N—Ga)-ethane-1,2-diamine",
];

const PRINTED_ALIASES: &[(&str, &str)] = &[
    (
        "boron trifluoride—bis(water)",
        "trifluoroborane—water (1/2)",
    ),
    ("trifluoridoboron dihydrate", "trifluoroborane—water (1/2)"),
    (
        "trichlorido(N,N-dimethylmethanamine-κN)boron",
        "N,N-dimethylmethanamine—trichloroborane (1/1)",
    ),
    (
        "[(ethylsulfanyl-κS)ethane]dihydridomethanidoboron",
        "(ethylsulfanyl)ethane—methylborane (1/1)",
    ),
    (
        "2,4-bis(ethanamine-κN)-2,3:2,5:3,4:4,5-tetra-μH-nido-pentaborane(9)",
        "ethanamine(N—B2)(N—B4)pentaborane(9) (2/1)",
    ),
    (
        "μ-(ethane-1,2-diamine-1κN1,2κN2)-bis(trihydridoboron)",
        "ethane-1,2-diamine—borane (1/2)",
    ),
    (
        "(trimethyl)amine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
        "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    ),
    (
        "(N,N-dimethylmethanamine)decahydrido[(methylsulfanyl)methane]dodecaboron",
        "N,N-dimethylmethanamine—(methylsulfanyl)methane—dodecaborane(10) (1/1/1)",
    ),
    (
        "trihydrido(O-methylhydroxylamine-κN)boron",
        "O-methylhydroxylamine(N—B)borane (1/1)",
    ),
    (
        "(N,N-dimethylphosphoramidous difluoride-κP)octahydridotetraboron",
        "N,N-dimethylphosphoramidous difluoride(P—B)tetraborane(8) (1/1)",
    ),
    (
        "trihydrido(N-phenylurea-κN′)boron",
        "N-phenylurea(N′—B)borane (1/1)",
    ),
    (
        "(2,2′-bipyridine-κ2N1,N1′)[2,2′-oxybis(benzen-1-ido-κC1)]boron(1+) perchlorate",
        "2,2′-bipyridine(N1,N1′—B)-10H-phenoxaborin-10-ylium perchlorate",
    ),
    (
        "trihydrido[N,N,N′,N′-tetramethylguanidine-κN′′]gallium",
        "N,N,N′,N′-tetramethylguanidine(N′′—Ga)gallane (1/1)",
    ),
    (
        "(2-amino-κN-ethan-1-olato-κO)dimethanidoboron",
        "(N—B)-2-aminoethyl dimethylborinate",
    ),
    (
        "(O—B)dichloro(2-nitrophenoxy)borane",
        "(O—B)-2-nitrophenyl borodichloridate",
    ),
    (
        "dichlorido(2-nitro-κO-phenolato-κO)boron",
        "(O—B)-2-nitrophenyl borodichloridate",
    ),
    (
        "[3,3′,3′′-nitrilo-κN-tris(propan-1-yl-κC1)]boron",
        "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    ),
    (
        "[3,3′,3′′-nitrilo-κN-tris(propan-1-ido-κC1)]boron",
        "(N—B)-1-aza-5-borabicyclo[3.3.3]undecane",
    ),
    (
        "difluorido(N-nitroso-κO-N-oxido-κO-methanamine)boron",
        "(O—B)-N-[(difluoroboranyl)oxy]-N-nitrosomethanamine",
    ),
    (
        "(N3—B)[2-(1H-benzimidazol-2-yl)phenyl]boronic acid",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "[2-(1H-1,3-benzimidazol-2-yl-κN3)benzen-1-ido-κC1]dihydroxidoboron",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "[2-(1H-benzimidazol-2-yl-κN3)benzen-1-ido-κC1]dihydroxidoboron",
        "(N3—B)[2-(1H-1,3-benzimidazol-2-yl)phenyl]boronic acid",
    ),
    (
        "bis(4-oxo-κO-pent-2-en-2-olato-κO)boron(1+) chloride",
        "[2(O—B)]bis[(4-oxopent-2-en-2-yl)oxy]boranylium chloride",
    ),
    (
        "[2,4-di-tert-butyl-6-{[{2-{[(3,5-di-tert-butyl-2-hydroxyphenyl)methylidene]amino}ethyl}imino-κN]methyl}phenolato-κO]diethanidogallium",
        "2,4-di-tert-butyl-6-[({2-[({(N—Ga)-3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)amino]ethyl}imino)methyl]phenol",
    ),
    (
        "(μ-{2,2′-[ethane-1,2-diylbis(azanylylidene-1κN1:2κN2-methanylylidene)]bis(4,6-di-tert-butylphenolato-1κO:2κO′)})bis[di(ethanido-1κ2C1,2κ2C1)gallium]",
        "N1,N2-bis({3,5-di-tert-butyl-2-[(diethylgallanyl)oxy]phenyl}methylidene)-2(N—Ga)-ethane-1,2-diamine",
    ),
];

#[test]
fn graph_backed_lewis_adduct_names_round_trip_as_non_pin_systematic_names() {
    for name in CANONICAL_NAMES {
        let parsed = parse(name);
        assert_eq!(parsed.canonical_name, *name, "{name}");
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, *name, "{name}");
        assert!(!named.warnings.is_empty(), "{name}");
    }
}

#[test]
fn multiplicative_component_form_canonicalizes_to_the_ratio_form() {
    let parsed = parse("ethane-1,2-diamine—bis(borane)");
    assert_eq!(parsed.canonical_name, "ethane-1,2-diamine—borane (1/2)");
}

#[test]
fn every_printed_coordination_or_functional_alias_canonicalizes() {
    for (alias, canonical) in PRINTED_ALIASES {
        let parsed = parse(alias);
        assert_eq!(parsed.canonical_name, *canonical, "{alias}");
    }
}

#[test]
fn printed_nonpreferred_intramolecular_construction_is_rejected() {
    let error = EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: "(N3—B)-2-(dihydroxyboranyl)phenylbenzimidazole".into(),
            language: NamingLanguage::English,
            kind: None,
        })
        .expect_err("P-68.1.6 printed not-name");
    assert!(matches!(
        error,
        chemsema_nomenclature::NamingFailure::InvalidInput { .. }
    ));
}

#[test]
fn representation_classifier_uses_the_drawn_dative_arrow() {
    let parsed = parse("N,N-dimethylmethanamine—trichloroborane (1/1)");
    assert_eq!(
        p68_1_6_lewis_representation(&parsed.graph, "n", "b").unwrap(),
        P6816LewisRepresentation::Dative
    );
    let water = parse("trifluoroborane—water (1/2)");
    assert_eq!(
        p68_1_6_lewis_representation(&water.graph, "water-o", "b").unwrap(),
        P6816LewisRepresentation::UndefinedAssociation
    );
}

#[test]
fn intermolecular_amine_borane_adducts_are_generated_compositionally() {
    // P-68.1.6.1-.2, PDF pp. 735-736: base—acid order and the 1/1 ratio are
    // coupled to a real donor-to-acceptor connection, not a name-only entry.
    for name in [
        "N,N-dimethylmethanamine—tribromoborane (1/1)",
        "N,N-diethylethanamine—trifluoroborane (1/1)",
        "N,N-diethylethanamine—triiodoborane (1/1)",
        "N,N-dipropylpropan-1-amine—trichloroborane (1/1)",
        "N,N-dibutylbutan-1-amine—tribromoborane (1/1)",
    ] {
        let parsed = parse(name);
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            p68_1_6_lewis_representation(&parsed.graph, "donor", "acceptor").unwrap(),
            P6816LewisRepresentation::Dative
        );
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn undefined_trihaloborane_water_associations_preserve_component_ratios() {
    // P-68.1.6.1-.2, PDF pp. 735-736: water is cited last, ratios are part
    // of the adduct name, and an undefined association has no drawn bond.
    for name in [
        "trichloroborane—water (1/3)",
        "tribromoborane—water (1/1)",
        "triiodoborane—water (1/4)",
    ] {
        let parsed = parse(name);
        assert_eq!(
            p68_1_6_lewis_representation(&parsed.graph, "water-o", "b").unwrap(),
            P6816LewisRepresentation::UndefinedAssociation
        );
        let water = parsed
            .graph
            .components
            .iter()
            .find(|component| component.id == "water")
            .expect("generated hydrate has a water component");
        assert!(name.ends_with(&format!("(1/{})", water.count)));
        let named = EnglishIupac2013Engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Systematic,
                },
            )
            .unwrap_or_else(|error| panic!("failed to name {name}: {error:?}"));
        assert_eq!(named.name, name);
    }
}

#[test]
fn terminal_alkanediamines_generate_two_donor_borane_adducts() {
    // P-68.1.6.2, PDF p. 736: both terminal nitrogens are drawn as donors,
    // and the 1/2 ratio and bis(borane) spellings denote the same graph.
    for (ratio_name, multiplied_name) in [
        (
            "propane-1,3-diamine—borane (1/2)",
            "propane-1,3-diamine—bis(borane)",
        ),
        (
            "icosane-1,20-diamine—borane (1/2)",
            "icosane-1,20-diamine—bis(borane)",
        ),
    ] {
        let ratio = parse(ratio_name);
        let multiplied = parse(multiplied_name);
        assert_eq!(multiplied.canonical_name, ratio_name);
        assert!(ratio.graph.is_isomorphic_to(&multiplied.graph).unwrap());
        for index in 1..=2 {
            assert_eq!(
                p68_1_6_lewis_representation(
                    &ratio.graph,
                    &format!("diamine-n{index}"),
                    &format!("borane-b{index}"),
                )
                .unwrap(),
                P6816LewisRepresentation::Dative
            );
        }
        assert_eq!(
            EnglishIupac2013Engine
                .name_graph(
                    &ratio.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Systematic,
                    },
                )
                .unwrap()
                .name,
            ratio_name
        );
    }
}

fn parse(name: &str) -> chemsema_nomenclature::NameParseResult {
    EnglishIupac2013Engine
        .parse_name(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("failed to parse {name}: {error:?}"))
}
