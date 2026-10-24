use chemsema_nomenclature::english::{
    EnglishHydrocarbonParentAst, parse_hydrocarbon_ast, parse_hydrocarbon_name,
};
use chemsema_nomenclature::graph::*;

#[test]
fn table_1_4_literal_terms_decode_without_changing_chain_sizes() {
    // P-14.2.1/Table1.4 PDF65--66, applied by P-21.2.1 PDF141--142.
    // Literal source-derived words, not words supplied by the tested generator.
    for (name, count) in [
        ("methane", 1),
        ("ethane", 2),
        ("propane", 3),
        ("butane", 4),
        ("icosane", 20),
        ("henicosane", 21),
        ("docosane", 22),
        ("tricosane", 23),
        ("tetracosane", 24),
        ("hentetracontane", 41),
        ("dopentacontane", 52),
        ("undecahectane", 111),
        ("trihexacontatrictane", 363),
        ("hexaoctacontatetractane", 486),
        ("henkillane", 1001),
        ("nonanonacontanonactanonaliane", 9999),
    ] {
        assert_eq!(
            parse_hydrocarbon_ast(name).unwrap().parent,
            EnglishHydrocarbonParentAst::Acyclic { carbons: count },
            "{name}"
        );
    }
}

#[test]
fn numeric_chain_name_constructs_an_independent_literal_graph() {
    // P-21.2.1:21 real C atoms,20 single edges, terminal H3/internal H2.
    let atoms = (0..21)
        .map(|i| AtomV1 {
            id: format!("c{i}"),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if i == 0 || i == 20 { 3 } else { 2 },
        })
        .collect::<Vec<_>>();
    let target = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        components: vec![ComponentV1 {
            id: "chain".into(),
            atoms: atoms.iter().map(|a| a.id.clone()).collect(),
            count: 1,
        }],
        atoms,
        bonds: (0..20)
            .map(|i| BondV1 {
                id: format!("edge{i}"),
                atoms: [format!("c{i}"), format!("c{}", i + 1)],
                kind: BondKind::Single,
                dative_direction: None,
            })
            .collect(),
        stereo: vec![],
        assumptions: vec![],
    };
    assert!(
        parse_hydrocarbon_name("henicosane")
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap()
    );
}

#[test]
fn suffix_and_substituent_ast_survive_the_stem_boundary_change() {
    // P-31/P-29: tokenization must leave suffix and alkyl locants intact.
    let alkene = parse_hydrocarbon_ast("henicos-2-ene").unwrap();
    assert_eq!(
        alkene.parent,
        EnglishHydrocarbonParentAst::Acyclic { carbons: 21 }
    );
    assert_eq!(alkene.double_bonds[0].lower, 2);
    let branched = parse_hydrocarbon_ast("2-methylhenicosane").unwrap();
    assert_eq!(
        branched.parent,
        EnglishHydrocarbonParentAst::Acyclic { carbons: 21 }
    );
    assert_eq!(
        (
            branched.substituents[0].locant,
            branched.substituents[0].carbons
        ),
        (2, 1)
    );
}

#[test]
fn unsupported_words_and_noncanonical_short_forms_do_not_gain_stems() {
    // P-21.2.1 preserves icos; this existing preferred grammar does not
    // silently add a synonym or pretend an unrelated heterocycle is a chain.
    for word in [
        "eicosane",
        "monoane",
        "furane",
        "pyridine",
        "benzofurane",
        "↔",
        "",
    ] {
        assert!(parse_hydrocarbon_ast(word).is_err(), "{word}");
    }
}
