use chemsema_nomenclature::english::parse_hydrocarbon_name;
use chemsema_nomenclature::english::specialized::*;

fn roundtrip(parent: &str, locant: usize, suffix: SimpleSuffix, expected: &str) {
    let ast = SimpleSuffixNameAst {
        parent: parent.into(),
        locant,
        suffix,
    };
    assert_eq!(ast.render().unwrap(), expected);
    let graph = ast.to_graph().unwrap();
    let (named_ast, name) = name_simple_suffix_graph(&graph, suffix).unwrap();
    assert_eq!(name, expected);
    assert_eq!(named_ast, ast);
    let parsed = parse_simple_suffix_name(expected, suffix).unwrap();
    assert!(parsed.graph.is_isomorphic_to(&graph).unwrap());
}

#[test]
fn ketone_graph_name_graph_roundtrip_p_64() {
    roundtrip("butane", 2, SimpleSuffix::Ketone, "butan-2-one");
}

#[test]
fn carboxylic_acid_graph_name_graph_roundtrip_p_65() {
    roundtrip("ethane", 1, SimpleSuffix::CarboxylicAcid, "ethanoic acid");
}

#[test]
fn carboxamide_graph_name_graph_roundtrip_p_66() {
    roundtrip("hexane", 1, SimpleSuffix::Carboxamide, "hexanamide");
}

#[test]
fn nitrile_graph_name_graph_roundtrip_p_66() {
    roundtrip("hexane", 1, SimpleSuffix::Nitrile, "hexanenitrile");
}

#[test]
fn formonitrile_is_the_p_66_5_1_one_carbon_pin() {
    // Blue Book 2013 V3 P-66.5.1 gives HCN the preferred name formonitrile;
    // methanenitrile remains a systematic comparison synonym, not the PIN.
    roundtrip("methane", 1, SimpleSuffix::Nitrile, "formonitrile");
    assert!(parse_simple_suffix_name("methanenitrile", SimpleSuffix::Nitrile).is_err());
}

#[test]
fn aldehyde_graph_name_graph_roundtrip_p_66() {
    roundtrip("pentane", 1, SimpleSuffix::Aldehyde, "pentanal");
}

#[test]
fn radical_graph_name_graph_roundtrip_p_71() {
    roundtrip("propane", 2, SimpleSuffix::RadicalYl, "propan-2-yl");
}

#[test]
fn anion_graph_name_graph_roundtrip_p_72() {
    roundtrip("methane", 1, SimpleSuffix::AnionIde, "methanide");
}

#[test]
fn ketone_rejects_a_terminal_carbon_without_two_hydrogens() {
    let parent = parse_hydrocarbon_name("propane").unwrap().graph;
    let err = apply_simple_suffix(&parent, 2, SimpleSuffix::CarboxylicAcid).unwrap_err();
    assert!(err.contains("enough removable hydrogens"));
}

#[test]
fn parser_rejects_wrong_suffix_family() {
    assert!(parse_simple_suffix_name("hexanamide", SimpleSuffix::Nitrile).is_err());
}

#[test]
fn suffix_naming_does_not_treat_atom_ids_as_locants() {
    let ast = SimpleSuffixNameAst {
        parent: "butane".into(),
        locant: 2,
        suffix: SimpleSuffix::Ketone,
    };
    let mut graph = ast.to_graph().unwrap();
    let atom_count = graph.atoms.len();
    for (index, atom) in graph.atoms.iter_mut().enumerate() {
        atom.id = format!("x{}", atom_count - index);
    }
    let old_to_new = [
        ("a1", "x5"),
        ("a2", "x4"),
        ("a3", "x3"),
        ("a4", "x2"),
        ("a5", "x1"),
    ];
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = old_to_new
                .iter()
                .find(|(old, _)| endpoint == old)
                .unwrap()
                .1
                .into();
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        name_simple_suffix_graph(&graph, SimpleSuffix::Ketone)
            .unwrap()
            .1,
        "butan-2-one"
    );
}
