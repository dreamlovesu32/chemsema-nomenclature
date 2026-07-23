use chemsema_nomenclature::english::advanced::{
    FullereneGraphOperation, FullereneNameClass, FullereneNumbering, FullereneOperation,
    FullereneOperationKind, FullereneParent, FullereneRingAddition, FullereneRingAdditionKind,
    PrimeLocant, ReplacementPrefix, apply_fullerene_graph_operation, classify_fullerene_name,
    fullerene_trivial_name, preferred_fullerene_parent_name, render_modified_fullerene,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn verified(section: &str, slug: &str) {
    let record = rule_record(&format!("en.iupac2013.{slug}")).unwrap();
    assert_eq!(record.source_section, section);
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);
}

fn c60() -> FullereneParent {
    FullereneParent {
        carbon_atoms: 60,
        point_group: "Ih".into(),
        point_group_environment: None,
        ring_sizes: vec![5, 6],
        saturated: false,
    }
}

fn locant(number: usize) -> PrimeLocant {
    PrimeLocant::new(number, 0).unwrap()
}

fn assert_public_graph_invariants() {
    let graph = parse_smiles("CCCCCC").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "hexane");
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        named.name
    );
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options).unwrap().name,
        named.name
    );
}

#[test]
fn evidence_v2_p_27_0() {
    // P-27.0 introduces fullerene parent names as cage-size, point-group, ring-size and suffix
    // data; all four fields must survive render/parse.
    verified("P-27.0", "p27.0");
    let parent = c60();
    let name = FullereneParent::render(&parent).unwrap();
    assert_eq!(name, "(C60-Ih)[5,6]fullerene");
    assert_eq!(FullereneParent::parse(&name).unwrap(), parent);
    assert!(FullereneParent::parse("(C19-Ih)[5,6]fullerene").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_1_1() {
    // P-27.1.1 defines fullerenes as unsaturated cage parents.
    verified("P-27.1.1", "p27.1.1");
    let parent = c60();
    assert!(!parent.saturated);
    assert!(FullereneParent::validate(&parent).is_ok());
    assert!(
        FullereneParent::render(&parent)
            .unwrap()
            .ends_with("fullerene")
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_1_2() {
    // P-27.1.2 distinguishes fulleranes by saturated parent suffix and state.
    verified("P-27.1.2", "p27.1.2");
    let mut parent = c60();
    parent.saturated = true;
    let name = FullereneParent::render(&parent).unwrap();
    assert_eq!(name, "(C60-Ih)[5,6]fullerane");
    assert!(FullereneParent::parse(&name).unwrap().saturated);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_1_3() {
    // P-27.1.3 keeps fulleroid-like modified cage operations separate from the base parent.
    verified("P-27.1.3", "p27.1.3");
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Homo,
        locants: vec![locant(1), locant(9)],
        multiplicity: 1,
    };
    let modified = render_modified_fullerene(&c60(), &[operation], &[]).unwrap();
    assert!(modified.starts_with("1,9-homo"));
    assert!(modified.ends_with("[5,6]fullerene"));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_2_1() {
    // P-27.2.1 systematic names are the parseable Cn-point-group-ring-size parent forms.
    verified("P-27.2.1", "p27.2.1");
    let systematic = FullereneParent::render(&c60()).unwrap();
    assert_eq!(systematic, "(C60-Ih)[5,6]fullerene");
    assert_eq!(
        FullereneParent::parse(&systematic).unwrap().carbon_atoms,
        60
    );
    assert!(FullereneParent::parse("C60 fullerene").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_2_2() {
    // P-27.2.2 records trivial fullerene names separately from systematic parent names.
    verified("P-27.2.2", "p27.2.2");
    let parent = c60();
    assert_eq!(
        fullerene_trivial_name(&parent),
        Some("buckminsterfullerene")
    );
    assert_eq!(
        classify_fullerene_name(&parent, "buckminsterfullerene").unwrap(),
        FullereneNameClass::Trivial
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_2_3() {
    // P-27.2.3 keeps the preferred IUPAC fullerene name distinct from a trivial name.
    verified("P-27.2.3", "p27.2.3");
    let parent = c60();
    let preferred = preferred_fullerene_parent_name(&parent).unwrap();
    assert_eq!(preferred, "(C60-Ih)[5,6]fullerene");
    assert_eq!(
        classify_fullerene_name(&parent, &preferred).unwrap(),
        FullereneNameClass::Preferred
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_3() {
    // P-27.3 numbering requires one unique locant for every fullerene cage atom.
    verified("P-27.3", "p27.3");
    let numbering = FullereneNumbering {
        carbon_atoms: 60,
        locants: (1..=60).collect(),
    };
    assert_eq!(FullereneNumbering::highest_locant(&numbering).unwrap(), 60);
    let duplicate = FullereneNumbering {
        carbon_atoms: 60,
        locants: vec![1; 60],
    };
    assert!(FullereneNumbering::validate(&duplicate).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_0() {
    // P-27.4.0 introduces structure-modifying operations and their ordered composition.
    verified("P-27.4.0", "p27.4.0");
    let homo = FullereneOperation {
        kind: FullereneOperationKind::Homo,
        locants: vec![locant(1), locant(2)],
        multiplicity: 1,
    };
    let nor = FullereneOperation {
        kind: FullereneOperationKind::Nor,
        locants: vec![locant(3)],
        multiplicity: 1,
    };
    let modified = render_modified_fullerene(&c60(), &[nor, homo], &[]).unwrap();
    assert!(modified.contains("homo"));
    assert!(modified.contains("nor"));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_1() {
    // P-27.4.1 homofullerene operation inserts a skeletal atom across a cage bond.
    verified("P-27.4.1", "p27.4.1");
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Homo,
        locants: vec![locant(1), locant(2)],
        multiplicity: 1,
    };
    assert_eq!(
        FullereneOperation::parse(&operation.render().unwrap()).unwrap(),
        operation
    );
    let graph = parse_smiles("C1CCCCC1").unwrap();
    let edited = apply_fullerene_graph_operation(
        &graph,
        &FullereneGraphOperation::Homo {
            bond: ["a1".into(), "a2".into()],
        },
    )
    .unwrap();
    assert_eq!(edited.atoms.len(), graph.atoms.len() + 1);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_2() {
    // P-27.4.2 norfullerene operation removes a skeletal atom and restores neighboring hydrogens.
    verified("P-27.4.2", "p27.4.2");
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Nor,
        locants: vec![locant(1)],
        multiplicity: 1,
    };
    assert_eq!(
        FullereneOperation::parse(&operation.render().unwrap()).unwrap(),
        operation
    );
    let graph = parse_smiles("C1CCCCC1").unwrap();
    let edited = apply_fullerene_graph_operation(
        &graph,
        &FullereneGraphOperation::Nor { atom: "a1".into() },
    )
    .unwrap();
    assert_eq!(edited.atoms.len(), graph.atoms.len() - 1);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_3() {
    // P-27.4.3 secofullerene operation cleaves a cage bond without deleting the endpoint atoms.
    verified("P-27.4.3", "p27.4.3");
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Seco,
        locants: vec![locant(1), locant(2)],
        multiplicity: 1,
    };
    assert_eq!(
        FullereneOperation::parse(&operation.render().unwrap()).unwrap(),
        operation
    );
    let graph = parse_smiles("C1CCCCC1").unwrap();
    let edited = apply_fullerene_graph_operation(
        &graph,
        &FullereneGraphOperation::Seco {
            bond: ["a1".into(), "a2".into()],
        },
    )
    .unwrap();
    assert_eq!(edited.bonds.len(), graph.bonds.len() - 1);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_4() {
    // P-27.4.4 cyclofullerene operation adds a bond between nonadjacent cage atoms.
    verified("P-27.4.4", "p27.4.4");
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Cyclo,
        locants: vec![locant(1), locant(3)],
        multiplicity: 1,
    };
    assert_eq!(
        FullereneOperation::parse(&operation.render().unwrap()).unwrap(),
        operation
    );
    let graph = parse_smiles("C1CCCCC1").unwrap();
    let edited = apply_fullerene_graph_operation(
        &graph,
        &FullereneGraphOperation::Cyclo {
            atoms: ["a1".into(), "a3".into()],
        },
    )
    .unwrap();
    assert_eq!(edited.bonds.len(), graph.bonds.len() + 1);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_4_5() {
    // P-27.4.5 combines multiple structure-modifying operations without losing operation identity.
    verified("P-27.4.5", "p27.4.5");
    let operations = [
        FullereneOperation {
            kind: FullereneOperationKind::Seco,
            locants: vec![locant(4), locant(5)],
            multiplicity: 1,
        },
        FullereneOperation {
            kind: FullereneOperationKind::Homo,
            locants: vec![locant(1), locant(2)],
            multiplicity: 1,
        },
    ];
    let modified = render_modified_fullerene(&c60(), &operations, &[]).unwrap();
    assert!(modified.contains("homo"));
    assert!(modified.contains("seco"));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_5_1() {
    // P-27.5.1 skeletal replacement records the heteroatom locant and edits the cage atom type.
    verified("P-27.5.1", "p27.5.1");
    let replacement = ReplacementPrefix {
        locant: PrimeLocant::new(1, 0).unwrap(),
        prefix: "aza".into(),
    };
    let name = render_modified_fullerene(&c60(), &[], &[replacement]).unwrap();
    assert!(name.starts_with("1-aza-"));
    let graph = parse_smiles("C1CCCCC1").unwrap();
    let edited = apply_fullerene_graph_operation(
        &graph,
        &FullereneGraphOperation::Replace {
            atom: "a1".into(),
            atomic_number: 7,
        },
    )
    .unwrap();
    assert_eq!(
        edited
            .atoms
            .iter()
            .find(|atom| atom.id == "a1")
            .unwrap()
            .atomic_number,
        7
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_5_2() {
    // P-27.5.2 orders skeletal replacement terms with homo/nor/seco/cyclo modifiers.
    verified("P-27.5.2", "p27.5.2");
    let replacement = ReplacementPrefix {
        locant: PrimeLocant::new(1, 0).unwrap(),
        prefix: "aza".into(),
    };
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Homo,
        locants: vec![locant(2), locant(3)],
        multiplicity: 1,
    };
    let name = render_modified_fullerene(&c60(), &[operation], &[replacement]).unwrap();
    assert!(name.starts_with("1-aza-2,3-homo"));
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_6_1() {
    // P-27.6.1 ortho-fused fullerene additions keep fullerene locants and attached ring name.
    verified("P-27.6.1", "p27.6.1");
    let addition = FullereneRingAddition {
        kind: FullereneRingAdditionKind::OrthoFused,
        fullerene_locants: vec![locant(1), locant(2)],
        attached_name: "benzene".into(),
    };
    let rendered = FullereneRingAddition::render(&addition).unwrap();
    assert_eq!(rendered, "1,2-fused-benzene");
    assert_eq!(FullereneRingAddition::parse(&rendered).unwrap(), addition);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_6_2() {
    // P-27.6.2 bridged fullerenes are a distinct ring-addition class, not a fused synonym.
    verified("P-27.6.2", "p27.6.2");
    let addition = FullereneRingAddition {
        kind: FullereneRingAdditionKind::Bridged,
        fullerene_locants: vec![locant(1), locant(4)],
        attached_name: "methano".into(),
    };
    let rendered = FullereneRingAddition::render(&addition).unwrap();
    assert_eq!(rendered, "1,4-bridged-methano");
    assert_eq!(
        FullereneRingAddition::parse(&rendered).unwrap().kind,
        FullereneRingAdditionKind::Bridged
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_6_3() {
    // P-27.6.3 spiro fullerenes use a separate spiro ring-addition class.
    verified("P-27.6.3", "p27.6.3");
    let addition = FullereneRingAddition {
        kind: FullereneRingAdditionKind::Spiro,
        fullerene_locants: vec![locant(6)],
        attached_name: "cyclopropane".into(),
    };
    let rendered = FullereneRingAddition::render(&addition).unwrap();
    assert_eq!(rendered, "6-spiro-cyclopropane");
    assert_eq!(
        FullereneRingAddition::parse(&rendered).unwrap().kind,
        FullereneRingAdditionKind::Spiro
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_27_7() {
    // P-27.7 boundary: other fullerene aspects must compose parent identity, operation modifiers,
    // replacement prefixes and name-class separation without silently accepting unknown names.
    verified("P-27.7", "p27.7");
    let parent = c60();
    let operation = FullereneOperation {
        kind: FullereneOperationKind::Cyclo,
        locants: vec![locant(1), locant(3)],
        multiplicity: 1,
    };
    let replacement = ReplacementPrefix {
        locant: PrimeLocant::new(2, 0).unwrap(),
        prefix: "oxa".into(),
    };
    let modified = render_modified_fullerene(&parent, &[operation], &[replacement]).unwrap();
    assert!(modified.starts_with("2-oxa-1,3-cyclo"));
    assert!(classify_fullerene_name(&parent, "unregistered fullerene").is_err());
    assert_public_graph_invariants();
}
