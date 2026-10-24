use chemsema_nomenclature::english::advanced::{
    FullereneFusionDescriptor, FullereneGraphOperation, FullereneHomoLocant, FullereneNameClass,
    FullereneNumbering, FullereneOperation, FullereneOperationKind, FullereneParent,
    FullereneRingAddition, FullereneRingAdditionKind, PrimeLocant, ReplacementPrefix,
    apply_fullerene_graph_operation, classify_fullerene_name, fullerene_operation_citation_order,
    fullerene_operation_lowest_locant_order, fullerene_trivial_name, fullerene_trivial_names,
    preferred_fullerene_parent_name, render_modified_fullerene,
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
fn p27_c60_c70_and_fulleranes_use_real_public_cage_graphs() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "(C60-Ih)[5,6]fullerene",
        "(C60-Ih)[5,6]fullerane",
        "(C70-D5h(6))[5,6]fullerene",
        "(C70-D5h(6))[5,6]fullerane",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            name
        );
        assert_eq!(
            parsed.graph.atoms.len(),
            if name.contains("C60") { 60 } else { 70 }
        );
        assert_eq!(parsed.graph.bonds.len() * 2, parsed.graph.atoms.len() * 3);
        assert!(parsed.decisions.iter().any(|decision| {
            decision.source_section == "P-27.1.1" || decision.source_section == "P-27.1.2"
        }));
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-27.2.1/P-27.2.3")
        );

        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
    }
}

#[test]
fn p27_modified_c60_source_examples_change_the_real_numbered_cage() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "1(9)aH-1(9)a-homo(C60-Ih)[5,6]fullerene",
        "1,9-dinor(C60-Ih)[5,6]fullerene",
        "1,9-seco(C60-Ih)[5,6]fullerene",
        "2H-2,9-cyclo-1-nor(C60-Ih)[5,6]fullerene",
        "sila(C60-Ih)[5,6]fullerene",
        "2H-1-aza(C60-Ih)[5,6]fullerene",
        "1aH-1a-aza-1(9)a-homo(C60-Ih)[5,6]fullerene",
        "1a-oxa-1(9)a-homo(C60-Ih)[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(&parsed.graph, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-27.3")
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
    }
}

#[test]
fn p27_homo_operation_is_generated_for_an_unprinted_c60_edge_class() {
    // P-27.4.1: unlike the printed 1-9 insertion, this inserts methylene
    // into a 5,6-ring edge. The public route must contract it back to C60,
    // compare cage symmetries, and recover the preferred 1(2)a locant.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "1(2)aH-1(2)a-homo(C60-Ih)[5,6]fullerene",
        "1,2-seco(C60-Ih)[5,6]fullerene",
        // P-27.4.3 applies the same bond-cleavage operation to the numbered
        // C70 parent and permits the ordinary multiplicative form.
        "1,2-seco(C70-D5h(6))[5,6]fullerene",
        "1,2:3,4-diseco(C70-D5h(6))[5,6]fullerene",
        "1,2-dinor(C60-Ih)[5,6]fullerene",
        // P-27.4.2 uses the retained numbering of the C70-D5h(6) parent too.
        "1-nor(C70-D5h(6))[5,6]fullerene",
        "1,2-dinor(C70-D5h(6))[5,6]fullerene",
        // P-27.4.2, PDF p. 281 explicitly distinguishes isolated deleted
        // atoms from a deleted block. Locants 1 and 3 are not cage-bonded.
        "1,3-dinor(C60-Ih)[5,6]fullerene",
        "1-nor(C60-Ih)[5,6]fullerene",
        "1,2,3-trinor(C60-Ih)[5,6]fullerene",
        "1,2,4-trinor(C60-Ih)[5,6]fullerene",
        // P-27.4.4-.5 reviewer-created cyclo/nor topology using the other
        // pair class among the three open neighbors of deleted carbon 1.
        "2H-2,5-cyclo-1-nor(C60-Ih)[5,6]fullerene",
        "2H-2,6-cyclo-1-nor(C70-D5h(6))[5,6]fullerene",
        "2H,29H-2,6:29,31-dicyclo-1,30-dinor(C70-D5h(6))[5,6]fullerene",
        // P-27.4.5 reviewer-created three-operation graph. Assignment order
        // is nor, seco, cyclo; citation order is exactly the reverse.
        "2H-2,6-cyclo-40,41-seco-1-nor(C70-D5h(6))[5,6]fullerene",
        // P-27.4.5 reviewer-created all-four-operation graph. The cyclo bond
        // uses the compound locant created by homo; graph inversion still
        // compares nor, homo, seco, and cyclo in assignment order.
        "1(9)aH-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene",
        // P-27.4.5 reviewer-created mixed operation. Assignment compares nor
        // first; citation renders seco before nor.
        "1,2-seco-10-nor(C60-Ih)[5,6]fullerene",
        // P-27.4.5 applies the same reverse priority / forward citation order
        // to the numbered C70 parent.
        "1,2-seco-10-nor(C70-D5h(6))[5,6]fullerene",
        // P-27.4.5 reviewer-created mixed expansion/contraction. The nor
        // deletion is assigned first, while homo is cited before nor.
        "1(9)aH-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene",
        "1(9)aH-1(9)a-homo-10-nor(C70-D5h(6))[5,6]fullerene",
        // P-27.4.5 reviewer-created expansion/bond-cleavage combination.
        // Homo controls assignment before seco, but seco is cited first.
        "1(9)aH-2,12-seco-1(9)a-homo(C60-Ih)[5,6]fullerene",
        "1(9)aH-2,12-seco-1(9)a-homo(C70-D5h(6))[5,6]fullerene",
        // P-27.4.5 reviewer-created case where cyclo uses two compound
        // locants created by homo; cyclo is nevertheless cited first.
        "1(9)aH,2(12)aH-1(9)a,2(12)a-cyclo-1(9)a,2(12)a-dihomo(C60-Ih)[5,6]fullerene",
        "1(9)aH,2(12)aH-1(9)a,2(12)a-cyclo-1(9)a,2(12)a-dihomo(C70-D5h(6))[5,6]fullerene",
        "2H,29H-2,6:29,31-dicyclo-1,30-dinor(C70-D5h(6))[5,6]fullerene",
        // P-52.2.6.3 printed multi-seco C60 example (PDF p. 452).
        "1,9:2,12:7,8:13,14:22,23:32,33:41,42:50,51:55,56-nonaseco(C60-Ih)[5,6]fullerene",
        "1,2-disila(C60-Ih)[5,6]fullerene",
        // P-27.5.1 replacement on the numbered C70 parent.
        "sila(C70-D5h(6))[5,6]fullerene",
        "1,2-disila(C70-D5h(6))[5,6]fullerene",
        // P-27.5.1 reviewer-created nonstandard bonding and mixed replacement
        // cases through the same public graph route.
        "1λ4-aza(C60-Ih)[5,6]fullerene",
        "2H-1λ3-sila(C60-Ih)[5,6]fullerene",
        "3H-1-aza-2-sila(C60-Ih)[5,6]fullerene",
        // P-27.5.2 reviewer-created replacement/nor composition. Nor has
        // locant priority; replacement is nevertheless cited first.
        "aza-10-nor(C60-Ih)[5,6]fullerene",
        "aza-10-nor(C70-D5h(6))[5,6]fullerene",
        // P-27.5.2 reviewer-created replacement/seco composition. Seco has
        // locant priority; replacement is nevertheless cited first.
        "sila-2,12-seco(C60-Ih)[5,6]fullerene",
        "sila-2,12-seco(C70-D5h(6))[5,6]fullerene",
        // P-27.5.2 reviewer-created replacement/cyclo composition. Cyclo
        // has locant priority; replacement is nevertheless cited first.
        "sila-1,3-cyclo(C60-Ih)[5,6]fullerene",
        "sila-1,3-cyclo(C70-D5h(6))[5,6]fullerene",
        // P-27.5.1 saturated replacement parents use fullerane when the
        // cage contains no double bonds.
        "sila(C60-Ih)[5,6]fullerane",
        "1-aza-2-sila(C60-Ih)[5,6]fullerane",
        "sila(C70-D5h(6))[5,6]fullerane",
        "1-aza-2-sila(C70-D5h(6))[5,6]fullerane",
        // P-27.4.1 reviewer-created multiple insertions on distinct bonds and
        // twice on one bond, exercising compound a/b locants.
        "1(9)aH,2(12)aH-1(9)a,2(12)a-dihomo(C60-Ih)[5,6]fullerene",
        "1(9)aH,1(9)bH-1(9)a,1(9)b-dihomo(C60-Ih)[5,6]fullerene",
        // P-27.4.1 reviewer-created C70 homo operations on two numbered
        // edge classes represented by the Fig. 2.29 topology.
        "1(2)aH-1(2)a-homo(C70-D5h(6))[5,6]fullerene",
        "1(6)aH-1(6)a-homo(C70-D5h(6))[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(&parsed.graph, &options).unwrap().name,
            name
        );
    }
}

#[test]
fn p27_c70_composed_modifiers_round_trip_through_public_graph_api() {
    // P-27.4.5/P-27.5.2 reviewer-created C70 cases kept separate so these newly
    // parameterized parent paths can be exercised directly as well as in the
    // broader P-27 family regression above.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "sila-2,12-seco(C70-D5h(6))[5,6]fullerene",
        "aza-10-nor(C70-D5h(6))[5,6]fullerene",
        "sila-1,3-cyclo(C70-D5h(6))[5,6]fullerene",
        "1(9)aH-2,12-seco-1(9)a-homo(C70-D5h(6))[5,6]fullerene",
        "1(9)aH-1(9)a-homo-10-nor(C70-D5h(6))[5,6]fullerene",
        "1(9)aH,2(12)aH-1(9)a,2(12)a-cyclo-1(9)a,2(12)a-dihomo(C70-D5h(6))[5,6]fullerene",
        "2H-2,6-cyclo-40,41-seco-1-nor(C70-D5h(6))[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(parsed.canonical_name, name);
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
    }
}

#[test]
fn p27_c70_replaced_homo_round_trips_through_reordered_public_graph() {
    // P-27.5.2: replacement is cited before homo after the C70 cage
    // numbering has selected the compound homo locant. Exercise the public
    // bidirectional graph path independently of the other composed modifiers.
    let name = "1aH-1a-aza-1(9)a-homo(C70-D5h(6))[5,6]fullerene";
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
}

#[test]
fn p27_homogeneous_heteroatom_bridge_round_trips_through_public_graph() {
    // P-27.6.2/P-25.4.2.1.4: the bridge is a real oriented N-N=N path,
    // numbered from the atom beside the higher fullerene attachment locant.
    let name = "1,3-epitriaz[1]eno(C60-Ih)[5,6]fullerene";
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(structure_to_name(&reordered, &options).unwrap().name, name);
}

#[test]
fn p27_four_structure_operations_round_trip_through_reordered_public_graph() {
    // P-27.4.5: all four operation classes use the public ChemicalGraphV1
    // route. Reordering atom/bond storage ensures the inverse does not depend
    // on constructor ids or insertion order.
    let name = "1(9)aH-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_replacement_composes_with_all_four_operations_through_public_graph() {
    // P-27.5.2: replacement is cited first, while P-27.4.5 still controls
    // the reverse nor/homo/seco/cyclo locant assignment. Reordered storage
    // verifies that neither direction depends on constructor identifiers.
    let name = "1(9)aH-2-sila-1(9)a,12-cyclo-40,41-seco-1(9)a-homo-10-nor(C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, name);
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_repeated_etheno_nor_source_parent_is_not_a_name_fixture() {
    // P-27.6.2, PDF p. 287: all five ethene bridges and the ten deleted cage
    // atoms are recovered from the reordered graph before the source PIN is
    // rendered. This used to be an exact-name constructor.
    let name = "7,20:8,10:11,13:14,16:17,19-pentaetheno-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_cyclopenta_nor_source_parent_is_not_a_name_fixture() {
    // P-27.6.1, PDF pp. 285-286: the maximally noncumulative cyclopentadiene
    // component and the deleted cage fragment are both recovered from the
    // reordered graph.
    let name = "3′H-cyclopenta[7,8]-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_c70_tricyclopropa_source_parent_is_identifier_independent() {
    // P-27.6.1: exact reconstruction of the retained C70 bonding pattern,
    // not lexical atom ids, selects the printed three fusion pairs.
    let name = "3′H,3″H,3‴H-tricyclopropa[7,22:33,34:46,47](C70-D5h(6))[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("renamed-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_composite_dicyclopropa_bridge_is_not_a_registered_name_fixture() {
    // P-27.6.2, PDF p. 287: the two methano-oxy-methano arms, para-phenylene
    // center, and both fused cyclopropa components are decomposed from graph
    // topology and attributes after all lexical atom identifiers are lost.
    let name = "3′H,3″H-3′,3″-(methanooxymethano[1,4]benzenomethanooxymethano)dicyclopropa-[1,9:32,33](C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("mixed-bridge-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p27_source_ring_additions_use_real_numbered_cages() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "3′H-cyclopropa[1,9](C60-Ih)[5,6]fullerene",
        // P-27.6.1 reviewer-created fusion on the other C60 edge class.
        "3′H-cyclopropa[1,2](C60-Ih)[5,6]fullerene",
        "[1,3]dioxolo[4′,5′:1,9](C60-Ih)[5,6]fullerene",
        "3′H-cyclopenta[7,8]-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene",
        "3′H,3″H,3‴H-tricyclopropa[7,22:33,34:46,47](C70-D5h(6))[5,6]fullerene",
        "oxireno[2′,3′:1,9](C60-Ih)[5,6]fullerene",
        "bis(oxireno)[2′,3′:1,9;2″,3″:2,12](C60-Ih)[5,6]fullerene",
        "tris(oxireno)[2′,3′:1,9;2″,3″:2,12;2‴,3‴:7,8](C60-Ih)[5,6]fullerene",
        "1,4-ethano(C70-D5h(6))[5,6]fullerene",
        // P-27.6.2 reviewer-created simple bridge on C60.
        "1,3-methano(C60-Ih)[5,6]fullerene",
        // P-27.6.2 reviewer-created unsaturated two-carbon bridge.
        "1,3-etheno(C60-Ih)[5,6]fullerene",
        "1,4-[1,2]benzeno(C70-D5h(6))[5,6]fullerene",
        "7,20:8,10:11,13:14,16:17,19-pentaetheno-1,2,3,4,5,6,9,12,15,18-decanor(C60-Ih)[5,6]fullerene",
        "3′H,3″H-3′,3″-(methanooxymethano[1,4]benzenomethanooxymethano)dicyclopropa-[1,9:32,33](C60-Ih)[5,6]fullerene",
        "spiro[cyclohexane-1,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]",
        // P-27.6.3 reviewer-created saturated spiro component.
        "spiro[cyclopentane-1,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]",
        // P-27.6.3 delegates the organic component to P-24.5 and therefore
        // has no former implementation-only C10 ceiling.
        "spiro[cycloundecane-1,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]",
        // P-27.6.3 reviewer-created C70 homo-derived spiro system.
        "spiro[cyclopentane-1,1′a-[1(9)a]homo(C70-D5h(6))[5,6]fullerene]",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(&parsed.graph, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
        assert!(
            parsed.decisions.iter().any(|decision| {
                matches!(
                    decision.source_section.as_str(),
                    "P-27.6.1" | "P-27.6.2" | "P-27.6.3"
                )
            }),
            "{name}: source decision was not classified as P-27.6"
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
    }
}

#[test]
fn p276_dioxolo_fusion_is_not_limited_to_the_printed_fixture() {
    // P-27.6.1, PDF pp. 284-285: the printed 1,9 example instantiates a
    // general adjacent-bond fusion rule. Exercise the other C60 edge class
    // and the C70 parent through the public graph API, with storage order
    // deliberately destroyed before inverse naming.
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "[1,3]dioxolo[4′,5′:1,2](C60-Ih)[5,6]fullerene",
        "[1,3]dioxolo[4′,5′:1,2](C70-D5h(6))[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
    }
}

#[test]
fn p276_benzeno_bridge_is_not_limited_to_the_printed_c70_fixture() {
    // P-27.6.2/P-25.4: an aromatic ring bridge is a graph family. The C60
    // case is reviewer-created and reaches inverse naming only after atom,
    // bond, and component storage order have been reversed.
    let name = "1,3-[1,2]benzeno(C60-Ih)[5,6]fullerene";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p276_fused_ring_spiro_origin_uses_graph_topology() {
    // P-27.6.3 names spiro fullerenes from either homofullerenes or
    // fullerenes already fused to an organic ring. Here the cyclopropa apex,
    // never a pristine cage atom, is shared with cyclohexane.
    let name = "spiro[cyclohexane-1,3″-cyclopropa[1,9](C60-Ih)[5,6]fullerene]";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("fused-spiro-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p276_official_fused_dicyclopropa_dispiro_is_identifier_independent() {
    // P-27.6.3/P-24.6, official IUPAC Fu-9 example 4: both spiro centers are
    // supplied by fused cyclopropa components. Prime domains advance through
    // both organic fusion components and the final terminal ring.
    let name =
        "dispiro[cyclohexane-1,3″-dicyclopropa[1,9:52,60](C60-Ih)[5,6]fullerene-3‴,1⁗-cyclohexane]";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("dispiro-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p276_official_fused_cyclobuta_mixed_dispiro_is_identifier_independent() {
    // P-27.6.3/P-24.6, official IUPAC Fu-9 example 3: graph decomposition
    // must retain which cyclobuta atom is shared with cyclopropane and which
    // is shared with 1,3-dioxane.
    let name = "dispiro[cyclopropane-1,3″-cyclobuta[1,9](C60-Ih)[5,6]fullerene-4″,2‴-[1,3]dioxane]";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("mixed-dispiro-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p276_official_fused_fluorene_spiro_is_identifier_independent() {
    // P-27.6.3/P-24.5.1, official IUPAC Fu-9 example 2: the graph must
    // recover fluorene C-9 as the spiro atom and C-2/C-7 as nitro sites,
    // independently of every storage identifier.
    let name = "2″,7″-dinitrospiro[cyclopropa[1,9](C60-Ih)[5,6]fullerene-3′,9″-fluorene]";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .decisions
            .iter()
            .any(|decision| decision.source_section == "P-27.6.3")
    );
    let mut graph = parsed.graph;
    let renames = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.clone(), format!("fluorene-spiro-{}", index + 1)))
        .collect::<std::collections::HashMap<_, _>>();
    for atom in &mut graph.atoms {
        atom.id = renames[&atom.id].clone();
    }
    for bond in &mut graph.bonds {
        for endpoint in &mut bond.atoms {
            *endpoint = renames[endpoint].clone();
        }
    }
    for component in &mut graph.components {
        for atom in &mut component.atoms {
            *atom = renames[atom].clone();
        }
    }
    graph.atoms.reverse();
    graph.bonds.reverse();
    assert_eq!(
        structure_to_name(
            &graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
}

#[test]
fn p276_homofullerene_spiro_accepts_a_numbered_saturated_heterocycle() {
    // P-27.6.3 delegates component naming to P-24.5. This reviewer-created
    // graph makes that delegation observable: the dioxolane numbering and
    // the homofullerene compound locant must both survive graph reordering.
    let name = "spiro[1,3-dioxolane-2,1′a-[1(9)a]homo(C60-Ih)[5,6]fullerene]";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let mut reordered = parsed.graph;
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(
            &reordered,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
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
    // P-27.2.2 records bracketed size/symmetry and shortened size-only trivial names separately
    // from systematic parent names; buckminsterfullerene remains a C60-only trivial alias.
    verified("P-27.2.2", "p27.2.2");
    let parent = c60();
    assert_eq!(fullerene_trivial_name(&parent), Some("[60-Ih]fullerene"));
    assert_eq!(
        fullerene_trivial_names(&parent),
        vec!["[60-Ih]fullerene", "[60]fullerene", "buckminsterfullerene"]
    );
    assert_eq!(
        classify_fullerene_name(&parent, "[60]fullerene").unwrap(),
        FullereneNameClass::Trivial
    );
    let c70 = FullereneParent {
        carbon_atoms: 70,
        point_group: "D5h".into(),
        point_group_environment: Some(6),
        ring_sizes: vec![5, 6],
        saturated: false,
    };
    assert_eq!(
        classify_fullerene_name(&c70, "[70-D5h(6)]fullerene").unwrap(),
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
    let shifted = FullereneNumbering {
        carbon_atoms: 60,
        locants: (2..=61).collect(),
    };
    assert!(FullereneNumbering::validate(&shifted).is_err());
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
    // P-27.4.1 homofullerene operation inserts a skeletal atom across a cage bond and uses a
    // fullerene-specific compound locant such as 1(9)a, with indicated H attached when needed.
    verified("P-27.4.1", "p27.4.1");
    let compound = FullereneHomoLocant::new(9, 1, 'a', true).unwrap();
    assert_eq!(compound.render(), "1(9)aH");
    assert_eq!(FullereneHomoLocant::parse("1(9)aH").unwrap(), compound);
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
    assert!(
        fullerene_operation_citation_order(FullereneOperationKind::Cyclo)
            < fullerene_operation_citation_order(FullereneOperationKind::Nor)
    );
    assert!(
        fullerene_operation_lowest_locant_order(FullereneOperationKind::Nor)
            < fullerene_operation_lowest_locant_order(FullereneOperationKind::Cyclo)
    );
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
    assert!(modified.starts_with("4,5-seco-1,2-homo"));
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
    // P-27.6.1 ortho-fused fullerene additions keep the fullerene parent unprimed and place the
    // fusion descriptor in a prefix bracket; monocyclic hydrocarbon locants may be omitted.
    verified("P-27.6.1", "p27.6.1");
    let descriptor = FullereneFusionDescriptor {
        prefix_name: "cyclopropa".into(),
        organic_locants: Vec::new(),
        fullerene_locants: vec![locant(1), locant(9)],
    };
    assert_eq!(descriptor.render().unwrap(), "cyclopropa[1,9]");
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
fn p27_all_hetero_replacement_parents_are_public_systematic_names() {
    // P-27.5.1/P-12.2: complete cage replacement creates a preselected
    // all-hetero parent. Parsing and naming must therefore agree on the
    // systematic classification and on omission of exhaustive locants.
    for name in [
        "hexacontaaza(C60-Ih)[5,6]fullerane",
        "heptacontasila(C70-D5h(6))[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Systematic),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(parsed.kind, NameKind::Systematic);
        assert!(parsed.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-27.5.1.all-hetero-preselected"
        }));

        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
            },
        )
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(named.name, name);
        assert_eq!(named.kind, NameKind::Systematic);
    }
}

#[test]
fn p27_larger_monocyclic_fusions_roundtrip_publicly() {
    // P-27.6.1 applies P-25 fusion principles to organic monocyclic
    // components generally. Even components need no indicated H; odd
    // components cite the unmatched maximum-noncumulative-bonding site.
    for name in [
        "cyclobuta[1,9](C60-Ih)[5,6]fullerene",
        "3′H-cyclopenta[1,9](C60-Ih)[5,6]fullerene",
        "benzo[1,9](C60-Ih)[5,6]fullerene",
        "pyrido[2′,3′:1,9](C60-Ih)[5,6]fullerene",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        let named = structure_to_name(
            &parsed.graph,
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
