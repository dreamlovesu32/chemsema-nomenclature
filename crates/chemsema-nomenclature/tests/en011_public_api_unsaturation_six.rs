use std::collections::BTreeMap;

use chemsema_nomenclature::english::advanced::{
    P3112RetainedAcyclicParentStatus, P3112RetainedAcyclicSubstitutionPolicy,
    P31134RetainedSideChainSubstitutionPolicy, P31134RetainedSideChainUnsaturationStatus,
    p31_1_2_retained_acyclic_parent_name_status,
    p31_1_3_4_retained_side_chain_unsaturation_name_status,
};
use chemsema_nomenclature::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ComponentV1, RadicalState,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleDirection, RuleStatus};
use chemsema_nomenclature::{
    ChemicalGraphV1, NameInput, NameKind, NamingFailure, NamingLanguage, NamingOptions,
    name_to_structure, structure_to_name,
};

fn assert_verified(section: &str) {
    assert!(ENGLISH_HYDROCARBON_RULES.iter().any(|rule| {
        rule.source_section == section
            && rule.direction == RuleDirection::Both
            && rule.status == RuleStatus::Verified
    }));
}

fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind,
    }
}

fn hydrocarbon(carbons: usize, edges: &[(usize, usize, BondKind)]) -> ChemicalGraphV1 {
    let mut valence = vec![0usize; carbons];
    for &(left, right, kind) in edges {
        let order = match kind {
            BondKind::Single => 1,
            BondKind::Double => 2,
            BondKind::Triple => 3,
            _ => panic!("unsupported test bond"),
        };
        valence[left] += order;
        valence[right] += order;
    }
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: valence
            .into_iter()
            .enumerate()
            .map(|(index, valence)| AtomV1 {
                id: format!("a{}", index + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: (4 - valence) as u8,
            })
            .collect(),
        bonds: edges
            .iter()
            .enumerate()
            .map(|(index, &(left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=carbons).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn chain(kinds: &[BondKind]) -> ChemicalGraphV1 {
    hydrocarbon(
        kinds.len() + 1,
        &kinds
            .iter()
            .copied()
            .enumerate()
            .map(|(index, kind)| (index, index + 1, kind))
            .collect::<Vec<_>>(),
    )
}

fn cycle(kinds: &[BondKind]) -> ChemicalGraphV1 {
    hydrocarbon(
        kinds.len(),
        &kinds
            .iter()
            .copied()
            .enumerate()
            .map(|(index, kind)| (index, (index + 1) % kinds.len(), kind))
            .collect::<Vec<_>>(),
    )
}

fn bicyclo(a: usize, b: usize, c: usize) -> ChemicalGraphV1 {
    let mut edges = Vec::new();
    let mut next = 2;
    for internal in [a, b, c] {
        let mut previous = 0;
        for _ in 0..internal {
            edges.push((previous, next, BondKind::Single));
            previous = next;
            next += 1;
        }
        edges.push((previous, 1, BondKind::Single));
    }
    hydrocarbon(next, &edges)
}

fn spiro(a: usize, b: usize) -> ChemicalGraphV1 {
    let mut edges = Vec::new();
    let mut next = 1;
    for ring_atoms_excluding_spiro in [a, b] {
        let mut previous = 0;
        for _ in 0..ring_atoms_excluding_spiro {
            edges.push((previous, next, BondKind::Single));
            previous = next;
            next += 1;
        }
        edges.push((previous, 0, BondKind::Single));
    }
    hydrocarbon(next, &edges)
}

fn with_double_bonds(mut graph: ChemicalGraphV1, bond_indices: &[usize]) -> ChemicalGraphV1 {
    for &index in bond_indices {
        graph.bonds[index].kind = BondKind::Double;
        for atom_id in graph.bonds[index].atoms.clone() {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == atom_id)
                .expect("bond atom exists");
            atom.implicit_hydrogens -= 1;
        }
    }
    graph
}

fn relabel_and_reverse(graph: &ChemicalGraphV1) -> ChemicalGraphV1 {
    let mut changed = graph.clone();
    let mapping: BTreeMap<String, String> = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| {
            (
                atom.id.clone(),
                format!("x{}", graph.atoms.len().saturating_sub(index)),
            )
        })
        .collect();
    changed.atoms.reverse();
    for atom in &mut changed.atoms {
        atom.id = mapping[&atom.id].clone();
    }
    changed.bonds.reverse();
    for (index, bond) in changed.bonds.iter_mut().enumerate() {
        bond.id = format!("y{}", index + 1);
        bond.atoms = [
            mapping[&bond.atoms[1]].clone(),
            mapping[&bond.atoms[0]].clone(),
        ];
    }
    for component in &mut changed.components {
        component.atoms.reverse();
        for atom in &mut component.atoms {
            *atom = mapping[atom].clone();
        }
    }
    changed
}

fn assert_public_roundtrip(section: &str, graph: ChemicalGraphV1, expected: &str) {
    assert_verified(section);
    let named = structure_to_name(&graph, &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from decisions: {:?}",
        named.decisions
    );

    let parsed = name_to_structure(&NameInput {
        name: expected.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(parsed.canonical_name, expected);
    assert_eq!(parsed.kind, NameKind::Preferred);
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());

    let perturbed = relabel_and_reverse(&graph);
    let renamed = structure_to_name(&perturbed, &options(NameKind::Preferred)).unwrap();
    assert_eq!(renamed.name, expected);
}

fn assert_public_structure_name(section: &str, graph: ChemicalGraphV1, expected: &str) {
    assert_verified(section);
    let named = structure_to_name(&graph, &options(NameKind::Preferred)).unwrap();
    assert_eq!(named.name, expected);
    assert_eq!(named.kind, NameKind::Preferred);
    assert!(
        named
            .decisions
            .iter()
            .any(|decision| decision.source_section == section),
        "{section} missing from decisions: {:?}",
        named.decisions
    );
}

fn assert_public_name_rejected(name: &str) {
    let error = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
    assert!(matches!(
        error,
        NamingFailure::InvalidInput { .. } | NamingFailure::Unsupported { .. }
    ));
}

#[test]
fn evidence_v2_p_31_1_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-31.1.1",
        chain(&[BondKind::Double, BondKind::Single, BondKind::Double]),
        "buta-1,3-diene",
    );
    assert_public_name_rejected("buta-1,3-ene");
}

#[test]
fn evidence_v2_p_31_1_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-31.1.2",
        chain(&[BondKind::Double, BondKind::Single, BondKind::Single]),
        "but-1-ene",
    );
    assert_public_name_rejected("decaliane-1-ene");
    let acetylene = p31_1_2_retained_acyclic_parent_name_status("acetylene").unwrap();
    assert_eq!(
        acetylene.status,
        P3112RetainedAcyclicParentStatus::PreferredPin
    );
    assert_eq!(
        acetylene.substitution_policy,
        P3112RetainedAcyclicSubstitutionPolicy::NoneInPreferredGeneralOnlyWithoutChainExtensionOrSuffixGroups
    );
    let allene = p31_1_2_retained_acyclic_parent_name_status("allene").unwrap();
    assert_eq!(allene.status, P3112RetainedAcyclicParentStatus::GeneralOnly);
    assert_eq!(allene.preferred_pin, "propa-1,2-diene");
    let formazan = p31_1_2_retained_acyclic_parent_name_status("formazan").unwrap();
    assert_eq!(
        formazan.status,
        P3112RetainedAcyclicParentStatus::PreferredPin
    );
    assert_eq!(
        formazan.substitution_policy,
        P3112RetainedAcyclicSubstitutionPolicy::FullySubstitutable
    );
}

#[test]
fn evidence_v2_p_31_1_3() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-31.1.3",
        cycle(&[
            BondKind::Double,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
        ]),
        "cyclohexene",
    );
    assert_public_roundtrip(
        "P-31.1.3",
        cycle(&[
            BondKind::Double,
            BondKind::Single,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
            BondKind::Single,
        ]),
        "cyclohexa-1,4-diene",
    );
    assert_public_structure_name(
        "P-31.1.3",
        cycle(&[
            BondKind::Double,
            BondKind::Single,
            BondKind::Single,
            BondKind::Triple,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
        ]),
        "cyclopentadec-1-en-4-yne",
    );
    assert_public_structure_name(
        "P-31.1.3",
        cycle(&[
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
            BondKind::Double,
        ]),
        "cycloundecaundecaene",
    );
    assert_public_name_rejected("cyclohexa-4,1-diene");
    let styrene = p31_1_3_4_retained_side_chain_unsaturation_name_status("styrene").unwrap();
    assert_eq!(
        styrene.status,
        P31134RetainedSideChainUnsaturationStatus::GeneralOnly
    );
    assert_eq!(styrene.preferred_pin, "ethenylbenzene");
    assert_eq!(
        styrene.substitution_policy,
        P31134RetainedSideChainSubstitutionPolicy::RingOnlyAsP151822
    );
    let fulvene = p31_1_3_4_retained_side_chain_unsaturation_name_status("fulvene").unwrap();
    assert_eq!(fulvene.preferred_pin, "5-methylidenecyclopenta-1,3-diene");
    assert_eq!(
        fulvene.substitution_policy,
        P31134RetainedSideChainSubstitutionPolicy::NoSubstitution
    );
}

#[test]
fn evidence_v2_p_31_1_4() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-31.1.4",
        with_double_bonds(bicyclo(3, 2, 1), &[1]),
        "bicyclo[3.2.1]oct-2-ene",
    );
    assert_public_roundtrip(
        "P-31.1.4",
        with_double_bonds(bicyclo(2, 2, 2), &[1, 4]),
        "bicyclo[2.2.2]octa-2,5-diene",
    );
    assert_public_structure_name(
        "P-31.1.4",
        with_double_bonds(bicyclo(4, 2, 0), &[8]),
        "bicyclo[4.2.0]oct-1(6)-ene",
    );
    assert_public_name_rejected("bicyclo[1.2.3]oct-2-ene");
}

#[test]
fn evidence_v2_p_31_1_5() {
    let _public_forward = structure_to_name;
    assert_public_structure_name(
        "P-31.1.5",
        with_double_bonds(spiro(4, 5), &[6]),
        "spiro[4.5]dec-6-ene",
    );
}

#[test]
fn evidence_v2_p_44_3_2() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-44.3.2",
        hydrocarbon(
            7,
            &[
                (0, 1, BondKind::Double),
                (1, 2, BondKind::Single),
                (2, 3, BondKind::Single),
                (3, 4, BondKind::Single),
                (4, 5, BondKind::Single),
                (2, 6, BondKind::Single),
            ],
        ),
        "3-methylhex-1-ene",
    );
    assert_public_name_rejected("1-ethylbut-1-ene");
}

#[test]
fn evidence_v2_p_44_4_1_1() {
    let _public_forward = structure_to_name;
    let _public_inverse = name_to_structure;
    assert_public_roundtrip(
        "P-44.4.1.1",
        hydrocarbon(
            5,
            &[
                (0, 1, BondKind::Single),
                (1, 2, BondKind::Single),
                (2, 3, BondKind::Single),
                (2, 4, BondKind::Double),
            ],
        ),
        "2-methylbut-1-ene",
    );
    assert_public_name_rejected("2-methylbut-4-ene");
}
