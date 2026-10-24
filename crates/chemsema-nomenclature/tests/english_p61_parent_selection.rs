use chemsema_nomenclature::english::{
    P6121AcyclicParentSelection, P6122CyclicParentSelection, P6123RingChainParentSelection,
    P6124HeterocycleParentSelection, p61_2_1_acyclic_parent_selection,
    p61_2_2_cyclic_parent_selection, p61_2_3_ring_chain_parent_selection,
    p61_2_4_heterocycle_parent_selection,
};
use chemsema_nomenclature::rules::validate_decision_trace;
use chemsema_nomenclature::smiles::parse_smiles;

#[test]
fn p61_2_1_acyclic_parent_source_examples_are_rule_activated() {
    for name in [
        "2-methylpropane",
        "2-methylbutane",
        "2,2-dimethylpropane",
        "3-methylidenehexane",
    ] {
        let (class, decisions) = p61_2_1_acyclic_parent_selection(name).unwrap();
        assert_eq!(class, P6121AcyclicParentSelection::PreferredSourceExample);
        assert!(
            decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.2.1")
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_1_rejects_deprecated_or_older_parent_choices() {
    for name in ["isobutane", "isopentane", "neopentane"] {
        let (class, decisions) = p61_2_1_acyclic_parent_selection(name).unwrap();
        assert_eq!(
            class,
            P6121AcyclicParentSelection::DeprecatedRetainedAlkaneName
        );
        validate_decision_trace(&decisions).unwrap();
    }
    let (class, decisions) = p61_2_1_acyclic_parent_selection("2-ethylpent-1-ene").unwrap();
    assert_eq!(
        class,
        P6121AcyclicParentSelection::DeprecatedShortUnsaturatedParent
    );
    validate_decision_trace(&decisions).unwrap();
    let (class, decisions) = p61_2_1_acyclic_parent_selection("isoprene").unwrap();
    assert_eq!(
        class,
        P6121AcyclicParentSelection::RetainedIsopreneNoSubstitution
    );
    validate_decision_trace(&decisions).unwrap();
}

#[test]
fn p61_2_1_representative_structures_are_computable_graphs() {
    let isobutane = parse_smiles("CC(C)C").unwrap();
    let alternate_isobutane = parse_smiles("C(C)(C)C").unwrap();
    assert!(isobutane.is_isomorphic_to(&alternate_isobutane).unwrap());

    let isopentane = parse_smiles("CC(C)CC").unwrap();
    let alternate_isopentane = parse_smiles("CCC(C)C").unwrap();
    assert!(isopentane.is_isomorphic_to(&alternate_isopentane).unwrap());

    let neopentane = parse_smiles("CC(C)(C)C").unwrap();
    let alternate_neopentane = parse_smiles("C(C)(C)(C)C").unwrap();
    assert!(neopentane.is_isomorphic_to(&alternate_neopentane).unwrap());
}

#[test]
fn p61_2_2_cyclic_parent_source_examples_are_rule_activated() {
    for (name, expected) in [
        (
            "2-phenylnaphthalene",
            P6122CyclicParentSelection::RingCountSeniority,
        ),
        (
            "cyclobutylcyclohexane",
            P6122CyclicParentSelection::RingAtomCountSeniority,
        ),
        (
            "phenylcycloheptane",
            P6122CyclicParentSelection::RingAtomCountSeniority,
        ),
        (
            "cyclohexylbenzene",
            P6122CyclicParentSelection::MultipleBondSeniority,
        ),
    ] {
        let (class, decisions) = p61_2_2_cyclic_parent_selection(name).unwrap();
        assert_eq!(class, expected);
        assert!(
            decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.2.2")
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_2_rejects_reversed_cyclic_parent_choices() {
    for name in [
        "naphthalen-2-ylbenzene",
        "cyclohexylcyclobutane",
        "cycloheptylbenzene",
        "phenylcyclohexane",
    ] {
        let (class, decisions) = p61_2_2_cyclic_parent_selection(name).unwrap();
        assert_eq!(
            class,
            P6122CyclicParentSelection::NonpreferredReversedParent
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_3_ring_chain_source_examples_are_rule_activated() {
    for (name, expected) in [
        (
            "1,2-xylene",
            P6123RingChainParentSelection::RetainedXylenePreferredButUnsubstitutable,
        ),
        (
            "1,2-dimethylbenzene",
            P6123RingChainParentSelection::RetainedXylenePreferredButUnsubstitutable,
        ),
        (
            "1,4-diethenylbenzene",
            P6123RingChainParentSelection::RetainedXylenePreferredButUnsubstitutable,
        ),
        (
            "decylcyclohexane",
            P6123RingChainParentSelection::RingPreferredToChain,
        ),
        (
            "(prop-2-en-1-yl)cyclohexane",
            P6123RingChainParentSelection::RingSubstitutedByUnsaturatedChain,
        ),
        (
            "1,3,5-tri(decyl)cyclohexane",
            P6123RingChainParentSelection::MultiplicativePrefixBoundary,
        ),
        (
            "(5-methyl-2,3-dimethylidenehexyl)cyclohexane",
            P6123RingChainParentSelection::LongerChainPreferredInComplexSubstituent,
        ),
        (
            "[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]benzene",
            P6123RingChainParentSelection::LongerChainPreferredInComplexSubstituent,
        ),
    ] {
        let (class, decisions) = p61_2_3_ring_chain_parent_selection(name).unwrap();
        assert_eq!(class, expected);
        assert!(
            decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.2.3")
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_3_rejects_retained_or_reversed_ring_chain_names() {
    for (name, expected) in [
        (
            "toluene",
            P6123RingChainParentSelection::RetainedTolueneNoPreferredSubstitution,
        ),
        (
            "o-methyltoluene",
            P6123RingChainParentSelection::RetainedTolueneNoPreferredSubstitution,
        ),
        (
            "mesitylene",
            P6123RingChainParentSelection::RetainedMesityleneGeneralOnlyNoSubstitution,
        ),
        (
            "styrene",
            P6123RingChainParentSelection::RetainedStyreneStilbeneGeneralOnlyRingSubstitution,
        ),
        (
            "stilbene",
            P6123RingChainParentSelection::RetainedStyreneStilbeneGeneralOnlyRingSubstitution,
        ),
        (
            "fulvene",
            P6123RingChainParentSelection::RetainedFulveneGeneralOnlyNoSubstitution,
        ),
    ] {
        let (class, decisions) = p61_2_3_ring_chain_parent_selection(name).unwrap();
        assert_eq!(class, expected);
        validate_decision_trace(&decisions).unwrap();
    }
    for name in [
        "1-cyclohexyldecane",
        "3-cyclohexylprop-1-ene",
        "allylcyclohexane",
        "1,3,5-tris(decyl)cyclohexane",
        "[2-methylidene-3-(2-methylpropyl)but-3-en-1-yl]cyclohexane",
        "[1-methyl-3-(4-methylcyclohex-3-en-1-yl)prop-2-en-1-yl]benzene",
    ] {
        let (class, decisions) = p61_2_3_ring_chain_parent_selection(name).unwrap();
        assert_eq!(
            class,
            P6123RingChainParentSelection::DeprecatedRetainedOrReversedName
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_4_heterocycle_source_pins_are_rule_activated() {
    for (name, expected) in [
        (
            "2-(3-ethylidene-7-methyloct-6-en-2-yl)pyridine",
            P6124HeterocycleParentSelection::HeterocyclePreferredOverUnsaturatedChain,
        ),
        (
            "2,6-di(tetraphen-1-yl)pyridine",
            P6124HeterocycleParentSelection::SeniorRingSystemPreferredAsPrefix,
        ),
    ] {
        let (class, decisions) = p61_2_4_heterocycle_parent_selection(name).unwrap();
        assert_eq!(class, expected);
        assert!(
            decisions
                .iter()
                .any(|decision| decision.source_section == "P-61.2.4")
        );
        validate_decision_trace(&decisions).unwrap();
    }
}

#[test]
fn p61_2_4_rejects_nonpreferred_heterocycle_parent_prefixes() {
    for name in [
        "2-(2-ethylidene-1,6-dimethylhept-5-en-1-yl)pyridine",
        "2,6-bis(benzo[a]anthracen-1-yl)pyridine",
    ] {
        let (class, decisions) = p61_2_4_heterocycle_parent_selection(name).unwrap();
        assert_eq!(
            class,
            P6124HeterocycleParentSelection::NonpreferredParentSubstituentPrefix
        );
        validate_decision_trace(&decisions).unwrap();
    }
}
