use chemsema_nomenclature::graph::{AtomV1, BondKind, BondV1, RadicalState};
use chemsema_nomenclature::*;
const PAIRS: &[(&str, &str, &str)] = &[
    ("CCNO", "N-hydroxyethanamine", "N-ethylhydroxylamine"),
    (
        "CCN(C)O",
        "N-hydroxy-N-methylethanamine",
        "N-ethyl-N-methylhydroxylamine",
    ),
    (
        "CCN(CC)O",
        "N-ethyl-N-hydroxyethanamine",
        "N,N-diethylhydroxylamine",
    ),
    (
        "CCNOC",
        "N-methoxyethanamine",
        "N-ethyl-O-methylhydroxylamine",
    ),
    ("CNOC", "N-methoxymethanamine", "N,O-dimethylhydroxylamine"),
    (
        "CCONc1ccccc1",
        "N-ethoxyaniline",
        "O-ethyl-N-phenylhydroxylamine",
    ),
    (
        "CCONC",
        "N-ethoxymethanamine",
        "O-ethyl-N-methylhydroxylamine",
    ),
    (
        "CCCN(O)C",
        "N-hydroxy-N-methylpropan-1-amine",
        "N-methyl-N-propylhydroxylamine",
    ),
    ("CNO", "N-hydroxymethanamine", "N-methylhydroxylamine"),
    (
        "CN(C)O",
        "N-hydroxy-N-methylmethanamine",
        "N,N-dimethylhydroxylamine",
    ),
];
fn request(name: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: name.into(),
        kind: Some(kind),
        language: NamingLanguage::English,
    }
}
fn options(kind: NameKind) -> NamingOptions {
    NamingOptions {
        kind,
        language: NamingLanguage::English,
    }
}
#[test]
fn hydroxylamine_alternatives_bind_their_own_n_and_o_sites() {
    let mut failures = vec![];
    for &(sm, pin, alt) in PAIRS {
        let g = smiles::parse_smiles(sm).unwrap();
        for (name, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            match structure_to_name(&g, &options(kind)) {
                Ok(n)
                    if n.name == name
                        && n.decisions.iter().any(|d| d.source_section == "P-62.4") => {}
                x => failures.push(format!("{name} generation {:?}", x.map(|n| n.name))),
            }
            match name_to_structure(&request(name, kind)) {
                Ok(p) if p.graph.is_isomorphic_to(&g).unwrap() => {}
                x => failures.push(format!("{name} parsing {:?}", x.map(|p| p.canonical_name))),
            }
        }
        let a = analyze_name(&request(alt, NameKind::Preferred), &Default::default()).unwrap();
        assert!(
            a.input_requirement.is_err() && a.parsed.graph.is_isomorphic_to(&g).unwrap(),
            "{alt}"
        );
    }
    assert!(failures.is_empty(), "{failures:?}");
}
#[test]
fn invalid_or_inferior_locants_cannot_gain_qualification() {
    for word in [
        "N,N,N-trimethylhydroxylamine",
        "N,O,O-trimethylhydroxylamine",
        "N,O-ethylhydroxylamine",
    ] {
        assert!(
            name_to_structure(&request(word, NameKind::Systematic)).is_err(),
            "{word}"
        );
    }
    for (word, sm) in [
        ("O-methyl-N-ethylhydroxylamine", "CCNOC"),
        ("N-methyl-N-methylhydroxylamine", "CN(C)O"),
    ] {
        let a = analyze_name(&request(word, NameKind::Systematic), &Default::default()).unwrap();
        assert!(
            a.input_requirement.is_err()
                && a.parsed
                    .graph
                    .is_isomorphic_to(&smiles::parse_smiles(sm).unwrap())
                    .unwrap(),
            "{word}"
        );
    }
}
const OXIMES: &[(&str, &str)] = &[
    (
        "CC(=NO)C(=NO)CC(=O)O",
        "3,4-bis(hydroxyimino)pentanoic acid",
    ),
    (
        "O=C(O)C1CC(=NO)CC(=NO)C1",
        "3,5-bis(hydroxyimino)cyclohexane-1-carboxylic acid",
    ),
    (
        "C1(C)(C(=O)O)C=CC(=NO)C=C1",
        "4-(hydroxyimino)-1-methylcyclohexa-2,5-diene-1-carboxylic acid",
    ),
    (
        "O=C(O)C1CC(=NO)CCC1",
        "3-(hydroxyimino)cyclohexane-1-carboxylic acid",
    ),
    (
        "O=C(O)C1CCC(=NO)CC1",
        "4-(hydroxyimino)cyclohexane-1-carboxylic acid",
    ),
    ("CC(=NO)CC(=O)O", "3-(hydroxyimino)butanoic acid"),
    ("CCC(=NO)C(=O)O", "2-(hydroxyimino)butanoic acid"),
    ("CC(=NO)CC(=O)OC", "methyl 3-(hydroxyimino)butanoate"),
];
#[test]
fn oxime_below_a_senior_carboxylic_site() {
    let mut failures = vec![];
    for &(sm, pin) in OXIMES {
        let g = smiles::parse_smiles(sm).unwrap();
        match structure_to_name(&g, &options(NameKind::Preferred)) {
            Ok(n)
                if n.name == pin
                    && n.decisions
                        .iter()
                        .any(|d| d.source_section == "P-68.3.1.1.2") => {}
            x => failures.push(format!(
                "{pin} generation {:?}",
                x.map(|n| (
                    n.name,
                    n.decisions
                        .into_iter()
                        .map(|d| d.source_section)
                        .collect::<Vec<_>>()
                ))
            )),
        }
        match name_to_structure(&request(pin, NameKind::Preferred)) {
            Ok(p) if p.graph.is_isomorphic_to(&g).unwrap() => {}
            x => failures.push(format!("{pin} parsing {:?}", x.map(|p| p.canonical_name))),
        }
    }
    assert!(failures.is_empty(), "{failures:?}");
}

// V3 pp.522,775 draw neutral Br with one or two terminal =O.
// Explicit connection tables avoid the bracket-SMILES valence boundary.
fn target(sm: &str) -> ChemicalGraphV1 {
    if matches!(sm, "CNBr=O" | "CN[Br](=O)=O") {
        let mut g = smiles::parse_smiles("CNBr").unwrap();
        let br = g
            .atoms
            .iter()
            .find(|a| a.atomic_number == 35)
            .unwrap()
            .id
            .clone();
        for i in 0..sm.matches("=O").count() {
            let id = format!("oxo{i}");
            g.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 8,
                implicit_hydrogens: 0,
                isotope: None,
                radical: RadicalState::None,
                formal_charge: 0,
            });
            g.components[0].atoms.push(id.clone());
            g.bonds.push(BondV1 {
                id: format!("oxo-bond{i}"),
                atoms: [br.clone(), id],
                kind: BondKind::Double,
                dative_direction: None,
            });
        }
        return g;
    }
    smiles::parse_smiles(sm).unwrap()
}
const SENIOR: &[(&str, &str, &str)] = &[
    ("CCNCl", "ethylhypochlorous amide", "N-chloroethanamine"),
    ("CCNBr", "ethylhypobromous amide", "N-bromoethanamine"),
    (
        "CCCCCCCNCl",
        "heptylhypochlorous amide",
        "N-chloroheptan-1-amine",
    ),
    ("CNBr=O", "methylbromous amide", "N-bromosylmethanamine"),
    ("CN[Br](=O)=O", "methylbromic amide", "N-bromylmethanamine"),
    ("CNN=O", "methylnitrous amide", "N-nitrosomethanamine"),
    ("CCNN=O", "ethylnitrous amide", "N-nitrosoethanamine"),
    ("CCCCCCNN=O", "hexylnitrous amide", "N-nitrosohexan-1-amine"),
    ("CCN[N+](=O)[O-]", "ethylnitramide", "N-nitroethanamine"),
    (
        "CN([N+](=O)[O-])[N+](=O)[O-]",
        "methyl(nitro)nitramide",
        "N,N-dinitromethanamine",
    ),
    (
        "CCN([N+](=O)[O-])[N+](=O)[O-]",
        "ethyl(nitro)nitramide",
        "N,N-dinitroethanamine",
    ),
];
#[test]
fn n_heteroatom_acid_parent_and_general_amine_are_distinct() {
    for &(sm, pin, alt) in SENIOR {
        let g = target(sm);
        for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
            let n =
                structure_to_name(&g, &options(kind)).unwrap_or_else(|e| panic!("{word} {e:?}"));
            assert_eq!(n.name, word);
            assert!(n.decisions.iter().any(|d| d.source_section == "P-62.4"));
            let parsed =
                name_to_structure(&request(word, kind)).unwrap_or_else(|e| panic!("{word} {e:?}"));
            assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "{word}");
        }
        let a = analyze_name(&request(alt, NameKind::Preferred), &Default::default()).unwrap();
        assert!(
            a.input_requirement.is_err() && a.parsed.graph.is_isomorphic_to(&g).unwrap(),
            "{alt}"
        );
    }
}
#[test]
fn equivalent_storage_and_bond_direction_preserve_parent_and_general_sources() {
    for &(sm, pin, alt) in SENIOR.iter().chain(PAIRS) {
        let mut g = target(sm);
        let mut state = 33u64;
        for _ in 0..4 {
            for i in (1..g.atoms.len()).rev() {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                g.atoms.swap(i, state as usize % (i + 1));
            }
            g.bonds.rotate_left(1);
            for b in &mut g.bonds {
                b.atoms.swap(0, 1);
            }
            for (word, kind) in [(pin, NameKind::Preferred), (alt, NameKind::Systematic)] {
                let n = EnglishIupac2013GraphV2Engine
                    .name_graph_v2(&ChemicalGraphV2::from_v1(&g), &options(kind))
                    .unwrap_or_else(|e| panic!("{word} {e:?}"));
                assert_eq!(n.name, word);
            }
        }
    }
}
#[test]
fn n_site_cannot_be_inferred_from_a_formula() {
    for (sm, wrong) in [
        ("ClCCN", "ethylhypochlorous amide"),
        ("CCON", "N-hydroxyethanamine"),
        ("CCNO", "O-ethylhydroxylamine"),
        ("CC(=O)NO", "N-hydroxyethanamine"),
        ("CC(C)NCl", "propylhypochlorous amide"),
    ] {
        let g = target(sm);
        assert!(
            !structure_to_name(&g, &options(NameKind::Preferred)).is_ok_and(|n| n.name == wrong),
            "{sm}"
        );
    }
}

#[test]
fn multiplied_oxygen_groups_keep_the_written_scope() {
    for (sm, word) in [
        ("CC(=NO)C(=NO)CC(=O)O", "3,4-di(hydroxyimino)pentanoic acid"),
        (
            "O=C(O)C1CC(=NO)CC(=NO)C1",
            "3,5-di(hydroxyimino)cyclohexane-1-carboxylic acid",
        ),
    ] {
        let a = analyze_name(&request(word, NameKind::Preferred), &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&target(sm)).unwrap());
        assert!(
            a.input_requirement.is_err() && a.supplied.designation.is_none(),
            "{word}"
        );
    }
    for (sm, word) in [
        ("CCCCCCCCCCNOCCCCCCCCCC", "N,O-di(decyl)hydroxylamine"),
        ("CCCCCCCCCCCCCN(O)C", "N-methyl-N-tridecylhydroxylamine"),
    ] {
        let g = target(sm);
        let n = structure_to_name(&g, &options(NameKind::Systematic)).unwrap();
        assert_eq!(n.name, word);
        assert!(
            name_to_structure(&request(word, NameKind::Systematic))
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
    }
}

#[test]
fn amide_preference_does_not_grant_retention_or_a_free_valence() {
    for word in [
        "ethylhypochlorous amide",
        "ethylnitramide",
        "methylnitrous amide",
    ] {
        let a = analyze_name(&request(word, NameKind::Preferred), &Default::default()).unwrap();
        assert_eq!(a.supplied.is_retained, Some(false), "{word}");
        assert!(name_to_structure(&request(word, NameKind::Retained)).is_err());
    }
    for (word, kind) in [
        ("N-ethylhydroxylamine", NameKind::Systematic),
        ("O-ethylhydroxylamine", NameKind::Preferred),
        ("ethylhypochlorous amide", NameKind::Preferred),
        ("N-nitroethanamine", NameKind::Systematic),
    ] {
        assert!(
            name_to_structure_with_context(
                &request(word, kind),
                NameInterpretationContext::Substituent
            )
            .is_err(),
            "{word}"
        );
        assert!(
            name_to_structure_with_context(
                &request(word, kind),
                NameInterpretationContext::Molecular
            )
            .is_ok(),
            "{word}"
        );
    }
}
