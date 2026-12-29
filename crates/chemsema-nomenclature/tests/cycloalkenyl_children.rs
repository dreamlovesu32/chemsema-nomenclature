//! P-32.1.2, P-62.2.2.2. Ring and chain unsaturation have separate numbering.
use chemsema_nomenclature::*;
fn input(s: &str, k: NameKind) -> NameInput {
    NameInput {
        name: s.into(),
        language: NamingLanguage::English,
        kind: Some(k),
    }
}
fn check(sm: &str, pin: &str, forms: &[&str]) {
    let mut g = smiles::parse_smiles(sm).unwrap();
    for _ in 0..2 {
        let n = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(n.name, pin, "{sm}");
        rules::validate_decision_trace(&n.decisions).unwrap();
        assert!(
            n.decisions.iter().any(|d| d.source_section == "P-32.1.2"),
            "{pin}"
        );
        g.atoms.reverse();
        g.atoms.rotate_left(3);
        g.bonds.reverse();
    }
    for (source, k) in std::iter::once((pin, NameKind::Preferred))
        .chain(forms.iter().map(|s| (*s, NameKind::Systematic)))
    {
        let p = name_to_structure(&input(source, k)).unwrap_or_else(|e| panic!("{source} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{source}");
        if k == NameKind::Systematic {
            assert!(name_to_structure(&input(source, NameKind::Preferred)).is_err());
        }
    }
}
#[test]
fn two_numberings_one_nitrogen() {
    check(
        "CN(C)C(C)C=CC1CC=C(C)CC1",
        "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        &[
            "dimethyl[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]azane",
            "dimethyl[4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-yl]amine",
        ],
    );
}
#[test]
fn ene_precedes_methyl() {
    check(
        "CN(C)C(C)C=CC1CC=CCC1C",
        "N,N-dimethyl-4-(6-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
        &[],
    );
}
#[test]
fn amide_free_valence_precedes_double_bond() {
    check("CC(=O)NC1CCCCC=1", "N-(cyclohex-1-en-1-yl)acetamide", &[]);
    check("CC(=O)NC1C=CCC1", "N-(cyclopent-2-en-1-yl)acetamide", &[]);
}
#[test]
fn cyclic_child_on_a_carboxylic_acid() {
    check(
        "O=C(O)CCC1C=CCC1",
        "3-(cyclopent-2-en-1-yl)propanoic acid",
        &[],
    );
}

#[test]
fn independent_double_positions_and_nonpreferred_direction() {
    check(
        "CC(=O)NC1C=CC=CC1",
        "N-(cyclohexa-2,4-dien-1-yl)acetamide",
        &[],
    );
    check(
        "CC(=O)N(C1CC=CC1)C1CC=CC1",
        "N,N-di(cyclopent-3-en-1-yl)acetamide",
        &[],
    );
    for w in [
        "3-(cyclopent-4-en-1-yl)propanoic acid",
        "N-(cyclopent-4-en-1-yl)acetamide",
        "N-(cyclopent-6-en-1-yl)acetamide",
        "N-(cyclopent-2,3-dien-1-yl)acetamide",
    ] {
        assert!(
            name_to_structure(&input(w, NameKind::Preferred)).is_err(),
            "{w}"
        );
    }
}

#[test]
fn first_group_of_nitrogen_parent_keeps_ring_double_bond() {
    let target = smiles::parse_smiles("CNC1C=CCC1").unwrap();
    for s in [
        "(cyclopent-2-en-1-yl)(methyl)azane",
        "(cyclopent-2-en-1-yl)(methyl)amine",
    ] {
        let a = analyze_name(&input(s, NameKind::Systematic), &Default::default())
            .unwrap_or_else(|e| panic!("{s} {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic),
            "{s} {:?}",
            a.supplied
        );
        assert!(name_to_structure(&input(s, NameKind::Systematic)).is_ok());
        assert!(name_to_structure(&input(s, NameKind::Preferred)).is_err());
    }
}
