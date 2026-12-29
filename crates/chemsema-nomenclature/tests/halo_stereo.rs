//! P-59.2.5 p493. Independent SMILES, checked with RDKit 2026.03.4
//! rdCIPLabeler.AssignCIPLabels for these Rule 1a centres.
use chemsema_nomenclature::*;
const CASES: &[(&str, &str)] = &[
    (
        "FC(F)(Cl)[C@H](Br)I",
        "(2R)-2-bromo-1-chloro-1,1-difluoro-2-iodoethane",
    ),
    (
        "FC(F)(Cl)[C@@H](Br)I",
        "(2S)-2-bromo-1-chloro-1,1-difluoro-2-iodoethane",
    ),
    (
        "FC(F)(Br)[C@](F)(Cl)I",
        "(2S)-1-bromo-2-chloro-1,1,2-trifluoro-2-iodoethane",
    ),
    (
        "FC(F)(Br)[C@@](F)(Cl)I",
        "(2R)-1-bromo-2-chloro-1,1,2-trifluoro-2-iodoethane",
    ),
    ("F[C@H](Cl)CC", "(1R)-1-chloro-1-fluoropropane"),
    ("C[C@H](Br)CC", "(2S)-2-bromobutane"),
    (
        "Br[C@H](Cl)C(F)(F)F",
        "(2S)-2-bromo-2-chloro-1,1,1-trifluoroethane",
    ),
];
#[test]
fn chain_cip() {
    for &(sm, name) in CASES {
        let mut g = smiles::parse_smiles(sm).unwrap();
        let p = english::parse_stereochemical_name(name).unwrap_or_else(|e| panic!("{name} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name} {p:?}");
        for i in 0..g.atoms.len() {
            g.atoms.rotate_left(1);
            g.bonds.reverse();
            if i % 2 == 1 {
                g.atoms.swap(0, 2);
            }
            let out = english::name_stereochemical_compound(&g)
                .unwrap_or_else(|e| panic!("{name} {e:?}"));
            assert_eq!(out.name, name);
        }
    }
}
#[test]
fn public_halo() {
    let language = NamingLanguage::English;
    for &(sm, name) in CASES {
        let g = smiles::parse_smiles(sm).unwrap();
        let kind = NameKind::Preferred;
        let p = name_to_structure(&NameInput {
            language,
            name: name.into(),
            kind: Some(kind),
        })
        .unwrap_or_else(|e| panic!("{name} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        let a = analyze_name(
            &NameInput {
                language,
                name: name.into(),
                kind: Some(kind),
            },
            &NameAnalysisOptions::default(),
        )
        .unwrap();
        assert!(a.input_requirement.is_ok());
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::Preferred)
        );
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        let out = structure_to_name(&g, &NamingOptions { language, kind })
            .unwrap_or_else(|e| panic!("{name} {e:?}"));
        assert_eq!(out.name, name);
        for d in [p.decisions, out.decisions] {
            for rule in ["P-91.3", "P-92.1.6"] {
                assert!(d.iter().any(|x| x.source_section == rule), "{name} {d:?}");
            }
            if name.ends_with("ethane") {
                assert!(d.iter().any(|x| x.source_section == "P-59.2.5"));
            }
        }
    }
}
#[test]
fn refuse_invalid_centres() {
    for name in [
        "(1S)-2-bromobutane",
        "(2S)-2-bromopropane",
        "(1S)-1,1-difluoroethane",
        "(3S)-3-bromobutane",
        "(2R,2S)-2-bromobutane",
    ] {
        assert!(english::parse_stereochemical_name(name).is_err(), "{name}");
    }
}

#[test]
fn noncanonical_locant_preserves_structure_only() {
    let mut input = NameInput {
        language: NamingLanguage::English,
        name: "(02S)-2-bromobutane".into(),
        kind: None,
    };
    let parsed = name_to_structure(&input).unwrap();
    assert!(
        parsed
            .graph
            .is_isomorphic_to(&smiles::parse_smiles("C[C@H](Br)CC").unwrap())
            .unwrap()
    );
    input.kind = Some(NameKind::Preferred);
    assert!(name_to_structure(&input).is_err());
    assert!(
        analyze_name(&input, &NameAnalysisOptions::default())
            .unwrap()
            .input_requirement
            .is_err()
    );
}
