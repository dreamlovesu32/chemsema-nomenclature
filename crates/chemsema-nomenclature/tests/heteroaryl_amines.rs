//! Independently positioned N and NH atoms, V3 pp.373,512–513.
use chemsema_nomenclature::*;
fn input(word: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: word.into(),
        kind: Some(kind),
        language: NamingLanguage::English,
    }
}
fn verify(sm: &str, word: &str, forms: &[&str]) {
    let mut g = smiles::parse_smiles(sm).unwrap();
    for _ in 0..2 {
        let selected = structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(selected.name, word);
        rules::validate_decision_trace(&selected.decisions).unwrap();
        g.atoms
            .sort_by_key(|a| a.id.bytes().fold(0u32, |n, b| (n * 7 + u32::from(b)) % 19));
        g.bonds.reverse();
    }
    for (source, kind) in std::iter::once((word, NameKind::Preferred))
        .chain(forms.iter().map(|w| (*w, NameKind::Systematic)))
    {
        let p =
            name_to_structure(&input(source, kind)).unwrap_or_else(|e| panic!("{source} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap(), "{source}");
        assert_eq!(p.canonical_name, word);
        if kind == NameKind::Systematic {
            assert!(name_to_structure(&input(source, NameKind::Preferred)).is_err())
        }
    }
}
#[test]
fn pyridine_beats_benzene() {
    verify(
        "n1ccc(Nc2ccccc2)cc1",
        "N-phenylpyridin-4-amine",
        &["phenyl-4-pyridylamine"],
    );
    let g = smiles::parse_smiles("C1=CC=CC=C1NC1=CC=CN=C1").unwrap();
    assert_eq!(
        structure_to_name(
            &g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred
            }
        )
        .unwrap()
        .name,
        "N-phenylpyridin-3-amine"
    );
    verify(
        "c1ccccc1Nc1cccnc1",
        "N-phenylpyridin-3-amine",
        &["phenyl(pyridin-3-yl)azane", "phenyl(pyridin-3-yl)amine"],
    );
    verify("n1ccccc1Nc1ccccc1", "N-phenylpyridin-2-amine", &[]);
    verify("n1ccc(Nc2ccccc2)cc1", "N-phenylpyridin-4-amine", &[]);
}
#[test]
fn nitrogen_ring_precedes_oxygen_ring() {
    verify(
        "[nH]1cc(Nc2ccoc2)cc1",
        "N-(furan-3-yl)-1H-pyrrol-3-amine",
        &["3-furyl(1H-pyrrol-3-yl)amine"],
    );
    verify(
        "o1cccc1Nc1ccc[nH]1",
        "N-(furan-2-yl)-1H-pyrrol-2-amine",
        &[
            "(furan-2-yl)(1H-pyrrol-2-yl)azane",
            "2-furyl(1H-pyrrol-2-yl)azane",
            "(furan-2-yl)(1H-pyrrol-2-yl)amine",
            "2-furyl(1H-pyrrol-2-yl)amine",
        ],
    );
    verify(
        "[nH]1cc(Nc2ccoc2)cc1",
        "N-(furan-3-yl)-1H-pyrrol-3-amine",
        &[],
    );
    verify("n1ccc(Nc2ccco2)cc1", "N-(furan-2-yl)pyridin-4-amine", &[]);
}
#[test]
fn compare_other_heteroatoms_and_ring_sizes() {
    verify("o1cccc1Nc1cccs1", "N-(thiophen-2-yl)furan-2-amine", &[]);
    verify(
        "[nH]1cccc1Nc1ccccn1",
        "N-(1H-pyrrol-2-yl)pyridin-2-amine",
        &[],
    );
}
#[test]
fn wrong_parent_and_reversed_citation_do_not_acquire_pin() {
    for w in [
        "N-(pyridin-3-yl)aniline",
        "N-phenylpyridin-5-amine",
        "N-(1H-pyrrol-2-yl)furan-2-amine",
        "(pyridin-3-yl)phenylamine",
    ] {
        assert!(
            name_to_structure(&input(w, NameKind::Preferred)).is_err(),
            "{w}"
        );
    }
    assert!(name_to_structure(&input("(pyridin-3-yl)phenylamine", NameKind::Systematic)).is_err());
}

#[test]
fn hydro_locants_and_senior_fused_parent() {
    verify(
        "c1ccc2cc(Nc3ccc4CCCCc4c3)ccc2c1",
        "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
        &[
            "2-naphthyl(5,6,7,8-tetrahydro-2-naphthyl)azane",
            "2-naphthyl(5,6,7,8-tetrahydro-2-naphthyl)amine",
        ],
    );
    verify(
        "c1ccc2c(Nc3cccc4CCCCc34)cccc2c1",
        "N-(5,6,7,8-tetrahydronaphthalen-1-yl)naphthalen-1-amine",
        &["1-naphthyl(5,6,7,8-tetrahydro-1-naphthyl)amine"],
    );
    verify(
        "c1ccc2cc(Nc3cccc4CCCCc34)ccc2c1",
        "N-(5,6,7,8-tetrahydronaphthalen-1-yl)naphthalen-2-amine",
        &[],
    );
}
#[test]
fn fused_and_single_ring_candidates() {
    verify(
        "c1ccc2cc(Nc3ccccc3)ccc2c1",
        "N-phenylnaphthalen-2-amine",
        &[],
    );
    verify(
        "c1ccc2cc(Nc3cccnc3)ccc2c1",
        "N-(naphthalen-2-yl)pyridin-3-amine",
        &[],
    );
}
