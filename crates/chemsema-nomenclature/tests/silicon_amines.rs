//! Independent structures for P-62.2.1.2-.3, P-62.2.2.1 and P-51.4.1.
use chemsema_nomenclature::*;
use english::general::NameDesignation as D;
fn input(word: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: word.into(),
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
fn verify(sm: &str, word: &str, designation: D, general: &[&str]) {
    let mut g = smiles::parse_smiles(sm).unwrap();
    let kind = if designation == D::Preferred {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    for _ in 0..2 {
        let n = structure_to_name(&g, &options(kind)).unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(n.name, word, "{sm}");
        assert_eq!(n.iupac_designation(), Some(designation));
        rules::validate_decision_trace(&n.decisions).unwrap();
        g.atoms.rotate_left(1);
        g.bonds.reverse();
    }
    let p = name_to_structure(&input(word, kind)).unwrap_or_else(|e| panic!("{word} {e:?}"));
    assert!(p.graph.is_isomorphic_to(&g).unwrap());
    if kind == NameKind::Systematic {
        assert!(name_to_structure(&input(word, NameKind::Preferred)).is_err());
        assert!(structure_to_name(&g, &options(NameKind::Preferred)).is_err());
    }
    for source in general {
        let p = name_to_structure(&input(source, NameKind::Systematic))
            .unwrap_or_else(|e| panic!("{source} {e:?}"));
        assert!(p.graph.is_isomorphic_to(&g).unwrap());
        assert!(name_to_structure(&input(source, NameKind::Preferred)).is_err());
    }
}
#[test]
fn silicon_ligands_and_preselection() {
    verify(
        "[SiH3]N[SiH3]",
        "N-silylsilanamine",
        D::Preselected,
        &["disilylazane", "(disilyl)amine"],
    );
    verify(
        "[SiH3]N([SiH3])[SiH3]",
        "N,N-disilylsilanamine",
        D::Preselected,
        &["trisilylazane", "(trisilyl)amine"],
    );
}
#[test]
fn substituted_silicon_sites() {
    verify(
        "CCCCCCCCCC[Si](CCCCCCCCCC)(CCCCCCCCCC)N",
        "1,1,1-tri(decyl)silanamine",
        D::Preferred,
        &["[tri(decyl)silyl]amine"],
    );
    assert!(name_to_structure(&input("1,1,1-tridecylsilanamine", NameKind::Preferred)).is_err());
    verify(
        "C[Si](C)(C)N",
        "1,1,1-trimethylsilanamine",
        D::Preferred,
        &["(trimethylsilyl)azane", "(trimethylsilyl)amine"],
    );
    verify(
        "CC[Si](CC)(CC)N",
        "1,1,1-triethylsilanamine",
        D::Preferred,
        &["(triethylsilyl)amine"],
    );
}
#[test]
fn principal_site_outside_the_skeleton() {
    verify(
        "CSC[SiH2]CSC[SiH2]CCN",
        "2,6-dithia-4,8-disiladecan-10-amine",
        D::Preferred,
        &[
            "(2,6-dithia-4,8-disiladecan-10-yl)azane",
            "(2,6-dithia-4,8-disiladecan-10-yl)amine",
        ],
    );
    verify(
        "CSC[SiH2]CSC[SiH2]C(N)C",
        "2,6-dithia-4,8-disiladecan-9-amine",
        D::Preferred,
        &[],
    );
    verify(
        "NC[SiH2]C[SiH2]C[SiH2]C[SiH2]C",
        "2,4,6,8-tetrasilanonan-1-amine",
        D::Preferred,
        &[],
    );
    verify(
        "COC[SiH2]COC[SiH2]CCN",
        "2,6-dioxa-4,8-disiladecan-10-amine",
        D::Preferred,
        &[],
    );
}
#[test]
fn amino_n_does_not_supply_the_fourth_unit() {
    let g = smiles::parse_smiles("CSC[SiH2]CSCCN").unwrap();
    assert!(matches!(
        structure_to_name(&g, &options(NameKind::Preferred)),
        Err(NamingFailure::Unresolved { .. })
    ));
    for word in [
        "2,6-dithia-4,8-disiladecan-12-amine",
        "2,6-dithia-4,8-disiladecan-09-amine",
        "2,6-dithia-4-silaoctan-8-amine",
    ] {
        assert!(
            name_to_structure(&input(word, NameKind::Preferred)).is_err(),
            "{word}"
        )
    }
}
