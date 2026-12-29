//! P-62.2.4.1.3 and P-51.4.1.3, V3 pp.435, 516-518.
use chemsema_nomenclature::*;
fn input(name: &str, kind: NameKind) -> NameInput {
    NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(kind),
    }
}
fn verify(sm: &str, pin: &str, general: Option<&str>) {
    let mut g = smiles::parse_smiles(sm).unwrap();
    let opts = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    g.atoms
        .sort_by_key(|a| a.id.bytes().fold(0u32, |n, c| (31 * n + u32::from(c)) % 97));
    g.bonds.reverse();
    for _ in 0..2 {
        let named = structure_to_name(&g, &opts).unwrap_or_else(|e| panic!("{sm} {e:?}"));
        assert_eq!(named.name, pin, "{sm}");
        rules::validate_decision_trace(&named.decisions).unwrap();
        g.atoms.reverse();
    }
    let parsed =
        name_to_structure(&input(pin, opts.kind)).unwrap_or_else(|e| panic!("{pin} {e:?}"));
    if sm.contains("C1=CC=") {
        assert!(
            chemistry::same_benzene_core_representation(&parsed.graph, &g).unwrap(),
            "{sm}"
        );
    } else {
        assert!(parsed.graph.is_isomorphic_to(&g).unwrap(), "{sm}");
    }
    if let Some(source) = general {
        let a = analyze_name(&input(source, opts.kind), &Default::default())
            .unwrap_or_else(|e| panic!("{source} {e:?}"));
        assert!(a.input_requirement.is_err());
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(
            a.supplied.general_use,
            Some(true),
            "{source} {:?}",
            a.supplied
        );
        assert!(name_to_structure(&input(source, NameKind::Systematic)).is_ok());
    }
}
#[test]
fn replacement_excludes_both_suffix_atoms() {
    verify(
        "NCCNCCNCCNCCNCCN",
        "3,6,9,12-tetraazatetradecane-1,14-diamine",
        Some("N1,N2-bis{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine"),
    );
    verify(
        "NCCNCCNCCNCCNCCNCCN",
        "3,6,9,12,15-pentaazaheptadecane-1,17-diamine",
        None,
    );
    verify(
        "NCCCNCCNCCNCCNCCN",
        "3,6,9,12-tetraazapentadecane-1,15-diamine",
        None,
    );
}
#[test]
fn equivalent_terminal_diamines() {
    verify(
        "NCCNCCNCCNCCN",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)",
        Some("N1-(2-aminoethyl)-N2-{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine"),
    );
    verify(
        "NCCCNCCNCCNCCCN",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(propane-1,3-diamine)",
        None,
    );
    verify("NCCNCNCCN", "N1,N1'-methylenedi(ethane-1,2-diamine)", None);
    verify(
        "NCCNCCNCCN",
        "N1,N1'-(ethane-1,2-diyl)di(ethane-1,2-diamine)",
        None,
    );
}
#[test]
fn compare_unequal_diamine_parents() {
    verify("NCCNCN", "N1-(aminomethyl)ethane-1,2-diamine", None);
    verify("NCCNCCN", "N1-(2-aminoethyl)ethane-1,2-diamine", None);
    verify(
        "NCNCCNCCNCCN",
        "N1-{2-[(2-aminoethyl)amino]ethyl}-N2-(aminomethyl)ethane-1,2-diamine",
        None,
    );
}
#[test]
fn principal_n_is_not_a_replacement_locant() {
    for word in [
        "N1,N1''-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)",
        "N1-(²-aminoethyl)ethane-1,2-diamine",
        "1,4,7,10-tetraazadecane",
        "1,4,7,10,13-pentaazatridecane",
        "1,4,7,10,13,16-hexaazahexadecane",
    ] {
        assert!(
            name_to_structure(&input(word, NameKind::Preferred)).is_err(),
            "{word}"
        );
    }
    verify("NCCN", "ethane-1,2-diamine", Some("ethylenediamine"));
}

#[test]
fn index_prime_and_multiplier_must_refer_to_actual_sites() {
    for s in [
        "N1'-{2-[(2-aminoethyl)amino]ethyl}-N2-(aminomethyl)ethane-1,2-diamine",
        "N2-(aminomethyl)-N1-{2-[(2-aminoethyl)amino]ethyl}ethane-1,2-diamine",
        "N3-(aminomethyl)ethane-1,2-diamine",
        "N1,N1-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)",
        "3,6,9,12-triazatetradecane-1,14-diamine",
        "3,6,9,14-tetraazatetradecane-1,14-diamine",
    ] {
        assert!(
            name_to_structure(&input(s, NameKind::Preferred)).is_err(),
            "{s}"
        );
    }
    let n = "N¹,N¹′-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)";
    let target = smiles::parse_smiles("NCCNCCNCCNCCN").unwrap();
    assert!(
        name_to_structure(&input(n, NameKind::Preferred))
            .unwrap()
            .graph
            .is_isomorphic_to(&target)
            .unwrap()
    );
}

#[test]
fn phenylene_bridges_use_ring_bonds() {
    for (site, sm) in [
        (2, "NCCCNCCc1ccccc1CCNCCCN"),
        (3, "NCCCNCCc1cccc(CCNCCCN)c1"),
        (4, "NCCCNCCc1ccc(CCNCCCN)cc1"),
    ] {
        verify(
            sm,
            &format!("N1,N1'-[1,{site}-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)"),
            None,
        );
    }
    verify(
        "NCCCCNCCCC1=CC=C(CCCNCCCCN)C=C1",
        "N1,N1'-[1,4-phenylenedi(propane-3,1-diyl)]di(butane-1,4-diamine)",
        None,
    );
}
#[test]
fn general_arms_survive_long_replacement_parents() {
    verify(
        "NCCNCCNCCNCCNCCNCCNCCN",
        "3,6,9,12,15,18-hexaazaicosane-1,20-diamine",
        Some("N1,N2-bis[2-({2-[(2-aminoethyl)amino]ethyl}amino)ethyl]ethane-1,2-diamine"),
    );
}
