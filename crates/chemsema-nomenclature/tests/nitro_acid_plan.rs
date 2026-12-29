use chemsema_nomenclature::*;
const TARGETS: &[(&str, &str)] = &[
    (
        "O=C(O)c1c(N)ccc([N+](=O)[O-])c1",
        "2-amino-5-nitrobenzoic acid",
    ),
    (
        "NC1=CC=C([N+]([O-])=O)C=C1C(O)=O",
        "2-amino-5-nitrobenzoic acid",
    ),
    (
        "O=C(O)c1c([N+](=O)[O-])ccc(N)c1",
        "5-amino-2-nitrobenzoic acid",
    ),
    (
        "O=C(O)c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1",
        "3,5-dinitrobenzoic acid",
    ),
    (
        "O=C(O)c1ccc(Cl)cc1[N+](=O)[O-]",
        "4-chloro-2-nitrobenzoic acid",
    ),
    ("O=C(O)c1ccc([N+](=O)[O-])cc1", "4-nitrobenzoic acid"),
    (
        "O=C(O)c1cc([N+](=O)[O-])cc(N)c1",
        "3-amino-5-nitrobenzoic acid",
    ),
    (
        "O=C(O)c1c(O)cc([N+](=O)[O-])cc1",
        "2-hydroxy-4-nitrobenzoic acid",
    ),
    ("COC(=O)c1ccc([N+](=O)[O-])cc1", "methyl 4-nitrobenzoate"),
    (
        "CCOC(=O)c1c(N)ccc([N+]([O-])=O)c1",
        "ethyl 2-amino-5-nitrobenzoate",
    ),
    (
        "COC(=O)c1cc([N+](=O)[O-])cc([N+](=O)[O-])c1",
        "methyl 3,5-dinitrobenzoate",
    ),
    ("CC(=O)Oc1ccc([N+](=O)[O-])cc1", "4-nitrophenyl acetate"),
    (
        "O=C(Oc1ccc([N+](=O)[O-])cc1)c1cc([N+](=O)[O-])ccc1",
        "4-nitrophenyl 3-nitrobenzoate",
    ),
    (
        "O=C(Oc1cc([N+](=O)[O-])ccc1)c1ccc([N+](=O)[O-])cc1",
        "3-nitrophenyl 4-nitrobenzoate",
    ),
    (
        "CC(=O)Oc1cc([N+](=O)[O-])cc([N+](=O)[O-])c1",
        "3,5-dinitrophenyl acetate",
    ),
    (
        "CC(=O)Oc1c([N+](=O)[O-])cc(Cl)cc1",
        "4-chloro-2-nitrophenyl acetate",
    ),
];
#[test]
fn nitro_and_other_prefixes_share_the_numbered_acid_parent() {
    let language = NamingLanguage::English;
    let opts = NamingOptions {
        kind: NameKind::Preferred,
        language,
    };
    let mut errors = vec![];
    for &(sm, name) in TARGETS {
        let g = smiles::parse_smiles(sm).unwrap();
        let mut reordered = g.clone();
        let mut state = 73u64;
        for i in (1..reordered.atoms.len()).rev() {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            reordered.atoms.swap(i, state as usize % (i + 1));
        }
        reordered.bonds.reverse();
        for b in &mut reordered.bonds {
            b.atoms.swap(0, 1);
        }
        for g in [&g, &reordered] {
            match structure_to_name(g, &opts) {
                Ok(n)
                    if n.name == name
                        && [
                            "P-61.5.1",
                            if name.ends_with("ate") {
                                "P-65.6.3.3.1"
                            } else {
                                "P-65.1.2.4"
                            },
                        ]
                        .iter()
                        .all(|s| n.decisions.iter().any(|d| &d.source_section == s)) => {}
                r => errors.push(format!("{sm} generation {r:?}")),
            }
        }
        let input = NameInput {
            name: name.into(),
            language,
            kind: Some(NameKind::Preferred),
        };
        match name_to_structure(&input) {
            Ok(p) if chemistry::same_benzene_core_representation(&p.graph, &g).unwrap() => {}
            r => errors.push(format!("{sm} source {r:?}")),
        }
    }
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}
#[test]
fn wrong_direction_and_citation_retain_positions_without_pin() {
    let language = NamingLanguage::English;
    let g = smiles::parse_smiles(TARGETS[0].0).unwrap();
    for word in [
        "6-amino-3-nitrobenzoic acid",
        "5-nitro-2-aminobenzoic acid",
        "2-amino-05-nitrobenzoic acid",
    ] {
        let input = NameInput {
            name: word.into(),
            language,
            kind: Some(NameKind::Preferred),
        };
        let a =
            analyze_name(&input, &Default::default()).unwrap_or_else(|e| panic!("{word}: {e:?}"));
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap());
        assert!(a.input_requirement.is_err(), "{word}");
    }
    for word in [
        "5-nitroanthranilic acid",
        "2,4-nitrobenzoic acid",
        "2,2-dinitrobenzoic acid",
        "1-nitrobenzoic acid",
    ] {
        let input = NameInput {
            name: word.into(),
            language,
            kind: Some(NameKind::Preferred),
        };
        assert!(name_to_structure(&input).is_err(), "{word}");
    }
}
