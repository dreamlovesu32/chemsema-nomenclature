//! Independent connectivity and qualification controls for oxygen junctions.
use chemsema_nomenclature::*;

fn pin(name: &str) -> NameInput {
    NameInput {
        name: name.into(),
        kind: Some(NameKind::Preferred),
        language: NamingLanguage::English,
    }
}

#[test]
fn shared_and_distinct_oxygens_preserve_all_acyl_and_alkyl_sites() {
    let options = NamingOptions {
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
    };
    for (smiles, name) in [
        (
            "CCCCCCCCCCCCCCCCOCCCCCCCCCCCCC",
            "1-(tridecyloxy)hexadecane",
        ),
        ("CCCCCC(O)OCCCCC", "1-(pentyloxy)hexan-1-ol"),
        ("CCCCCCCCCC(O)OCCCCCCCCCC", "1-(decyloxy)decan-1-ol"),
        ("CCCCCCOCCCCC", "1-(pentyloxy)hexane"),
        ("CC(=O)OC(=O)C", "acetic anhydride"),
        ("CCCCCC(=O)OC(=O)CCCCC", "hexanoic anhydride"),
        (
            "C1CCCCC1C(=O)OC(=O)C1CCCCC1",
            "cyclohexanecarboxylic anhydride",
        ),
        ("ClCC(=O)OC(=O)CCl", "chloroacetic anhydride"),
        ("CC(=O)OC(=O)CC", "acetic propanoic anhydride"),
        ("CC(=O)OC(=O)CCl", "acetic chloroacetic anhydride"),
        ("CC(=O)OC(=O)c1ccccc1", "acetic benzoic anhydride"),
        ("CC(C)C(=O)OC(=O)C(C)C", "2-methylpropanoic anhydride"),
        ("C=CC(=O)OC(=O)CC", "propanoic prop-2-enoic anhydride"),
        (
            "OCC(=O)OC(=O)c1ccc(Cl)cc1",
            "4-chlorobenzoic hydroxyacetic anhydride",
        ),
        (
            "C1CCCC1C(=O)OC(=O)CCBr",
            "3-bromopropanoic cyclopentanecarboxylic anhydride",
        ),
        ("O=COC(=O)C", "acetic formic anhydride"),
        ("N#CCC(=O)OC(=O)C", "acetic cyanoacetic anhydride"),
        ("O=COC=O", "formic anhydride"),
        ("O=COC(=O)OC=O", "carbonic diformic dianhydride"),
        ("O=COC(=O)OC(=O)OC=O", "dicarbonic diformic dianhydride"),
        ("COC", "methoxymethane"),
        ("COCC", "methoxyethane"),
        ("CCOCC", "ethoxyethane"),
        ("COCCC", "1-methoxypropane"),
        ("COC(C)C", "2-methoxypropane"),
        ("CCOCCC", "1-ethoxypropane"),
        ("CCCOCCCC", "1-propoxybutane"),
        (
            "CCCCCCCCCC(OCCCCCCCCCC)OCCCCCCCCCC",
            "1,1-bis(decyloxy)decane",
        ),
        ("CCCCCC(OCCCC)OCCC", "1-butoxy-1-propoxyhexane"),
        ("CCC(OC)(OCC)CCC", "3-ethoxy-3-methoxyhexane"),
        ("CCCC(O)OCC", "1-ethoxybutan-1-ol"),
        ("CCOC(OCC)CC", "1,1-diethoxypropane"),
        ("COC(OC)CC", "1,1-dimethoxypropane"),
        ("CCOC(OCC)C", "1,1-diethoxyethane"),
        ("CCOCCCOCC", "1,3-diethoxypropane"),
    ] {
        let mut g = smiles::parse_smiles(smiles).unwrap();
        let source = pin(name);
        let parsed = name_to_structure(&source).unwrap_or_else(|err| panic!("{name}: {err:?}"));
        assert!(g.is_isomorphic_to(&parsed.graph).unwrap(), "{name}");
        assert!(
            name_to_structure_v2(&source)
                .unwrap()
                .graph
                .is_isomorphic_to(&ChemicalGraphV2::from_v1(&g))
                .unwrap(),
            "{name}"
        );
        for _ in 0..2 {
            let result =
                structure_to_name(&g, &options).unwrap_or_else(|err| panic!("{smiles}: {err:?}"));
            assert_eq!(result.name, name, "{smiles}");
            g.atoms.sort_by_key(|a| {
                a.id.bytes()
                    .fold(17u32, |h, b| h.wrapping_mul(16777619) ^ u32::from(b))
            });
            g.bonds.reverse();
            for b in &mut g.bonds {
                b.atoms.swap(0, 1);
            }
        }
    }
}

#[test]
fn nonpreferred_order_repetition_and_multiplier_keep_the_graph() {
    for (smiles, name) in [
        (
            "CCCCCCCCCCCCCCCC(OCCCCCCCCCC)(OCCCCCCCCCC)OCCCCCCCCCC",
            "1,1,1-tridecyloxyhexadecane",
        ),
        ("CC(=O)OC(=O)CC", "propanoic acetic anhydride"),
        ("CC(=O)OC(=O)C", "acetic acetic anhydride"),
        ("CCCCCCCCCC(OCCCCCCCCCC)OCCCCCCCCCC", "1,1-didecyloxydecane"),
    ] {
        let g = smiles::parse_smiles(smiles).unwrap();
        let source = pin(name);
        let a = analyze_name(&source, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert!(a.supplied.designation.is_none(), "{name}");
        assert!(a.input_requirement.is_err(), "{name}");
        assert!(name_to_structure(&source).is_err(), "{name}");
        assert!(name_to_structure_v2(&source).is_err(), "{name}");
    }
}

#[test]
fn unframed_compound_alkoxy_uses_the_actual_number_of_sites() {
    for (smiles, name) in [
        ("CCCCCCCCCCCCCCCCOCCCCCCCCCCCCC", "1-tridecyloxyhexadecane"),
        ("CCCCCC(O)OCCCCC", "1-pentyloxyhexan-1-ol"),
        ("CCCCCCCCCC(O)OCCCCCCCCCC", "1-decyloxydecan-1-ol"),
        ("CCCCCCOCCCCC", "1-pentyloxyhexane"),
    ] {
        let g = smiles::parse_smiles(smiles).unwrap();
        let mut source = pin(name);
        let a = analyze_name(&source, &Default::default()).unwrap();
        assert!(a.parsed.graph.is_isomorphic_to(&g).unwrap(), "{name}");
        assert_eq!(
            a.supplied.designation,
            Some(english::general::NameDesignation::GeneralSystematic)
        );
        assert!(name_to_structure(&source).is_err());
        source.kind = Some(NameKind::Systematic);
        assert!(
            name_to_structure(&source)
                .unwrap()
                .graph
                .is_isomorphic_to(&g)
                .unwrap()
        );
    }
    let mut ambiguous = pin("tridecyloxymethane");
    ambiguous.kind = None;
    assert!(analyze_name(&ambiguous, &Default::default()).is_err());
}
