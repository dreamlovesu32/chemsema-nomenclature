//! P-65.6.3.3.4 regression tests exercise the public mapped ester paths.
#[cfg(test)]
mod tests {
    use crate::*;
    fn read(name: &str, kind: NameKind) -> Result<NameParseResult, NamingFailure> {
        name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
    }
    fn preferred(g: &crate::graph::ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
        structure_to_name(
            g,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
    }

    #[test]
    fn mapped_network_general_survives_pending_preferred_method() {
        let mixed = crate::smiles::parse_smiles(
            "COC(=O)C1=CC=CC(C(=O)Oc3ccc(OC(=O)c2cccc(C(=O)OC)c2)cc3)=C1",
        )
        .unwrap();
        let plan = super::super::ester_owner::plan_network(&mixed)
            .unwrap()
            .unwrap();
        assert_eq!(plan.graph(), &mixed);
        let name = "dimethyl ethane-1,2-diyl di(benzene-1,3-dicarboxylate)";
        let parsed = read(name, NameKind::Systematic).unwrap();
        let gold = crate::smiles::parse_smiles("COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OC)c2)c1")
            .unwrap();
        assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
        assert_eq!(parsed.canonical_name, name);
        let pin = read(name, NameKind::Preferred).unwrap();
        assert!(pin.graph.is_isomorphic_to(&gold).unwrap());
        let cyclic = "diphenyl ethane-1,2-diyl di(benzene-1,3-dicarboxylate)";
        let expected = crate::smiles::parse_smiles(
            "O=C(Oc1ccccc1)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)Oc3ccccc3)c2)c1",
        )
        .unwrap();
        let parsed = read(cyclic, NameKind::Systematic).unwrap();
        assert!(parsed.graph.is_isomorphic_to(&expected).unwrap());
        assert!(read(cyclic, NameKind::Preferred).is_err());
    }

    #[test]
    fn remaining_source_pairs_are_bidirectional() {
        for (word,sm) in [
            ("phenyl 3,6,9-trioxo-2,5,8-trioxa-1,10(1),4,7(1,3)-tetrabenzenadecaphane-1³-carboxylate","O=C(Oc1ccccc1)c2cccc(OC(=O)c3cccc(OC(=O)c4cccc(OC(=O)c5ccccc5)c4)c3)c2"),
            ("dimethyl 2,7,9,14,16,21-hexaoxo-3,6,10,13,17,20-hexaoxa-1,22(1),8,15(1,3)-tetrabenzenadocosaphane-1³,22³-dicarboxylate","COC(=O)c1cccc(C(=O)OCCOC(=O)c2cccc(C(=O)OCCOC(=O)c3cccc(C(=O)OCCOC(=O)c4cccc(C(=O)OC)c4)c3)c2)c1"),
        ]{
            let parsed=read(word,NameKind::Preferred).unwrap();
            let gold=crate::smiles::parse_smiles(sm).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
            let named=preferred(&gold).unwrap();
            assert_eq!(named.name,word);
            assert!(named.decisions.iter().any(|d|d.source_section.starts_with("P-65.6.3.3.4.4")));
        }
    }

    #[test]
    fn symmetric_linear_multiple_component_polyesters_are_generated() {
        for (name, sm) in [
            (
                "diethyl propane-1,3-diyl di(pentanedioate)",
                "CCOC(=O)CCCC(=O)OCCCOC(=O)CCCC(=O)OCC",
            ),
            (
                "dipropyl butane-1,4-diyl di(hexanedioate)",
                "CCCOC(=O)CCCCC(=O)OCCCCOC(=O)CCCCC(=O)OCCC",
            ),
        ] {
            let gold = crate::smiles::parse_smiles(sm).unwrap();
            let parsed = read(name, NameKind::Preferred).unwrap();
            assert!(parsed.graph.is_isomorphic_to(&gold).unwrap());
            assert_eq!(preferred(&gold).unwrap().name, name);
        }
    }
}
