//! Single-acid examples now test public mapped constructions.
#[cfg(test)]
mod tests {
    use crate::*;
    fn read(name: &str) -> NameParseResult {
        name_to_structure(&NameInput {
            name: name.into(),
            kind: Some(NameKind::Preferred),
            language: NamingLanguage::English,
        })
        .unwrap()
    }
    fn preferred(g: &crate::graph::ChemicalGraphV1) -> NamingResult {
        structure_to_name(
            g,
            &NamingOptions {
                kind: NameKind::Preferred,
                language: NamingLanguage::English,
            },
        )
        .unwrap()
    }

    #[test]
    fn independent_diester_components_cannot_overlap_or_drop_other_atoms() {
        // P-65.6.3.3.2.1: migrated OH/unsaturation now compose; shared
        // alcohols, anhydrides and unrepresented isotopes still cannot vanish.
        for s in ["O=C1OC(=O)C(O)C1", "O=C1OCCOC1=O", "COC(=O)[13CH2]CC(=O)OC"] {
            assert!(super::super::ester_owner::plan_carboxylic_polyester(
                &crate::smiles::parse_smiles(s).unwrap()
            )
            .unwrap()
            .is_none());
        }
        for (s, n) in [
            ("COC(=O)CCC(=O)OC", "dimethyl butanedioate"),
            ("CCOC(=O)CC(=O)OC", "ethyl methyl propanedioate"),
            ("COC(=O)C(O)CC(=O)OC", "dimethyl 2-hydroxybutanedioate"),
            ("COC(=O)C=CC(=O)OC", "dimethyl but-2-enedioate"),
        ] {
            let graph = crate::smiles::parse_smiles(s).unwrap();
            assert_eq!(
                super::super::ester_owner::plan_carboxylic_polyester(&graph)
                    .unwrap()
                    .unwrap()
                    .render(NameKind::Preferred)
                    .unwrap()
                    .name,
                n
            );
        }
    }

    #[test]
    fn all_displayed_names_and_rejections_are_executable() {
        let word = "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate";
        let g = crate::smiles::parse_smiles("COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]")
            .unwrap();
        assert!(read(word).graph.is_isomorphic_to(&g).unwrap());
        assert_eq!(preferred(&g).name, word);
    }

    #[test]
    fn linear_diesters_are_generated_and_ordered() {
        for name in [
            "diethyl pentanedioate",
            "ethyl propyl hexanedioate",
            "butyl methyl heptanedioate",
        ] {
            let parsed = read(name);
            assert_eq!(preferred(&parsed.graph).name, name);
        }
    }
}
