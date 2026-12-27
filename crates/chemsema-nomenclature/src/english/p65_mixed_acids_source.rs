//! P-65.1.6.1–.3: only explicit source exclusions remain here.
//! Positive sources use the retained diacid grammar and mapped plans.
pub(crate) fn p65_1_6_rejected_source_name(name: &str) -> bool {
    matches!(name, "oxalamic acid" | "glyoxylic acid")
}

#[cfg(test)]
mod tests {
    use crate::{
        NameInput, NameKind, NamingLanguage, NamingOptions, chemistry, name_to_structure, smiles,
        structure_to_name,
    };
    #[test]
    fn aldehydic_acids_preserve_the_actual_carbonyl_attachment() {
        for (sm, pin, general) in [
            (
                "O=C(O)c1ccc(C=O)cc1",
                "4-formylbenzoic acid",
                "terephthalaldehydic acid",
            ),
            (
                "O=C(O)c1cccc(C=O)c1",
                "3-formylbenzoic acid",
                "isophthalaldehydic acid",
            ),
            (
                "O=C(O)c1ccccc1C=O",
                "2-formylbenzoic acid",
                "phthalaldehydic acid",
            ),
            ("O=C(O)CCC=O", "4-oxobutanoic acid", "succinaldehydic acid"),
            (
                "O=C(O)CCC=O",
                "4-oxobutanoic acid",
                "3-formylpropanoic acid",
            ),
            ("O=C(O)CC=O", "3-oxopropanoic acid", "malonaldehydic acid"),
            (
                "O=C(O)CCCC=O",
                "5-oxopentanoic acid",
                "glutaraldehydic acid",
            ),
            (
                "S=Cc1ccc(C(=O)O)cc1",
                "4-(methanethioyl)benzoic acid",
                "4-(thioformyl)benzoic acid",
            ),
            (
                "[Se]=CC1CCC(C(=O)O)CC1",
                "4-(methaneselenoyl)cyclohexane-1-carboxylic acid",
                "4-(selenoformyl)cyclohexane-1-carboxylic acid",
            ),
        ] {
            let graph = smiles::parse_smiles(sm).unwrap();
            let named = structure_to_name(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(named.name, pin);
            assert!(
                named.decisions.iter().any(|d| {
                    if general.contains("thioformyl") || general.contains("selenoformyl") {
                        d.source_section.starts_with("P-66.6.3")
                    } else {
                        d.source_section == "P-65.1.6.3"
                    }
                }),
                "{pin}"
            );
            for (word, kind) in [(pin, NameKind::Preferred), (general, NameKind::Systematic)] {
                let mut input = NameInput {
                    name: word.into(),
                    kind: Some(kind),
                    language: NamingLanguage::English,
                };
                let result = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
                assert_eq!(result.canonical_name, pin);
                assert!(
                    chemistry::same_benzene_core_representation(&graph, &result.graph).unwrap()
                );
                if word == general {
                    input.kind = Some(NameKind::Preferred);
                    assert!(name_to_structure(&input).is_err(), "{word}");
                }
            }
        }
    }
    #[test]
    fn displaced_retained_names_are_rejected() {
        for name in ["oxalamic acid", "glyoxylic acid"] {
            assert!(
                name_to_structure(&NameInput {
                    name: name.into(),
                    kind: None,
                    language: NamingLanguage::English
                })
                .is_err()
            );
        }
        let input = NameInput {
            name: "oxoacetic acid".into(),
            kind: Some(NameKind::Preferred),
            language: NamingLanguage::English,
        };
        assert!(
            name_to_structure(&input)
                .unwrap()
                .graph
                .is_isomorphic_to(&smiles::parse_smiles("O=CC(=O)O").unwrap())
                .unwrap()
        );
    }
    #[test]
    fn chalcogen_aldehyde_beats_a_lower_hydroxyl_suffix() {
        for (symbol, stem, prefix) in [
            ("S", "thialdehyde", "methanethioyl"),
            ("[Se]", "selenaldehyde", "methaneselenoyl"),
            ("[Te]", "telluraldehyde", "methanetelluroyl"),
        ] {
            let g = smiles::parse_smiles(&format!("{symbol}=Cc1c(O)cc(O)cc1")).unwrap();
            let n = structure_to_name(
                &g,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
            assert_eq!(n.name, format!("2,4-dihydroxybenzenecarbo{stem}"));
            let input = NameInput {
                name: format!("4-({prefix})benzene-1,3-diol"),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            };
            assert!(name_to_structure(&input).is_err());
        }
    }
    #[test]
    fn substituted_aldehyde_evidence_uses_the_supplied_orientation() {
        for (word, qualified) in [
            ("3-amino-5-nitrobenzaldehyde", true),
            ("5-amino-3-nitrobenzaldehyde", false),
            ("5-nitro-3-aminobenzaldehyde", false),
            ("03-amino-5-nitrobenzaldehyde", false),
        ] {
            let (g, status) = crate::english::substituted_benzaldehyde_source(word)
                .unwrap()
                .unwrap();
            assert_eq!(status, qualified);
            assert!(
                chemistry::same_benzene_core_representation(
                    &g,
                    &smiles::parse_smiles("O=Cc1cc(N)cc([N+](=O)[O-])c1").unwrap()
                )
                .unwrap()
            );
            let input = NameInput {
                name: word.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            };
            assert_eq!(
                crate::analyze_name(&input, &Default::default())
                    .is_ok_and(|a| a.input_requirement.is_ok()),
                qualified,
                "{word}"
            );
        }
    }
}
