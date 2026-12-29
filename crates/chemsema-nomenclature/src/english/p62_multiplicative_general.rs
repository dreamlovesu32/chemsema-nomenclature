//! Independent P-62.2.5 graph controls, including each printed alternative.
mod tests {
    use crate::*;
    #[test]
    fn every_printed_general_name_uses_the_public_systematic_route() {
        for (sm, canonical, preferred, alternatives) in [
            (
                "N#Cc1c(Nc2c(C#N)cccc2)cccc1",
                "2,2'-azanediyldibenzonitrile",
                true,
                &[
                    "2-(2-cyanoanilino)benzonitrile",
                    "2-[(2-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "N#Cc1c(Nc2cc(C#N)ccc2)cccc1",
                "2-(3-cyanoanilino)benzonitrile",
                true,
                &[
                    "2,3'-azanediyldibenzonitrile",
                    "2-[(3-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "N#Cc1c(Nc2ccc(C#N)cc2)cccc1",
                "2-(4-cyanoanilino)benzonitrile",
                true,
                &[
                    "2,4'-azanediyldibenzonitrile",
                    "2-[(4-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "N#Cc1cc(Nc2cc(C#N)ccc2)ccc1",
                "3,3'-azanediyldibenzonitrile",
                true,
                &[
                    "3-(3-cyanoanilino)benzonitrile",
                    "3-[(3-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "N#Cc1cc(Nc2ccc(C#N)cc2)ccc1",
                "3-(4-cyanoanilino)benzonitrile",
                true,
                &[
                    "3,4'-azanediyldibenzonitrile",
                    "3-[(4-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "N#Cc1ccc(Nc2ccc(C#N)cc2)cc1",
                "4,4'-azanediyldibenzonitrile",
                true,
                &[
                    "4-(4-cyanoanilino)benzonitrile",
                    "4-[(4-cyanophenyl)amino]benzonitrile",
                ][..],
            ),
            (
                "O=C(O)CN(CC(=O)O)CC(=O)O",
                "2,2',2''-nitrilotriacetic acid",
                false,
                &["N,N-bis(carboxymethyl)glycine"][..],
            ),
        ] {
            let expected = smiles::parse_smiles(sm).unwrap();
            let language = NamingLanguage::English;
            let mut permuted = expected.clone();
            permuted
                .atoms
                .sort_by_key(|a| (a.atomic_number, a.id.clone()));
            permuted.bonds.reverse();
            for g in [&expected, &permuted] {
                for kind in [NameKind::Preferred, NameKind::Systematic] {
                    let r = structure_to_name(g, &NamingOptions { language, kind });
                    if !preferred && kind == NameKind::Preferred {
                        assert!(r.is_err());
                        continue;
                    }
                    let r = r.unwrap_or_else(|e| panic!("{sm} {e:?}"));
                    assert_eq!(r.name, canonical);
                    rules::validate_decision_trace(&r.decisions).unwrap();
                }
            }
            for word in alternatives.iter().copied().chain([canonical]) {
                let mut input = NameInput {
                    name: word.into(),
                    language,
                    kind: Some(NameKind::Systematic),
                };
                let parsed = name_to_structure(&input).unwrap_or_else(|e| panic!("{word} {e:?}"));
                assert!(expected.is_isomorphic_to(&parsed.graph).unwrap(), "{word}");
                rules::validate_decision_trace(&parsed.decisions).unwrap();
                input.kind = Some(NameKind::Preferred);
                assert_eq!(
                    name_to_structure(&input).is_ok(),
                    preferred && word == canonical,
                    "{word}"
                );
            }
        }
    }
}
