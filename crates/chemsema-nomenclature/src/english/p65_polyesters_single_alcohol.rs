//! P-65.6.3.3.3 uses the shared alcohol polyester plan in both directions.
#[cfg(test)]
mod tests {
    use crate::*;
    #[test]
    fn linear_diol_diesters_are_generated() {
        for (sm, name) in [
            ("CCC(=O)OCCCOC(=O)CC", "propane-1,3-diyl dipropanoate"),
            ("CC(=O)OCCCCOC(=O)C", "butane-1,4-diyl diacetate"),
            ("CCCC(=O)OCCCCCOC(=O)CCC", "pentane-1,5-diyl dibutanoate"),
        ] {
            let g = smiles::parse_smiles(sm).unwrap();
            let plan = crate::english::ester_owner::plan_alcohol_polyester(&g)
                .unwrap()
                .unwrap();
            assert_eq!(plan.render(NameKind::Preferred).unwrap().name, name);
            let parsed = name_to_structure(&NameInput {
                name: name.into(),
                kind: Some(NameKind::Preferred),
                language: NamingLanguage::English,
            })
            .unwrap();
            assert!(parsed.graph.is_isomorphic_to(&g).unwrap());
        }
    }
}
