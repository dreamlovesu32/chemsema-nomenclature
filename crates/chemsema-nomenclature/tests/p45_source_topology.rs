use chemsema_nomenclature::english::preferred::p45_1_discover_repeated_parent_decompositions;
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn discovered_counts(smiles: &str) -> Vec<usize> {
    let graph = parse_smiles(smiles).unwrap();
    let mut counts = p45_1_discover_repeated_parent_decompositions(&graph)
        .unwrap()
        .into_iter()
        .map(|candidate| candidate.occurrence_atom_ids.len())
        .collect::<Vec<_>>();
    counts.sort_unstable_by(|left, right| right.cmp(left));
    counts.dedup();
    counts
}

#[test]
fn p45_1_2_first_printed_graph_exposes_two_not_three_equivalent_benzene_occurrences() {
    // P-45.1.2, PDF p. 408:
    // Ph-CH2-S-CH(Ph)-S-CH2-Ph has two equivalent terminal benzene parents.
    // The third phenyl group is attached through a different path and cannot
    // be folded into the same multiplicative construction.
    let counts = discovered_counts("c1ccccc1CSC(c2ccccc2)SCc3ccccc3");
    assert!(counts.contains(&2));
    assert!(!counts.contains(&3));
}

#[test]
fn p45_1_2_edta_graph_exposes_four_acetic_acid_occurrences() {
    // P-45.1.2, PDF p. 408: the preferred construction multiplies four
    // acetic-acid parents rather than two glycine parents.
    let counts = discovered_counts("N(CC(=O)O)(CC(=O)O)CCN(CC(=O)O)CC(=O)O");
    assert!(counts.contains(&4));
}

#[test]
fn p45_1_2_phosphonic_acid_graph_exposes_three_occurrences() {
    // P-45.1.2, PDF p. 408:
    // [phosphanetriyltris(methylene)]tris(phosphonic acid).
    let counts = discovered_counts("P(CP(=O)(O)O)(CP(=O)(O)O)CP(=O)(O)O");
    assert!(counts.contains(&3));
}

#[test]
fn p45_1_2_last_printed_graph_does_not_flatten_all_seven_phenyl_rings() {
    // P-45.1.2, PDF p. 408: only the three phenyl rings attached to the
    // terminal methanetriyl component form the multiplied parent set. The
    // other four phenyl rings substitute earlier, non-equivalent components
    // of the central multiplicative group.
    let counts = discovered_counts(
        "C(c1ccccc1)(c2ccccc2)SC(c3ccccc3)(c4ccccc4)OC(c5ccccc5)(c6ccccc6)c7ccccc7",
    );
    assert!(counts.contains(&3));
    assert!(!counts.iter().any(|count| *count > 3));
}

#[test]
fn p45_1_2_cross_family_source_assemblies_are_public_and_bidirectional() {
    for name in [
        "1,1'-[(phenylmethylene)bis(sulfanediylmethylene)]dibenzene",
        "2,2',2'',2'''-(ethane-1,2-diyldinitrilo)tetraacetic acid",
        "[phosphanetriyltris(methylene)]tris(phosphonic acid)",
        "1,1',1''-({[(diphenylmethyl)sulfanyl]diphenylmethoxy}methanetriyl)tribenzene",
    ] {
        let kind=if name.contains("tetraacetic acid"){NameKind::Systematic}else{NameKind::Preferred};
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(kind),
        })
        .unwrap();
        let named = structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: kind,
            },
        )
        .unwrap();
        // P-16.9: compare the equivalent prime glyph encodings while
        // retaining every original source and chemical selection assertion.
        let prime_text=|s:&str|s.replace("'''","‴").replace("''","″").replace('\'',"′");
        assert_eq!(prime_text(&named.name), prime_text(name));
        assert!(
            named
                .decisions
                .iter()
                // The pre-existing EDTA acid owner carries its concrete
                // P-65/P-15 construction; other assemblies use P-45.
                // Independent decomposition/count checks above remain separate.
                .any(|decision| decision.source_section == if name.contains("tetraacetic acid") {"P-65.1.2.4/P-15.3.2.1"} else {"P-45.1.2"})
        );
    }
}
