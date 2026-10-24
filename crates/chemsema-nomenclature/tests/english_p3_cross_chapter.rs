use chemsema_nomenclature::english::advanced::{
    P323SubstitutionKind, P29621BenzylGeneralSubstitution, PhaneParentName,
    validate_p29_6_2_1_benzyl_use, validate_p32_3_retained_unsaturated_prefix_use,
    validate_p32_4_retained_polycyclic_prefix_use,
};
use chemsema_nomenclature::english::preferred::{
    FreeValence, FreeValenceOrder, SubstituentGroupName, p32_2_1_source_heteromonocycle_groups,
    p32_3_preferred_group_for_retained_prefix, p32_4_systematic_preferred_prefixes,
};
use chemsema_nomenclature::graph::RadicalState;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn options() -> NamingOptions {
    NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    }
}

#[test]
fn p31_acyclic_retained_and_preselected_parents_use_real_graphs() {
    // Blue Book P-31.1.2.1-.2, PDF pp. 316-317. The formazan display was
    // checked visually because its structure was absent from the text cache.
    assert_public_roundtrip("formazan", &["P-31.1.2.1"]);
    assert_public_roundtrip("methanediimine", &["P-31.1.2.1"]);
    assert_public_roundtrip("disilyne", &["P-12.2", "P-31.1.2.2.1"]);
    assert_public_roundtrip(
        "N-phosphanylidene-1-(phosphanylimino)phosphanamine",
        &["P-12.2", "P-31.1.2.2.1"],
    );

    let formazan = name_to_structure(&NameInput {
        name: "formazan".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(
        formazan
            .atoms
            .iter()
            .map(|atom| (atom.atomic_number, atom.implicit_hydrogens))
            .collect::<Vec<_>>(),
        vec![(7, 1), (7, 0), (6, 1), (7, 0), (7, 2)]
    );
}

#[test]
fn p31_heterocyclic_cumulene_uses_lambda_and_complete_ring_unsaturation() {
    // Blue Book P-31.1.3.3, PDF p. 319.
    assert_public_roundtrip(
        "1λ4,2λ4-dithiacycloundecaundecaene",
        &["P-14.3.4.5", "P-31.1.3.3"],
    );
    let graph = name_to_structure(&NameInput {
        name: "1λ4,2λ4-dithiacycloundecaundecaene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap()
    .graph;
    assert_eq!(graph.atoms.len(), 11);
    assert_eq!(
        graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 16)
            .count(),
        2
    );
    assert!(
        graph
            .bonds
            .iter()
            .all(|bond| matches!(bond.kind, chemsema_nomenclature::graph::BondKind::Double))
    );
}

#[test]
fn p31_aza_annulene_pins_do_not_invent_indicated_hydrogen_prefixes() {
    // Blue Book P-31.1.3.2, PDF p. 318. These are the preferred
    // skeletal-replacement names; the adjacent annulene forms are alternatives.
    for name in [
        "1-azacyclotrideca-2,4,6,8,10,12-hexaene",
        "1,3-diazacyclotetradeca-1,3,5,7,9,11,13-heptaene",
    ] {
        assert_public_roundtrip(name, &["P-22.2.3", "P-31.1.3.2"]);
    }
}

#[test]
fn p24_dispiroter_and_p31_unsaturation_share_one_graph_numbering() {
    // Blue Book P-31.1.5.2.1-.2, PDF p. 324: three identical von Baeyer
    // components are decomposed and numbered as a whole dispiroter system.
    for (name, section) in [
        (
            "3,3′:6′,6′′-dispiroter[bicyclo[3.1.0]hexan]-2′′-ene",
            "P-31.1.5.2.1",
        ),
        (
            "2′′,7-dioxa-2,3′:7′,7′′-dispiroter[bicyclo[4.1.0]heptan]-4′′-ene",
            "P-31.1.5.2.1",
        ),
    ] {
        assert_public_roundtrip(name, &["P-24.4.1", section]);
    }
}

#[test]
fn p24_simple_heterospiro_gives_replacement_atoms_priority_over_unsaturation() {
    // Blue Book P-31.1.5.1.3, PDF p. 323.
    for name in [
        "1-azaspiro[4.5]dec-3-ene",
        "1,4,7-trithiaspiro[4.5]dec-9-ene",
        "3-silaspiro[5.5]undec-7-ene",
    ] {
        assert_public_roundtrip(name, &["P-24.2", "P-31.1.5.1.3"]);
    }
}

fn assert_public_roundtrip(name: &str, sections: &[&str]) {
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert_eq!(parsed.canonical_name, name);
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, name);
    let mut reordered = parsed.graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options()).unwrap().name,
        name,
        "advanced-parent naming must not depend on atom or bond storage order"
    );
    assert!(
        parsed
            .graph
            .is_isomorphic_to(
                &name_to_structure(&NameInput {
                    name: named.name,
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap()
                .graph
            )
            .unwrap()
    );
    for section in sections {
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == *section),
            "{name} did not execute {section}"
        );
    }
}

#[test]
fn p34_preferred_retained_functional_parents_are_real_public_graphs() {
    // Blue Book P-34.1.1-.2, PDF pp. 345-348. Every retained/preselected
    // functional parent in the exhaustive source table is reconstructed as a
    // molecular graph; the table is not treated as name-only evidence.
    for name in [
        "acetic acid",
        "aniline",
        "anisole",
        "benzoic acid",
        "carbamic acid",
        "carbamimidic acid",
        "carbonic acid",
        "cyanic acid",
        "formazan",
        "formic acid",
        "guanidine",
        "hydroxylamine",
        "oxalic acid",
        "oxamide",
        "oxamic acid",
        "phenol",
        "urea",
    ] {
        assert_public_roundtrip(name, &["P-34.1.1/P-34.1.2"]);
    }
    assert_public_roundtrip("ethanedial", &["P-34.1.1"]);
}

#[test]
fn p33_suffix_and_p35_prefix_rules_are_reached_by_real_functional_graphs() {
    // P-33.1/P-33.2.1 supplies the exclusive principal suffix used by the
    // class-specific P-6 renderer.
    for name in ["propan-2-one", "butan-2-ol", "butanoic acid", "butanal"] {
        assert_public_roundtrip(name, &["P-33.1", "P-33.2.1"]);
    }

    // P-35.0/P-35.2.1 supplies retained subordinate hydroxy/oxo prefixes;
    // these are exercised in complete names, not only by querying the table.
    for name in ["3-hydroxybutan-2-one", "3-oxobutanoic acid"] {
        assert_public_roundtrip(name, &["P-35.0", "P-35.2.1"]);
    }
}

fn assert_heterospirobi_source_roundtrip(sections: &[&str]) {
    let parsed = name_to_structure(&NameInput {
        name: "5,6'-dioxa-2,2'-spirobi[bicyclo[2.2.2]octane]-7,7'-diene".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    let named = structure_to_name(&parsed.graph, &options()).unwrap();
    assert_eq!(named.name, parsed.canonical_name);
    assert_eq!(
        parsed
            .graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 8)
            .count(),
        2,
        "both P-24 skeletal-replacement locants must become oxygen atoms"
    );
    assert!(
        parsed
            .graph
            .is_isomorphic_to(
                &name_to_structure(&NameInput {
                    name: named.name.clone(),
                    language: NamingLanguage::English,
                    kind: Some(NameKind::Preferred),
                })
                .unwrap()
                .graph
            )
            .unwrap()
    );
    for section in sections {
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == *section)
        );
    }
}

#[test]
fn p28_parent_and_p31_ring_assembly_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.7.1, PDF p. 326: the P-31 ending follows the
    // complete bracketed P-28 ring-assembly parent.
    assert_public_roundtrip(
        "[1,1′-bi(cyclohexane)]-1,2′-diene",
        &["P-28.2.1", "P-31.1.7.1"],
    );
    assert_public_roundtrip(
        "[2,2′-bi(bicyclo[2.2.2]octane)]-5,5′-diene",
        &["P-28.2.1", "P-31.1.7.1"],
    );
}

#[test]
fn p28_two_component_unbranched_and_replacement_source_pins_are_real_graphs() {
    // Blue Book P-28.2.1-P-28.4.2, PDF pp. 289-294. Every printed PIN was
    // reread from the rendered pages. The list covers single and double
    // junctions, assembly-level indicated H, composite locants, the
    // exceptional phenyl component word, and both skeletal-replacement
    // component classes.
    for (name, section) in [
        ("1,1′-bi(cyclopropane)", "P-28.2.1"),
        ("1,1′-biphenyl", "P-28.2.1"),
        ("2,2′-bipyridine", "P-28.2.1"),
        ("1,2′-binaphthalene", "P-28.2.1"),
        ("2,3′-bifuran", "P-28.2.1"),
        ("1,1′-bi(cyclopentylidene)", "P-28.2.2"),
        ("2,2′-bi(bicyclo[2.2.1]heptanylidene)", "P-28.2.2"),
        ("6H,6′H-2,2′-bipyran", "P-28.2.3"),
        ("1,1′-bipyrrole", "P-28.2.3"),
        ("1H,1′H-1,1′-biindene", "P-28.2.3"),
        ("3a,3′a-biindene", "P-28.2.3"),
        ("2′H-1,2′-biindole", "P-28.2.3"),
        ("1H,3′H-4,4′-biazepine", "P-28.2.3"),
        ("2H-1,2′-biisoindole", "P-28.2.3"),
        ("2′H-1,4′a-binaphthalene", "P-28.2.3"),
        ("2H-1,2′-bipyridine", "P-28.2.3"),
        ("2′H,3H-2,3′-bifuranylidene", "P-28.2.3"),
        ("1¹,2¹:2²,3¹-tercyclopropane", "P-28.3.1"),
        ("1¹,2¹:2²,3¹:3³,4¹-quatercyclobutane", "P-28.3.1"),
        ("1²,2²:2⁶,3²:3⁶,4²-quaterpyridine", "P-28.3.1"),
        ("1¹H,3³H-1³,2³:2³,3³-terindole", "P-28.3.1"),
        ("1²H,2²H,2⁴H,3²H-1¹,2¹:2³,3¹-terpyrimidine", "P-28.3.1"),
        ("1²,2⁵:2²,3⁴-terpyridine", "P-28.3.1"),
        ("1³,2³:2⁵,3⁴-terpyridine", "P-28.3.1"),
        ("1¹,2¹:2⁴,3¹-terphenyl", "P-28.3.2"),
        ("1¹,2¹:2³,3¹:3³,4¹-quaterphenyl", "P-28.3.2"),
        ("3,3′-dioxa-1,1′-bi(cyclotetradecane)", "P-28.4.1"),
        (
            "1³,2⁹,3³-trioxa-1¹,2¹:2⁷,3¹-tercyclotetradecane",
            "P-28.4.1",
        ),
        ("5,6′-diaza-2,2′-bi(bicyclo[2.2.2]octane)", "P-28.4.1"),
        ("2,2′-dithia-1,1′-bi(cyclododecylidene)", "P-28.4.1"),
        ("3′-oxa-2-thia-1,1′-bi(cyclotetradecane)", "P-28.4.2"),
        ("5-aza-5′-phospha-2,2′-bi(bicyclo[2.2.2]octane)", "P-28.4.2"),
    ] {
        assert_public_roundtrip(name, &[section]);
    }
}

#[test]
fn p28_unmodified_saturated_assemblies_are_generated_beyond_the_source_registry() {
    // P-28.2.1/P-28.3.1: these saturated cyclohexane/cyclopentane examples
    // are not printed source fixtures. They exercise the general graph
    // decomposition, component numbering, composite junction rendering, and
    // inverse grammar without borrowing a P-31 unsaturation suffix.
    for (name, section) in [
        ("1,1′-bi(cyclohexane)", "P-28.2.1"),
        ("1¹,2¹:2²,3¹-tercyclopentane", "P-28.3.1"),
        ("1¹,2¹:2²,3¹-terphenyl", "P-28.3.2"),
    ] {
        assert_public_roundtrip(name, &[section]);
    }
}

#[test]
fn p28_three_ring_parent_and_p31_composite_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.7.1-.2, PDF pp. 326-327: three-component
    // assemblies use composite locants, including parenthesized terminal
    // locants for double bonds that link two rings.
    for (name, section) in [
        ("[1¹,2¹:2⁴,3¹-tercyclohexane]-1²,2¹-diene", "P-31.1.7.1"),
        (
            "[1¹,2¹:2⁴,3¹-terbicyclo[2.2.2]octane]-1²,2²,3²-triene",
            "P-31.1.7.1",
        ),
        ("[1¹,2¹:2⁴,3¹-tercyclohexan]-1¹(2¹)-ene", "P-31.1.7.2"),
        (
            "[1¹,2¹:2⁴,3¹-tercyclohexane]-1¹(2¹),2⁴(3¹)-diene",
            "P-31.1.7.2",
        ),
        (
            "[1¹,2¹:2⁴,3¹-tercyclohexane]-1¹(2¹),2²,3²-triene",
            "P-31.1.7.2",
        ),
        (
            "1²,2³,3³-trithia[1¹,2¹:2⁴,3¹-terbicyclo[2.2.2]octane]-1⁵,2⁵,3⁵-triene",
            "P-31.1.7.3",
        ),
    ] {
        assert_public_roundtrip(name, &["P-28.3.1", section]);
    }
}

#[test]
fn p28_four_ring_parent_uses_the_general_p14_assembly_term() {
    // Blue Book P-14.2.3 + P-28.3.1 + P-31.1.7.1: `ter` in the printed
    // P-31 examples is not a three-component ceiling. An unbranched assembly
    // of four identical rings uses `quater`, retains all three junction
    // pairs, and numbers unsaturation only after the complete assembly is
    // numbered.
    assert_public_roundtrip(
        "[1¹,2¹:2⁴,3¹:3⁴,4¹-quatercyclohexane]-1²,2²,3²,4²-tetraene",
        &["P-14.2.3", "P-28.3.1", "P-31.1.7.1"],
    );
}

#[test]
fn p28_large_assembly_source_pins_are_real_phane_graphs() {
    // Blue Book P-28.5, PDF pp. 294-295: preferred names above six cyclic
    // systems switch to P-26 phane nomenclature. These are the complete three
    // printed PINs, including Hantzsch-Widman amplificants and assembly-level
    // indicated hydrogen.
    for name in [
        "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane",
        "1,8(2),2,3,4,5,6,7(2,5)-octathiophenaoctaphane",
        "1¹H,2¹H,3¹H,4¹H,5¹H,6¹H,7¹H-1,7(2),2,3,4,5,6(2,5)-heptapyrrolaheptaphane",
    ] {
        assert_public_roundtrip(name, &["P-26.1.1-P-26.1.6", "P-28.5"]);
    }
}

#[test]
fn p28_large_saturated_assembly_is_decomposed_beyond_source_fixtures() {
    // P-28.5, PDF pp. 294-295: a reviewer-created chain of seven identical
    // cyclohexane rings is converted to the P-26 phane medium by graph
    // decomposition, not by registration of this complete name.
    for name in [
        "1,7(1),2,3,4,5,6(1,4)-heptacyclohexanaheptaphane",
        "1,9(2),2,3,4,5,6,7,8(2,5)-nonathiophenanonaphane",
    ] {
        assert_public_roundtrip(name, &["P-26.1.1-P-26.1.6", "P-28.5"]);
    }
}

#[test]
fn p28_branched_assembly_source_pins_are_real_graphs() {
    // Blue Book P-28.6, PDF pp. 295-296: the first three printed preferred
    // names exercise a phenyl branch, a biphenylyl branch, the
    // maximum-substituent tie-break, and the final large P-26 phane parent.
    // They are connected molecular graphs, not comparator-only evidence.
    for name in [
        "2⁵-phenyl-1¹,2¹:2³,3¹-terphenyl",
        "3⁵-([1,1′-biphenyl]-3-yl)-1¹,2¹:2³,3¹:3³,4¹:4³,5¹-quinquephenyl",
        "2³,2⁴,2⁵,2⁶-tetraphenyl-1¹,2¹:2²,3¹-terphenyl",
        "3⁶-([1,1′-biphenyl]-4-yl)-4⁴-([1¹,2¹:2⁴,3¹-terphenyl]-1⁴-yl)-1,7(1),2,3,4,5(1,3),6(1,4)-heptabenzenaheptaphane",
    ] {
        assert_public_roundtrip(name, &["P-28.6", "P-29.3.5"]);
    }
}

#[test]
fn p28_branched_polyphenyl_is_generated_beyond_the_source_registry() {
    // P-28.6, PDF p. 295: this 1,2,4 attachment pattern is deliberately not
    // one of the printed examples.  It proves that the public route now
    // chooses the lowest principal-assembly junction locants and derives the
    // remaining P-29.3.5 phenyl prefix from a new molecular graph.
    assert_public_roundtrip(
        "2⁴-phenyl-1¹,2¹:2²,3¹-terphenyl",
        &["P-14.3.2", "P-28.6", "P-29.3.5"],
    );
}

#[test]
fn p28_branched_saturated_ring_assembly_uses_the_same_principal_chain_rules() {
    // P-28.6, PDF p. 295 says identical cyclic systems, not only benzene.
    // This unprinted four-cyclopropane tree therefore selects a
    // tercyclopropane principal assembly and cites the remaining component as
    // a P-29.3.3 cyclopropyl branch.
    assert_public_roundtrip(
        "2³-cyclopropyl-1¹,2¹:2²,3¹-tercyclopropane",
        &["P-14.3.2", "P-28.6", "P-29.3.3"],
    );
}

#[test]
fn p28_branched_hantzsch_widman_assembly_preserves_component_numbering() {
    // P-22.2/P-28.3.1/P-28.6: a heterocycle is numbered as its isolated
    // parent before the principal assembly is selected. This unprinted
    // triazine tree therefore retains locant 2 in the off-parent
    // 1,3,5-triazin-2-yl prefix.
    assert_public_roundtrip(
        "2⁶-1,3,5-triazin-2-yl-1²,2²:2⁴,3²-ter(1,3,5-triazine)",
        &["P-14.3.2", "P-22.2.2/P-22.2.7", "P-28.6", "P-29.3.4"],
    );
}

#[test]
fn p29_ring_assembly_prefixes_are_public_free_valence_graphs() {
    // Blue Book P-29.3.5, PDF pp. 305-306: all eight visually printed
    // fragment structures use the public graph API.  `yl`, `diyl`, and
    // `ylidene` sites are graph attributes and survive storage-order reversal.
    for name in [
        "[1,1′-biphenyl]-4-yl",
        "[1,1′-biphenyl]-2,4′-diyl",
        "[1,1′-bi(cyclohexan)]-4-yl-4′-ylidene",
        "[2,2′-bipyridin]-5-yl",
        "[1¹,2¹:2³,3¹-terphenyl]-1⁴,2⁴-diyl",
        "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,2³-diyl",
        "[1,2′-binaphthalen]-1′,5-diyl",
        "[1,2′-binaphthalen]-4(1H)-ylidene",
    ] {
        assert_public_roundtrip(name, &["P-28", "P-29.2", "P-29.3.5"]);
    }
}

#[test]
fn p29_polyphenyl_prefix_is_generated_beyond_the_source_registry() {
    // P-29.3.5, PDF pp. 304-305: the P-28 junction locants are fixed before
    // this reviewer-created free-valence locant is minimized. This is not one
    // of the eight printed fragment fixtures.
    assert_public_roundtrip(
        "[1¹,2¹:2³,3¹-terphenyl]-1³-yl",
        &["P-28", "P-29.2", "P-29.3.5"],
    );
}

#[test]
fn p29_saturated_ring_assembly_prefixes_are_generated_from_p28_parents() {
    // P-29.3.5, PDF pp. 304-305: these reviewer-created fragments prove the
    // general method reaches both P-28.2.1 prime locants and P-28.3.1
    // composite locants, including the required parent-final-e elision.
    for name in [
        "[1,1′-bi(cyclohexan)]-2-yl",
        "[1¹,2¹:2²,3¹-tercyclopentan]-1²-yl",
    ] {
        assert_public_roundtrip(name, &["P-28", "P-29.2", "P-29.3.5"]);
    }
}

#[test]
fn p29_phane_prefixes_preserve_primary_and_composite_free_valences() {
    // Blue Book P-29.3.6, PDF p. 306: the first ylidene site is primary
    // skeleton locant 2.  The second is amplificant locant 1^4 and requires
    // the printed indicated hydrogen at pyridine N-1.
    for name in [
        "1,3,5,7(2,6)-tetrapyridinacyclooctaphan-2-ylidene",
        "1,3,5,7(2,6)-tetrapyridinacyclooctaphan-1⁴(1¹H)-ylidene",
    ] {
        assert_public_roundtrip(name, &["P-14.3.2", "P-29.2", "P-29.3.6"]);
    }
}

#[test]
fn p29_phane_prefix_is_generated_from_a_numbered_p26_parent() {
    // P-29.3.6, PDF p. 306: the instruction applies the preceding
    // parent-hydride principles to cyclophanes, so this reviewer-created
    // primary-skeleton `yl` derivative must use the real P-26 parent route
    // rather than a printed-prefix registry.
    assert_public_roundtrip(
        "1,4(1,4)-dibenzenacyclohexaphan-2-yl",
        &["P-14.3.2", "P-26.1.1-P-26.1.6", "P-29.2", "P-29.3.6"],
    );
}

#[test]
fn p29_mancude_prefixes_preserve_quinoid_and_added_hydrogen_graphs() {
    // Blue Book P-29.3.4.1-.2, PDF pp. 303-304: all eleven structures were
    // reread from the rendered pages.  The graph route distinguishes ordinary
    // H replacement, added indicated H, quinoid rearrangement, fusion-atom
    // free valence, and the numbered C60 cage example.
    for name in [
        "naphthalen-2-yl",
        "pyridin-2-yl",
        "pyridin-1(4H)-yl",
        "imidazo[1,2-b][1,2,4]triazin-1(2H)-yl",
        "azulen-2(1H)-ylidene",
        "naphthalen-1(2H)-ylidene",
        "(C60-Ih)[5,6]fulleren-1(9H)-yl",
        "naphthalene-2,3-diylidene",
        "naphthalene-4a,8a-diyl",
        "naphthalene-1,3(2H,4H)-diylidene",
        "naphthalen-4a(2H)-yl",
    ] {
        assert_public_roundtrip(name, &["P-14.7", "P-29.2", "P-29.3.4"]);
    }
}

#[test]
fn p29_saturated_cyclic_prefixes_use_public_free_valence_graphs() {
    // Blue Book P-29.3.3, PDF pp. 302-303: the rendered source contains nine
    // examples, not the six reported by the old extraction count.
    for name in [
        "cyclohexyl",
        "cyclopentylidene",
        "cyclohexan-1-yl-2-ylidene",
        "cyclopentane-1,3-diyl",
        "phosphinane-3,5-diyl",
        "oxolan-3-yl-4-ylidene",
        "1-oxacyclododecan-7-yl",
        "2-thiabicyclo[2.2.2]octan-3-yl",
        "2-phosphaspiro[4.5]decan-8-yl",
    ] {
        assert_public_roundtrip(name, &["P-29.2", "P-29.3.3"]);
    }
}

#[test]
fn p28_biphenyl_parent_and_p31_partial_hydrogenation_are_one_public_route() {
    // Blue Book P-31.2.3.3.5.1, PDF p. 333: the biphenyl parent remains
    // because its second component is still benzene.
    assert_public_roundtrip("2,3-dihydro-1,1′-biphenyl", &["P-28.2.1", "P-31.2.3.3.5.1"]);
}

#[test]
fn p28_biphenyl_parent_and_p31_complete_component_hydrogenation_are_one_public_route() {
    // Blue Book P-31.2.3.3.5.1, PDF p. 333: locants are retained when one
    // complete phenyl component is hydrogenated inside an assembly.
    assert_public_roundtrip(
        "1,2,3,4,5,6-hexahydro-1,1′-biphenyl",
        &["P-28.2.1", "P-31.2.3.3.5.1"],
    );
}

#[test]
fn p31_hydrogenated_ring_assembly_source_examples_are_public_graph_routes() {
    // Blue Book P-31.2.3.3.5.1-.2, PDF pp. 333-335. These are the
    // preferred source examples beyond the generalized biphenyl pair.
    for (name, section) in [
        (
            "1²,1⁵,2²,2³-tetrahydro-1¹,2¹:2⁴,3¹-terphenyl",
            "P-31.2.3.3.5.1",
        ),
        (
            "1¹,1²,1³,1⁴,1⁵,1⁶,2¹,2²,2³,2⁴,2⁵,2⁶,4¹,4²,4³,4⁴,4⁵,4⁶,5¹,5²,5³,5⁴,5⁵,5⁶-tetracosahydro-1¹,2¹:2⁴,3¹:3⁴,4¹:4⁴,5¹:5⁴,6¹-sexiphenyl",
            "P-31.2.3.3.5.1",
        ),
        (
            "1(1),4(1,4)-dibenzena-2,3,5,6(1,4),7(1)-pentacyclohexanaheptaphane",
            "P-31.2.3.3.5.1",
        ),
        (
            "1¹,1⁶,2³,2⁴,3²,3⁵-hexahydro-1²,2³:2⁶,3⁴-terpyridine",
            "P-31.2.3.3.5.1",
        ),
        (
            "1⁴,1⁵,2⁴,2⁵,3⁴,3⁵-hexahydro-1¹H,2¹H,3¹H-1²,2²:2⁵,3³-terazepine",
            "P-31.2.3.3.5.1",
        ),
        ("1,2′,3′,4-tetrahydro-2,2′-binaphthalene", "P-31.2.3.3.5.2"),
        (
            "1⁷,1⁸,2⁷,2⁸,3⁷,3⁸-hexahydro-1²,2⁷:2²,3⁷-terquinoline",
            "P-31.2.3.3.5.2",
        ),
        (
            "3a,3′a,4,4′,5,5′,6,6′,7,7′,7a,7′a-dodecahydro-1H,1′H-2,2′-biindole",
            "P-31.2.3.3.5.2",
        ),
    ] {
        assert_public_roundtrip(name, &[section]);
    }
}

#[test]
fn p24_mancude_spiro_hydrogenation_is_one_public_graph_route() {
    // Blue Book P-31.2.3.3.3, PDF p. 332. Prime marks, fusion letters,
    // indicated hydrogen and the remaining ene bond were checked on the
    // printed structures rather than inherited from the flattened cache.
    for name in [
        "4′a,5′,6′,7′,8′,8′a-hexahydro-1′H-spiro[imidazolidine-4,2′-quinoxaline]",
        "4,5-dihydro-3H-spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene",
    ] {
        assert_public_roundtrip(name, &["P-24", "P-31.2.3.3.3"]);
    }
}

#[test]
fn p26_mancude_amplificant_hydrogenation_is_one_public_graph_route() {
    // Blue Book P-31.2.3.3.4, PDF p. 333. Composite locants identify atoms
    // inside the naphthalena/pyridina amplificants, not flattened primary
    // positions on the simplified phane skeleton.
    for name in [
        "1¹,1²,1³,1⁴,1⁴a,1⁵,1⁶,1⁷,1⁸,1⁸a-decahydro-1(2,7)-naphthalena-5(1,4)-benzenacyclooctaphane",
        "1¹,1⁴-dihydro-1,7(2,6)-dipyridinacyclododecaphane",
    ] {
        assert_public_roundtrip(name, &["P-26.4.3", "P-31.2.3.3.4"]);
    }
}

#[test]
fn p21_hetero_chain_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.2.2.1-.2, PDF pp. 316-317.
    for name in [
        "pentaaz-2-ene",
        "hexasil-2-ene",
        "tristannaphospha-1,3-diene",
        "2,5,8,11-tetraoxatetradec-13-ene",
        "2,5,8,11-tetraoxadodec-3-ene",
    ] {
        assert_public_roundtrip(name, &["P-21.2", "P-31.1.2.2"]);
    }
}

#[test]
fn p22_benzene_parent_and_p31_dehydro_are_one_public_route() {
    // Blue Book P-31.2.4.1, PDF p. 335: benzyne is not the PIN.
    assert_public_roundtrip("1,2-didehydrobenzene", &["P-22.1.2", "P-31.2.4.1"]);
}

#[test]
fn p22_p31_parent_and_p32_monocyclic_free_valence_are_one_fragment_route() {
    // Blue Book P-32.1.2, PDF p. 337.
    for group in [
        SubstituentGroupName {
            parent: "cyclohex-1-en".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "cyclopent-3-ene".into(),
            free_valences: vec![
                FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Single,
                },
                FreeValence {
                    locant: 2,
                    order: FreeValenceOrder::Single,
                },
            ],
            nondetachable_hydro: Vec::new(),
        },
    ] {
        let graph = group
            .graph()
            .unwrap_or_else(|error| panic!("{}: {error}", group.parent));
        let recognized = SubstituentGroupName::from_graph(&graph).unwrap();
        assert_eq!(recognized, group);
        assert_eq!(recognized.graph().unwrap(), graph);
    }
}

#[test]
fn p32_acyclic_unsaturated_source_prefixes_are_graph_fragments() {
    // Blue Book P-32.1.1, PDF pp. 336-337.  These are the complete
    // method-(1) carbon-parent examples, including internal free valences,
    // multiple free valences, and mixed ene/yne parents.  The assertion is
    // deliberately graph -> name -> graph, because a rendered prefix alone
    // does not implement the free-valence/parent-numbering join.
    for (parent, sites, order, expected) in [
        (
            "but-3-en",
            vec![1],
            FreeValenceOrder::Single,
            "but-3-en-1-yl",
        ),
        (
            "prop-2-en",
            vec![1],
            FreeValenceOrder::Single,
            "prop-2-en-1-yl",
        ),
        (
            "but-3-en",
            vec![2],
            FreeValenceOrder::Single,
            "but-3-en-2-yl",
        ),
        (
            "prop-1-en",
            vec![2],
            FreeValenceOrder::Single,
            "prop-1-en-2-yl",
        ),
        (
            "non-1-en",
            vec![4],
            FreeValenceOrder::Single,
            "non-1-en-4-yl",
        ),
        (
            "hept-2-en",
            vec![4],
            FreeValenceOrder::Single,
            "hept-2-en-4-yl",
        ),
        (
            "hepta-1,6-diene",
            vec![3, 5],
            FreeValenceOrder::Single,
            "hepta-1,6-diene-3,5-diyl",
        ),
        (
            "but-3-yn",
            vec![1],
            FreeValenceOrder::Single,
            "but-3-yn-1-yl",
        ),
        (
            "oct-1-en-6-yn",
            vec![4],
            FreeValenceOrder::Double,
            "oct-1-en-6-yn-4-ylidene",
        ),
        (
            "hept-1-en-6-yn",
            vec![4],
            FreeValenceOrder::Single,
            "hept-1-en-6-yn-4-yl",
        ),
    ] {
        let group = SubstituentGroupName {
            parent: parent.into(),
            free_valences: sites
                .into_iter()
                .map(|locant| FreeValence { locant, order })
                .collect(),
            nondetachable_hydro: Vec::new(),
        };
        assert_eq!(group.render().unwrap(), expected);
        let graph = group.graph().unwrap();
        let recognized = SubstituentGroupName::from_graph(&graph).unwrap();
        assert_eq!(recognized.render().unwrap(), expected);
        assert!(
            recognized
                .graph()
                .unwrap()
                .is_isomorphic_to(&graph)
                .unwrap(),
            "{expected}"
        );
    }
}

#[test]
fn p32_preselected_heteroatom_chain_prefixes_are_graph_fragments() {
    // Blue Book P-32.1.1, PDF p. 337.
    for group in [
        SubstituentGroupName {
            parent: "diazen".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "diazene".into(),
            free_valences: vec![
                FreeValence {
                    locant: 1,
                    order: FreeValenceOrder::Single,
                },
                FreeValence {
                    locant: 2,
                    order: FreeValenceOrder::Single,
                },
            ],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "triaz-2-en".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "distiben".into(),
            free_valences: vec![FreeValence {
                locant: 1,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
    ] {
        let rendered = group.render().unwrap();
        assert_eq!(SubstituentGroupName::parse(&rendered).unwrap(), group);
        let graph = group
            .graph()
            .unwrap_or_else(|error| panic!("{rendered}: {error}"));
        let recognized = SubstituentGroupName::from_graph(&graph).unwrap();
        assert_eq!(recognized.render().unwrap(), rendered);
        assert!(
            recognized
                .graph()
                .unwrap()
                .is_isomorphic_to(&graph)
                .unwrap(),
            "{rendered}"
        );
    }
}

#[test]
fn p32_retained_prefix_restrictions_use_typed_substitution_context() {
    // Blue Book P-32.3, PDF p. 339.
    for (retained, preferred) in [
        ("vinyl", "ethenyl"),
        ("vinylidene", "ethenylidene"),
        ("allyl", "prop-2-en-1-yl"),
        ("allylidene", "prop-2-en-1-ylidene"),
        ("allylidyne", "prop-2-en-1-ylidyne"),
        ("isopropenyl", "prop-1-en-2-yl"),
        ("styryl", "2-phenylethen-1-yl"),
    ] {
        let group = p32_3_preferred_group_for_retained_prefix(retained).unwrap();
        assert_eq!(group.render().unwrap(), preferred);
        assert_eq!(SubstituentGroupName::parse(preferred).unwrap(), group);
        let graph = group.graph().unwrap();
        assert_eq!(
            SubstituentGroupName::from_graph(&graph)
                .unwrap()
                .render()
                .unwrap(),
            preferred
        );
    }
    for prefix in ["vinyl", "vinylidene", "allyl", "allylidene", "allylidyne"] {
        assert!(
            validate_p32_3_retained_unsaturated_prefix_use(
                prefix,
                false,
                P323SubstitutionKind::OtherNonChainExtendingPrefix,
            )
            .is_ok()
        );
        assert!(
            validate_p32_3_retained_unsaturated_prefix_use(
                prefix,
                false,
                P323SubstitutionKind::CarbonChainExtending,
            )
            .is_err()
        );
        assert!(
            validate_p32_3_retained_unsaturated_prefix_use(
                prefix,
                false,
                P323SubstitutionKind::SuffixCharacteristicGroup,
            )
            .is_err()
        );
    }
    assert!(
        validate_p32_3_retained_unsaturated_prefix_use(
            "isopropenyl",
            false,
            P323SubstitutionKind::Ring,
        )
        .is_err()
    );
    assert!(
        validate_p32_3_retained_unsaturated_prefix_use(
            "styryl",
            false,
            P323SubstitutionKind::Ring,
        )
        .is_ok()
    );
    assert!(
        validate_p32_3_retained_unsaturated_prefix_use(
            "styryl",
            false,
            P323SubstitutionKind::OtherNonChainExtendingPrefix,
        )
        .is_err()
    );
    assert!(
        validate_p32_3_retained_unsaturated_prefix_use("vinyl", true, P323SubstitutionKind::None,)
            .is_err()
    );

    // Blue Book P-32.4/Table 3.2, PDF pp. 339-340: every retained row is
    // general-only and fully substitutable.
    for prefix in [
        "indan-2-yl",
        "indolin-2-yl",
        "isoindolin-2-yl",
        "chroman-2-yl",
        "thiochroman-2-yl",
        "selenochroman-2-yl",
        "tellurochroman-2-yl",
        "isochroman-3-yl",
        "isothiochroman-3-yl",
        "isoselenochroman-3-yl",
        "isotellurochroman-3-yl",
    ] {
        assert!(validate_p32_4_retained_polycyclic_prefix_use(prefix, false, true).is_ok());
        assert!(validate_p32_4_retained_polycyclic_prefix_use(prefix, true, false).is_err());
    }
}

#[test]
fn p32_table_3_2_systematic_prefixes_are_real_fused_graphs() {
    // Blue Book P-32.4, Table 3.2, PDF pp. 339-340. Every preferred
    // systematic prefix and every explicitly listed free-valence isomer is a
    // graph route; the retained indan/chroman-family spellings stay general-only.
    let names = p32_4_systematic_preferred_prefixes();
    assert_eq!(names.len(), 71);
    for name in names {
        let parsed = name_to_structure(&NameInput {
            name: name.clone(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        let named = structure_to_name(&parsed.graph, &options()).unwrap();
        assert_eq!(named.name, name);
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-32.4")
        );
        let mut reordered = parsed.graph;
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options()).unwrap().name,
            name
        );
    }
}

#[test]
fn p32_hantzsch_widman_hydro_prefixes_are_graph_fragments() {
    // Blue Book P-32.2.1, PDF p. 338.
    let expected = [
        "1-azacyclododeca-1,5,7,9,11-pentaen-6-yl",
        "1-azacyclotrideca-2,4,6,8,10-pentaen-4-yl",
        "3,4-dihydro-2H-pyran-3-yl",
        "oxan-3-ylidene",
        "2,3-dihydropyrazine-1,4-diyl",
    ];
    for (group, expected) in p32_2_1_source_heteromonocycle_groups()
        .into_iter()
        .zip(expected)
    {
        assert_eq!(group.render().unwrap(), expected);
        assert_eq!(SubstituentGroupName::parse(expected).unwrap(), group);
        let graph = group
            .graph()
            .unwrap_or_else(|error| panic!("{expected}: {error}"));
        let recognized = SubstituentGroupName::from_graph(&graph).unwrap();
        assert_eq!(recognized.render().unwrap(), expected);
        assert!(
            recognized
                .graph()
                .unwrap()
                .is_isomorphic_to(&graph)
                .unwrap()
        );
    }
}

#[test]
fn p29_3_2_acyclic_prefix_source_examples_are_public_graph_routes() {
    // Blue Book P-29.3.2.1-.2, PDF pp. 300-302. This list was transcribed
    // directly from the displayed source structures. Preferred/preselected
    // spellings are asserted; explicitly rejected alternatives are excluded.
    for name in [
        "ethyl",
        "propyl",
        "butyl",
        "propylidene",
        "butylidyne",
        "propan-2-yl",
        "butan-2-yl",
        "propan-2-ylidene",
        "pentan-3-ylidene",
        "propane-1,3-diyl",
        "ethane-1,1-diyl",
        "butane-1,3-diyl",
        "ethan-1-yl-2-ylidene",
        "propan-1-yl-1-ylidene",
        "butan-3-yl-1-ylidene",
        "butan-2-yl-3-ylidene",
        "diarsanyl",
        "disilanyl",
        "triazan-1-yl",
        "trisilan-2-yl",
        "disiloxanyl",
        "(silylamino)silyl",
        "disilylamino",
        "bis(silylamino)silyl",
        "hydrazinyl",
        "hydrazinylidene",
        "2,5,8,11-tetraoxatetradecan-14-yl",
    ] {
        assert_public_roundtrip(name, &["P-29.3.2"]);
    }
}

#[test]
fn p29_3_1_mononuclear_prefix_source_examples_are_public_graph_routes() {
    // Blue Book P-29.3.1, PDF pp. 299-300. The preselected spellings replace
    // the explicitly rejected boryl/mercapto/arsinidene alternatives.
    for name in [
        "methyl",
        "germyl",
        "boranyl",
        "methylidene",
        "stannylidene",
        "boranylidene",
        "sulfanyl",
        "phosphanyl",
        "arsanylidene",
        "alumanyl",
        "alumanylidene",
        "sulfanylidene",
        "silylidyne",
        "phosphanylidyne",
    ] {
        assert_public_roundtrip(name, &["P-29.3.1"]);
    }
}

#[test]
fn p29_2_method_source_examples_are_public_graph_routes() {
    // Blue Book P-29.2, PDF p. 298: method (1) names and method (2) names
    // share one free-valence representation while retaining fixed parent
    // numbering for the von Baeyer and spiro examples.
    for name in [
        "methyl",
        "silyl",
        "methylidene",
        "ethylidyne",
        "trisilan-1-yl",
        "propan-2-yl",
        "cyclohexyl",
        "bicyclo[2.2.1]heptan-2-yl",
        "spiro[4.4]nonan-2-ylidene",
    ] {
        assert_public_roundtrip(name, &["P-29.2"]);
    }
}

#[test]
fn p29_1_compound_and_complex_definition_examples_are_public_graph_routes() {
    // Blue Book P-29.1.2-.3, PDF p. 297. These examples distinguish
    // substitutive, additive, mixed concatenated, complex substituted, and
    // complex concatenated fragment construction.
    for (name, section) in [
        ("chloromethyl", "P-29.1.2"),
        ("carbonochloridoyl", "P-29.1.2"),
        ("(chloroazanediyl)bis(methylene)", "P-29.1.2"),
        ("2-bromo-2-(bromomethyl)butyl", "P-29.1.3"),
        ("oxybis(methylenenitrilo)", "P-29.1.3"),
        ("ethane-1,2-diylbis[oxy(chloromethylene)]", "P-29.1.3"),
    ] {
        assert_public_roundtrip(name, &[section]);
    }
}

#[test]
fn p29_4_1_compound_substituted_source_examples_are_public_graph_routes() {
    // Blue Book P-29.4.1, PDF pp. 306-308: longest-chain selection,
    // free-valence numbering, retained-prefix selection, cyclic parents, and
    // heteroatom parent/substituent joins are all exercised.
    for name in [
        "pentan-2-yl",
        "2-methylbutyl",
        "3-silyltetrasilan-1-yl",
        "1-methyltetrasilan-1-yl",
        "propan-2-ylidene",
        "tert-butyl",
        "2-methylpentan-3-yl",
        "pentane-1,4-diyl",
        "butane-1,1,2-triyl",
        "2-methylcyclopentyl",
        "2,6-di(butan-2-yl)cyclohexyl",
        "7-methylnaphthalen-2-yl",
        "6-disiloxanylpyridin-2-yl",
    ] {
        assert_public_roundtrip(name, &["P-29.4.1"]);
    }
}

#[test]
fn p29_4_2_compound_catenated_source_examples_are_public_graph_routes() {
    // Blue Book P-29.4.2, PDF p. 308: central/peripheral additive assembly,
    // retained divalent components, and symmetry-preserving substitution.
    for name in [
        "silanediyldi(ethane-2,1-diyl)",
        "methylenebis(disilane-2,1-diyl)",
        "1,4-phenylenebis(methylene)",
        "cyclohexane-1,4-diylbis(sulfanediyl)",
        "silanediylbis(1-fluoroethane-2,1-diyl)",
    ] {
        assert_public_roundtrip(name, &["P-29.4.2"]);
    }
}

#[test]
fn p29_5_complex_substituent_source_examples_are_public_graph_routes() {
    // Blue Book P-29.5.1-.2, PDF pp. 308-309: chain/ring seniority and
    // symmetry-preserving three-or-more-component concatenation.
    for (name, section) in [
        ("6-(3-methylbutyl)undecyl", "P-29.5.1"),
        ("2-(germylmethyl)cyclohexyl", "P-29.5.1"),
        ("sulfanediylbis(methyleneoxy)", "P-29.5.2"),
        ("(methylphosphanediyl)bis(oxyethane-2,1-diyl)", "P-29.5.2"),
    ] {
        assert_public_roundtrip(name, &[section]);
    }
}

#[test]
fn p29_6_1_fully_substitutable_retained_prefix_examples_are_graph_routes() {
    // Blue Book P-29.6.1, PDF p. 310: methylene, phenyl, and phenylene keep
    // retained preferred status after substitution.
    for name in [
        "bromomethylene",
        "4-methylphenyl",
        "2,6-dimethyl-1,4-phenylene",
    ] {
        assert_public_roundtrip(name, &["P-29.6.1"]);
    }
}

#[test]
fn p29_6_3_removed_retained_prefixes_select_systematic_graph_names() {
    // Blue Book P-29.6.3, PDF p. 313: every removed retained prefix has an
    // explicit systematic replacement backed by the same fragment graph.
    for name in [
        "2-phenylethyl",
        "diphenylmethyl",
        "2-methylpropyl",
        "butan-2-yl",
        "3-methylbutyl",
        "2-methylbutan-2-yl",
        "2,2-dimethylpropyl",
        "(furan-2-yl)methyl",
        "(thiophen-2-yl)methyl",
    ] {
        assert_public_roundtrip(name, &["P-29.6.3"]);
    }
}

#[test]
fn p29_6_2_general_only_retained_prefix_examples_select_systematic_graph_names() {
    // Blue Book P-29.6.2.1-.2, PDF pp. 310-311: preferred nomenclature
    // expands substituted benzyl forms and replaces forbidden substituted
    // isopropyl/isopropylidene/trityl forms.
    for (name, subsection) in [
        ("bromo(4-methylphenyl)methyl", "P-29.6.2.1"),
        ("1-(4-methylphenyl)propyl", "P-29.6.2.1"),
        ("carboxy(4-carboxyphenyl)methylidene", "P-29.6.2.1"),
        ("(3,4,5-trimethylphenyl)methylidyne", "P-29.6.2.1"),
        ("1,3-dibromo-2-(bromomethyl)propan-2-yl", "P-29.6.2.2"),
        ("1-hydroxypropan-2-ylidene", "P-29.6.2.2"),
        ("propan-2-ylidene", "P-29.6.2.2"),
        ("triphenylmethyl", "P-29.6.2.2"),
        ("(4-methylphenyl)di(phenyl)methyl", "P-29.6.2.2"),
    ] {
        assert_public_roundtrip(name, &[subsection]);
    }
    // P-29.2/P-29.6.2.1: three free valences must not share the triplet
    // marker used for ylidene. The public graph preserves ylidyne as a
    // distinct quartet center and therefore round-trips without guessing.
    let parsed = name_to_structure(&NameInput {
        name: "(3,4,5-trimethylphenyl)methylidyne".into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(
        parsed
            .graph
            .atoms
            .iter()
            .any(|atom| atom.radical == RadicalState::Quartet)
    );
}

#[test]
fn p29_6_2_3_all_listed_ring_isomers_use_systematic_preferred_prefixes() {
    // Blue Book P-29.6.2.3, PDF pp. 311-312: expand every locant included by
    // “also ... isomers”, not merely the one drawn member of each family.
    for name in [
        "adamantan-1-yl",
        "adamantan-2-yl",
        "anthracen-1-yl",
        "anthracen-2-yl",
        "anthracen-9-yl",
        "furan-2-yl",
        "furan-3-yl",
        "isoquinolin-1-yl",
        "isoquinolin-3-yl",
        "isoquinolin-4-yl",
        "isoquinolin-5-yl",
        "isoquinolin-6-yl",
        "isoquinolin-7-yl",
        "isoquinolin-8-yl",
        "naphthalen-1-yl",
        "naphthalen-2-yl",
        "phenanthren-1-yl",
        "phenanthren-2-yl",
        "phenanthren-3-yl",
        "phenanthren-4-yl",
        "phenanthren-9-yl",
        "piperidin-1-yl",
        "piperidin-2-yl",
        "piperidin-3-yl",
        "piperidin-4-yl",
        "pyridin-2-yl",
        "pyridin-3-yl",
        "pyridin-4-yl",
        "quinolin-2-yl",
        "quinolin-3-yl",
        "quinolin-4-yl",
        "quinolin-5-yl",
        "quinolin-6-yl",
        "quinolin-7-yl",
        "quinolin-8-yl",
        "thiophen-2-yl",
        "thiophen-3-yl",
        "2-methylphenyl",
        "3-methylphenyl",
        "4-methylphenyl",
    ] {
        assert_public_roundtrip(name, &["P-29.6.2.3"]);
    }
}

#[test]
fn p29_6_2_1_benzyl_substitution_boundary_is_explicit() {
    // Blue Book P-29.6.1/P-29.6.2.1, PDF pp. 309-310.
    assert!(
        validate_p29_6_2_1_benzyl_use(true, P29621BenzylGeneralSubstitution::Unsubstituted,)
            .is_ok()
    );
    assert!(validate_p29_6_2_1_benzyl_use(false, P29621BenzylGeneralSubstitution::Ring).is_ok());
    assert!(
        validate_p29_6_2_1_benzyl_use(
            false,
            P29621BenzylGeneralSubstitution::AlphaCharacteristicOrNonChainExtending,
        )
        .is_ok()
    );
    assert!(validate_p29_6_2_1_benzyl_use(true, P29621BenzylGeneralSubstitution::Ring,).is_err());
    assert!(
        validate_p29_6_2_1_benzyl_use(false, P29621BenzylGeneralSubstitution::AlphaChainExtending,)
            .is_err()
    );
}

#[test]
fn p32_polycyclic_mancude_prefixes_use_real_fused_graphs() {
    // Blue Book P-32.2.2, PDF p. 338: fixed fused-system numbering precedes
    // free-valence and hydro locants, including fusion-atom free valences.
    for name in [
        "3,4-dihydronaphthalen-1-yl",
        "1,2-dihydroisoquinolin-3-yl",
        "1,2,3,4-tetrahydronaphthalene-4a,8a-diyl",
    ] {
        assert_public_roundtrip(name, &["P-32.2.2"]);
    }
}

#[test]
fn p32_added_indicated_hydrogen_prefixes_use_real_fused_graphs() {
    // Blue Book P-32.2.3, PDF p. 339: parent indicated H, free valence,
    // the added-indicated-H atom and hydro locants remain distinct tiers.
    for name in [
        "1,3,4,5-tetrahydronaphthalen-4a(2H)-yl",
        "3,4-dihydroquinolin-2(1H)-ylidene",
        "5,6,7,8-tetrahydronaphthalen-2(4aH)-ylidene",
        "3a,4-dihydro-1H-isoindol-2(3H)-yl-1-ylidene",
    ] {
        assert_public_roundtrip(name, &["P-32.2.3"]);
    }
}

#[test]
fn p23_p24_p31_parent_and_p32_fixed_numbering_free_valence_are_one_fragment_route() {
    // Blue Book P-32.1.3, PDF p. 337.
    for group in [
        SubstituentGroupName {
            parent: "bicyclo[2.2.2]oct-5-en".into(),
            free_valences: vec![FreeValence {
                locant: 2,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "spiro[4.5]deca-1,9-dien".into(),
            free_valences: vec![FreeValence {
                locant: 6,
                order: FreeValenceOrder::Double,
            }],
            nondetachable_hydro: Vec::new(),
        },
        SubstituentGroupName {
            parent: "2,5,8,11-tetraoxatridec-12-en".into(),
            free_valences: vec![FreeValence {
                locant: 13,
                order: FreeValenceOrder::Single,
            }],
            nondetachable_hydro: Vec::new(),
        },
    ] {
        let graph = group
            .graph()
            .unwrap_or_else(|error| panic!("{}: {error}", group.parent));
        assert_eq!(
            SubstituentGroupName::from_graph(&graph)
                .unwrap_or_else(|error| panic!("{}: {error}", group.parent)),
            group
        );
    }
}

#[test]
fn p22_large_heteromonocycle_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.3.2, PDF p. 318.
    assert_public_roundtrip(
        "1,4,7,10-tetraoxacyclododec-2-ene",
        &["P-22.2.3", "P-31.1.3.2"],
    );
    for name in [
        "1-oxa-4-azacyclododec-3-ene",
        "1,11-disilacycloicosa-5,7-dien-3-yne",
        "1,10-disilacycloicosa-12,14,16-trien-18-yne",
    ] {
        assert_public_roundtrip(name, &["P-22.2.3", "P-31.1.3.2"]);
    }
}

#[test]
fn p23_von_baeyer_parent_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.4.1-.4, PDF pp. 319-322. The stereodescriptors printed
    // for three P-31.1.4.3 examples belong to Chapter P-9; this test exercises
    // their complete P-23/P-31 parent-hydride names and multiple-bond ordering.
    for (name, parent_section) in [
        ("bicyclo[4.2.0]oct-6-ene", "P-23.2.2"),
        ("bicyclo[6.5.1]tetradec-8-ene", "P-23.2.2"),
        ("bicyclo[12.2.2]octadeca-1(16),14,17-triene", "P-23.2.2"),
        ("bicyclo[4.1.0]hepta-1,3,5-triene", "P-23.2.2"),
        (
            "tricyclo[9.3.1.1⁴,⁸]hexadeca-1(15),11,13-triene",
            "P-23.2.5",
        ),
        (
            "tricyclo[9.3.1.1⁴,⁸]hexadeca-1(15),4(16),5,7,11,13-hexaene",
            "P-23.2.5",
        ),
        (
            "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadeca-3,11(18)-diene",
            "P-23.2.6",
        ),
        ("bicyclo[8.3.1]tetradeca-4,6,10-trien-2-yne", "P-23.2.2"),
        ("bicyclo[14.3.1]icosa-11,13,18-trien-2-yne", "P-23.2.2"),
        ("bicyclo[11.3.1]heptadec-2-en-11-yne", "P-23.2.2"),
        ("2-thiabicyclo[2.2.2]oct-5-ene", "P-23"),
        ("2-oxabicyclo[2.2.1]hept-5-ene", "P-23"),
        ("3-azabicyclo[3.2.2]non-6-ene", "P-23"),
    ] {
        assert_public_roundtrip(name, &[parent_section, "P-31.1.4"]);
    }

    for (name, subsection) in [
        ("bicyclo[12.2.2]octadeca-1(16),14,17-triene", "P-31.1.4.2"),
        ("bicyclo[8.3.1]tetradeca-4,6,10-trien-2-yne", "P-31.1.4.3"),
        ("bicyclo[14.3.1]icosa-11,13,18-trien-2-yne", "P-31.1.4.3"),
        ("bicyclo[11.3.1]heptadec-2-en-11-yne", "P-31.1.4.3"),
    ] {
        assert_public_roundtrip(name, &["P-23.2.2", subsection]);
    }
}

#[test]
fn p31_von_baeyer_and_spiro_source_stereodescriptors_roundtrip() {
    // Blue Book P-31.1.4.3/P-31.1.5.1.2, PDF pp. 321-323. The P-31 parent
    // and multiple-bond rules remain in the trace when the P-9 E/Z layer is
    // applied to the complete preferred name.
    for name in [
        "(4Z,6E)-bicyclo[8.3.1]tetradeca-4,6,10-trien-2-yne",
        "(11E,13E)-bicyclo[14.3.1]icosa-11,13,18-trien-2-yne",
        "(2Z)-bicyclo[11.3.1]heptadec-2-en-11-yne",
        "(10Z)-spiro[4.10]pentadec-10-en-8-yne",
        "(6Z)-spiro[4.10]pentadec-6-en-14-yne",
    ] {
        assert_public_roundtrip(name, &["P-91.3"]);
    }
}

#[test]
fn p31_individual_polycyclic_mancude_hydrogenation_is_one_public_route() {
    // Blue Book P-31.2.3.3.2, PDF p. 332.  This is the complete printed
    // preferred-name set: partial and total hydrogenation, fused systems, and
    // the large bridged system whose saturated von Baeyer spelling is only
    // shown as a cross-reference rather than selected as the PIN.
    for name in [
        "1,4-dihydronaphthalene",
        "6,7-dihydro-5H-benzo[7]annulene",
        "decahydronaphthalene",
        "tetradecahydroanthracene",
        "octadecahydro-7,14-methano-4,6:8,10-dipropanodicyclohepta[a,d][8]annulene",
    ] {
        assert_public_roundtrip(name, &["P-31.2.2", "P-31.2.3.3.2"]);
    }
}

#[test]
fn p31_mancude_hydro_prefix_source_examples_are_public_graph_routes() {
    // Blue Book P-31.2.2/P-31.2.3.1, PDF pp. 328-329. Hydro derivatives of
    // benzene are deliberately absent because the source selects ordinary
    // cyclohexene/cyclohexadiene names for those graphs.
    for (name, section) in [
        ("1′,2′,3′,4′-tetrahydro-1,2′-binaphthalene", "P-31.2.2"),
        ("4,5-dihydro-3H-azepine", "P-31.2.2"),
        ("3,4-dihydro-2H-pyrrole", "P-31.2.2"),
        ("1,2-dihydropyridine", "P-31.2.3.1"),
        ("4,5,6,7-tetrahydro-1,4-thiazepine", "P-31.2.3.1"),
        ("2,7-dihydro-1H-azepine", "P-31.2.3.1"),
        ("2,3-dihydro-1H-phosphole", "P-31.2.3.1"),
    ] {
        assert_public_roundtrip(name, &["P-31.2.2", section]);
    }
}

#[test]
fn p31_total_heteromonocycle_hydrogenation_selects_saturated_parent_names() {
    // Blue Book P-31.2.3.2, PDF pp. 329-330: maximum-hydro forms remain
    // general nomenclature only; these retained/Hantzsch-Widman saturated
    // names are the preferred graph results.
    for name in [
        "phospholane",
        "silinane",
        "oxolane",
        "piperidine",
        "oxane",
        "1,4-thiazepane",
        "pentazolidine",
    ] {
        assert_public_roundtrip(name, &["P-31.2.3.2", "P-52.1.5"]);
    }
}

#[test]
fn p24_spirobi_parent_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.5.2.1, PDF p. 324.
    for name in [
        "3,3′-spirobi[bicyclo[3.3.1]nonane]-6,6′-diene",
        "2,2′-spirobi[bicyclo[2.2.1]heptan]-5-ene",
        "2-phospha-3,3′-spirobi[bicyclo[3.3.1]nonane]-6′,7-diene",
    ] {
        assert_public_roundtrip(name, &["P-24.3.1", "P-31.1.5.2.1"]);
    }
}

#[test]
fn p24_heterospirobi_parent_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.5.2.1, PDF p. 324: skeletal replacements belong to
    // the complete P-24 spiro parent and precede the nondetachable spirobi
    // descriptor; they must be reconstructed as heteroatoms.
    assert_heterospirobi_source_roundtrip(&["P-24.3.1", "P-31.1.5.2.1"]);
}

#[test]
fn p26_phane_parent_and_p31_unsaturation_are_one_public_route() {
    // Blue Book P-31.1.6.1, PDF p. 325.
    assert_public_roundtrip(
        "1,9(1,3)-dibenzenacyclohexadecaphan-2-ene",
        &["P-26.1.1", "P-31.1.6.1"],
    );
}

#[test]
fn p26_mixed_amplificants_are_not_collapsed_into_one_prefix() {
    // Blue Book P-31.1.6.1 parent, PDF p. 325.
    let parent =
        PhaneParentName::parse("1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphane").unwrap();
    assert_eq!(parent.amplificants.len(), 2);
    assert_eq!(parent.amplificants[0].prefix, "benzena");
    assert_eq!(parent.amplificants[1].prefix, "cyclohexana");
    assert_eq!(parent.amplificants[0].superatoms, [1]);
    assert_eq!(parent.amplificants[1].superatoms, [9]);
}

#[test]
fn p26_phane_composite_and_compound_unsaturation_locants_roundtrip() {
    // Blue Book P-31.1.6.1, PDF pp. 324-325: saturated amplificants are
    // expanded into the graph, and their internal multiple bonds use
    // superscript composite or parenthesized compound locants.
    for name in [
        "1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphane-9³,9⁵-diene",
        "1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphane-9¹(9⁶),9³-diene",
        "1(1,3)-benzena-9(1,3)-cyclohexanacyclohexadecaphan-2,8(9¹),9²-triene",
        "1(1,4)-cyclooctana-4(1,4)-benzenacyclohexaphane-1¹(1⁸),1²,1⁴,1⁶-tetraene",
    ] {
        assert_public_roundtrip(name, &["P-26.4.3", "P-31.1.6.1"]);
    }
}

#[test]
fn p26_phane_ene_yne_priority_roundtrips_through_one_graph() {
    // Blue Book P-31.1.6.2, PDF p. 325: the complete multiple-bond set is
    // minimized before the lower locants are assigned to double bonds.
    for name in [
        "1,7(1,3)-dibenzenacyclotridecaphan-4-en-2-yne",
        "1,7(1,3)-dibenzenacyclotridecaphan-2-en-5-yne",
    ] {
        assert_public_roundtrip(name, &["P-26.4.3", "P-31.1.6.2"]);
    }
}

#[test]
fn p31_non_pin_phane_skeletons_do_not_override_p52_parent_priority() {
    // These reviewer-generated P-31.1.6.1 forms are mechanically
    // constructible phane names, but none meets the P-52.2.5 preferred-name
    // thresholds (cyclic: at least six nodes and two qualifying ring
    // systems; linear: at least seven nodes and four ring systems).  The
    // preferred-name API must therefore reject them instead of allowing a
    // P-31 modifier test to override the later parent-selection rule.
    for name in [
        "3(1,4)-benzenapentaphan-1-ene",
        "1(1,3,5)-benzenabicyclo[2.2.1]heptaphan-2-ene",
        "1(1,4)-benzenaspiro[2.3]hexaphan-2-ene",
    ] {
        assert!(
            name_to_structure(&NameInput {
                name: name.into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .is_err(),
            "{name} must not be accepted as a PIN"
        );
    }
}

#[test]
fn p51_4_2_7_large_unsaturated_heteromonocycle_uses_the_ene_pin() {
    assert_public_roundtrip(
        "1-azacyclotrideca-2,4,6,8,10,12-hexaene",
        &["P-51.4.2.1", "P-51.4.2.7", "P-52.2.3"],
    );
    assert!(
        name_to_structure(&NameInput {
            name: "1H-1-aza[13]annulene".into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .is_err(),
        "the general azaannulene construction must not enter the preferred inverse path"
    );
}
