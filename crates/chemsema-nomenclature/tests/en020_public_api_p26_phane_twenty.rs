use chemsema_nomenclature::english::advanced::{
    Amplificant, CompositePhaneLocant, PhaneParentName, PrimeLocant, ReplacementPrefix,
    SimplifiedPhaneSkeleton, amplification_prefix, amplify_phane_superatom,
    compare_composite_phane_locants, compare_phane_amplificant_prefixes,
    parse_phane_amplificant_multiplier, phane_amplificant_multiplier,
    validate_phane_amplification_parent,
};
use chemsema_nomenclature::rules::{RuleDirection, RuleStatus, rule_record};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn locant(number: usize) -> PrimeLocant {
    PrimeLocant::new(number, 0).unwrap()
}

fn verified(section: &str, slug: &str) {
    let record = rule_record(&format!("en.iupac2013.{slug}")).unwrap();
    assert_eq!(record.source_section, section);
    assert_eq!(record.direction, RuleDirection::Both);
    assert_eq!(record.status, RuleStatus::Verified);
}

fn parent(
    skeleton: SimplifiedPhaneSkeleton,
    amplificants: Vec<Amplificant>,
    replacements: Vec<ReplacementPrefix>,
) -> PhaneParentName {
    PhaneParentName {
        skeleton,
        amplificants,
        replacements,
    }
}

fn assert_public_graph_invariants() {
    let graph = parse_smiles("CCCCCC").unwrap();
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    let named = structure_to_name(&graph, &options).unwrap();
    assert_eq!(named.name, "hexane");
    let parsed = name_to_structure(&NameInput {
        name: named.name.clone(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
    assert_eq!(
        structure_to_name(&parsed.graph, &options).unwrap().name,
        named.name
    );
    let mut reordered = graph.clone();
    reordered.atoms.reverse();
    reordered.bonds.reverse();
    reordered.components[0].atoms.reverse();
    assert_eq!(
        structure_to_name(&reordered, &options).unwrap().name,
        named.name
    );
}

#[test]
fn p26_source_phanes_are_real_public_graphs() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "1(4)-pyrimidina-3,6(5,2),9(3)-tripyridinanonaphane",
        "3(5,2)-pyridina-1(3,1)-piperidina-6(3,1)-naphthalenacyclononaphane",
        "1(8,5)-quinolina-4(1,4)-phenanthrena-7(1,4)-naphthalenacyclononaphane",
        "1(3,10)-fluoranthenacyclononaphane",
        "1(4,2),9(2,4)-diquinolina-3(4,2),7(3,5)-dipyridina-5(3,5)-[1,2]oxazolacyclotetradecaphane",
        "1(4,2),9(2,4)-diquinolina-3,7(4,2)-dipyridina-5(3,5)-[1,2]oxazolacyclotetradecaphane",
        "3(3,10)-phenanthrena-6(8,5,3,1)-naphthalena-8(1,3)-benzenaspiro[5.7]tridecaphane",
        "1⁴H-1(3,5)-pyrana-4(1,3)-benzenacyclohexaphane",
        "3⁴,3⁷,3¹³,3¹⁶-tetraoxa-3¹,3¹⁰-diaza-3(1,10)-cyclooctadecana-1,5(1,3)-dibenzenacyclooctaphane",
        "1⁷,3,6,9,13,16,19-heptaoxa-1(1,4)-bicyclo[2.2.1]heptana-11(1,4)-benzenacycloicosaphane",
        "2,7-dioxa-1⁸,5²-diaza-1,5(1,5)-dicycloundecana-3(1,3)-benzenacycloheptaphane",
        "1⁴,2,4,5¹⁴,6,12-hexaoxa-1¹⁴,5⁴-dithia-3(2,5)-furana-1,5(1,5)-dicyclotetradecanacyclododecaphane",
        "1,4(1,4)-dibenzenacyclohexaphane",
        "1(1,3),4(1,4)-dibenzenacycloheptaphane",
        "1,4(1,3)-dibenzenacyclohexaphane",
        "1,3,5,7(1,3)-tetrabenzenacyclooctaphane",
        "2,4,6-trithia-1,7(1),3,5(1,4)-tetrabenzenaheptaphane",
        "5-oxa-2-thia-1,7(1,3)-dibenzenacyclododecaphane",
        "2-thia-6-aza-1,4(1,4)-dibenzenacyclohexaphane",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(parsed.canonical_name, name);
        assert_eq!(
            structure_to_name(&parsed.graph, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| { decision.source_section == "P-26.1.1-P-26.1.6" })
        );
        let mut reordered = parsed.graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert_eq!(
            structure_to_name(&reordered, &options)
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .name,
            name
        );
    }
}

#[test]
fn p26_unprinted_underqualified_phanes_are_not_preferred_names() {
    // P-52.2.5.2-.3, PDF pp. 446-450: invertibility under the P-26 grammar
    // does not make a linear-phane construction a PIN. These five-node
    // reviewer-generated parents all fail the seven-node/four-ring-system
    // threshold, whether or not the current engine can generate a competing
    // fused or bridged spelling for the same graph.
    for name in [
        "3(1,4)-naphthalenapentaphane",
        "3(5,8)-quinolinapentaphane",
        "3(1,4)-phenanthrenapentaphane",
        "3(1,2)-acridinapentaphane",
    ] {
        let error = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
        assert!(
            format!("{error:?}").contains("P-52.2.5"),
            "{name}: {error:?}"
        );
    }

    // P-52.2.5.1 applies before the P-44 comparison within already-qualified
    // cyclic phanes. One naphthalene amplificant on a six-node skeleton does
    // not meet the required two-ring-system condition.
    let name = "1(2,7)-naphthalenacyclohexaphane";
    let error = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap_err();
    assert!(format!("{error:?}").contains("P-52.2.5"));
}

#[test]
fn p26_hantzsch_widman_amplificants_still_require_p52_pin_qualification() {
    // P-26.2.2.1 makes these Hantzsch-Widman rings valid amplificants, but
    // P-52.2.5.1 still controls PIN eligibility. Each artificial construction
    // has only one ring amplificant and therefore cannot be accepted as a
    // Preferred name merely to demonstrate parser symmetry.
    for name in [
        "1(2,3)-oxiranacyclohexaphane",
        "1(2,4)-1,3-dioxolanacyclohexaphane",
        "1(3,5)-1,2-oxathiolanacyclohexaphane",
    ] {
        let error = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_err();
        assert!(
            format!("{error:?}").contains("P-52.2.5"),
            "{name}: {error:?}"
        );
    }
}

#[test]
fn evidence_v2_p_26_0() {
    // P-26.0 introduces phane names as parent-hydride names assembled from a simplified skeleton
    // plus named amplificants; this test exercises both parts as one public parent name.
    verified("P-26.0", "p26.0");
    let skeleton = SimplifiedPhaneSkeleton::Monocyclic(6);
    let phane = parent(
        skeleton,
        vec![Amplificant {
            prefix: amplification_prefix("cyclopentane").unwrap(),
            superatoms: vec![1],
            attachments: vec![vec![1]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "1(1)-cyclopentanacyclohexaphane");
    let parsed = PhaneParentName::parse(&rendered).unwrap();
    assert_eq!(PhaneParentName::render(&parsed).unwrap(), rendered);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_1() {
    // P-26.1.1 defines the simplification/amplification operation, so the structural API must
    // replace a superatom without using atom-storage order as a name surrogate.
    verified("P-26.1.1", "p26.1.1");
    let simplified = parse_smiles("CCC").unwrap();
    let amplificant = parse_smiles("C1CCCCC1").unwrap();
    let amplified =
        amplify_phane_superatom(&simplified, "a2", &amplificant, &["a1".into(), "a4".into()])
            .unwrap();
    assert_eq!(amplified.atoms.len(), 8);
    assert!(amplify_phane_superatom(&simplified, "a9", &amplificant, &["a1".into()]).is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_2() {
    // P-26.1.2 keeps the simplified phane skeleton and its skeletal name as separate auditable
    // state; acyclic, monocyclic, von Baeyer, and spiro skeletons must parse back to that state.
    verified("P-26.1.2", "p26.1.2");
    for (skeleton, name) in [
        (SimplifiedPhaneSkeleton::Acyclic(5), "pentaphane"),
        (SimplifiedPhaneSkeleton::Monocyclic(6), "cyclohexaphane"),
        (
            SimplifiedPhaneSkeleton::VonBaeyer {
                nodes: 7,
                bridges: [2, 2, 1],
            },
            "bicyclo[2.2.1]heptaphane",
        ),
        (
            SimplifiedPhaneSkeleton::Spiro {
                nodes: 6,
                paths: [2, 3],
            },
            "spiro[2.3]hexaphane",
        ),
    ] {
        assert_eq!(SimplifiedPhaneSkeleton::name(skeleton).unwrap(), name);
        assert_eq!(SimplifiedPhaneSkeleton::parse(name).unwrap(), skeleton);
    }
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_3() {
    // P-26.1.3 requires explicit superatom locants; changing the superatom list changes the
    // locant prefix and therefore is not hidden inside an unlabelled graph traversal.
    verified("P-26.1.3", "p26.1.3");
    let first_parent = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "cyclopentana".into(),
            superatoms: vec![1],
            attachments: vec![vec![1, 2]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let first = PhaneParentName::render(&first_parent).unwrap();
    let second_parent = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "cyclopentana".into(),
            superatoms: vec![3],
            attachments: vec![vec![1, 2]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let second = PhaneParentName::render(&second_parent).unwrap();
    assert_eq!(first, "1(1,2)-cyclopentanacyclohexaphane");
    assert_eq!(second, "3(1,2)-cyclopentanacyclohexaphane");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_4() {
    // P-26.1.4 separates amplificant identity from the simplified skeleton: the amplification
    // prefix is a named parent-hydride-derived token with its own locants.
    verified("P-26.1.4", "p26.1.4");
    assert_eq!(amplification_prefix("benzene").unwrap(), "benzena");
    assert_eq!(amplification_prefix("pyridine").unwrap(), "pyridina");
    assert!(amplification_prefix("benzene ring").is_err());
    let phane = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "benzena".into(),
            superatoms: vec![2],
            attachments: vec![vec![1, 4]],
            seniority: 10,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "2(1,4)-benzenacyclohexaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_5() {
    // P-26.1.5 makes attachment atoms/locants explicit. Distinct attachment pairs must survive
    // render/parse rather than collapsing to one repeated group.
    verified("P-26.1.5", "p26.1.5");
    let name = parent(
        SimplifiedPhaneSkeleton::Monocyclic(8),
        vec![Amplificant {
            prefix: "cyclopentana".into(),
            superatoms: vec![1, 5],
            attachments: vec![vec![1], vec![2]],
            seniority: 2,
        }],
        Vec::new(),
    );
    let name = PhaneParentName::render(&name).unwrap();
    assert_eq!(name, "1(1),5(2)-dicyclopentanacyclooctaphane");
    let parsed = PhaneParentName::parse(&name).unwrap();
    assert_eq!(parsed.amplificants[0].attachments, vec![vec![1], vec![2]]);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_1_6() {
    // P-26.1.6 treats the complete phane parent name as skeleton + ordered amplificants; senior
    // amplificants render first regardless of insertion order.
    verified("P-26.1.6", "p26.1.6");
    let name = parent(
        SimplifiedPhaneSkeleton::Acyclic(5),
        vec![
            Amplificant {
                prefix: "cyclopentana".into(),
                superatoms: vec![3],
                attachments: vec![vec![1]],
                seniority: 1,
            },
            Amplificant {
                prefix: "benzena".into(),
                superatoms: vec![1],
                attachments: vec![vec![1, 4]],
                seniority: 10,
            },
        ],
        Vec::new(),
    );
    let name = PhaneParentName::render(&name).unwrap();
    assert_eq!(name, "1(1,4)-benzena-3(1)-cyclopentanapentaphane");
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_2_1() {
    // P-26.2.1 defines the simplified skeletal-name forms and rejects malformed descriptors.
    verified("P-26.2.1", "p26.2.1");
    assert_eq!(
        SimplifiedPhaneSkeleton::parse("cyclodecaphane").unwrap(),
        SimplifiedPhaneSkeleton::Monocyclic(10)
    );
    assert!(SimplifiedPhaneSkeleton::parse("cyclodeca").is_err());
    assert!(SimplifiedPhaneSkeleton::parse("bicyclo[2.2]hexaphane").is_err());
    assert!(SimplifiedPhaneSkeleton::parse("bicyclo[3.2.1]nonaphane").is_err());
    assert!(SimplifiedPhaneSkeleton::parse("spiro[2.3.4]nonaphane").is_err());
    assert!(SimplifiedPhaneSkeleton::parse("spiro[2.3]heptaphane").is_err());
    assert!(SimplifiedPhaneSkeleton::parse("cyclodiphane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_2_2() {
    // P-26.2.2 derives amplification prefixes from explicitly allowed parent hydride classes and
    // rejects the listed modified, assembly, partially hydrogenated, and functional-parent forms.
    verified("P-26.2.2", "p26.2.2");
    assert_eq!(
        amplification_prefix("cyclopentane").unwrap(),
        "cyclopentana"
    );
    assert!(amplification_prefix("ethane").is_err());
    assert!(amplification_prefix("borane").is_err());
    assert!(amplification_prefix("phosphorane").is_err());
    assert_eq!(amplification_prefix("benzene").unwrap(), "benzena");
    assert_eq!(amplification_prefix("gonane").unwrap(), "gonana");
    assert_eq!(amplification_prefix("morphinan").unwrap(), "morphinana");
    assert_eq!(
        amplification_prefix("bicyclo[2.2.1]heptane").unwrap(),
        "bicyclo[2.2.1]heptana"
    );
    assert_eq!(
        amplification_prefix("spiro[2.3]hexane").unwrap(),
        "spiro[2.3]hexana"
    );
    assert!(validate_phane_amplification_parent("pyridine").is_ok());
    assert!(amplification_prefix("").is_err());
    assert!(amplification_prefix("cyclo hexane").is_err());
    assert!(amplification_prefix("spirobiindane").is_err());
    assert!(amplification_prefix("biphenyl").is_err());
    assert!(amplification_prefix("2-azabenzene").is_err());
    assert!(amplification_prefix("indane").is_err());
    assert!(amplification_prefix("phenol").is_err());
    assert_public_graph_invariants();
}

#[test]
fn p_26_2_2_3_derives_unlike_amplificant_order_from_their_parent_graphs() {
    // P-26.2.2.3, PDF p. 265: unlike amplificants are cited in decreasing
    // P-44.2 seniority. Acridine is deliberately outside the former
    // source-example whitelist; its executable parent graph must still put
    // the nitrogen-containing fused system before benzene. Caller metadata
    // is intentionally reversed to prove that it cannot override the rule.
    assert!(compare_phane_amplificant_prefixes("acridina", "benzena").is_lt());
    assert!(compare_phane_amplificant_prefixes("benzena", "cyclohexana").is_lt());
    let name = parent(
        SimplifiedPhaneSkeleton::Acyclic(5),
        vec![
            Amplificant {
                prefix: "benzena".into(),
                superatoms: vec![1],
                attachments: vec![vec![1]],
                seniority: usize::MAX,
            },
            Amplificant {
                prefix: "acridina".into(),
                superatoms: vec![3],
                attachments: vec![vec![1]],
                seniority: 0,
            },
        ],
        Vec::new(),
    )
    .render()
    .unwrap();
    assert_eq!(name, "3(1)-acridina-1(1)-benzenapentaphane");
}

#[test]
fn p_26_2_2_stereoparent_amplificants_are_real_numbered_graphs() {
    // P-26.2.2.2.1, PDF p. 264, specifically admits gonane and morphinan.
    // Two attachment locants prove that their conventional locant spaces,
    // rather than opaque representative graphs, reach the public API.
    for name in [
        "1(1,2)-gonanacyclohexaphane",
        "1(1,2)-morphinanacyclohexaphane",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: name.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap();
        assert_eq!(
            structure_to_name(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap()
            .name,
            name
        );
    }
}

#[test]
fn evidence_v2_p_26_2_3() {
    // P-26.2.3 uses a multiplying prefix when identical amplificants occupy multiple superatoms;
    // simple prefixes use di/tri, while prefixes already beginning with a multiplier use bis/tris.
    verified("P-26.2.3", "p26.2.3");
    assert_eq!(
        phane_amplificant_multiplier("cyclopentana", 2).unwrap(),
        "di"
    );
    assert_eq!(
        phane_amplificant_multiplier("[1,3]dioxola", 2).unwrap(),
        "bis"
    );
    assert_eq!(parse_phane_amplificant_multiplier("tris").unwrap(), 3);
    let phane = parent(
        SimplifiedPhaneSkeleton::Monocyclic(8),
        vec![Amplificant {
            prefix: "cyclopentana".into(),
            superatoms: vec![1, 5],
            attachments: vec![vec![1], vec![1]],
            seniority: 2,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "1,5(1)-dicyclopentanacyclooctaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    let complex = parent(
        SimplifiedPhaneSkeleton::Monocyclic(8),
        vec![Amplificant {
            prefix: "[1,3]dioxola".into(),
            superatoms: vec![1, 5],
            attachments: vec![vec![1], vec![1]],
            seniority: 2,
        }],
        Vec::new(),
    );
    let rendered_complex = PhaneParentName::render(&complex).unwrap();
    assert_eq!(rendered_complex, "1,5(1)-bis[1,3]dioxolacyclooctaphane");
    assert_eq!(
        PhaneParentName::parse(&rendered_complex)
            .unwrap()
            .amplificants[0]
            .prefix,
        "[1,3]dioxola"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_3_1() {
    // P-26.3.1 orders superatom locants as a numeric set; comparison is independent from textual
    // input order and supplies the deterministic tie-breaker used by phane names.
    verified("P-26.3.1", "p26.3.1");
    let lower = [CompositePhaneLocant {
        superatom: 1,
        amplificant_locant: 4,
    }];
    let higher = [CompositePhaneLocant {
        superatom: 2,
        amplificant_locant: 1,
    }];
    assert!(compare_composite_phane_locants(&lower, &higher).is_lt());
    assert_eq!(
        PhaneParentName::parse("4(1)-cyclopentanacyclohexaphane")
            .unwrap()
            .amplificants[0]
            .superatoms,
        vec![4]
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_3_2() {
    // P-26.3.2 distinguishes one shared attachment-locant group from one group per superatom.
    verified("P-26.3.2", "p26.3.2");
    let shared = PhaneParentName::parse("1,5(1)-dicyclopentanacyclooctaphane").unwrap();
    let distinct = PhaneParentName::parse("1(1),5(2)-dicyclopentanacyclooctaphane").unwrap();
    let shared_amplificant: &Amplificant = &shared.amplificants[0];
    let distinct_amplificant: &Amplificant = &distinct.amplificants[0];
    assert_eq!(shared.amplificants[0].attachments, vec![vec![1], vec![1]]);
    assert_eq!(distinct.amplificants[0].attachments, vec![vec![1], vec![2]]);
    assert_eq!(
        shared_amplificant.superatoms,
        distinct_amplificant.superatoms
    );
    assert!(PhaneParentName::parse("1(1),5(2),7(3)-dicyclopentanacyclooctaphane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_4_1() {
    // P-26.4.1 requires numbering the simplified skeleton and amplificants together; composite
    // locants compare first by superatom, then by amplificant locant.
    verified("P-26.4.1", "p26.4.1");
    let left = [
        CompositePhaneLocant {
            superatom: 2,
            amplificant_locant: 1,
        },
        CompositePhaneLocant {
            superatom: 1,
            amplificant_locant: 3,
        },
    ];
    let right = [
        CompositePhaneLocant {
            superatom: 2,
            amplificant_locant: 1,
        },
        CompositePhaneLocant {
            superatom: 1,
            amplificant_locant: 4,
        },
    ];
    assert!(compare_composite_phane_locants(&left, &right).is_lt());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_4_2() {
    // P-26.4.2 makes simplified-skeleton numbering responsive to amplificant numbering; the
    // selected skeleton locant must appear before the amplificant prefix.
    verified("P-26.4.2", "p26.4.2");
    let name = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "benzena".into(),
            superatoms: vec![2],
            attachments: vec![vec![1, 4]],
            seniority: 9,
        }],
        Vec::new(),
    );
    let name = PhaneParentName::render(&name).unwrap();
    assert!(name.starts_with("2(1,4)-benzena"));
    assert_eq!(
        PhaneParentName::parse(&name).unwrap().skeleton,
        SimplifiedPhaneSkeleton::Monocyclic(6)
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_4_3() {
    // P-26.4.3 preserves the numbered parent hydride through name->state->name round trips.
    verified("P-26.4.3", "p26.4.3");
    let name = "1(1),5(2)-dicyclopentanacyclooctaphane";
    let parsed = PhaneParentName::parse(name).unwrap();
    assert_eq!(PhaneParentName::render(&parsed).unwrap(), name);
    assert_eq!(
        SimplifiedPhaneSkeleton::name(parsed.skeleton).unwrap(),
        "cyclooctaphane"
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_5_1() {
    // P-26.5.1 applies skeletal replacement prefixes directly to the simplified phane skeleton.
    verified("P-26.5.1", "p26.5.1");
    let phane = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        Vec::new(),
        vec![ReplacementPrefix {
            locant: PrimeLocant::new(2, 0).unwrap(),
            prefix: "aza".into(),
        }],
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "2-aza-cyclohexaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_5_2() {
    // P-26.5.2 applies skeletal replacement only after a permitted cyclic
    // amplificant has been installed. It does not turn mononuclear azane
    // into an amplificant.
    verified("P-26.5.2", "p26.5.2");
    assert!(amplification_prefix("azane").is_err());
    let name = "3⁴,3⁷,3¹³,3¹⁶-tetraoxa-3¹,3¹⁰-diaza-3(1,10)-cyclooctadecana-1,5(1,3)-dibenzenacyclooctaphane";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_5_3() {
    // P-26.5.3 allows simultaneous replacement in the simplified skeleton
    // and in cyclic amplificants; the source composite locants survive the
    // public graph round trip.
    verified("P-26.5.3", "p26.5.3");
    let name = "1⁴,2,4,5¹⁴,6,12-hexaoxa-1¹⁴,5⁴-dithia-3(2,5)-furana-1,5(1,5)-dicyclotetradecanacyclododecaphane";
    let parsed = name_to_structure(&NameInput {
        name: name.into(),
        language: NamingLanguage::English,
        kind: Some(NameKind::Preferred),
    })
    .unwrap();
    assert_eq!(
        structure_to_name(
            &parsed.graph,
            &NamingOptions {
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
            },
        )
        .unwrap()
        .name,
        name
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_5_4() {
    // P-26.5.4 keeps heterophane replacement locants in the same ordered locant space used for
    // phane numbering, so low heteroatom locants remain auditable.
    verified("P-26.5.4", "p26.5.4");
    let name = "2-aza-4-oxa-cyclohexaphane";
    let parsed = PhaneParentName::parse(name).unwrap();
    let first_replacement: &ReplacementPrefix = &parsed.replacements[0];
    let first_locant: &PrimeLocant = &first_replacement.locant;
    assert_eq!(first_locant.number, 2);
    assert_eq!(
        parsed
            .replacements
            .iter()
            .map(|replacement| replacement.locant.number)
            .collect::<Vec<_>>(),
        vec![2, 4]
    );
    assert_eq!(PhaneParentName::render(&parsed).unwrap(), name);
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_6() {
    // P-26.6 collects other phane-name aspects at the parent-name boundary; this boundary test
    // ensures replacement, amplificant, and non-monocyclic skeleton forms compose deterministically.
    verified("P-26.6", "p26.6");
    let phane = parent(
        SimplifiedPhaneSkeleton::Spiro {
            nodes: 6,
            paths: [2, 3],
        },
        vec![Amplificant {
            prefix: "cyclopentana".into(),
            superatoms: vec![1],
            attachments: vec![vec![1, 2]],
            seniority: 2,
        }],
        vec![ReplacementPrefix {
            locant: locant(3),
            prefix: "aza".into(),
        }],
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "3-aza-1(1,2)-cyclopentanaspiro[2.3]hexaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    assert_public_graph_invariants();
}
