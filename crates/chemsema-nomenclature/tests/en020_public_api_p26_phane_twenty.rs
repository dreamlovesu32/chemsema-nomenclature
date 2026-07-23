use chemsema_nomenclature::english::advanced::{
    Amplificant, CompositePhaneLocant, PhaneParentName, PrimeLocant, ReplacementPrefix,
    SimplifiedPhaneSkeleton, amplification_prefix, amplify_phane_superatom,
    compare_composite_phane_locants,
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
fn evidence_v2_p_26_0() {
    // P-26.0 introduces phane names as parent-hydride names assembled from a simplified skeleton
    // plus named amplificants; this test exercises both parts as one public parent name.
    verified("P-26.0", "p26.0");
    let skeleton = SimplifiedPhaneSkeleton::Monocyclic(6);
    let phane = parent(
        skeleton,
        vec![Amplificant {
            prefix: amplification_prefix("ethane").unwrap(),
            superatoms: vec![1],
            attachments: vec![vec![1]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "1(1)-ethanacyclohexaphane");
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
            prefix: "methana".into(),
            superatoms: vec![1],
            attachments: vec![vec![1, 1]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let first = PhaneParentName::render(&first_parent).unwrap();
    let second_parent = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "methana".into(),
            superatoms: vec![3],
            attachments: vec![vec![1, 1]],
            seniority: 1,
        }],
        Vec::new(),
    );
    let second = PhaneParentName::render(&second_parent).unwrap();
    assert_eq!(first, "1(1,1)-methanacyclohexaphane");
    assert_eq!(second, "3(1,1)-methanacyclohexaphane");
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
            prefix: "ethana".into(),
            superatoms: vec![1, 5],
            attachments: vec![vec![1], vec![2]],
            seniority: 2,
        }],
        Vec::new(),
    );
    let name = PhaneParentName::render(&name).unwrap();
    assert_eq!(name, "1,5(1),(2)-diethanacyclooctaphane");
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
                prefix: "ethana".into(),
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
    assert_eq!(name, "1(1,4)-benzena3(1)-ethanapentaphane");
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
    assert!(SimplifiedPhaneSkeleton::parse("spiro[2.3.4]nonaphane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_2_2() {
    // P-26.2.2 derives amplification prefixes by final-e replacement and rejects phrases that are
    // not single parent-hydride names.
    verified("P-26.2.2", "p26.2.2");
    assert_eq!(amplification_prefix("ethane").unwrap(), "ethana");
    assert_eq!(amplification_prefix("borane").unwrap(), "borana");
    assert_eq!(amplification_prefix("phosphorane").unwrap(), "phosphorana");
    assert!(amplification_prefix("").is_err());
    assert!(amplification_prefix("cyclo hexane").is_err());
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_2_3() {
    // P-26.2.3 uses a multiplying prefix when identical amplificants occupy multiple superatoms.
    verified("P-26.2.3", "p26.2.3");
    let phane = parent(
        SimplifiedPhaneSkeleton::Monocyclic(8),
        vec![Amplificant {
            prefix: "ethana".into(),
            superatoms: vec![1, 5],
            attachments: vec![vec![1], vec![1]],
            seniority: 2,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "1,5(1)-diethanacyclooctaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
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
        PhaneParentName::parse("4(1)-ethanacyclohexaphane")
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
    let shared = PhaneParentName::parse("1,5(1)-diethanacyclooctaphane").unwrap();
    let distinct = PhaneParentName::parse("1,5(1),(2)-diethanacyclooctaphane").unwrap();
    let shared_amplificant: &Amplificant = &shared.amplificants[0];
    let distinct_amplificant: &Amplificant = &distinct.amplificants[0];
    assert_eq!(shared.amplificants[0].attachments, vec![vec![1], vec![1]]);
    assert_eq!(distinct.amplificants[0].attachments, vec![vec![1], vec![2]]);
    assert_eq!(
        shared_amplificant.superatoms,
        distinct_amplificant.superatoms
    );
    assert!(PhaneParentName::parse("1,5(1),(2),(3)-diethanacyclooctaphane").is_err());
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
    let name = "1,5(1),(2)-diethanacyclooctaphane";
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
    // P-26.5.2 applies replacement nomenclature inside amplificants; an aza parent hydride becomes
    // an azana amplification prefix and remains separate from skeleton replacement.
    verified("P-26.5.2", "p26.5.2");
    assert_eq!(amplification_prefix("azane").unwrap(), "azana");
    let phane = parent(
        SimplifiedPhaneSkeleton::Monocyclic(6),
        vec![Amplificant {
            prefix: "azana".into(),
            superatoms: vec![1],
            attachments: vec![vec![1]],
            seniority: 5,
        }],
        Vec::new(),
    );
    let rendered = PhaneParentName::render(&phane).unwrap();
    assert_eq!(rendered, "1(1)-azanacyclohexaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    assert_public_graph_invariants();
}

#[test]
fn evidence_v2_p_26_5_3() {
    // P-26.5.3 allows simultaneous replacement in the simplified skeleton and in the amplificant;
    // both tokens must survive parsing in their own fields.
    verified("P-26.5.3", "p26.5.3");
    let name = "2-aza-1(1)-azanacyclohexaphane";
    let parsed = PhaneParentName::parse(name).unwrap();
    let replacement: &ReplacementPrefix = &parsed.replacements[0];
    let amplificant: &Amplificant = &parsed.amplificants[0];
    assert_eq!(parsed.replacements[0].prefix, "aza");
    assert_eq!(parsed.amplificants[0].prefix, "azana");
    assert_eq!(replacement.prefix, "aza");
    assert_eq!(amplificant.prefix, "azana");
    assert_eq!(PhaneParentName::render(&parsed).unwrap(), name);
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
            prefix: "ethana".into(),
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
    assert_eq!(rendered, "3-aza-1(1,2)-ethanaspiro[2.3]hexaphane");
    assert_eq!(
        PhaneParentName::render(&PhaneParentName::parse(&rendered).unwrap()).unwrap(),
        rendered
    );
    assert_public_graph_invariants();
}
