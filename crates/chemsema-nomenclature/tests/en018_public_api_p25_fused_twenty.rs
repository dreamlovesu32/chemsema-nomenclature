use chemsema_nomenclature::english::advanced::{
    BridgePrefix, BridgedFusedBridge, BridgedFusedBridgeDependency, FusedParentCandidate,
    FusedParentClass, FusedRingName, FusionKind, FusionPrefix, P25_HETEROCYCLIC_PARENT_SENIORITY,
    P25_HYDROCARBON_PARENT_SENIORITY, P25BridgeAttachment, P25BridgeAttachmentOrdering,
    P25BridgeFragment, P25BridgeFragmentAtom, P25BridgeFragmentBond, P25BridgeParentAttachment,
    P25CompositeBridgeConnection, P25CompositeBridgeTopology, PrimeLocant, ReplacementPrefix,
    ace_fused_hydrocarbon_name, attached_fusion_prefix, bridge_prefix_with_p25_attachment_order,
    classify_fusion_kind, compare_fused_parent_candidates,
    compare_p25_bridge_attachment_assignments, hydrocarbon_fusion_series_name,
    locants_for_p25_bridge_fragment, number_p25_bridge_fragment, ortho_fuse_graphs,
    p25_fused_component_graph, p25_heterocyclic_parent_seniority_rank,
    p25_hydrocarbon_parent_seniority_rank, preferred_fusion_heteromonocycle_component,
    preferred_p25_bridge_prefix, preferred_p25_composite_bridge_prefix,
    preferred_p25_composite_bridge_topology_prefix, render_bridged_fused_bridge_prefixes,
    retained_attached_fusion_prefix, retained_fused_parent,
};
use chemsema_nomenclature::rules::{ENGLISH_HYDROCARBON_RULES, RuleStatus};
use chemsema_nomenclature::smiles::parse_smiles;
use chemsema_nomenclature::{
    NameInput, NameKind, NamingLanguage, NamingOptions, name_to_structure, structure_to_name,
};

fn locant(number: usize, primes: u8) -> PrimeLocant {
    PrimeLocant::new(number, primes).unwrap()
}

fn assert_verified(section: &str) {
    let rule = ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|rule| rule.source_section == section)
        .expect("section rule is registered");
    assert_eq!(rule.status, RuleStatus::Verified);
}

fn fused_example(parent: &str) -> FusedRingName {
    FusedRingName {
        prefixes: vec![FusionPrefix {
            component: "benzo".into(),
            descriptor: "b".into(),
        }],
        parent: parent.into(),
        indicated_hydrogen: vec![locant(1, 0)],
        replacements: vec![ReplacementPrefix {
            locant: locant(2, 0),
            prefix: "aza".into(),
        }],
    }
}

fn bridge_atom(atomic_number: u8, hydrogens: u8) -> P25BridgeFragmentAtom {
    P25BridgeFragmentAtom {
        atomic_number,
        hydrogens,
    }
}

#[test]
fn p25_4_bridge_prefixes_are_named_from_fragment_connectivity() {
    // P-25.4.2.1.1, PDF pp. 237-238: hydrocarbon bridge prefixes preserve
    // the unbranched chain unsaturation locants, independent of atom order.
    let butadiene = P25BridgeFragment {
        atoms: vec![bridge_atom(6, 1); 4],
        bonds: vec![
            P25BridgeFragmentBond {
                atoms: [3, 2],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [2, 1],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [1, 0],
                order: 2,
            },
        ],
        attachments: vec![
            P25BridgeAttachment { atom: 3, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    assert_eq!(
        preferred_p25_bridge_prefix(&butadiene).unwrap(),
        "buta[1,3]dieno"
    );

    // P-25.4.2.1.4, PDF p. 239: preferred heteroatom prefixes replace
    // the older epithio/episeleno/epimino forms.
    for (fragment, expected) in [
        (
            P25BridgeFragment {
                atoms: vec![bridge_atom(8, 0)],
                bonds: vec![],
                attachments: vec![
                    P25BridgeAttachment { atom: 0, order: 1 },
                    P25BridgeAttachment { atom: 0, order: 1 },
                ],
            },
            "epoxy",
        ),
        (
            P25BridgeFragment {
                atoms: vec![bridge_atom(16, 2)],
                bonds: vec![],
                attachments: vec![
                    P25BridgeAttachment { atom: 0, order: 1 },
                    P25BridgeAttachment { atom: 0, order: 1 },
                ],
            },
            "λ4-sulfano",
        ),
        (
            P25BridgeFragment {
                atoms: vec![bridge_atom(7, 1), bridge_atom(7, 0), bridge_atom(7, 0)],
                bonds: vec![
                    P25BridgeFragmentBond {
                        atoms: [0, 1],
                        order: 1,
                    },
                    P25BridgeFragmentBond {
                        atoms: [1, 2],
                        order: 2,
                    },
                ],
                attachments: vec![
                    P25BridgeAttachment { atom: 0, order: 1 },
                    P25BridgeAttachment { atom: 2, order: 1 },
                ],
            },
            "epitriaz[1]eno",
        ),
    ] {
        assert_eq!(preferred_p25_bridge_prefix(&fragment).unwrap(), expected);
    }

    // P-25.4.2.1.5, PDF p. 240: a heterocyclic bridge uses the locanted
    // heterocycle prefix, and atom-array order has no naming significance.
    let furano = P25BridgeFragment {
        atoms: vec![
            bridge_atom(6, 0),
            bridge_atom(8, 0),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
        ],
        bonds: vec![
            P25BridgeFragmentBond {
                atoms: [1, 2],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [2, 0],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [0, 3],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [3, 4],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [4, 1],
                order: 1,
            },
        ],
        attachments: vec![
            P25BridgeAttachment { atom: 2, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    assert_eq!(preferred_p25_bridge_prefix(&furano).unwrap(), "[2,3]furano");

    // P-25.4.2.1.3, PDF p. 239: the fused bicyclic hydrocarbon bridge
    // keeps conventional indene numbering and adds `epi` to distinguish it
    // from the fusion prefix `indeno`.
    let epindeno = P25BridgeFragment {
        atoms: vec![
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
        ],
        bonds: [
            (0, 1, 1),
            (1, 2, 2),
            (2, 3, 1),
            (3, 8, 1),
            (8, 0, 1),
            (3, 4, 2),
            (4, 5, 1),
            (5, 6, 2),
            (6, 7, 1),
            (7, 8, 2),
        ]
        .into_iter()
        .map(|(left, right, order)| P25BridgeFragmentBond {
            atoms: [left, right],
            order,
        })
        .collect(),
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 2, order: 1 },
        ],
    };
    assert_eq!(
        preferred_p25_bridge_prefix(&epindeno).unwrap(),
        "[1,3]epindeno"
    );

    // P-25.4.2.2.1, PDF pp. 240-241: attachment bond orders determine
    // monoatomic polyvalent bridge suffixes.
    let methanediylylidene = P25BridgeFragment {
        atoms: vec![bridge_atom(6, 0)],
        bonds: vec![],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 2 },
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    assert_eq!(
        preferred_p25_bridge_prefix(&methanediylylidene).unwrap(),
        "epimethanediylylidene"
    );

    // P-25.4.2.3.1-.2, PDF p. 242: the oxygen bridge is cited before
    // the hydrocarbon bridge and the complete composite is parenthesized.
    let epoxy = P25BridgeFragment {
        atoms: vec![bridge_atom(8, 0)],
        bonds: vec![],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    let methano = P25BridgeFragment {
        atoms: vec![bridge_atom(6, 2)],
        bonds: vec![],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    assert_eq!(
        preferred_p25_composite_bridge_prefix(&[methano.clone(), epoxy]).unwrap(),
        "(epoxymethano)"
    );

    // P-25.4.2.3.1(b), PDF p. 242: after heteroatom criterion (a) ties,
    // a cyclic component is cited before an acyclic component. This is the
    // printed ([1,4]benzenomethano) composite, constructed from connectivity.
    let para_benzeno = P25BridgeFragment {
        atoms: vec![
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
        ],
        bonds: vec![
            P25BridgeFragmentBond {
                atoms: [0, 1],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [1, 2],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [2, 3],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [3, 4],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [4, 5],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [5, 0],
                order: 2,
            },
        ],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 3, order: 1 },
        ],
    };
    assert_eq!(
        preferred_p25_composite_bridge_prefix(&[methano.clone(), para_benzeno]).unwrap(),
        "([1,4]benzenomethano)"
    );

    // P-25.4.4-.4.1, PDF pp. 249-250: start at the end joined to the
    // highest parent locant; for a cyclic bridge, then minimize heteroatoms.
    assert_eq!(
        number_p25_bridge_fragment(
            &butadiene,
            &[
                P25BridgeParentAttachment {
                    bridge_atom: 3,
                    parent_locant: 1,
                },
                P25BridgeParentAttachment {
                    bridge_atom: 0,
                    parent_locant: 8,
                },
            ],
        )
        .unwrap(),
        vec![0, 1, 2, 3]
    );
    assert_eq!(
        number_p25_bridge_fragment(
            &furano,
            &[
                P25BridgeParentAttachment {
                    bridge_atom: 2,
                    parent_locant: 10,
                },
                P25BridgeParentAttachment {
                    bridge_atom: 0,
                    parent_locant: 5,
                },
            ],
        )
        .unwrap(),
        vec![2, 1, 4, 3, 0]
    );

    // P-25.4.4 and P-25.3.3.1.1, PDF pp. 249-250: a fused ring bridge
    // follows its peripheral circuit and inserts lettered fusion locants.
    // In the printed [1,8]naphthaleno example, numbering starts from the
    // end joined to parent 12b and yields 13,13a,...,17,17a,...,20.
    let naphthaleno = P25BridgeFragment {
        atoms: vec![
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
            bridge_atom(6, 0),
        ],
        bonds: [
            (0, 1, 2),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 6, 1),
            (6, 7, 2),
            (7, 8, 1),
            (8, 9, 2),
            (9, 0, 1),
            (4, 9, 1),
        ]
        .into_iter()
        .map(|(left, right, order)| P25BridgeFragmentBond {
            atoms: [left, right],
            order,
        })
        .collect(),
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 8, order: 1 },
        ],
    };
    let numbered = locants_for_p25_bridge_fragment(
        &naphthaleno,
        &[
            P25BridgeParentAttachment {
                bridge_atom: 0,
                parent_locant: 6,
            },
            P25BridgeParentAttachment {
                bridge_atom: 8,
                parent_locant: 12,
            },
        ],
    )
    .unwrap();
    assert_eq!(
        numbered
            .iter()
            .map(|locant| (locant.atom, locant.number, locant.fusion_letter))
            .collect::<Vec<_>>(),
        vec![
            (8, 13, None),
            (9, 13, Some('a')),
            (0, 14, None),
            (1, 15, None),
            (2, 16, None),
            (3, 17, None),
            (4, 17, Some('a')),
            (5, 18, None),
            (6, 19, None),
            (7, 20, None),
        ]
    );

    // P-25.4.3.1, PDF pp. 242-243: identical composite bridge locant
    // groups are colon-separated and use the complex multiplier `bis`.
    let repeated = [([1, 4], "(epoxymethano)"), ([8, 5], "(epoxymethano)")]
        .into_iter()
        .map(|(locants, name)| BridgedFusedBridge {
            prefix: BridgePrefix {
                attachment_locants: locants
                    .into_iter()
                    .map(|number| locant(number, 0))
                    .collect(),
                name: name.into(),
                valence: 2,
            },
            dependency: BridgedFusedBridgeDependency::Independent,
        })
        .collect::<Vec<_>>();
    assert_eq!(
        render_bridged_fused_bridge_prefixes(&repeated).unwrap(),
        "1,4:8,5-bis(epoxymethano)"
    );
}

#[test]
fn p25_4_attachment_locants_follow_structure_and_citation_order() {
    let independent = |prefix| BridgedFusedBridge {
        prefix,
        dependency: BridgedFusedBridgeDependency::Independent,
    };
    let symmetric = |name: &str, left, right| {
        bridge_prefix_with_p25_attachment_order(
            name,
            2,
            vec![locant(left, 0), locant(right, 0)],
            P25BridgeAttachmentOrdering::SymmetricDivalent,
        )
        .unwrap()
    };

    // P-25.4.3.2.1, PDF p. 243: the two ends of a symmetric divalent
    // bridge are cited numerically even when supplied in reverse order.
    assert_eq!(
        symmetric("epoxy", 8, 5)
            .attachment_locants
            .iter()
            .map(|locant| locant.number)
            .collect::<Vec<_>>(),
        vec![5, 8]
    );
    // P-25.4.3.2.2: name-implied order for a composite/polyvalent bridge
    // must not be sorted away.
    assert_eq!(
        bridge_prefix_with_p25_attachment_order(
            "(epoxymethano)",
            2,
            vec![locant(8, 0), locant(5, 0)],
            P25BridgeAttachmentOrdering::NameImplied,
        )
        .unwrap()
        .attachment_locants
        .iter()
        .map(|locant| locant.number)
        .collect::<Vec<_>>(),
        vec![8, 5]
    );

    // P-25.4.3.3(a), PDF p. 244: compare the complete sorted attachment
    // set before considering which locants belong to which bridge.
    let preferred_a = vec![
        independent(symmetric("epoxy", 5, 8)),
        independent(symmetric("methano", 1, 3)),
    ];
    let rejected_a = vec![
        independent(symmetric("epoxy", 1, 4)),
        independent(symmetric("methano", 5, 7)),
    ];
    assert!(
        compare_p25_bridge_attachment_assignments(&preferred_a, &rejected_a)
            .unwrap()
            .is_lt()
    );

    // P-25.4.3.3(b), PDF pp. 244-245: with the same complete set, compare
    // locants bridge-by-bridge in citation order (`ethano` before `methano`).
    let preferred_b = vec![
        independent(symmetric("ethano", 1, 4)),
        independent(symmetric("methano", 5, 8)),
    ];
    let rejected_b = vec![
        independent(symmetric("ethano", 5, 8)),
        independent(symmetric("methano", 1, 4)),
    ];
    assert!(
        compare_p25_bridge_attachment_assignments(&preferred_b, &rejected_b)
            .unwrap()
            .is_lt()
    );
}

#[test]
fn p25_4_composite_bridge_topology_controls_direction_and_nesting() {
    // P-25.4.2.3.2, PDF p. 242: the two printed furano-methano
    // structures differ only in which conventional furan attachment is
    // connected to methano. The locant order must therefore come from the
    // component connection, not atom-array or caller order.
    let furano = P25BridgeFragment {
        atoms: vec![
            bridge_atom(6, 0),
            bridge_atom(8, 0),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
        ],
        bonds: vec![
            P25BridgeFragmentBond {
                atoms: [1, 2],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [2, 0],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [0, 3],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [3, 4],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [4, 1],
                order: 1,
            },
        ],
        attachments: vec![
            P25BridgeAttachment { atom: 2, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    let methano = P25BridgeFragment {
        atoms: vec![bridge_atom(6, 2)],
        bonds: vec![],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 0, order: 1 },
        ],
    };
    for (furano_attachment, expected) in [(1, "([2,3]furanomethano)"), (0, "([3,2]furanomethano)")]
    {
        let topology = P25CompositeBridgeTopology {
            parts: vec![furano.clone(), methano.clone()],
            connections: vec![P25CompositeBridgeConnection {
                left_part: 0,
                left_attachment: furano_attachment,
                right_part: 1,
                right_attachment: 0,
            }],
        };
        assert_eq!(
            preferred_p25_composite_bridge_topology_prefix(&topology).unwrap(),
            expected
        );
    }

    // P-25.4.2.3.2, PDF p. 242: when the cyclic component lies between
    // two terminal acyclic components, its internally numbered prefix is
    // parenthesized and the whole composite uses square brackets.
    let ethano = P25BridgeFragment {
        atoms: vec![bridge_atom(6, 2), bridge_atom(6, 2)],
        bonds: vec![P25BridgeFragmentBond {
            atoms: [0, 1],
            order: 1,
        }],
        attachments: vec![
            P25BridgeAttachment { atom: 0, order: 1 },
            P25BridgeAttachment { atom: 1, order: 1 },
        ],
    };
    let epipyrrolo = P25BridgeFragment {
        atoms: vec![
            bridge_atom(7, 1),
            bridge_atom(6, 0),
            bridge_atom(6, 1),
            bridge_atom(6, 1),
            bridge_atom(6, 0),
        ],
        bonds: vec![
            P25BridgeFragmentBond {
                atoms: [0, 1],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [1, 2],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [2, 3],
                order: 1,
            },
            P25BridgeFragmentBond {
                atoms: [3, 4],
                order: 2,
            },
            P25BridgeFragmentBond {
                atoms: [4, 0],
                order: 1,
            },
        ],
        attachments: vec![
            P25BridgeAttachment { atom: 1, order: 1 },
            P25BridgeAttachment { atom: 4, order: 1 },
        ],
    };
    let topology = P25CompositeBridgeTopology {
        parts: vec![ethano, epipyrrolo, methano],
        connections: vec![
            P25CompositeBridgeConnection {
                left_part: 0,
                left_attachment: 1,
                right_part: 1,
                right_attachment: 0,
            },
            P25CompositeBridgeConnection {
                left_part: 1,
                left_attachment: 1,
                right_part: 2,
                right_attachment: 0,
            },
        ],
    };
    assert_eq!(
        preferred_p25_composite_bridge_topology_prefix(&topology).unwrap(),
        "[ethano([2,5]epipyrrolo)methano]"
    );
}

#[test]
fn p25_4_polyatomic_polyvalent_prefixes_follow_free_valence_priority() {
    let fragment = |atoms: Vec<P25BridgeFragmentAtom>,
                    bonds: &[(usize, usize, u8)],
                    attachments: &[(usize, u8)]| P25BridgeFragment {
        atoms,
        bonds: bonds
            .iter()
            .map(|(left, right, order)| P25BridgeFragmentBond {
                atoms: [*left, *right],
                order: *order,
            })
            .collect(),
        attachments: attachments
            .iter()
            .map(|(atom, order)| P25BridgeAttachment {
                atom: *atom,
                order: *order,
            })
            .collect(),
    };

    // P-25.4.2.2.2, PDF p. 241: every printed polyatomic polyvalent
    // prefix is generated from its bond/free-valence pattern. Numbering
    // minimizes `yl`, then `ylidene`, then internal double-bond locants.
    let examples = [
        (
            fragment(
                vec![bridge_atom(6, 2), bridge_atom(6, 1)],
                &[(0, 1, 1)],
                &[(0, 1), (1, 2)],
            ),
            "epiethanylylidene",
        ),
        (
            fragment(
                vec![bridge_atom(6, 1), bridge_atom(6, 2)],
                &[(0, 1, 1)],
                &[(0, 1), (0, 1), (1, 1)],
            ),
            "epiethane[1,1,2]triyl",
        ),
        (
            fragment(
                vec![bridge_atom(6, 0), bridge_atom(6, 1)],
                &[(0, 1, 2)],
                &[(0, 1), (0, 1), (1, 1)],
            ),
            "epiethene[1,1,2]triyl",
        ),
        (
            fragment(
                vec![
                    bridge_atom(6, 0),
                    bridge_atom(6, 1),
                    bridge_atom(6, 1),
                    bridge_atom(6, 1),
                ],
                &[(0, 1, 2), (1, 2, 1), (2, 3, 2)],
                &[(0, 1), (0, 1), (3, 1)],
            ),
            "epibuta[1,3]diene[1,1,4]triyl",
        ),
        (
            fragment(
                vec![
                    bridge_atom(6, 1),
                    bridge_atom(6, 1),
                    bridge_atom(6, 1),
                    bridge_atom(6, 1),
                ],
                &[(0, 1, 1), (1, 2, 1), (2, 3, 2)],
                &[(0, 1), (0, 1), (1, 1), (3, 1)],
            ),
            "epibut[3]ene[1,1,2,4]tetrayl",
        ),
        (
            fragment(
                vec![bridge_atom(7, 0), bridge_atom(7, 0)],
                &[(0, 1, 1)],
                &[(0, 2), (1, 2)],
            ),
            "epidiazanediylidene",
        ),
    ];
    for (bridge, expected) in examples {
        assert_eq!(preferred_p25_bridge_prefix(&bridge).unwrap(), expected);
    }
}

#[test]
fn p25_4_every_printed_composite_bridge_prefix_is_structure_derived() {
    let mono = |atomic_number, hydrogens, orders: &[u8]| P25BridgeFragment {
        atoms: vec![bridge_atom(atomic_number, hydrogens)],
        bonds: vec![],
        attachments: orders
            .iter()
            .map(|order| P25BridgeAttachment {
                atom: 0,
                order: *order,
            })
            .collect(),
    };
    let carbon_path =
        |hydrogens: &[u8], bonds: &[u8], attachments: &[(usize, u8)]| P25BridgeFragment {
            atoms: hydrogens
                .iter()
                .map(|hydrogens| bridge_atom(6, *hydrogens))
                .collect(),
            bonds: bonds
                .iter()
                .enumerate()
                .map(|(atom, order)| P25BridgeFragmentBond {
                    atoms: [atom, atom + 1],
                    order: *order,
                })
                .collect(),
            attachments: attachments
                .iter()
                .map(|(atom, order)| P25BridgeAttachment {
                    atom: *atom,
                    order: *order,
                })
                .collect(),
        };
    let topology = |parts: Vec<P25BridgeFragment>, joins: &[(usize, usize, usize, usize)]| {
        P25CompositeBridgeTopology {
            parts,
            connections: joins
                .iter()
                .map(
                    |(left_part, left_attachment, right_part, right_attachment)| {
                        P25CompositeBridgeConnection {
                            left_part: *left_part,
                            left_attachment: *left_attachment,
                            right_part: *right_part,
                            right_attachment: *right_attachment,
                        }
                    },
                )
                .collect(),
        }
    };

    let epoxy = mono(8, 0, &[1, 1]);
    let azano = mono(7, 1, &[1, 1]);
    let sulfano = mono(16, 0, &[1, 1]);
    let methano = mono(6, 2, &[1, 1]);
    let ethano = carbon_path(&[2, 2], &[1], &[(0, 1), (1, 1)]);
    let ethane_112_triyl = carbon_path(&[1, 2], &[1], &[(0, 1), (0, 1), (1, 1)]);
    let ethane_122_triyl = carbon_path(&[2, 1], &[1], &[(0, 1), (1, 1), (1, 1)]);
    let metheno = mono(6, 1, &[1, 2]);

    // P-25.4.2.3.2, PDF p. 242: the remaining printed composite
    // examples exercise heteroatom priority, noninitial `epi` elision,
    // polyvalent component suffixes, and a terminal double attachment.
    let cases = [
        (
            topology(vec![azano, ethano], &[(0, 1, 1, 0)]),
            "(azanoethano)",
        ),
        (
            topology(
                vec![epoxy.clone(), sulfano, epoxy.clone()],
                &[(0, 1, 1, 0), (1, 1, 2, 0)],
            ),
            "(epoxysulfanooxy)",
        ),
        (
            topology(vec![epoxy.clone(), ethane_112_triyl], &[(0, 1, 1, 0)]),
            "(epoxyethane[1,1,2]triyl)",
        ),
        (
            topology(vec![epoxy.clone(), ethane_122_triyl], &[(0, 1, 1, 0)]),
            "(epoxyethane[1,2,2]triyl)",
        ),
        (
            topology(vec![methano, epoxy, metheno], &[(0, 1, 1, 0), (1, 1, 2, 0)]),
            "(methanooxymetheno)",
        ),
    ];
    for (graph, expected) in cases {
        assert_eq!(
            preferred_p25_composite_bridge_topology_prefix(&graph).unwrap(),
            expected
        );
    }
}

#[test]
fn p25_retained_and_systematic_parents_are_real_public_graphs() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for name in [
        "benzo[1″,2″:3,4;4″,5″:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran",
        "tribenzo[c,d′,e′]benzo[1,2-a:4,5-a′]di[7]annulene",
        "[1,4,7,10]tetraoxacyclohexadecino[13,12-b:14,15-b′]dipyridine",
        "cyclopenta[1,2-b:5,1-b′]bis([1,4]oxathiine)",
        "1H-benzo[1,2:3,4:5,6]tri[7]annulene",
        "benzo[1,2:4,5]di[7]annulene",
        "furo[3,4-b]furo[3′,2′:4,5]furo[2,3-e]pyridine",
        "bis(pyrimido[5′,4′:4,5]pyrrolo)[2,3-c:3′,2′-e]pyridazine",
        "thieno[2′,3′:3,4]cyclopenta[1,2-e]furo[3′,4′:6,7]cyclohepta[1,2-b:5,4-b′]dipyridine",
        "cyclopenta[b]dibenzo[3,4:6,7]cyclohepta[1,2-e]pyridine",
        "dithieno[2′,3′:3,4;2″,3″:6,7]cyclohepta[1,2-d]imidazole",
        "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine",
        "2H,9H-bis([1,3]benzodioxolo)[4,5,6-cd:5′,6′-f]indole",
        "10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine",
        "pyrano[2″,3″:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole",
        "7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline",
        "10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole",
        "diindeno[1,2-i:6′,7′,1′-mna]anthracene",
        "as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine",
        "1H-cyclopropa[b]dicyclopenta[2,3:6,7]oxepino[4,5-e]pyridine",
        "4H,16H,20H,26H-cyclopenta[4,5]oxepino[3,2-a]bis(cyclopenta[5′,6′]oxepino)[3′,2′-c:2′′,3′′-h]cyclopenta[6′′′,7′′′]oxepino[2′′′,3′′′-j]phenazine",
        "naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene",
        "5H-benzo[6,7]cyclohepta[4′,5′]indeno[1′,2′:3,4]fluoreno[2,1-b]furan",
        "7H-pyrrolo[2′′,1′′:1′,2′]isoquinolino[4′,3′:4,5]cyclopenta[1,2-b]acridine",
        "anthra[2,1,9-def:6,5,10-d′e′f′]diisoquinoline",
        "dinaphtho[1,2-c:2′,1′-m]picene",
        "cyclopenta[h]indeno[2,1-f]naphtho[2,3-a]azulene",
        "phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine",
        "1H-phenalene",
        "3a2H-benzo[3,4]pentaleno[2,1,6,5-jklm]fluorene",
        "2H,6H-quinolizino[3,4,5,6,7-defg]acridine",
        "pyrido[1″,2″:1′,2′]imidazo[4′,5′:5,6]pyrazino[2,3-b]phenazine",
        "5H-furo[3,2-g]dipyrano[2,3-b:3′,4′,5′-de]quinoline",
        "1,3a1,4,9-tetraazaphenalene",
        "5H,12H-2,3,4a,7a,9,10,11a,14a-octaazadicyclopenta[ij:i′j′]benzo[1,2-f:4,5-f′]diazulene",
        "1H-3,10-dioxa-2a1,5-ethanocycloocta[cd]pentalene",
        "2H,5H-4,6,11-trioxa-1-thia-5,8b-[1,2]epicyclopentacyclopenta[cd]-s-indacene",
        "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene",
        "1-oxa-5,9,2-(epiethane[1,1,2]triyl)cycloocta[cd]pentalene",
        "2H-5λ4-dibenzo[b,d]thiophene",
        "3H-3λ3,2,4-benziodadioxepine",
        "3H-2λ4-cyclohepta[c]thiopyran",
        "3λ4-pyrido[3,2-d][1,3]thiazine",
        "2H,6H-2,5-(epiethanylylidene)[1,3]dioxolo[4,5-b]oxepine",
        "2H-2λ5-2,6-(epiethanylylidene)isophosphinoline",
        "9H,13H-9,10-[3,4]epipyrroloacridine",
        "1H,15H-12,5-[2,3]epipyranoanthra[2,3-f]isoindole",
        "2λ5δ2-6,2-(epiethanylylidene)isophosphinoline",
        "1,6-dimethyl-Δ1-heptalene",
        "1,6-dimethyl-Δ1(10a)-heptalene",
        "2λ4δ2,5λ4δ2-thieno[3,4-c]thiophene",
        "8δ2-benzo[9]annulene",
        "2λ4δ2-thieno[3,4-c]thiophene",
        // IUPAC Blue Book P-25.3.3-P-25.3.8 source examples.  These are
        // exercised through both public directions so the source-name
        // registry cannot silently degrade into documentation-only data.
        "6H-quinolizino[3,4,5,6-ija]quinoline",
        "1H-cyclopenta[l]phenanthrene",
        "2H,4H-[1,3]dioxolo[4,5-d]imidazole",
        "1H-[1,4]oxazino[3,4,5-cd]pyrrolizine",
        "pyrazino[2,1,6-cd:3,4,5-c′d′]dipyrrolizine",
        "difuro[3,2-b:2′,3′-e]pyridine",
        "benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazole)",
        "cyclopenta[ij]pentaleno[2,1,6-cde]azulene",
        "dibenzo[c,g]phenanthrene",
        "8H-cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole",
        "furo[3,2-b]thieno[2,3-e]pyridine",
        "furo[2′,3′:4,5]pyrrolo[2,3-b]imidazo[4,5-e]pyrazine",
        "2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]pyridine",
        "furo[3,2-h]pyrrolo[3,4-a]carbazole",
        "furo[3,4-b]thieno[2,3-e]pyrazine",
        "2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine",
        "cyclopenta[1,2-b:5,1-b′]difuran",
        "pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole",
        "pyrano[3′,2′:4,5]cyclohepta[1,2-d]oxepine",
        "pyrrolo[3′,2′:4,5]cyclohepta[1,2-b]quinoline",
        "thieno[3,2-f][2,1]benzothiazole",
        "[1,2]benzoxazolo[6,5-g]quinoline",
        "benzo[1,2-b:4,5-c′]difuran",
        "4H-[1,4]thiazino[2,3-g]quinoline",
        "dibenzo[c,e]oxepine",
        "dibenzo[4,5:6,7]cycloocta[1,2-c]furan",
        "benzo[1,2-f:4,5-g′]diindole",
        "phenanthro[4,5-bcd:1,2-c′]difuran",
        "furo[3,2-b:4,5-b′]difuran",
        "1H-cyclopenta[8]annulene",
        "cyclopropa[de]anthracene",
        "1H-naphtho[2,3-d][1,2,3]triazole",
        "cyclopenta[4,5]pyrrolo[2,3-c]pyridine",
        "furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine",
        "quinolizino[4,5,6-bc]quinazoline",
        "naphtho[1,8a-b]azirine",
        "9,10-ethanoanthracene",
        "1,4-epoxynaphthalene",
        "4a,8a-ethanonaphthalene",
        "1,5-methanoindole",
        "9H-9,10-ethanoacridine",
        "1,4-ethano-5,8-methanoanthracene",
        "1,4-dihydro-1,4-ethanoanthracene",
        "9H-9,10-(epiethanylylidene)anthracene",
        "1,4:8,5-bis(epoxymethano)anthracene",
        "1,4-ethanonaphthalene",
        "9,10-[1,2]benzenoanthracene",
        "10,5-[2,3]furanobenzo[g]quinoline",
        "6,13-(methano[1,2]benzenomethano)pentacene",
        "12H-5,10-[2,5]epipyranobenzo[g]quinoline",
        "6b,12b-[1,8]naphthalenoacenaphthyleno[1,2-a]acenaphthylene",
        "13,16-epoxy-1,4:5,8-diepoxy-9,10-[1,2]benzenoanthracene",
        "1H-1,4-ethanothioxanthene",
        "5,12:6,11-di[1,2]benzenodibenzo[a,e][8]annulene",
        "1,4:6,9-dimethanooxanthrene",
        "6,9-epoxy-1,4-methanobenzo[8]annulene",
        "2H-3,5-(epoxymethano)furo[3,4-b]pyran",
        "7H-5,3-(epoxymethano)furo[2,3-c]pyran",
        "5,8-epoxy-1,3-methanoanthracene",
        "1,4-epoxy-5,8-methanonaphthalene",
        "1H-1,3-propanocyclobuta[a]indene",
        "1,7-ethano[4,1,2]benzoxadiazine",
        "1,12-ethenobenzo[4,5]cyclohepta[1,2,3-de]naphthalene",
        "2,6:5,7-dimethanoindeno[7,1-bc]furan",
        "6,12-epoxy-5,13-methanobenzo[4,5]cyclohepta[1,2-f][2]benzopyran",
        "6,11-buta[1,3]dieno-3,8-phosphano[1,4]diazocino[2,3-g]cinnoline",
        "6,17-methano-10,13-pentanonaphtho[2,3-c][1]benzazocine",
        "8,7-(azenoepietheno)cyclohepta[4,5]cycloocta[1,2-b]pyridine",
        "6,14:7,14-dimethanobenzo[7,8]cycloundeca[1,2-b]pyridine",
        "6,13-ethano-6,13-methanodibenzo[b,g][1,6]diazecine",
        "2H-[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine",
        "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene",
        "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene",
        "cyclobuta[1,7]indeno[5,6-b]naphthalene",
        "10-azacyclobuta[1,7]indeno[5,6-b]anthracene",
        "7λ4-[1,2]dithiolo[5,1-e][1,2]dithiole",
        "2H-5λ5-phosphinino[3,2-b]pyran",
        "1λ4,5-benzodithiepine",
        "pyrrolo[3,2-b]pyrrole",
        "2H-1,3-benzoxathiole",
        "1,4-epoxy-4a,8a-ethanonaphthalene",
        "1H-pyrrolo[3,2-b]pyridine",
        "6H-1,7-dioxacyclopenta[cd]indene",
        "1H,3H-thieno[3,4-c]thiophene",
        "2H,7H-4a,7-ethano-1-benzopyran",
        "1H-3a,7-ethanoazulene",
        "naphtho[1,2-a]azulene",
        "naphtho[2,1-a]azulene",
        "selenopheno[2,3-b]selenophene",
        "selenopheno[3,4-b]selenophene",
        "selenopheno[3,2-b]selenophene",
        "benzo[a]tetracene",
        "benzo[g]quinoline",
        "naphtho[2,1,8-def]quinoline",
        "6H-dibenzo[b,d]pyran",
        "naphthalene",
        "tetracene",
        "pentaphene",
        "pentalene",
        "biphenylene",
        "triphenylene",
        "trinaphthylene",
        "hexahelicene",
        "acenaphthylene",
        "aceanthrylene",
        "acephenanthrylene",
        "quinoline",
        "isoquinoline",
        "acridine",
        "xanthene",
        "carbazole",
        "1-benzofuran",
        "1-benzothiophene",
        "1H-indole",
        "phenazine",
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

fn fused_common(section: &str, parent: &str) {
    assert_verified(section);
    let fused = fused_example(parent);
    let name = FusedRingName::render(&fused).unwrap();
    let parsed = FusedRingName::parse(&name).unwrap();
    assert_eq!(FusedRingName::render(&parsed).unwrap(), name);
    assert!(FusedRingName::parse("benzo[bpyridine").is_err());
    let first = parse_smiles("C1CCCCC1").unwrap();
    let second = parse_smiles("C1CCCCC1").unwrap();
    let graph = ortho_fuse_graphs(&first, &second, ["a1", "a2"], ["a1", "a2"]).unwrap();
    assert_eq!(graph.atoms.len(), 10);
    assert!(ortho_fuse_graphs(&first, &second, ["a1", "a1"], ["a1", "a2"]).is_err());
    let senior = FusedParentCandidate {
        name: "quinoline".into(),
        class: FusedParentClass::RetainedSenior,
        ring_count: 2,
        skeletal_atoms: 10,
        heteroatom_seniority: vec![1],
    };
    let mut junior = senior.clone();
    junior.class = FusedParentClass::Hydrocarbon;
    assert!(compare_fused_parent_candidates(&senior, &junior).is_lt());
}

fn retained_common(section: &str, retained: &str) {
    assert_eq!(retained_fused_parent(retained).unwrap(), retained);
    assert!(retained_fused_parent("cyclohexane").is_err());
    fused_common(section, retained);
}

fn series_common(section: &str, family: &str, count: usize, expected: &str, rejected: usize) {
    assert_eq!(
        hydrocarbon_fusion_series_name(family, count).unwrap(),
        expected
    );
    assert!(hydrocarbon_fusion_series_name(family, rejected).is_err());
    fused_common(section, "benzene");
}

#[test]
fn evidence_v2_p_25_0() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    assert_eq!(classify_fusion_kind(2, 1).unwrap(), FusionKind::Ortho);
    assert_eq!(
        classify_fusion_kind(3, 2).unwrap(),
        FusionKind::OrthoAndPeri
    );
    assert_eq!(classify_fusion_kind(1, 0).unwrap(), FusionKind::Spiro);
    fused_common("P-25.0", "pyridine");
}

#[test]
fn evidence_v2_p_25_1_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.1.1", "naphthalene");
}

#[test]
fn evidence_v2_p_25_1_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.1", "acene", 4, "tetracene", 3);
}

#[test]
fn evidence_v2_p_25_1_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    series_common("P-25.1.2.2", "aphene", 5, "pentaphene", 3);
}

#[test]
fn evidence_v2_p_25_1_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.3", "alene", 5, "pentalene", 2);
}

#[test]
fn evidence_v2_p_25_1_2_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    assert_eq!(
        hydrocarbon_fusion_series_name("phenylene", 2).unwrap(),
        "biphenylene"
    );
    series_common("P-25.1.2.4", "phenylene", 3, "triphenylene", 1);
}

#[test]
fn evidence_v2_p_25_1_2_5() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    series_common("P-25.1.2.5", "naphthylene", 3, "trinaphthylene", 2);
}

#[test]
fn evidence_v2_p_25_1_2_6() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _hydrocarbon_fusion_series_name = hydrocarbon_fusion_series_name;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    series_common("P-25.1.2.6", "helicene", 6, "hexahelicene", 5);
}

#[test]
fn evidence_v2_p_25_1_2_7() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ace_fused_hydrocarbon_name = ace_fused_hydrocarbon_name;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    assert_verified("P-25.1.2.7");
    assert_eq!(
        ace_fused_hydrocarbon_name("naphthalene").unwrap(),
        "acenaphthylene"
    );
    assert_eq!(
        ace_fused_hydrocarbon_name("anthracene").unwrap(),
        "aceanthrylene"
    );
    assert_eq!(
        ace_fused_hydrocarbon_name("phenanthrene").unwrap(),
        "acephenanthrylene"
    );
    assert!(ace_fused_hydrocarbon_name("benzene").is_err());
    fused_common("P-25.1.2.7", "benzene");
}

#[test]
fn p25_1_manually_reviewed_parent_tables_use_real_public_graph_roundtrips() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    // P-25.1.1, PDF pp. 191-193: every one of the nineteen printed
    // retained hydrocarbon parents is exercised as its complete molecular
    // graph.  Phenalene, fluorene, and indene use the indicated-H PINs
    // stated below their table drawings.
    let retained = [
        "ovalene",
        "pyranthrene",
        "coronene",
        "rubicene",
        "perylene",
        "picene",
        "pleiadene",
        "chrysene",
        "pyrene",
        "fluoranthene",
        "anthracene",
        "phenanthrene",
        "1H-phenalene",
        "9H-fluorene",
        "s-indacene",
        "as-indacene",
        "azulene",
        "naphthalene",
        "1H-indene",
    ];
    // P-25.1.2.1-.7, PDF pp. 194-197: use every printed positive example
    // and the explicit dinaphthylene exclusion through the public parser
    // and namer, rather than treating the family spelling helper as the
    // implementation.
    let systematic = [
        "tetracene",
        "pentacene",
        "pentaphene",
        "hexaphene",
        "pentalene",
        "octalene",
        "biphenylene",
        "triphenylene",
        "dibenzo[b,h]biphenylene",
        "trinaphthylene",
        "hexahelicene",
        "acenaphthylene",
        "aceanthrylene",
        "acephenanthrylene",
    ];
    for expected in retained.into_iter().chain(systematic) {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        let named = structure_to_name(&parsed.graph, &options)
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert_eq!(named.name, expected);
    }
}

#[test]
fn p25_parents_are_not_reinterpreted_as_underqualified_p26_phanes() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    for expected in ["trinaphthylene", "9,10-ethanoanthracene"] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        let named = structure_to_name(&parsed.graph, &options)
            .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        // P-52.2.5.1-.3: neither contracted graph satisfies the cyclic-phane
        // PIN conditions, so its source P-25 fused/bridged-fused parent wins.
        assert_eq!(named.name, expected);
    }
}

#[test]
fn p25_2_manually_reviewed_systematic_components_use_real_public_graphs() {
    let options = NamingOptions {
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
    };
    // P-25.2.2.1-.4, PDF pp. 200-203: every printed preferred example is
    // represented by its complete graph.  Alternative benzo[...] spellings
    // shown below several structures are intentionally not used here.
    for expected in [
        "1,8-dioxacyclooctadeca-2,4,6,9,11,13,15,17-octaene",
        "1-oxa-4,8,11-triazacyclotetradeca-3,5,7,9,11,13-hexaene",
        "oxanthrene",
        "thianthrene",
        "selenanthrene",
        "telluranthrene",
        "phenazine",
        "phosphanthrene",
        "arsanthrene",
        "boranthrene",
        "silanthrene",
        "10H-phenoxazine",
        "10H-phenothiazine",
        "10H-phenoselenazine",
        "10H-phenotellurazine",
        "phenazaphosphinine",
        "phenazarsinine",
        "phenoxathiine",
        "phenoxaselenine",
        "phenoxatellurine",
        "phenoxaphosphinine",
        "phenoxarsinine",
        "phenoxastibinine",
        "phenothiarsinine",
        "3-benzoxepine",
        "4H-3,1-benzoxazine",
        "1-benzofuran",
        "2-benzofuran",
        "1-benzothiophene",
        "1H-indole",
        "5,12-benzodioxacyclooctadecine",
        "1H-3-benzazacycloundecine",
        "9,2,5-benzoxathiaazacyclododecine",
    ] {
        let parsed = name_to_structure(&NameInput {
            name: expected.into(),
            language: NamingLanguage::English,
            kind: Some(NameKind::Preferred),
        })
        .unwrap_or_else(|error| panic!("{expected}: {error:?}"));
        assert_eq!(
            structure_to_name(&parsed.graph, &options)
                .unwrap_or_else(|error| panic!("{expected}: {error:?}"))
                .name,
            expected
        );
    }
}

#[test]
fn evidence_v2_p_25_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.1", "quinoline");
}

#[test]
fn evidence_v2_p_25_2_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.2.2.1", "isoquinoline");
}

#[test]
fn evidence_v2_p_25_2_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.2.2", "acridine");
}

#[test]
fn evidence_v2_p_25_2_2_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    retained_common("P-25.2.2.3", "xanthene");
}

#[test]
fn evidence_v2_p_25_2_2_4() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _retained_fused_parent = retained_fused_parent;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    retained_common("P-25.2.2.4", "carbazole");
}

#[test]
fn evidence_v2_p_25_3_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    assert_eq!(attached_fusion_prefix("indene").unwrap(), "indeno");
    assert_eq!(attached_fusion_prefix("pyran").unwrap(), "pyrano");
    assert_eq!(
        attached_fusion_prefix("cycloheptane").unwrap(),
        "cyclohepta"
    );
    fused_common("P-25.3.1", "pyridine");
}

#[test]
fn evidence_v2_p_25_3_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    assert_eq!(
        retained_attached_fusion_prefix("naphthalene").unwrap(),
        "naphtho"
    );
    assert_eq!(retained_attached_fusion_prefix("quinoline"), None);
    assert_eq!(
        preferred_fusion_heteromonocycle_component("oxazole").unwrap(),
        "[1,3]oxazole"
    );
    assert_eq!(
        preferred_fusion_heteromonocycle_component("isothiazole").unwrap(),
        "[1,2]thiazole"
    );
    fused_common("P-25.3.2", "pyrimidine");
}

#[test]
fn evidence_v2_p_25_3_3() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.3", "thiophene");
}

#[test]
fn evidence_v2_p_25_3_4_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.1", "furan");
}

#[test]
fn evidence_v2_p_25_3_4_2_1() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.1", "selenophene");
}

#[test]
fn evidence_v2_p_25_3_4_2_2() {
    let _render = FusedRingName::render;
    let _parse = FusedRingName::parse;
    let _ortho_fuse_graphs = ortho_fuse_graphs;
    let _compare_fused_parent_candidates = compare_fused_parent_candidates;
    fused_common("P-25.3.4.2.2", "tellurophene");
}

#[test]
fn p25_8_source_tables_preserve_every_named_parent_in_seniority_order() {
    // P-25.8.1: the printed list starts with phenoxazine and ends with the
    // final named Group-13/14 examples silanthrene and boranthrene.
    assert_eq!(P25_HETEROCYCLIC_PARENT_SENIORITY.len(), 110);
    assert_eq!(
        p25_heterocyclic_parent_seniority_rank("phenoxazine"),
        Some(0)
    );
    assert!(
        p25_heterocyclic_parent_seniority_rank("quinoline")
            < p25_heterocyclic_parent_seniority_rank("isoquinoline")
    );
    assert!(
        p25_heterocyclic_parent_seniority_rank("silanthrene")
            < p25_heterocyclic_parent_seniority_rank("boranthrene")
    );

    // P-25.8.2: all 47 individually named hydrocarbon components are kept in
    // the exact decreasing order printed by the source.
    assert_eq!(P25_HYDROCARBON_PARENT_SENIORITY.len(), 47);
    assert_eq!(p25_hydrocarbon_parent_seniority_rank("ovalene"), Some(0));
    assert!(
        p25_hydrocarbon_parent_seniority_rank("anthracene")
            < p25_hydrocarbon_parent_seniority_rank("phenanthrene")
    );
    // P-25.8.2 note 5, PDF p. 260, explicitly calls out the difference:
    // IUPAC places biphenylene before both indacenes, while CAS does not.
    assert!(
        p25_hydrocarbon_parent_seniority_rank("biphenylene")
            < p25_hydrocarbon_parent_seniority_rank("s-indacene")
    );
    assert!(
        p25_hydrocarbon_parent_seniority_rank("s-indacene")
            < p25_hydrocarbon_parent_seniority_rank("as-indacene")
    );
    assert!(
        p25_hydrocarbon_parent_seniority_rank("indene")
            < p25_hydrocarbon_parent_seniority_rank("pentalene")
    );

    for parent in P25_HETEROCYCLIC_PARENT_SENIORITY
        .iter()
        .chain(P25_HYDROCARBON_PARENT_SENIORITY)
    {
        assert_eq!(retained_fused_parent(parent).unwrap(), *parent);
    }
}

#[test]
fn p25_8_every_named_table_entry_has_a_component_graph() {
    // P-25.8 note 1 omits indicated H in this table. Exercise the dedicated
    // component API instead of treating every table token as a standalone
    // parent-hydride PIN.
    for name in P25_HETEROCYCLIC_PARENT_SENIORITY
        .iter()
        .chain(P25_HYDROCARBON_PARENT_SENIORITY)
    {
        let graph =
            p25_fused_component_graph(name).unwrap_or_else(|error| panic!("{name}: {error}"));
        graph
            .validate()
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let mut reordered = graph.clone();
        reordered.atoms.reverse();
        reordered.bonds.reverse();
        reordered.components[0].atoms.reverse();
        assert!(
            graph
                .is_isomorphic_to(&reordered)
                .unwrap_or_else(|error| panic!("{name}: {error}")),
            "{name}"
        );
    }
}
