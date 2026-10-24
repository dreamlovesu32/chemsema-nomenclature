//! P-34 preferred/preselected functional-parent compounds joined to real molecular graphs.

use crate::english::preferred::{
    P34RetainedNameStatus, P341FunctionalParentNameBasis,
    P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES, P3424_PRESELECTED_SUBSTITUENT_PREFIXES,
    p34_1_retained_functional_parent,
};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P34FunctionalParentParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const P34_PREFERRED_FUNCTIONAL_PARENTS: &[&str] = &[
    "acetic acid",
    "aniline",
    "anisole",
    "benzoic acid",
    "carbamic acid",
    "carbamimidic acid",
    "carbonic acid",
    "cyanic acid",
    "ethanedial",
    "formazan",
    "formic acid",
    "guanidine",
    "hydroxylamine",
    "oxalic acid",
    "oxamide",
    "oxamic acid",
    "phenol",
    "urea",
];

pub(crate) fn name_p34_functional_parent_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-34.2.1-.2/.4, PDF pp. 347-350: these names denote actual
    // substituent-group graphs.  A source inventory is not sufficient: the
    // free valence is encoded on the atom from which H or OH was removed and
    // participates in attributed graph isomorphism.
    if graph
        .atoms
        .iter()
        .all(|atom| atom.radical == RadicalState::None)
    {
        return Err(NamingFailure::Unsupported {
            feature: "graph has no P-34.2 free-valence site".into(),
            rule_area: "P-34.2 functional-parent substituent groups".into(),
        });
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for name in P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
        .iter()
        .map(|entry| entry.preferred_prefix)
        .chain(
            P3424_PRESELECTED_SUBSTITUENT_PREFIXES
                .iter()
                .map(|entry| entry.preselected_prefix),
        )
        // P-55, PDF p. 460: tert-butoxy is the retained preferred
        // functional-parent-derived prefix for which further substitution
        // is prohibited. It is not a P-34.2 table row, so keep its authority
        // and registration explicit here.
        .chain(std::iter::once("tert-butoxy"))
    {
        let candidate = p34_functional_parent_prefix_graph(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if same_graph_inventory(graph, &candidate)
            && graph
                .is_isomorphic_to(&candidate)
                .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let section = if name == "tert-butoxy" {
                "P-55"
            } else if P3424_PRESELECTED_SUBSTITUENT_PREFIXES
                .iter()
                .any(|entry| entry.preselected_prefix == name)
            {
                "P-34.2.4"
            } else {
                "P-34.2.1/P-34.2.2"
            };
            return Ok(NamingResult {
                name: name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: {
                    let mut decisions = vec![RuleDecision {
                        rule_id: if name == "tert-butoxy" {
                            "en.iupac2013.p-55".into()
                        } else {
                            "en.iupac2013.p34.2".into()
                        },
                        source_section: section.into(),
                        summary: if name == "tert-butoxy" {
                            "selected retained unsubstituted tert-butoxy and prohibited further preferred-name substitution"
                                .into()
                        } else {
                            "selected the source-listed preferred/preselected functional-parent prefix from its free-valence graph"
                                .into()
                        },
                    }];
                    decisions.push(RuleDecision {
                        // P-57.3, PDF pp. 467-468: retained preferred
                        // prefixes derived from functional parent compounds
                        // are the P-34.2 forms; other such retained prefixes
                        // are general-nomenclature material.
                        rule_id: "en.iupac2013.p-57.3".into(),
                        source_section: "P-57.3".into(),
                        summary:
                            "selected a preferred prefix derived from an organic functional parent through the P-34.2 route"
                                .into(),
                    });
                    if name == "formyl" {
                        // P-55, PDF p. 460: the retained formyl group is
                        // admitted as a preferred prefix but its substitution
                        // is explicitly limited.
                        decisions.push(RuleDecision {
                            rule_id: "en.iupac2013.p-55".into(),
                            source_section: "P-55".into(),
                            summary:
                                "selected retained formyl with its explicitly limited preferred-name substitution policy"
                            .into(),
                        });
                    }
                    if name == "carbonylbis(azanediyl)" {
                        // P-56.4, PDF p. 462: this printed multiplicative
                        // prefix uses azanediyl for two separated valences,
                        // not the former diimino/ureylene forms.
                        decisions.push(RuleDecision {
                            rule_id: "en.iupac2013.p-56.4".into(),
                            source_section: "P-56.4".into(),
                            summary:
                                "selected carbonylbis(azanediyl) from separated divalent free valences instead of diimino or ureylene wording"
                                    .into(),
                        });
                    }
                    decisions
                },
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a P-34.2 preferred/preselected functional-parent prefix".into(),
        rule_area: "P-34.2 functional-parent substituent groups".into(),
    })
}

pub(crate) fn parse_p34_functional_parent_prefix(
    name: &str,
) -> Result<P34FunctionalParentParse, NamingFailure> {
    let registered = P342_PREFERRED_FUNCTIONAL_PARENT_SUBSTITUENT_PREFIXES
        .iter()
        .any(|entry| entry.preferred_prefix == name)
        || P3424_PRESELECTED_SUBSTITUENT_PREFIXES
            .iter()
            .any(|entry| entry.preselected_prefix == name)
        || name == "tert-butoxy";
    if !registered {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-34.2 functional-parent substituent groups".into(),
        });
    }
    let graph = p34_functional_parent_prefix_graph(name)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let named = name_p34_functional_parent_prefix(&graph)?;
    Ok(P34FunctionalParentParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn name_p34_retained_functional_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-34.0/P-34.1.1-.2: functional-parent recognition is graph based and
    // the status comes from the source record; merely finding text in either
    // presentation is not enough to select a preferred name.
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput {
            message: format!("P-34 retained functional-parent graph is invalid: {message}"),
        })?;
    for name in P34_PREFERRED_FUNCTIONAL_PARENTS {
        let record = p34_1_retained_functional_parent(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if !matches!(
            record.status,
            P34RetainedNameStatus::PreferredPin | P34RetainedNameStatus::Preselected
        ) {
            continue;
        }
        let candidate = p34_retained_functional_parent_graph(name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if same_graph_inventory(graph, &candidate)
            && graph
                .is_isomorphic_to(&candidate)
                .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            let selection = match record.name_basis {
                P341FunctionalParentNameBasis::RetainedOrPreselected => {
                    "selected the source-listed retained or preselected functional parent from its molecular graph"
                }
                P341FunctionalParentNameBasis::Systematic => {
                    "selected the systematic functional-parent PIN displayed in P-34.1.1 from its molecular graph"
                }
            };
            let mut decisions = vec![RuleDecision {
                rule_id: "en.iupac2013.p34.1".into(),
                source_section: record.source_section.into(),
                summary: selection.into(),
            }];
            if *name == "formazan" {
                // P-31.1.2.1 and P-34.1.1/.2 assign compatible roles to the
                // same HN=N-CH=N-NH2 structure. Preserve the parent-hydride
                // construction citation when the earlier P-34 exact route
                // selects the shared retained spelling.
                decisions.push(RuleDecision {
                    rule_id: "en.iupac2013.p31.1.2.1".into(),
                    source_section: "P-31.1.2.1".into(),
                    summary: "recognized formazan as the retained acyclic parent defined in P-31"
                        .into(),
                });
                // P-52.2.2.1, PDF p. 442: formazan is independently
                // retained as the preferred name for HN=N-CH=N-NH2.
                decisions.push(RuleDecision {
                    rule_id: "en.iupac2013.p-52.2.2".into(),
                    source_section: "P-52.2.2".into(),
                    summary: "selected formazan as the retained preferred heteroacyclic parent"
                        .into(),
                });
            }
            if record.name_basis == P341FunctionalParentNameBasis::RetainedOrPreselected {
                // P-55, PDF p. 460: only the P-34.1 retained/preselected
                // functional parents enter this preferred-retained-name
                // class. Anisole admits no substitution; formic acid has
                // limited substitution; the other listed structures are
                // substitutable subject to characteristic-group seniority.
                let summary = match *name {
                    "anisole" => {
                        "selected retained anisole as a PIN only for the unsubstituted structure"
                    }
                    "formic acid" => {
                        "selected retained formic acid with its explicitly limited substitution policy"
                    }
                    _ => {
                        "selected a P-34.1 retained or preselected functional parent whose substitution remains subject to characteristic-group seniority"
                    }
                };
                decisions.push(RuleDecision {
                    rule_id: "en.iupac2013.p-55".into(),
                    source_section: "P-55".into(),
                    summary: summary.into(),
                });
            }
            return Ok(NamingResult {
                name: (*name).into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a P-34.1 preferred retained functional parent".into(),
        rule_area: "P-34.1 retained functional-parent compounds".into(),
    })
}

fn same_graph_inventory(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> bool {
    // P-34.1 exact retained-parent recognition first rejects structures with
    // a different atom/bond inventory. This is only an isomorphism
    // prefilter; the attributed topology comparison remains authoritative.
    if left.atoms.len() != right.atoms.len() || left.bonds.len() != right.bonds.len() {
        return false;
    }
    let mut left_atoms = left
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.atomic_number,
                atom.isotope,
                atom.formal_charge,
                atom.radical.clone(),
                atom.implicit_hydrogens,
            )
        })
        .collect::<Vec<_>>();
    let mut right_atoms = right
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.atomic_number,
                atom.isotope,
                atom.formal_charge,
                atom.radical.clone(),
                atom.implicit_hydrogens,
            )
        })
        .collect::<Vec<_>>();
    left_atoms.sort_by_key(|entry| (entry.0, entry.1, entry.2, entry.4));
    right_atoms.sort_by_key(|entry| (entry.0, entry.1, entry.2, entry.4));
    if left_atoms != right_atoms {
        return false;
    }
    let mut left_bonds = left.bonds.iter().map(|bond| bond.kind).collect::<Vec<_>>();
    let mut right_bonds = right.bonds.iter().map(|bond| bond.kind).collect::<Vec<_>>();
    let rank = |kind| match kind {
        BondKind::Single => 1,
        BondKind::Double => 2,
        BondKind::Triple => 3,
        BondKind::Quadruple => 4,
        BondKind::Aromatic => 5,
        BondKind::Dative => 6,
    };
    left_bonds.sort_by_key(|kind| rank(*kind));
    right_bonds.sort_by_key(|kind| rank(*kind));
    left_bonds == right_bonds
}

pub(crate) fn parse_p34_retained_functional_parent(
    name: &str,
) -> Result<P34FunctionalParentParse, NamingFailure> {
    // P-34.0/P-34.1 inverse: accept only the preferred/preselected
    // functional-parent spelling in this path, rebuild the graph, and
    // canonicalize it through the same graph-to-name selection.
    if !P34_PREFERRED_FUNCTIONAL_PARENTS.contains(&name) {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-34.1 retained functional-parent compounds".into(),
        });
    }
    let graph = p34_retained_functional_parent_graph(name)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let named = name_p34_retained_functional_parent(&graph)?;
    Ok(P34FunctionalParentParse {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn p34_retained_functional_parent_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-34.1.1/P-34.1.2: each entry below is the actual neutral connectivity
    // of the preferred functional parent. Alternative names in the two
    // source presentations do not create duplicate graph fixtures.
    match name {
        "acetic acid" => graph(
            &[("c1", 6), ("c2", 6), ("o1", 8), ("o2", 8)],
            &[
                ("c1", "c2", BondKind::Single),
                ("c2", "o1", BondKind::Double),
                ("c2", "o2", BondKind::Single),
            ],
            name,
        ),
        "aniline" => substituted_benzene("n1", 7, None, name),
        "anisole" => {
            let mut value = substituted_benzene("o1", 8, None, name)?;
            append_atom(&mut value, "c7", 6, "o1", BondKind::Single)?;
            finish_graph(value)
        }
        "benzoic acid" => {
            let mut value = substituted_benzene("c7", 6, None, name)?;
            append_atom(&mut value, "o1", 8, "c7", BondKind::Double)?;
            append_atom(&mut value, "o2", 8, "c7", BondKind::Single)?;
            finish_graph(value)
        }
        "carbamic acid" => graph(
            &[("c1", 6), ("o1", 8), ("o2", 8), ("n1", 7)],
            &[
                ("c1", "o1", BondKind::Double),
                ("c1", "o2", BondKind::Single),
                ("c1", "n1", BondKind::Single),
            ],
            name,
        ),
        "carbamimidic acid" => graph(
            &[("c1", 6), ("o1", 8), ("n1", 7), ("n2", 7)],
            &[
                ("c1", "o1", BondKind::Single),
                ("c1", "n1", BondKind::Double),
                ("c1", "n2", BondKind::Single),
            ],
            name,
        ),
        "carbonic acid" => graph(
            &[("c1", 6), ("o1", 8), ("o2", 8), ("o3", 8)],
            &[
                ("c1", "o1", BondKind::Double),
                ("c1", "o2", BondKind::Single),
                ("c1", "o3", BondKind::Single),
            ],
            name,
        ),
        "cyanic acid" => graph(
            &[("o1", 8), ("c1", 6), ("n1", 7)],
            &[
                ("o1", "c1", BondKind::Single),
                ("c1", "n1", BondKind::Triple),
            ],
            name,
        ),
        "ethanedial" => graph(
            &[("o1", 8), ("c1", 6), ("c2", 6), ("o2", 8)],
            &[
                ("o1", "c1", BondKind::Double),
                ("c1", "c2", BondKind::Single),
                ("c2", "o2", BondKind::Double),
            ],
            name,
        ),
        "formazan" => graph(
            &[("n1", 7), ("n2", 7), ("c1", 6), ("n3", 7), ("n4", 7)],
            &[
                ("n1", "n2", BondKind::Double),
                ("n2", "c1", BondKind::Single),
                ("c1", "n3", BondKind::Double),
                ("n3", "n4", BondKind::Single),
            ],
            name,
        ),
        "formic acid" => graph(
            &[("c1", 6), ("o1", 8), ("o2", 8)],
            &[
                ("c1", "o1", BondKind::Double),
                ("c1", "o2", BondKind::Single),
            ],
            name,
        ),
        "guanidine" => graph(
            &[("c1", 6), ("n1", 7), ("n2", 7), ("n3", 7)],
            &[
                ("c1", "n1", BondKind::Double),
                ("c1", "n2", BondKind::Single),
                ("c1", "n3", BondKind::Single),
            ],
            name,
        ),
        "hydroxylamine" => graph(
            &[("n1", 7), ("o1", 8)],
            &[("n1", "o1", BondKind::Single)],
            name,
        ),
        "oxalic acid" => graph(
            &[
                ("c1", 6),
                ("c2", 6),
                ("o1", 8),
                ("o2", 8),
                ("o3", 8),
                ("o4", 8),
            ],
            &[
                ("c1", "c2", BondKind::Single),
                ("c1", "o1", BondKind::Double),
                ("c1", "o2", BondKind::Single),
                ("c2", "o3", BondKind::Double),
                ("c2", "o4", BondKind::Single),
            ],
            name,
        ),
        "oxamide" => graph(
            &[
                ("c1", 6),
                ("c2", 6),
                ("o1", 8),
                ("o2", 8),
                ("n1", 7),
                ("n2", 7),
            ],
            &[
                ("c1", "c2", BondKind::Single),
                ("c1", "o1", BondKind::Double),
                ("c1", "n1", BondKind::Single),
                ("c2", "o2", BondKind::Double),
                ("c2", "n2", BondKind::Single),
            ],
            name,
        ),
        "oxamic acid" => graph(
            &[
                ("c1", 6),
                ("c2", 6),
                ("o1", 8),
                ("o2", 8),
                ("o3", 8),
                ("n1", 7),
            ],
            &[
                ("c1", "c2", BondKind::Single),
                ("c1", "o1", BondKind::Double),
                ("c1", "n1", BondKind::Single),
                ("c2", "o2", BondKind::Double),
                ("c2", "o3", BondKind::Single),
            ],
            name,
        ),
        "phenol" => substituted_benzene("o1", 8, None, name),
        "urea" => graph(
            &[("c1", 6), ("o1", 8), ("n1", 7), ("n2", 7)],
            &[
                ("c1", "o1", BondKind::Double),
                ("c1", "n1", BondKind::Single),
                ("c1", "n2", BondKind::Single),
            ],
            name,
        ),
        _ => Err("unrecognized P-34 retained functional parent".into()),
    }
}

fn p34_functional_parent_prefix_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    // P-34.2.1-.2, PDF pp. 347-350.  The identifiers are source locants for
    // fixed formazan positions and descriptive local identifiers elsewhere.
    let (base, free_valences): (ChemicalGraphV1, &[(&str, u8)]) = match name {
        "acetyl" => (
            graph(
                &[("c1", 6), ("c2", 6), ("o1", 8)],
                &[
                    ("c1", "c2", BondKind::Single),
                    ("c2", "o1", BondKind::Double),
                ],
                name,
            )?,
            &[("c2", 1)],
        ),
        "anilino" => (substituted_benzene("n1", 7, None, name)?, &[("n1", 1)]),
        "benzoyl" => {
            let mut value = substituted_benzene("c7", 6, None, name)?;
            append_atom(&mut value, "o1", 8, "c7", BondKind::Double)?;
            (finish_graph(value)?, &[("c7", 1)])
        }
        "carbamimidoyl" => (
            graph(
                &[("c1", 6), ("n1", 7), ("n2", 7)],
                &[
                    ("c1", "n1", BondKind::Double),
                    ("c1", "n2", BondKind::Single),
                ],
                name,
            )?,
            &[("c1", 1)],
        ),
        "carbamoyl" => (
            graph(
                &[("c1", 6), ("o1", 8), ("n1", 7)],
                &[
                    ("c1", "o1", BondKind::Double),
                    ("c1", "n1", BondKind::Single),
                ],
                name,
            )?,
            &[("c1", 1)],
        ),
        "carbonyl" => (
            graph(
                &[("c1", 6), ("o1", 8)],
                &[("c1", "o1", BondKind::Double)],
                name,
            )?,
            &[("c1", 2)],
        ),
        "oxamoyl" => (
            graph(
                &[("n1", 7), ("c1", 6), ("o1", 8), ("c2", 6), ("o2", 8)],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "o1", BondKind::Double),
                    ("c1", "c2", BondKind::Single),
                    ("c2", "o2", BondKind::Double),
                ],
                name,
            )?,
            &[("c2", 1)],
        ),
        "formyl" => (
            graph(
                &[("c1", 6), ("o1", 8)],
                &[("c1", "o1", BondKind::Double)],
                name,
            )?,
            &[("c1", 1)],
        ),
        "oxalyl" => (
            graph(
                &[("c1", 6), ("o1", 8), ("c2", 6), ("o2", 8)],
                &[
                    ("c1", "o1", BondKind::Double),
                    ("c1", "c2", BondKind::Single),
                    ("c2", "o2", BondKind::Double),
                ],
                name,
            )?,
            &[("c1", 1), ("c2", 1)],
        ),
        "phenoxy" => (substituted_benzene("o1", 8, None, name)?, &[("o1", 1)]),
        "formazan-1-yl"
        | "formazan-3-yl"
        | "formazan-5-yl"
        | "formazan-1,5-diyl"
        | "formazan-3,5-diyl"
        | "formazan-1-yl-5-ylidene"
        | "formazan-3-yl-5-ylidene"
        | "formazan-1,3,5-triyl" => {
            let sites: &[(&str, u8)] = match name {
                "formazan-1-yl" => &[("n1", 1)],
                "formazan-3-yl" => &[("c3", 1)],
                "formazan-5-yl" => &[("n5", 1)],
                "formazan-1,5-diyl" => &[("n1", 1), ("n5", 1)],
                "formazan-3,5-diyl" => &[("c3", 1), ("n5", 1)],
                "formazan-1-yl-5-ylidene" => &[("n1", 1), ("n5", 2)],
                "formazan-3-yl-5-ylidene" => &[("c3", 1), ("n5", 2)],
                "formazan-1,3,5-triyl" => &[("n1", 1), ("c3", 1), ("n5", 1)],
                _ => unreachable!(),
            };
            (
                graph(
                    &[("n1", 7), ("n2", 7), ("c3", 6), ("n4", 7), ("n5", 7)],
                    &[
                        ("n1", "n2", BondKind::Double),
                        ("n2", "c3", BondKind::Single),
                        ("c3", "n4", BondKind::Double),
                        ("n4", "n5", BondKind::Single),
                    ],
                    name,
                )?,
                sites,
            )
        }
        "carbamimidoylamino" => (
            graph(
                &[("n1", 7), ("c1", 6), ("n2", 7), ("n3", 7)],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "n2", BondKind::Double),
                    ("c1", "n3", BondKind::Single),
                ],
                name,
            )?,
            &[("n3", 1)],
        ),
        "(diaminomethylidene)amino" => (
            graph(
                &[("n1", 7), ("c1", 6), ("n2", 7), ("n3", 7)],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("n2", "c1", BondKind::Single),
                    ("c1", "n3", BondKind::Double),
                ],
                name,
            )?,
            &[("n3", 1)],
        ),
        "oxamoylamino" => (
            graph(
                &[
                    ("n1", 7),
                    ("c1", 6),
                    ("o1", 8),
                    ("c2", 6),
                    ("o2", 8),
                    ("n2", 7),
                ],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "o1", BondKind::Double),
                    ("c1", "c2", BondKind::Single),
                    ("c2", "o2", BondKind::Double),
                    ("c2", "n2", BondKind::Single),
                ],
                name,
            )?,
            &[("n2", 1)],
        ),
        "oxalylbis(azanediyl)" => (
            graph(
                &[
                    ("n1", 7),
                    ("c1", 6),
                    ("o1", 8),
                    ("c2", 6),
                    ("o2", 8),
                    ("n2", 7),
                ],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "o1", BondKind::Double),
                    ("c1", "c2", BondKind::Single),
                    ("c2", "o2", BondKind::Double),
                    ("c2", "n2", BondKind::Single),
                ],
                name,
            )?,
            &[("n1", 1), ("n2", 1)],
        ),
        "carbamoylamino" => (
            graph(
                &[("n1", 7), ("c1", 6), ("o1", 8), ("n2", 7)],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "o1", BondKind::Double),
                    ("c1", "n2", BondKind::Single),
                ],
                name,
            )?,
            &[("n2", 1)],
        ),
        "carbonylbis(azanediyl)" => (
            graph(
                &[("n1", 7), ("c1", 6), ("o1", 8), ("n2", 7)],
                &[
                    ("n1", "c1", BondKind::Single),
                    ("c1", "o1", BondKind::Double),
                    ("c1", "n2", BondKind::Single),
                ],
                name,
            )?,
            &[("n1", 1), ("n2", 1)],
        ),
        "hydroxyamino" => (
            graph(
                &[("n1", 7), ("o1", 8)],
                &[("n1", "o1", BondKind::Single)],
                name,
            )?,
            &[("n1", 1)],
        ),
        "hydroxyazanediyl" => (
            graph(
                &[("n1", 7), ("o1", 8)],
                &[("n1", "o1", BondKind::Single)],
                name,
            )?,
            &[("n1", 2)],
        ),
        "aminooxy" => (
            graph(
                &[("o1", 8), ("n1", 7)],
                &[("o1", "n1", BondKind::Single)],
                name,
            )?,
            &[("o1", 1)],
        ),
        "tert-butoxy" => (
            graph(
                &[("c1", 6), ("c2", 6), ("c3", 6), ("c4", 6), ("o1", 8)],
                &[
                    ("c1", "c2", BondKind::Single),
                    ("c1", "c3", BondKind::Single),
                    ("c1", "c4", BondKind::Single),
                    ("c1", "o1", BondKind::Single),
                ],
                name,
            )?,
            &[("o1", 1)],
        ),
        _ => return Err("unrecognized P-34.2 functional-parent prefix".into()),
    };
    mark_free_valences(base, free_valences)
}

fn mark_free_valences(
    mut graph: ChemicalGraphV1,
    free_valences: &[(&str, u8)],
) -> Result<ChemicalGraphV1, String> {
    let mut sites = Vec::new();
    for (id, count) in free_valences {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == *id)
            .ok_or("P-34.2 free-valence atom is missing")?;
        atom.implicit_hydrogens = atom
            .implicit_hydrogens
            .checked_sub(*count)
            .ok_or("P-34.2 free valence exceeds the removable hydrogens")?;
        atom.radical = if *count == 1 {
            RadicalState::Doublet
        } else {
            RadicalState::Triplet
        };
        // P-29.2.2/P-56.4: the count used by the P-34 functional-parent
        // inventory denotes distinct single-bond free valences.  In
        // particular, -diyl has two single sites and must not collapse onto
        // an -ylidene double-bond site merely because both use the legacy
        // triplet radical carrier in GraphV1.
        sites.extend((0..*count).map(|_| FreeValenceSiteV1 {
            atom: (*id).into(),
            order: FreeValenceOrderV1::Single,
        }));
    }
    graph.set_free_valence_topology(FreeValenceTopologyV1 { sites })?;
    graph.validate()?;
    Ok(graph)
}

fn substituted_benzene(
    substituent: &str,
    atomic_number: u8,
    substituent_bond: Option<BondKind>,
    component: &str,
) -> Result<ChemicalGraphV1, String> {
    let mut value = graph(
        &[
            ("c1", 6),
            ("c2", 6),
            ("c3", 6),
            ("c4", 6),
            ("c5", 6),
            ("c6", 6),
            (substituent, atomic_number),
        ],
        &[
            ("c1", "c2", BondKind::Double),
            ("c2", "c3", BondKind::Single),
            ("c3", "c4", BondKind::Double),
            ("c4", "c5", BondKind::Single),
            ("c5", "c6", BondKind::Double),
            ("c6", "c1", BondKind::Single),
            (
                "c1",
                substituent,
                substituent_bond.unwrap_or(BondKind::Single),
            ),
        ],
        component,
    )?;
    value.components[0].id = component.into();
    Ok(value)
}

fn graph(
    atoms: &[(&str, u8)],
    bonds: &[(&str, &str, BondKind)],
    component: &str,
) -> Result<ChemicalGraphV1, String> {
    let value = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: atoms
            .iter()
            .map(|(id, atomic_number)| AtomV1 {
                id: (*id).into(),
                atomic_number: *atomic_number,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            })
            .collect(),
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [(*left).into(), (*right).into()],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: component.into(),
            atoms: atoms.iter().map(|(id, _)| (*id).into()).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    finish_graph(value)
}

fn append_atom(
    graph: &mut ChemicalGraphV1,
    id: &str,
    atomic_number: u8,
    attachment: &str,
    kind: BondKind,
) -> Result<(), String> {
    graph.atoms.push(AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [attachment.into(), id.into()],
        kind,
        dative_direction: None,
    });
    graph.components[0].atoms.push(id.into());
    Ok(())
}

fn finish_graph(mut graph: ChemicalGraphV1) -> Result<ChemicalGraphV1, String> {
    for atom in &mut graph.atoms {
        let mut valence = 0u8;
        for bond in graph
            .bonds
            .iter()
            .filter(|bond| bond.atoms.iter().any(|endpoint| endpoint == &atom.id))
        {
            valence += match bond.kind {
                BondKind::Single => 1,
                BondKind::Double => 2,
                BondKind::Triple => 3,
                _ => {
                    return Err("P-34 retained parents use ordinary covalent bonds".into());
                }
            };
        }
        let standard: u8 = match atom.atomic_number {
            6 => 4,
            7 => 3,
            8 => 2,
            _ => return Err("P-34 retained-parent graph has an unsupported element".into()),
        };
        atom.implicit_hydrogens = standard
            .checked_sub(valence)
            .ok_or("P-34 retained-parent atom exceeds standard valence")?;
    }
    graph.validate()?;
    Ok(graph)
}
