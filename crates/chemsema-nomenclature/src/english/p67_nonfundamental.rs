use super::alkane::{ALKANE_ROOTS, ALKANE_STEM_LIMIT, alkane_root};
use super::fundamentals::parse_basic_numerical_term;
use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6731NonfundamentalParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

pub fn name_p67_3_1_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p67_3_1(graph, NameKind::Preferred)
}

pub fn name_p67_3_1_general(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p67_3_1(graph, NameKind::Systematic)
}

fn name_p67_3_1(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    for candidate in p67_3_1_phosphorus_oxoanhydride_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "derived both phosphorus acid/amide profiles from the O-bridged graph and applied the P-67.3.1 class order acid > anhydride > amide",
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_3_1_arsonochalcogenyl_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "retained phosphonic acid as the senior parent and expressed the graph-derived S/Se/Te bridge either in the arsonochalcogenyl prefix or in the functional-class anhydride replacement infix",
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_3_1_mixed_chalcogen_oxoacid_anhydride_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "recognized the mixed S/Se/Te oxoacid O-bridge, alphabetized the complete acid names, and selected the P-42.4 senior central atom for the substitutive alternative",
            );
            named.kind = kind;
            return Ok(named);
        }
    }
    if kind == NameKind::Preferred {
        let candidate = p67_3_1_n_bridged_phosphoramidic_candidate();
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                &candidate.name,
                "recognized the P-NH-P graph for which P-67.3.1 permits only the substitutive phosphoramidic-acid construction",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
        for candidate in p67_3_1_diligand_phosphanyl_phosphinic_candidates() {
            if graph == &candidate.graph
                || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)?
            {
                let mut named = result(
                    &candidate.name,
                    "retained phosphinic acid as parent and derived the monovalent diligand phosphanyl prefix from the directly bonded subordinate phosphorus graph",
                );
                named.kind = NameKind::Preferred;
                return Ok(named);
            }
        }
        if let Some(candidate) = p67_3_1_higher_diligand_phosphanyl_from_graph(graph)? {
            let mut named = result(
                &candidate.name,
                "recovered the two typed ligands of the higher normal-chain subordinate phosphanyl group directly from the P-P graph and applied their canonical prefix order",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
    }
    for candidate in p67_3_1_organic_noncarbon_anhydride_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "recognized an acidic organic/noncarbon oxoacid anhydride from its O-acyl connectivity, used the remaining noncarbon acid as the preferred parent, and retained the alphabetized anhydride class name as the general alternative",
            );
            // P-67.1.3.3, PDF p. 704, sends acidic anhydrides here rather
            // than applying the neutral functional-class procedure.
            named.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-67.1.3.3".into(),
                source_section: "P-67.1.3.3".into(),
                summary: "delegated an acidic anhydride to the senior-acid or systematic P-67.3.1 construction".into(),
            });
            named.kind = kind;
            return Ok(named);
        }
    }
    for candidate in p67_3_1_organic_dicarbonic_anhydride_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "recognized the acidic organic/dicarbonic monoanhydride from its three-carbonyl O-linked graph, retained formic acid as the preferred parent, and alphabetized the complete acid names for the general construction",
            );
            named.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-67.1.3.3".into(),
                source_section: "P-67.1.3.3".into(),
                summary: "delegated an acidic anhydride to the senior-acid or systematic P-67.3.1 construction".into(),
            });
            named.kind = kind;
            return Ok(named);
        }
    }
    if let Some(candidate) = p67_3_1_higher_organic_anhydride_from_graph(graph)? {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        let mut named = result(
            candidate_name,
            "recovered the higher normal organic-acid chain directly from the graph, then applied the P-67.3.1 acidic-anhydride parent and class-name constructions",
        );
        named.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.3.3".into(),
            source_section: "P-67.1.3.3".into(),
            summary: "delegated an acidic anhydride to the senior-acid or systematic P-67.3.1 construction".into(),
        });
        named.kind = kind;
        return Ok(named);
    }
    for candidate in p67_3_1_borate_phosphate_anhydride_candidates() {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            let mut named = result(
                candidate_name,
                "selected the phosphonate end as the preferred parent for the O-bridged borate/phosphate acidic anhydride, while the general name alphabetized the two complete ester-acid components",
            );
            named.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-67.1.3.3".into(),
                source_section: "P-67.1.3.3".into(),
                summary: "delegated an acidic anhydride to the senior-acid or systematic P-67.3.1 construction".into(),
            });
            named.kind = kind;
            return Ok(named);
        }
    }
    if let Some(candidate) = p67_3_1_higher_borate_phosphate_from_graph(graph)? {
        let candidate_name = if kind == NameKind::Preferred {
            &candidate.preferred_name
        } else {
            &candidate.general_name
        };
        let mut named = result(
            candidate_name,
            "recovered the two higher normal ester groups independently from the O-bridged borate/phosphate graph and applied the P-67.3.1 acidic-anhydride constructions",
        );
        named.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.3.3".into(),
            source_section: "P-67.1.3.3".into(),
            summary: "delegated an acidic anhydride to the senior-acid or systematic P-67.3.1 construction".into(),
        });
        named.kind = kind;
        return Ok(named);
    }
    if kind == NameKind::Preferred {
        if let Some(candidate) = p67_3_1_dialkoxyphosphoryl_from_graph(graph)? {
            let mut named = result(
                &candidate.name,
                "selected the hydride-bearing phosphonate center as parent and constructed the O-bridged subordinate dialkoxyphosphoryl prefix from its alphabetized normal alkoxy ligands",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
        if let Some(candidate) = p67_3_1_terminal_phosphanyl_from_graph(graph)? {
            let mut named = result(
                &candidate.name,
                "recognized the phosphinous-acid-centered P-P-P graph, derived each terminal typed phosphanyl-ligand pair, ordered the two complete prefixes, and used bis only when those prefixes were identical",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
        if let Some(candidate) = p67_3_1_dihalodisulfane_from_graph(graph)? {
            let mut named = result(
                &candidate.name,
                "recognized the hydroxy(dihalo)disulfane carbonitrile connectivity and cited the two graph-derived halogen prefixes with hydroxy in simple-prefix alphabetical order",
            );
            named.kind = NameKind::Preferred;
            return Ok(named);
        }
    }
    Err(unsupported(
        "not one of the graph-backed P-67.3.1 nonfundamental polyacid structures",
    ))
}

pub fn parse_p67_3_1_nonfundamental(
    name: &str,
) -> Result<P6731NonfundamentalParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-67.3.1 name has surrounding whitespace or is empty",
        ));
    }
    if [
        "trimethyl isohypophosphate",
        "1,1,3,3-tetramethyltriphosphan-2-ol",
        "diiodo(thiocyanatido)orthosulfurous acid",
        "orthosulfurodiiodidothiocyanatidous acid",
    ]
    .contains(&name)
    {
        return Err(invalid(
            "P-67.3.1 marks this historical or heterol-based construction as nonpreferred or unacceptable",
        ));
    }
    let generated = p67_3_1_organic_noncarbon_anhydride_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_phosphorus_oxoanhydride = p67_3_1_phosphorus_oxoanhydride_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_dicarbonic = p67_3_1_organic_dicarbonic_anhydride_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_higher = p67_3_1_higher_organic_anhydride_from_name(name)?;
    let generated_borate_phosphate = p67_3_1_borate_phosphate_anhydride_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_higher_borate_phosphate = p67_3_1_higher_borate_phosphate_from_name(name)?;
    let generated_phosphoryl = p67_3_1_dialkoxyphosphoryl_from_name(name)?;
    let generated_bis_dialkylphosphanyl = p67_3_1_terminal_phosphanyl_from_name(name);
    let generated_dihalodisulfane = p67_3_1_dihalodisulfane_from_name(name);
    let generated_arsonochalcogenyl = p67_3_1_arsonochalcogenyl_candidates()
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_mixed_chalcogen_anhydride =
        p67_3_1_mixed_chalcogen_oxoacid_anhydride_candidates()
            .into_iter()
            .find(|candidate| candidate.preferred_name == name || candidate.general_name == name);
    let generated_diligand_phosphanyl = p67_3_1_diligand_phosphanyl_phosphinic_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name);
    let generated_higher_diligand_phosphanyl =
        p67_3_1_higher_diligand_phosphanyl_from_name(name)?;
    let generated_n_bridged = p67_3_1_n_bridged_phosphoramidic_candidate();
    let generated_n_bridged = (generated_n_bridged.name == name).then_some(generated_n_bridged);
    let normalized_historical_alias = (name == "monoacetyl phosphate").then(|| {
        p67_3_1_organic_noncarbon_anhydride_candidates()
            .into_iter()
            .find(|candidate| candidate.general_name == "acetic phosphoric monoanhydride")
            .expect("the generated acetic/phosphoric candidate must exist")
    });
    let graph = generated
        .as_ref()
        .map(|candidate| candidate.graph.clone())
        .or_else(|| {
            generated_phosphorus_oxoanhydride
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_dicarbonic
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_higher
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_borate_phosphate
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_higher_borate_phosphate
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_phosphoryl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_bis_dialkylphosphanyl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_dihalodisulfane
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_arsonochalcogenyl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_mixed_chalcogen_anhydride
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_diligand_phosphanyl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_higher_diligand_phosphanyl
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            generated_n_bridged
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| {
            normalized_historical_alias
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .ok_or_else(|| unsupported("not a P-67.3.1 source name"))?;
    let kind = if generated
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_phosphorus_oxoanhydride
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_dicarbonic
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_higher
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_borate_phosphate
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_higher_borate_phosphate
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_phosphoryl.is_some()
        || generated_bis_dialkylphosphanyl.is_some()
        || generated_dihalodisulfane.is_some()
        || generated_arsonochalcogenyl
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_mixed_chalcogen_anhydride
            .as_ref()
            .is_some_and(|candidate| candidate.preferred_name == name)
        || generated_diligand_phosphanyl.is_some()
        || generated_higher_diligand_phosphanyl.is_some()
        || generated_n_bridged.is_some()
    {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    let canonical_name = if kind == NameKind::Preferred {
        name.to_string()
    } else {
        general_canonical_for_graph(&graph)?
    };
    let named = name_p67_3_1(&graph, kind)?;
    debug_assert_eq!(named.name, canonical_name);
    Ok(P6731NonfundamentalParseResult {
        graph,
        canonical_name,
        decisions: named.decisions,
        kind,
    })
}

fn general_canonical_for_graph(graph: &ChemicalGraphV1) -> Result<String, NamingFailure> {
    for candidate in p67_3_1_organic_noncarbon_anhydride_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    for candidate in p67_3_1_phosphorus_oxoanhydride_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    for candidate in p67_3_1_organic_dicarbonic_anhydride_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    if let Some(candidate) = p67_3_1_higher_organic_anhydride_from_graph(graph)? {
        return Ok(candidate.general_name);
    }
    for candidate in p67_3_1_borate_phosphate_anhydride_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    if let Some(candidate) = p67_3_1_higher_borate_phosphate_from_graph(graph)? {
        return Ok(candidate.general_name);
    }
    for candidate in p67_3_1_arsonochalcogenyl_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    for candidate in p67_3_1_mixed_chalcogen_oxoacid_anhydride_candidates() {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(candidate.general_name);
        }
    }
    Err(unsupported(
        "this preferred-only P-67.3.1 graph has no printed general synonym",
    ))
}

struct P6731GeneratedAnhydride {
    preferred_name: String,
    general_name: String,
    graph: ChemicalGraphV1,
}

fn p67_3_1_phosphorus_oxoanhydride_candidates() -> Vec<P6731GeneratedAnhydride> {
    // P-67.3.1, PDF p. 722, prints exactly two nonfundamental P-O-P profiles.
    // Keep that bounded vocabulary, but derive each structure from the ligand
    // counts instead of dispatching a name to an opaque numbered example.
    [
        (
            1usize,
            1usize,
            1usize,
            1usize,
            "{[amino(hydroxy)phosphanyl]oxy}phosphonamidic acid",
            "phosphoramidic phosphoramidous monoanhydride",
        ),
        (
            2usize,
            0usize,
            2usize,
            0usize,
            "phosphorodiamidic phosphorodiamidous anhydride",
            "[(diaminophosphanyl)oxy]phosphonic diamide",
        ),
    ]
    .into_iter()
    .map(
        |(
            subordinate_amino,
            subordinate_hydroxy,
            principal_amino,
            principal_hydroxy,
            preferred_name,
            general_name,
        )| {
            let mut builder = GraphBuilder::default();
            let subordinate = builder.add_atom(15, 0, 0, "subordinate_p");
            let principal = builder.add_atom(15, 0, 0, "principal_p");
            bridge(&mut builder, &subordinate, &principal, 8, "anhydride_o");
            for index in 0..subordinate_amino {
                amino(
                    &mut builder,
                    &subordinate,
                    &format!("subordinate_nh{index}"),
                );
            }
            for index in 0..subordinate_hydroxy {
                hydroxy(
                    &mut builder,
                    &subordinate,
                    &format!("subordinate_oh{index}"),
                );
            }
            oxo(&mut builder, &principal, "principal_oxo");
            for index in 0..principal_amino {
                amino(&mut builder, &principal, &format!("principal_nh{index}"));
            }
            for index in 0..principal_hydroxy {
                hydroxy(&mut builder, &principal, &format!("principal_oh{index}"));
            }
            P6731GeneratedAnhydride {
                preferred_name: preferred_name.to_string(),
                general_name: general_name.to_string(),
                graph: builder.finish(),
            }
        },
    )
    .collect()
}

fn p67_3_1_organic_noncarbon_anhydride_candidates() -> Vec<P6731GeneratedAnhydride> {
    // P-67.3.1, PDF pp. 722-723: acidic anhydrides that cannot be named by
    // direct functional replacement use the remaining acid as the preferred
    // parent. The general class name instead cites both acid names in
    // alphabetical order before monoanhydride. Generalize the printed
    // acetic/phosphoric and propanoic/boric examples over every normal acid
    // supported by the shared P-14 alkane-root vocabulary.
    let mut candidates = Vec::new();
    for carbons in 2..ALKANE_ROOTS.len() {
        if let Ok(mut generated) = p67_3_1_organic_noncarbon_candidates_for_carbons(carbons) {
            candidates.append(&mut generated);
        }
    }
    candidates
}

fn p67_3_1_organic_dicarbonic_anhydride_candidates() -> Vec<P6731GeneratedAnhydride> {
    (2..ALKANE_ROOTS.len())
        .filter_map(|carbons| p67_3_1_organic_dicarbonic_candidate(carbons).ok())
        .collect()
}

fn p67_3_1_organic_acid_words(
    carbons: usize,
) -> Result<(String, String), NamingFailure> {
    if carbons == 2 {
        return Ok(("acetic".into(), "acetyloxy".into()));
    }
    let root = alkane_root(carbons)
        .ok_or_else(|| invalid(format!("unsupported normal acid carbon count: {carbons}")))?;
    Ok((format!("{root}anoic"), format!("{root}anoyloxy")))
}

fn p67_3_1_organic_noncarbon_candidates_for_carbons(
    carbons: usize,
) -> Result<Vec<P6731GeneratedAnhydride>, NamingFailure> {
    const PARENTS: &[(u8, &str, &str)] =
        &[(15, "phosphonic", "phosphoric"), (5, "boronic", "boric")];
    let (organic_acid, acyl_prefix) = p67_3_1_organic_acid_words(carbons)?;
    Ok(PARENTS
        .iter()
        .map(|&(atomic_number, preferred_parent, class_acid)| {
            let mut builder = GraphBuilder::default();
            let center = builder.add_atom(atomic_number, 0, 0, "center");
            if atomic_number == 15 {
                oxo(&mut builder, &center, "oxo");
            }
            hydroxy(&mut builder, &center, "oh1");
            hydroxy(&mut builder, &center, "oh2");
            acyloxy(&mut builder, &center, carbons - 1, "acyl");
            let mut acid_names = [organic_acid.as_str(), class_acid];
            acid_names.sort_unstable();
            P6731GeneratedAnhydride {
                preferred_name: format!("({acyl_prefix}){preferred_parent} acid"),
                general_name: format!("{} {} monoanhydride", acid_names[0], acid_names[1]),
                graph: builder.finish(),
            }
        })
        .collect())
}

fn p67_3_1_organic_dicarbonic_candidate(
    carbons: usize,
) -> Result<P6731GeneratedAnhydride, NamingFailure> {
    let (organic_acid, acyl_prefix) = p67_3_1_organic_acid_words(carbons)?;
    let mut builder = GraphBuilder::default();
    let organic_carbonyl = carbonyl(&mut builder, "organic_carbonyl");
    let mut previous = organic_carbonyl.clone();
    for index in 0..(carbons - 1) {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons - 1 { 3 } else { 2 },
            0,
            &format!("organic_chain{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
    let middle_carbonyl = carbonyl(&mut builder, "dicarbonic_middle");
    bridge(
        &mut builder,
        &organic_carbonyl,
        &middle_carbonyl,
        8,
        "organic_dicarbonic_bridge",
    );
    let formic_carbonyl = carbonyl(&mut builder, "dicarbonic_formic");
    bridge(
        &mut builder,
        &middle_carbonyl,
        &formic_carbonyl,
        8,
        "dicarbonic_formic_bridge",
    );
    hydroxy(&mut builder, &formic_carbonyl, "dicarbonic_oh");
    let mut acid_names = [organic_acid.as_str(), "dicarbonic"];
    acid_names.sort_unstable();
    Ok(P6731GeneratedAnhydride {
        preferred_name: format!("{{[({acyl_prefix})carbonyl]oxy}}formic acid"),
        general_name: format!("{} {} monoanhydride", acid_names[0], acid_names[1]),
        graph: builder.finish(),
    })
}

fn p67_3_1_higher_organic_carbons_from_name(name: &str) -> Option<usize> {
    let root = if let Some(prefix) = name.strip_prefix('(') {
        prefix.split_once("anoyloxy")?.0
    } else if let Some(prefix) = name.strip_prefix("{[(") {
        prefix.split_once("anoyloxy")?.0
    } else {
        name.split_whitespace()
            .find_map(|word| word.strip_suffix("anoic"))?
    };
    let carbons = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    ((21..=ALKANE_STEM_LIMIT).contains(&carbons)
        && alkane_root(carbons).as_deref() == Some(root))
    .then_some(carbons)
}

fn p67_3_1_higher_organic_anhydride_from_name(
    name: &str,
) -> Result<Option<P6731GeneratedAnhydride>, NamingFailure> {
    let Some(carbons) = p67_3_1_higher_organic_carbons_from_name(name) else {
        return Ok(None);
    };
    let mut candidates = p67_3_1_organic_noncarbon_candidates_for_carbons(carbons)?;
    candidates.push(p67_3_1_organic_dicarbonic_candidate(carbons)?);
    Ok(candidates
        .into_iter()
        .find(|candidate| candidate.preferred_name == name || candidate.general_name == name))
}

fn p67_3_1_higher_organic_anhydride_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedAnhydride>, NamingFailure> {
    let carbon_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    let mut candidates = Vec::new();
    if (21..=ALKANE_STEM_LIMIT).contains(&carbon_count) {
        candidates.extend(p67_3_1_organic_noncarbon_candidates_for_carbons(
            carbon_count,
        )?);
    }
    if let Some(organic_carbons) = carbon_count.checked_sub(2)
        && (21..=ALKANE_STEM_LIMIT).contains(&organic_carbons)
    {
        candidates.push(p67_3_1_organic_dicarbonic_candidate(organic_carbons)?);
    }
    for candidate in candidates {
        if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
            return Ok(Some(candidate));
        }
    }
    Ok(None)
}

struct P6731GeneratedPreferred {
    name: String,
    graph: ChemicalGraphV1,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum P6731PhosphanylLigand {
    Hydroxy,
    Amino,
    Halogen(u8),
    Alkoxy(usize),
    Alkyl(usize),
}

impl P6731PhosphanylLigand {
    fn name(self) -> String {
        match self {
            Self::Hydroxy => "hydroxy".into(),
            Self::Amino => "amino".into(),
            Self::Halogen(9) => "fluoro".into(),
            Self::Halogen(17) => "chloro".into(),
            Self::Halogen(35) => "bromo".into(),
            Self::Halogen(53) => "iodo".into(),
            Self::Halogen(_) => unreachable!("bounded P-67.3.1 halogen vocabulary"),
            Self::Alkoxy(carbons) => p67_3_1_normal_alkoxy_name(carbons),
            Self::Alkyl(carbons) => p67_3_1_normal_alkyl_name(carbons),
        }
    }

    fn add(self, builder: &mut GraphBuilder, phosphorus: &str, stem: &str) {
        match self {
            Self::Hydroxy => hydroxy(builder, phosphorus, stem),
            Self::Amino => amino(builder, phosphorus, stem),
            Self::Halogen(atomic_number) => {
                let atom = builder.add_atom(atomic_number, 0, 0, stem);
                builder.connect(phosphorus, &atom, BondKind::Single);
            }
            Self::Alkoxy(carbons) => {
                p67_3_1_normal_alkoxy(builder, phosphorus, carbons, stem)
            }
            Self::Alkyl(carbons) => p67_3_1_normal_alkyl(builder, phosphorus, carbons, stem),
        }
    }
}

fn p67_3_1_phosphanyl_ligands() -> Vec<P6731PhosphanylLigand> {
    let mut profiles = vec![
        P6731PhosphanylLigand::Hydroxy,
        P6731PhosphanylLigand::Amino,
    ];
    profiles.extend(
        [9, 17, 35, 53]
            .into_iter()
            .map(P6731PhosphanylLigand::Halogen),
    );
    profiles.extend((1..ALKANE_ROOTS.len()).map(P6731PhosphanylLigand::Alkoxy));
    profiles.extend((1..ALKANE_ROOTS.len()).map(P6731PhosphanylLigand::Alkyl));
    profiles
}

fn p67_3_1_phosphanyl_prefix(ligands: [P6731PhosphanylLigand; 2]) -> String {
    let mut names = ligands.map(P6731PhosphanylLigand::name);
    names.sort();
    if names[0] == names[1] {
        format!("di{}phosphanyl", names[0])
    } else {
        format!("{}({})phosphanyl", names[0], names[1])
    }
}

fn p67_3_1_phosphanyl_profiles() -> Vec<([P6731PhosphanylLigand; 2], String)> {
    let ligands = p67_3_1_phosphanyl_ligands();
    let mut profiles = Vec::new();
    for left_index in 0..ligands.len() {
        for right_index in left_index..ligands.len() {
            let pair = [ligands[left_index], ligands[right_index]];
            profiles.push((pair, p67_3_1_phosphanyl_prefix(pair)));
        }
    }
    profiles
}

fn p67_3_1_n_bridged_phosphoramidic_candidate() -> P6731GeneratedPreferred {
    let mut builder = GraphBuilder::default();
    let phosphonoyl = builder.add_atom(15, 1, 0, "phosphonoyl_p");
    let phosphoramidic = builder.add_atom(15, 0, 0, "phosphoramidic_p");
    bridge(
        &mut builder,
        &phosphonoyl,
        &phosphoramidic,
        7,
        "bridging_nh",
    );
    oxo(&mut builder, &phosphonoyl, "phosphonoyl_oxo");
    hydroxy(&mut builder, &phosphonoyl, "phosphonoyl_oh");
    oxo(&mut builder, &phosphoramidic, "phosphoramidic_oxo");
    hydroxy(&mut builder, &phosphoramidic, "phosphoramidic_oh1");
    hydroxy(&mut builder, &phosphoramidic, "phosphoramidic_oh2");
    P6731GeneratedPreferred {
        name: "N-(hydroxyphosphonoyl)phosphoramidic acid".to_string(),
        graph: builder.finish(),
    }
}

fn p67_3_1_diligand_phosphanyl_phosphinic_candidates() -> Vec<P6731GeneratedPreferred> {
    let mut candidates = Vec::new();
    for (ligands, prefix) in p67_3_1_phosphanyl_profiles() {
        candidates.push(p67_3_1_diligand_phosphanyl_candidate(ligands, prefix));
    }
    candidates
}

fn p67_3_1_diligand_phosphanyl_candidate(
    ligands: [P6731PhosphanylLigand; 2],
    prefix: String,
) -> P6731GeneratedPreferred {
    let mut builder = GraphBuilder::default();
    let subordinate = builder.add_atom(15, 0, 0, "subordinate_p");
    let principal = builder.add_atom(15, 1, 0, "principal_p");
    builder.connect(&subordinate, &principal, BondKind::Single);
    oxo(&mut builder, &principal, "principal_oxo");
    hydroxy(&mut builder, &principal, "principal_oh");
    ligands[0].add(&mut builder, &subordinate, "subordinate_ligand1");
    ligands[1].add(&mut builder, &subordinate, "subordinate_ligand2");
    P6731GeneratedPreferred {
        name: format!("({prefix})phosphinic acid"),
        graph: builder.finish(),
    }
}

fn p67_3_1_parse_phosphanyl_ligand(name: &str) -> Option<P6731PhosphanylLigand> {
    match name {
        "hydroxy" => Some(P6731PhosphanylLigand::Hydroxy),
        "amino" => Some(P6731PhosphanylLigand::Amino),
        "fluoro" => Some(P6731PhosphanylLigand::Halogen(9)),
        "chloro" => Some(P6731PhosphanylLigand::Halogen(17)),
        "bromo" => Some(P6731PhosphanylLigand::Halogen(35)),
        "iodo" => Some(P6731PhosphanylLigand::Halogen(53)),
        _ => p67_3_1_parse_normal_alkoxy_name(name)
            .map(P6731PhosphanylLigand::Alkoxy)
            .or_else(|| {
                p67_3_1_parse_normal_alkyl_name(name).map(P6731PhosphanylLigand::Alkyl)
            }),
    }
}

fn p67_3_1_parse_phosphanyl_prefix(name: &str) -> Option<[P6731PhosphanylLigand; 2]> {
    let stem = name.strip_suffix("phosphanyl")?;
    let mut ligands = if let Some(ligand) = stem.strip_prefix("di") {
        let ligand = p67_3_1_parse_phosphanyl_ligand(ligand)?;
        [ligand, ligand]
    } else {
        let (first, second) = stem.split_once('(')?;
        let second = second.strip_suffix(')')?;
        [
            p67_3_1_parse_phosphanyl_ligand(first)?,
            p67_3_1_parse_phosphanyl_ligand(second)?,
        ]
    };
    ligands.sort_by_key(|ligand| ligand.name());
    (p67_3_1_phosphanyl_prefix(ligands) == name).then_some(ligands)
}

fn p67_3_1_higher_diligand_phosphanyl_from_name(
    name: &str,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let Some(prefix) = name
        .strip_prefix('(')
        .and_then(|value| value.strip_suffix(")phosphinic acid"))
    else {
        return Ok(None);
    };
    let Some(ligands) = p67_3_1_parse_phosphanyl_prefix(prefix) else {
        return Ok(None);
    };
    if !ligands.iter().any(|ligand| {
        matches!(ligand, P6731PhosphanylLigand::Alkoxy(carbons) | P6731PhosphanylLigand::Alkyl(carbons) if *carbons >= 21)
    }) {
        return Ok(None);
    }
    let candidate = p67_3_1_diligand_phosphanyl_candidate(ligands, prefix.to_string());
    Ok((candidate.name == name).then_some(candidate))
}

fn p67_3_1_arsonochalcogenyl_candidates() -> Vec<P6731GeneratedAnhydride> {
    [
        (16, "sulfanyl", "thio"),
        (34, "selanyl", "seleno"),
        (52, "tellanyl", "telluro"),
    ]
    .into_iter()
    .map(|(atomic_number, substituent_ending, replacement_infix)| {
        let mut builder = GraphBuilder::default();
        let phosphorus = builder.add_atom(15, 0, 0, "p");
        let arsenic = builder.add_atom(33, 0, 0, "as");
        bridge(&mut builder, &phosphorus, &arsenic, atomic_number, "bridge");
        for (center, stem) in [(&phosphorus, "p"), (&arsenic, "as")] {
            oxo(&mut builder, center, &format!("{stem}_oxo"));
            hydroxy(&mut builder, center, &format!("{stem}_oh1"));
            hydroxy(&mut builder, center, &format!("{stem}_oh2"));
        }
        P6731GeneratedAnhydride {
            preferred_name: format!("(arsono{substituent_ending})phosphonic acid"),
            general_name: format!("arsoric phosphoric {replacement_infix}monoanhydride"),
            graph: builder.finish(),
        }
    })
    .collect()
}

fn p67_3_1_mixed_chalcogen_oxoacid_anhydride_candidates() -> Vec<P6731GeneratedAnhydride> {
    struct Acid {
        atomic_number: u8,
        acid_name: &'static str,
        parent_hydride: &'static str,
        acid_prefix: &'static str,
    }
    const ACIDS: [Acid; 3] = [
        Acid {
            atomic_number: 16,
            acid_name: "sulfuric",
            parent_hydride: "sulfane",
            acid_prefix: "sulfono",
        },
        Acid {
            atomic_number: 34,
            acid_name: "selenic",
            parent_hydride: "selane",
            acid_prefix: "selenono",
        },
        Acid {
            atomic_number: 52,
            acid_name: "telluric",
            parent_hydride: "tellane",
            acid_prefix: "tellurono",
        },
    ];
    let mut candidates = Vec::new();
    for senior_index in 0..ACIDS.len() {
        for junior_index in senior_index + 1..ACIDS.len() {
            let senior = &ACIDS[senior_index];
            let junior = &ACIDS[junior_index];
            let mut acid_names = [senior.acid_name, junior.acid_name];
            acid_names.sort_unstable();
            let mut builder = GraphBuilder::default();
            let senior_center = builder.add_atom(senior.atomic_number, 0, 0, "senior_center");
            let junior_center = builder.add_atom(junior.atomic_number, 0, 0, "junior_center");
            bridge(&mut builder, &senior_center, &junior_center, 8, "bridge");
            for (center, stem) in [(&senior_center, "senior"), (&junior_center, "junior")] {
                oxo(&mut builder, center, &format!("{stem}_oxo1"));
                oxo(&mut builder, center, &format!("{stem}_oxo2"));
                hydroxy(&mut builder, center, &format!("{stem}_oh"));
            }
            candidates.push(P6731GeneratedAnhydride {
                preferred_name: format!("{} {} anhydride", acid_names[0], acid_names[1]),
                general_name: format!(
                    "({}oxy)hydroxy-λ6-{}dione",
                    junior.acid_prefix, senior.parent_hydride
                ),
                graph: builder.finish(),
            });
        }
    }
    candidates
}

fn p67_3_1_borate_phosphate_anhydride_candidates() -> Vec<P6731GeneratedAnhydride> {
    let mut candidates = Vec::new();
    for phosphate_carbons in 1..ALKANE_ROOTS.len() {
        for borate_carbons in 1..ALKANE_ROOTS.len() {
            candidates.push(p67_3_1_borate_phosphate_candidate(
                phosphate_carbons,
                borate_carbons,
            ));
        }
    }
    candidates
}

fn p67_3_1_borate_phosphate_candidate(
    phosphate_carbons: usize,
    borate_carbons: usize,
) -> P6731GeneratedAnhydride {
    let phosphate_alkyl = p67_3_1_normal_alkyl_name(phosphate_carbons);
    let borate_alkyl = p67_3_1_normal_alkyl_name(borate_carbons);
    let borate_alkoxy = p67_3_1_normal_alkoxy_name(borate_carbons);
    let mut components = [
        format!("({borate_alkyl} dihydrogen borate)"),
        format!("({phosphate_alkyl} dihydrogen phosphate)"),
    ];
    components.sort_unstable();

    let mut builder = GraphBuilder::default();
    let phosphorus = builder.add_atom(15, 0, 0, "p");
    let boron = builder.add_atom(5, 0, 0, "b");
    bridge(&mut builder, &phosphorus, &boron, 8, "bridge");
    oxo(&mut builder, &phosphorus, "po");
    hydroxy(&mut builder, &phosphorus, "poh");
    p67_3_1_normal_alkoxy(
        &mut builder,
        &phosphorus,
        phosphate_carbons,
        "phosphate_alkoxy",
    );
    hydroxy(&mut builder, &boron, "boh");
    p67_3_1_normal_alkoxy(&mut builder, &boron, borate_carbons, "borate_alkoxy");
    P6731GeneratedAnhydride {
        preferred_name: format!(
            "{phosphate_alkyl} hydrogen {{[{borate_alkoxy}(hydroxy)boranyl]oxy}}phosphonate"
        ),
        general_name: format!("{} {} anhydride", components[0], components[1]),
        graph: builder.finish(),
    }
}

fn p67_3_1_borate_phosphate_counts_from_name(name: &str) -> Option<(usize, usize)> {
    if let Some((phosphate, borate_tail)) = name.split_once(" hydrogen {[") {
        let borate = borate_tail.strip_suffix("(hydroxy)boranyl]oxy}phosphonate")?;
        return Some((
            p67_3_1_parse_normal_alkyl_name(phosphate)?,
            p67_3_1_parse_normal_alkoxy_name(borate)?,
        ));
    }
    let components = name
        .strip_suffix(" anhydride")?
        .strip_prefix('(')?
        .strip_suffix(')')?
        .split(") (")
        .collect::<Vec<_>>();
    if components.len() != 2 {
        return None;
    }
    let mut phosphate = None;
    let mut borate = None;
    for component in components {
        if let Some(alkyl) = component.strip_suffix(" dihydrogen phosphate") {
            phosphate = p67_3_1_parse_normal_alkyl_name(alkyl);
        } else {
            let alkyl = component.strip_suffix(" dihydrogen borate")?;
            borate = p67_3_1_parse_normal_alkyl_name(alkyl);
        }
    }
    Some((phosphate?, borate?))
}

fn p67_3_1_higher_borate_phosphate_from_name(
    name: &str,
) -> Result<Option<P6731GeneratedAnhydride>, NamingFailure> {
    let Some((phosphate, borate)) = p67_3_1_borate_phosphate_counts_from_name(name) else {
        return Ok(None);
    };
    if phosphate < 21 && borate < 21 {
        return Ok(None);
    }
    let candidate = p67_3_1_borate_phosphate_candidate(phosphate, borate);
    Ok((candidate.preferred_name == name || candidate.general_name == name).then_some(candidate))
}

fn p67_3_1_higher_borate_phosphate_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedAnhydride>, NamingFailure> {
    let Some(phosphorus) = graph.atoms.iter().find(|atom| atom.atomic_number == 15) else {
        return Ok(None);
    };
    let Some(boron) = graph.atoms.iter().find(|atom| atom.atomic_number == 5) else {
        return Ok(None);
    };
    if graph.atoms.iter().filter(|atom| atom.atomic_number == 15).count() != 1
        || graph.atoms.iter().filter(|atom| atom.atomic_number == 5).count() != 1
    {
        return Ok(None);
    }
    let bridges = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 8
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&atom.id)
                        && bond.atoms.contains(&phosphorus.id)
                })
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&atom.id)
                        && bond.atoms.contains(&boron.id)
                })
        })
        .collect::<Vec<_>>();
    if bridges.len() != 1 {
        return Ok(None);
    }
    let phosphate = p67_3_1_center_alkoxy_lengths(graph, &phosphorus.id, &bridges[0].id);
    let borate = p67_3_1_center_alkoxy_lengths(graph, &boron.id, &bridges[0].id);
    if phosphate.len() != 1 || borate.len() != 1 || phosphate[0] < 21 && borate[0] < 21 {
        return Ok(None);
    }
    let candidate = p67_3_1_borate_phosphate_candidate(phosphate[0], borate[0]);
    if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
        return Ok(Some(candidate));
    }
    Ok(None)
}

fn p67_3_1_dialkoxyphosphoryl_name(
    principal_carbons: usize,
    left_carbons: usize,
    right_carbons: usize,
) -> String {
    let alkyl = p67_3_1_normal_alkyl_name(principal_carbons);
    let mut alkoxy = [
        p67_3_1_normal_alkoxy_name(left_carbons),
        p67_3_1_normal_alkoxy_name(right_carbons),
    ];
    alkoxy.sort();
    let ligand_words = if alkoxy[0] == alkoxy[1] {
        format!("di{}", alkoxy[0])
    } else {
        format!("{}({})", alkoxy[0], alkoxy[1])
    };
    format!("{alkyl} [({ligand_words}phosphoryl)oxy]phosphonate")
}

fn p67_3_1_dialkoxyphosphoryl_graph(
    principal_carbons: usize,
    left_carbons: usize,
    right_carbons: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let subordinate = builder.add_atom(15, 0, 0, "subordinate_p");
    let principal = builder.add_atom(15, 1, 0, "principal_p");
    bridge(
        &mut builder,
        &subordinate,
        &principal,
        8,
        "phosphorus_bridge",
    );
    oxo(&mut builder, &subordinate, "subordinate_oxo");
    p67_3_1_normal_alkoxy(
        &mut builder,
        &subordinate,
        left_carbons,
        "subordinate_alkoxy_1",
    );
    p67_3_1_normal_alkoxy(
        &mut builder,
        &subordinate,
        right_carbons,
        "subordinate_alkoxy_2",
    );
    oxo(&mut builder, &principal, "principal_oxo");
    p67_3_1_normal_alkoxy(
        &mut builder,
        &principal,
        principal_carbons,
        "principal_alkoxy",
    );
    builder.finish()
}

fn p67_3_1_dialkoxyphosphoryl_from_name(
    name: &str,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let Some((principal_word, ligand_tail)) = name.split_once(" [(") else {
        return Ok(None);
    };
    let Some(ligand_words) = ligand_tail.strip_suffix("phosphoryl)oxy]phosphonate") else {
        return Ok(None);
    };
    let Some(principal) = p67_3_1_parse_normal_alkyl_name(principal_word) else {
        return Ok(None);
    };
    let (left, right) = if let Some(ligand) = ligand_words.strip_prefix("di") {
        let Some(carbons) = p67_3_1_parse_normal_alkoxy_name(ligand) else {
            return Ok(None);
        };
        (carbons, carbons)
    } else {
        let Some((left, right)) = ligand_words.split_once('(') else {
            return Ok(None);
        };
        let Some(right) = right.strip_suffix(')') else {
            return Ok(None);
        };
        let (Some(left), Some(right)) = (
            p67_3_1_parse_normal_alkoxy_name(left),
            p67_3_1_parse_normal_alkoxy_name(right),
        ) else {
            return Ok(None);
        };
        (left, right)
    };
    let candidate_name = p67_3_1_dialkoxyphosphoryl_name(principal, left, right);
    Ok((candidate_name == name).then(|| P6731GeneratedPreferred {
        name: candidate_name,
        graph: p67_3_1_dialkoxyphosphoryl_graph(principal, left, right),
    }))
}

fn p67_3_1_dialkoxyphosphoryl_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let phosphorus = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .collect::<Vec<_>>();
    if phosphorus.len() != 2 {
        return Ok(None);
    }
    let Some(principal) = phosphorus.iter().find(|atom| atom.implicit_hydrogens == 1) else {
        return Ok(None);
    };
    let Some(subordinate) = phosphorus.iter().find(|atom| atom.implicit_hydrogens == 0) else {
        return Ok(None);
    };
    let bridges = graph
        .atoms
        .iter()
        .filter(|atom| {
            atom.atomic_number == 8
                && atom.implicit_hydrogens == 0
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&atom.id)
                        && bond.atoms.contains(&principal.id)
                })
                && graph.bonds.iter().any(|bond| {
                    bond.kind == BondKind::Single
                        && bond.atoms.contains(&atom.id)
                        && bond.atoms.contains(&subordinate.id)
                })
        })
        .collect::<Vec<_>>();
    if bridges.len() != 1 {
        return Ok(None);
    }
    let bridge_id = &bridges[0].id;
    let principal_alkoxy = p67_3_1_center_alkoxy_lengths(graph, &principal.id, bridge_id);
    let subordinate_alkoxy = p67_3_1_center_alkoxy_lengths(graph, &subordinate.id, bridge_id);
    if principal_alkoxy.len() != 1 || subordinate_alkoxy.len() != 2 {
        return Ok(None);
    }
    let mut subordinate_alkoxy = subordinate_alkoxy;
    subordinate_alkoxy.sort_unstable();
    let expected = p67_3_1_dialkoxyphosphoryl_graph(
        principal_alkoxy[0],
        subordinate_alkoxy[0],
        subordinate_alkoxy[1],
    );
    if !graph.is_isomorphic_to(&expected).map_err(invalid)? {
        return Ok(None);
    }
    Ok(Some(P6731GeneratedPreferred {
        name: p67_3_1_dialkoxyphosphoryl_name(
            principal_alkoxy[0],
            subordinate_alkoxy[0],
            subordinate_alkoxy[1],
        ),
        graph: expected,
    }))
}

fn p67_3_1_terminal_phosphanyl_name(
    profiles: [[P6731PhosphanylLigand; 2]; 2],
) -> String {
    // P-67.3.1, PDF p. 722 supplies the two equivalent terminal phosphanyl
    // attachments. P-14.5.2, PDF p. 78 orders compound substituent prefixes
    // from the first letter of each complete prefix name. Identical complete
    // prefixes use the printed multiplicative construction; unlike prefixes
    // remain separately enclosed and are cited in that complete-name order.
    let mut prefixes = profiles.map(p67_3_1_phosphanyl_prefix);
    prefixes.sort();
    if prefixes[0] == prefixes[1] {
        let enclosure = if prefixes[0].contains('(') {
            format!("[{}]", prefixes[0])
        } else {
            format!("({})", prefixes[0])
        };
        format!("bis{enclosure}phosphinous acid")
    } else {
        format!("({})({})phosphinous acid", prefixes[0], prefixes[1])
    }
}

fn p67_3_1_terminal_phosphanyl_graph(
    profiles: [[P6731PhosphanylLigand; 2]; 2],
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let left = builder.add_atom(15, 0, 0, "left_p");
    let principal = builder.add_atom(15, 0, 0, "principal_p");
    let right = builder.add_atom(15, 0, 0, "right_p");
    builder.connect(&left, &principal, BondKind::Single);
    builder.connect(&principal, &right, BondKind::Single);
    hydroxy(&mut builder, &principal, "principal_oh");
    for (terminal_index, terminal) in [&left, &right].into_iter().enumerate() {
        for (ligand_index, ligand) in profiles[terminal_index].iter().enumerate() {
            ligand.add(
                &mut builder,
                terminal,
                &format!("terminal_{terminal_index}_ligand_{ligand_index}"),
            );
        }
    }
    builder.finish()
}

fn p67_3_1_terminal_phosphanyl_from_name(
    name: &str,
) -> Option<P6731GeneratedPreferred> {
    let suffix = "phosphinous acid";
    let head = name.strip_suffix(suffix)?;
    let terminal_profiles = if let Some(enclosed) = head.strip_prefix("bis") {
        let prefix = enclosed
            .strip_prefix('(')
            .and_then(|value| value.strip_suffix(')'))
            .or_else(|| {
                enclosed
                    .strip_prefix('[')
                    .and_then(|value| value.strip_suffix(']'))
            })?;
        let profile = p67_3_1_parse_phosphanyl_prefix(prefix)?;
        [profile, profile]
    } else {
        let (first_prefix, second_prefix) = p67_3_1_two_enclosed_prefixes(head)?;
        if first_prefix >= second_prefix {
            return None;
        }
        [
            p67_3_1_parse_phosphanyl_prefix(first_prefix)?,
            p67_3_1_parse_phosphanyl_prefix(second_prefix)?,
        ]
    };
    let canonical = p67_3_1_terminal_phosphanyl_name(terminal_profiles);
    (canonical == name).then(|| P6731GeneratedPreferred {
        name: canonical,
        graph: p67_3_1_terminal_phosphanyl_graph(terminal_profiles),
    })
}

fn p67_3_1_two_enclosed_prefixes(text: &str) -> Option<(&str, &str)> {
    fn take(text: &str) -> Option<(&str, &str)> {
        if !text.starts_with('(') {
            return None;
        }
        let mut depth = 0usize;
        for (index, ch) in text.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth = depth.checked_sub(1)?;
                    if depth == 0 {
                        return Some((&text[1..index], &text[index + 1..]));
                    }
                }
                _ => {}
            }
        }
        None
    }
    let (first, rest) = take(text)?;
    let (second, tail) = take(rest)?;
    tail.is_empty().then_some((first, second))
}

fn p67_3_1_terminal_phosphanyl_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let phosphorus = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .collect::<Vec<_>>();
    if phosphorus.len() != 3 {
        return Ok(None);
    }
    let Some(principal) = phosphorus.iter().find(|candidate| {
        phosphorus
            .iter()
            .filter(|other| {
                other.id != candidate.id
                    && graph.bonds.iter().any(|bond| {
                        bond.kind == BondKind::Single
                            && bond.atoms.contains(&candidate.id)
                            && bond.atoms.contains(&other.id)
                    })
            })
            .count()
            == 2
    }) else {
        return Ok(None);
    };
    let terminals = phosphorus
        .iter()
        .filter(|atom| atom.id != principal.id)
        .collect::<Vec<_>>();
    let has_principal_hydroxy = graph.atoms.iter().any(|atom| {
        atom.atomic_number == 8
            && atom.implicit_hydrogens == 1
            && graph.bonds.iter().any(|bond| {
                bond.kind == BondKind::Single
                    && bond.atoms.contains(&principal.id)
                    && bond.atoms.contains(&atom.id)
            })
    });
    if !has_principal_hydroxy {
        return Ok(None);
    }
    let mut terminal_profiles = Vec::new();
    for terminal in terminals {
        let attached = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single || !bond.atoms.contains(&terminal.id) {
                    return None;
                }
                let other = if bond.atoms[0] == terminal.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                (other != &principal.id).then_some(other.as_str())
            })
            .collect::<Vec<_>>();
        if attached.len() != 2 {
            return Ok(None);
        }
        let mut ligands = [
            p67_3_1_phosphanyl_ligand_from_graph_up_to(
                graph,
                attached[0],
                &terminal.id,
                ALKANE_STEM_LIMIT,
            ),
            p67_3_1_phosphanyl_ligand_from_graph_up_to(
                graph,
                attached[1],
                &terminal.id,
                ALKANE_STEM_LIMIT,
            ),
        ];
        if ligands.iter().any(Option::is_none) {
            return Ok(None);
        }
        let mut ligands = [ligands[0].take().unwrap(), ligands[1].take().unwrap()];
        ligands.sort_by_key(|ligand| ligand.name());
        terminal_profiles.push(ligands);
    }
    if terminal_profiles.len() != 2 {
        return Ok(None);
    }
    let profiles = [terminal_profiles[0], terminal_profiles[1]];
    let expected = p67_3_1_terminal_phosphanyl_graph(profiles);
    if !graph.is_isomorphic_to(&expected).map_err(invalid)? {
        return Ok(None);
    }
    Ok(Some(P6731GeneratedPreferred {
        name: p67_3_1_terminal_phosphanyl_name(profiles),
        graph: expected,
    }))
}

fn p67_3_1_phosphanyl_ligand_from_graph_up_to(
    graph: &ChemicalGraphV1,
    root: &str,
    phosphorus: &str,
    limit: usize,
) -> Option<P6731PhosphanylLigand> {
    let atom = graph.atoms.iter().find(|atom| atom.id == root)?;
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| bond.atoms.contains(&atom.id))
        .collect::<Vec<_>>();
    if bonds.iter().any(|bond| bond.kind != BondKind::Single)
        || !bonds
            .iter()
            .any(|bond| bond.atoms.iter().any(|id| id == phosphorus))
    {
        return None;
    }
    match atom.atomic_number {
        8 if atom.implicit_hydrogens == 1 && bonds.len() == 1 => {
            Some(P6731PhosphanylLigand::Hydroxy)
        }
        8 if atom.implicit_hydrogens == 0 && bonds.len() == 2 => {
            let carbon = bonds.iter().find_map(|bond| {
                let other = if bond.atoms[0] == atom.id {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                (other != phosphorus
                    && graph
                        .atoms
                        .iter()
                        .any(|candidate| candidate.id == *other && candidate.atomic_number == 6))
                .then_some(other.as_str())
            })?;
            p67_3_1_normal_chain_length_up_to(graph, carbon, &atom.id, limit)
                .map(P6731PhosphanylLigand::Alkoxy)
        }
        7 if atom.implicit_hydrogens == 2 && bonds.len() == 1 => {
            Some(P6731PhosphanylLigand::Amino)
        }
        9 | 17 | 35 | 53 if atom.implicit_hydrogens == 0 && bonds.len() == 1 => {
            Some(P6731PhosphanylLigand::Halogen(atom.atomic_number))
        }
        6 => p67_3_1_normal_chain_length_up_to(graph, root, phosphorus, limit)
            .map(P6731PhosphanylLigand::Alkyl),
        _ => None,
    }
}

fn p67_3_1_higher_diligand_phosphanyl_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let phosphorus = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 15)
        .collect::<Vec<_>>();
    if phosphorus.len() != 2 {
        return Ok(None);
    }
    let Some(principal) = phosphorus.iter().find(|atom| atom.implicit_hydrogens == 1) else {
        return Ok(None);
    };
    let Some(subordinate) = phosphorus.iter().find(|atom| atom.id != principal.id) else {
        return Ok(None);
    };
    let attached = graph
        .bonds
        .iter()
        .filter_map(|bond| {
            if bond.kind != BondKind::Single || !bond.atoms.contains(&subordinate.id) {
                return None;
            }
            let other = if bond.atoms[0] == subordinate.id {
                &bond.atoms[1]
            } else {
                &bond.atoms[0]
            };
            (other != &principal.id).then_some(other.as_str())
        })
        .collect::<Vec<_>>();
    if attached.len() != 2 {
        return Ok(None);
    }
    let (Some(first), Some(second)) = (
        p67_3_1_phosphanyl_ligand_from_graph_up_to(
            graph,
            attached[0],
            &subordinate.id,
            ALKANE_STEM_LIMIT,
        ),
        p67_3_1_phosphanyl_ligand_from_graph_up_to(
            graph,
            attached[1],
            &subordinate.id,
            ALKANE_STEM_LIMIT,
        ),
    ) else {
        return Ok(None);
    };
    let mut ligands = [first, second];
    if !ligands.iter().any(|ligand| {
        matches!(ligand, P6731PhosphanylLigand::Alkoxy(carbons) | P6731PhosphanylLigand::Alkyl(carbons) if *carbons >= 21)
    }) {
        return Ok(None);
    }
    ligands.sort_by_key(|ligand| ligand.name());
    let candidate = p67_3_1_diligand_phosphanyl_candidate(
        ligands,
        p67_3_1_phosphanyl_prefix(ligands),
    );
    if graph == &candidate.graph || graph.is_isomorphic_to(&candidate.graph).map_err(invalid)? {
        return Ok(Some(candidate));
    }
    Ok(None)
}

fn p67_3_1_halogen_prefix(atomic_number: u8) -> Option<&'static str> {
    match atomic_number {
        9 => Some("fluoro"),
        17 => Some("chloro"),
        35 => Some("bromo"),
        53 => Some("iodo"),
        _ => None,
    }
}

fn p67_3_1_dihalodisulfane_name(mut halogens: [u8; 2]) -> Option<String> {
    halogens.sort_unstable_by_key(|atomic_number| p67_3_1_halogen_prefix(*atomic_number));
    let first = p67_3_1_halogen_prefix(halogens[0])?;
    let second = p67_3_1_halogen_prefix(halogens[1])?;
    let mut prefixes = if first == second {
        vec![(first, format!("1,1-di{first}"))]
    } else {
        vec![
            (first, format!("1-{first}")),
            (second, format!("1-{second}")),
        ]
    };
    prefixes.push(("hydroxy", "1-hydroxy".into()));
    prefixes.sort_unstable_by_key(|(base, _)| *base);
    Some(format!(
        "{}-1λ4-disulfane-2-carbonitrile",
        prefixes
            .into_iter()
            .map(|(_, rendered)| rendered)
            .collect::<Vec<_>>()
            .join("-")
    ))
}

fn p67_3_1_dihalodisulfane_graph(mut halogens: [u8; 2]) -> ChemicalGraphV1 {
    halogens.sort_unstable();
    let mut builder = GraphBuilder::default();
    let principal = builder.add_atom(16, 0, 0, "principal_s");
    let nitrile_sulfur = builder.add_atom(16, 0, 0, "nitrile_s");
    builder.connect(&principal, &nitrile_sulfur, BondKind::Single);
    hydroxy(&mut builder, &principal, "principal_oh");
    for (index, atomic_number) in halogens.into_iter().enumerate() {
        let halogen = builder.add_atom(atomic_number, 0, 0, &format!("halogen_{index}"));
        builder.connect(&principal, &halogen, BondKind::Single);
    }
    let carbon = builder.add_atom(6, 0, 0, "nitrile_c");
    let nitrogen = builder.add_atom(7, 0, 0, "nitrile_n");
    builder.connect(&nitrile_sulfur, &carbon, BondKind::Single);
    builder.connect(&carbon, &nitrogen, BondKind::Triple);
    builder.finish()
}

fn p67_3_1_dihalodisulfane_from_name(name: &str) -> Option<P6731GeneratedPreferred> {
    const HALOGENS: [u8; 4] = [9, 17, 35, 53];
    HALOGENS
        .into_iter()
        .enumerate()
        .find_map(|(left_index, left)| {
            HALOGENS[left_index..].iter().find_map(|right| {
                let halogens = [left, *right];
                let candidate_name = p67_3_1_dihalodisulfane_name(halogens)?;
                (candidate_name == name).then(|| P6731GeneratedPreferred {
                    name: candidate_name,
                    graph: p67_3_1_dihalodisulfane_graph(halogens),
                })
            })
        })
}

fn p67_3_1_dihalodisulfane_from_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<P6731GeneratedPreferred>, NamingFailure> {
    let mut halogens = graph
        .atoms
        .iter()
        .filter(|atom| p67_3_1_halogen_prefix(atom.atomic_number).is_some())
        .map(|atom| atom.atomic_number)
        .collect::<Vec<_>>();
    if halogens.len() != 2 {
        return Ok(None);
    }
    halogens.sort_unstable();
    let profile = [halogens[0], halogens[1]];
    let expected = p67_3_1_dihalodisulfane_graph(profile);
    if !graph.is_isomorphic_to(&expected).map_err(invalid)? {
        return Ok(None);
    }
    Ok(Some(P6731GeneratedPreferred {
        name: p67_3_1_dihalodisulfane_name(profile)
            .expect("supported halogen profile must have a name"),
        graph: expected,
    }))
}

fn p67_3_1_center_alkoxy_lengths(
    graph: &ChemicalGraphV1,
    center: &str,
    bridge: &str,
) -> Vec<usize> {
    graph
        .bonds
        .iter()
        .filter_map(|bond| {
            if bond.kind != BondKind::Single || !bond.atoms.contains(&center.to_string()) {
                return None;
            }
            let neighbor = if bond.atoms[0] == center {
                &bond.atoms[1]
            } else {
                &bond.atoms[0]
            };
            if neighbor == bridge {
                return None;
            }
            let oxygen = graph
                .atoms
                .iter()
                .find(|atom| atom.id == *neighbor && atom.atomic_number == 8)?;
            let carbon = graph.bonds.iter().find_map(|candidate| {
                if candidate.kind != BondKind::Single || !candidate.atoms.contains(&oxygen.id) {
                    return None;
                }
                let other = if candidate.atoms[0] == oxygen.id {
                    &candidate.atoms[1]
                } else {
                    &candidate.atoms[0]
                };
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.id == *other && atom.atomic_number == 6)
                    .then_some(other.as_str())
            })?;
            p67_3_1_normal_chain_length_up_to(
                graph,
                carbon,
                &oxygen.id,
                ALKANE_STEM_LIMIT,
            )
        })
        .collect()
}

fn p67_3_1_normal_chain_length_up_to(
    graph: &ChemicalGraphV1,
    first_carbon: &str,
    attachment: &str,
    limit: usize,
) -> Option<usize> {
    let mut previous = attachment.to_string();
    let mut current = first_carbon.to_string();
    let mut count = 0;
    loop {
        count += 1;
        if count > limit {
            return None;
        }
        let atom = graph
            .atoms
            .iter()
            .find(|atom| atom.id == current && atom.atomic_number == 6)?;
        let next = graph
            .bonds
            .iter()
            .filter_map(|bond| {
                if bond.kind != BondKind::Single || !bond.atoms.contains(&current) {
                    return None;
                }
                let other = if bond.atoms[0] == current {
                    &bond.atoms[1]
                } else {
                    &bond.atoms[0]
                };
                (other != &previous).then_some(other.clone())
            })
            .collect::<Vec<_>>();
        if next.is_empty() {
            return (atom.implicit_hydrogens == 3).then_some(count);
        }
        if next.len() != 1 || atom.implicit_hydrogens != 2 {
            return None;
        }
        previous = current;
        current = next[0].clone();
    }
}

fn p67_3_1_normal_alkoxy_name(carbons: usize) -> String {
    let root = alkane_root(carbons).expect("validated P-67.3.1 normal alkoxy carbon count");
    if carbons <= 4 {
        format!("{root}oxy")
    } else {
        format!("{root}yloxy")
    }
}

fn p67_3_1_normal_alkyl_name(carbons: usize) -> String {
    format!(
        "{}yl",
        alkane_root(carbons).expect("validated P-67.3.1 normal alkyl carbon count")
    )
}

fn p67_3_1_parse_normal_alkyl_name(name: &str) -> Option<usize> {
    let root = name.strip_suffix("yl")?;
    p67_3_1_parse_normal_group_root(root)
}

fn p67_3_1_parse_normal_alkoxy_name(name: &str) -> Option<usize> {
    if let Some(carbons) = (1..=4).find(|&carbons| p67_3_1_normal_alkoxy_name(carbons) == name) {
        return Some(carbons);
    }
    let root = name.strip_suffix("yloxy")?;
    p67_3_1_parse_normal_group_root(root).filter(|carbons| *carbons >= 5)
}

fn p67_3_1_parse_normal_group_root(root: &str) -> Option<usize> {
    if let Some(carbons) = (1..ALKANE_ROOTS.len()).find(|&carbons| ALKANE_ROOTS[carbons] == root) {
        return Some(carbons);
    }
    let carbons = parse_basic_numerical_term(&format!("{root}a")).ok()?;
    ((21..=ALKANE_STEM_LIMIT).contains(&carbons)
        && alkane_root(carbons).as_deref() == Some(root))
    .then_some(carbons)
}

fn p67_3_1_normal_alkoxy(builder: &mut GraphBuilder, center: &str, carbons: usize, tag: &str) {
    let oxygen = builder.add_atom(8, 0, 0, &format!("{tag}_o"));
    builder.connect(center, &oxygen, BondKind::Single);
    let mut previous = oxygen;
    for index in 0..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("{tag}_c{}", index + 1),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn p67_3_1_normal_alkyl(builder: &mut GraphBuilder, center: &str, carbons: usize, tag: &str) {
    let mut previous = center.to_string();
    for index in 0..carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == carbons { 3 } else { 2 },
            0,
            &format!("{tag}_c{}", index + 1),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn oxo(builder: &mut GraphBuilder, center: &str, id: &str) {
    let oxygen = builder.add_atom(8, 0, 0, id);
    builder.connect(center, &oxygen, BondKind::Double);
}

fn hydroxy(builder: &mut GraphBuilder, center: &str, id: &str) {
    let oxygen = builder.add_atom(8, 1, 0, id);
    builder.connect(center, &oxygen, BondKind::Single);
}

fn amino(builder: &mut GraphBuilder, center: &str, id: &str) {
    let nitrogen = builder.add_atom(7, 2, 0, id);
    builder.connect(center, &nitrogen, BondKind::Single);
}

fn bridge(builder: &mut GraphBuilder, left: &str, right: &str, element: u8, id: &str) {
    let atom = builder.add_atom(element, if element == 7 { 1 } else { 0 }, 0, id);
    builder.connect(left, &atom, BondKind::Single);
    builder.connect(&atom, right, BondKind::Single);
}

fn acyloxy(builder: &mut GraphBuilder, center: &str, alkyl_carbons: usize, id: &str) {
    let oxygen = builder.add_atom(8, 0, 0, &format!("{id}o"));
    let carbonyl = carbonyl(builder, &format!("{id}co"));
    builder.connect(center, &oxygen, BondKind::Single);
    builder.connect(&oxygen, &carbonyl, BondKind::Single);
    let mut previous = carbonyl;
    for index in 0..alkyl_carbons {
        let carbon = builder.add_atom(
            6,
            if index + 1 == alkyl_carbons { 3 } else { 2 },
            0,
            &format!("{id}c{index}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn carbonyl(builder: &mut GraphBuilder, id: &str) -> String {
    let carbon = builder.add_atom(6, 0, 0, id);
    let oxygen = builder.add_atom(8, 0, 0, &format!("{id}o"));
    builder.connect(&carbon, &oxygen, BondKind::Double);
    carbon
}

fn result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-67.3.1".into(),
            source_section: "P-67.3.1".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-67.3.1 nonfundamental polynuclear oxoacids".into(),
    }
}
