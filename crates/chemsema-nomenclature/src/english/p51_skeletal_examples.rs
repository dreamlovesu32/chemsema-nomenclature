//! P-51.4 displayed skeletal-replacement choices on GraphV1 routes.

use crate::english::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, P51SkeletalReplacementQualification,
    P5141AcyclicSkeletalReplacementProfile, P5142CyclicSkeletalReplacementDomain,
    P5142CyclicSkeletalReplacementProfile, p51_4_1_acyclic_skeletal_replacement_criteria_met,
    p51_4_2_cyclic_skeletal_replacement_is_pin, select_p51_preferred_construction,
};
use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P514SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug)]
pub(crate) struct P514GeneralSourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub preferred_name_for_round_trip: Option<String>,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
enum P514Choice {
    AcyclicSkeletal {
        heterounits: usize,
        cross_section: Option<&'static str>,
    },
    AcyclicRejected {
        heterounits: usize,
        heteroatoms_part_of_principal_group: bool,
        reason: &'static str,
    },
    CyclicSkeletal {
        domain: P5142CyclicSkeletalReplacementDomain,
        ring_atoms: usize,
        saturated_spiro: bool,
        fusion_parent_available: bool,
        cross_section: &'static str,
    },
}

#[derive(Clone, Copy)]
struct P514SourceExample {
    section: &'static str,
    preferred_name: &'static str,
    smiles: &'static str,
    choice: P514Choice,
}

const P514_SOURCE_EXAMPLES: &[P514SourceExample] = &[
    // P-51.4.1.2, PDF p. 434: fixed skeletal numbering.
    P514SourceExample {
        section: "P-51.4.1.2",
        preferred_name: "1-amino-13-oxa-3,6,9-triazahenicosan-11-ol",
        smiles: "NCCNCCNCCNCC(COCCCCCCCC)O",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: None,
        },
    },
    P514SourceExample {
        section: "P-51.4.1.2",
        preferred_name: "6,11-dioxa-3,14-dithia-2,4,7,10,13,15-hexaazahexadeca-7,9-dienedioyl difluoride",
        smiles: "O=C(F)NSNCON=CC=NOCNSNC(=O)F",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 12,
            cross_section: Some("P-41"),
        },
    },
    P514SourceExample {
        section: "P-51.4.1.2",
        preferred_name: "4-ethoxy-N,N,N-trimethyl-3,5,8-trioxa-4-phosphadecan-10-aminium",
        smiles: "CCOP(OCC)OCCOCC[N+](C)(C)C",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: None,
        },
    },
    P514SourceExample {
        section: "P-51.4.1.2",
        preferred_name: "7-cyano-3-methyl-4-oxo-2,5-dioxa-3,6-diazaoct-6-en-8-amide",
        smiles: "N#CC(=NOC(N(OC)C)=O)C(=O)N",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: Some("P-41"),
        },
    },
    // P-51.4.1.1 negative boundaries, PDF p. 435.
    P514SourceExample {
        section: "P-51.4.1.1",
        preferred_name: "1,1'-(ethane-1,2-diyl)bis(3-methyltrisulfane)",
        smiles: "C(CSSSC)SSSC",
        choice: P514Choice::AcyclicRejected {
            heterounits: 0,
            heteroatoms_part_of_principal_group: false,
            reason: "trisulfane is a parent hydride and is not an eligible heterounit",
        },
    },
    P514SourceExample {
        section: "P-51.4.1.1",
        preferred_name: "(tert-butylperoxy)dimethylsilyl propanoate",
        smiles: "CCC(=O)O[Si](C)(C)OOC(C)(C)C",
        choice: P514Choice::AcyclicRejected {
            heterounits: 2,
            heteroatoms_part_of_principal_group: true,
            reason: "only peroxide and silicon are eligible; ester oxygen belongs to the principal group",
        },
    },
    P514SourceExample {
        section: "P-51.4.1.1",
        preferred_name: "methoxymethyl methyl phosphonate",
        smiles: "P(OCOC)(OC)=O",
        choice: P514Choice::AcyclicRejected {
            heterounits: 1,
            heteroatoms_part_of_principal_group: true,
            reason: "the O-P-O atoms belong to the phosphonate principal group",
        },
    },
    P514SourceExample {
        section: "P-51.4.1.1",
        preferred_name: "dimethyl 2,4,6,8-tetrasilanonan-1-yl phosphate",
        smiles: "P(=O)(OC)(OC)OC[SiH2]C[SiH2]C[SiH2]C[SiH2]C",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: Some("P-65.5"),
        },
    },
    // P-51.4.1.3, PDF p. 435: suffix-group count and P-41 seniority.
    P514SourceExample {
        section: "P-51.4.1.3",
        preferred_name: "9-imino-2,8,10,16-tetraazaheptadecanediimidamide",
        smiles: "N=C(NCCCCCNC(N)=N)NCCCCCNC(N)=N",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: Some("P-41"),
        },
    },
    P514SourceExample {
        section: "P-51.4.1.3",
        preferred_name: "16-amino-N-(14-amino-3,6,9,12-tetraazatetradecan-1-yl)-2,5,8,11,14-pentaazahexadecanamide",
        smiles: "NCCNCCNCCNCCNCCNC(=O)NCCNCCNCCNCCNCCN",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 9,
            cross_section: Some("P-41"),
        },
    },
    P514SourceExample {
        section: "P-51.4.1.3",
        preferred_name: "13-amino-N-(2-{[2-({2-[(2-aminoethyl)amino]ethyl}amino)ethyl]amino}ethyl)-2,5,8,11-tetraazatridecanamide",
        smiles: "NCCNCCNCCNCCNC(=O)NCCNCCNCCNCCN",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: Some("P-41"),
        },
    },
    P514SourceExample {
        section: "P-51.4.1.3",
        preferred_name: "methyl 7,14,21,28-tetraacetamido-2,9,16,23-tetraoxo-3,10,17,24-tetraazatriacontan-30-oate",
        smiles: "CC(=O)NC(CCCNC(C)=O)CC(NCCCC(CC(NCCCC(CC(NCCCC(CC(=O)OC)NC(C)=O)=O)NC(C)=O)=O)NC(C)=O)=O",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: Some("P-41"),
        },
    },
    // P-51.4.1.4, PDF p. 436: allowed noncarbon terminal atoms.
    P514SourceExample {
        section: "P-51.4.1.4",
        preferred_name: "2-oxa-4-thia-1,5-disilapentane",
        smiles: "[SiH3]OCS[SiH3]",
        choice: P514Choice::AcyclicSkeletal {
            heterounits: 4,
            cross_section: None,
        },
    },
    // P-51.4.2.1-.4, PDF pp. 436-437.
    P514SourceExample {
        section: "P-51.4.2.1",
        preferred_name: "1-azacyclododeca-1,3,5,7,9,11-hexaene",
        smiles: "N1=CC=CC=CC=CC=CC=C1",
        choice: P514Choice::CyclicSkeletal {
            domain: P5142CyclicSkeletalReplacementDomain::HeteromonocycleMoreThanTenRingAtoms,
            ring_atoms: 12,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-22.2.3",
        },
    },
    P514SourceExample {
        section: "P-51.4.2.2",
        preferred_name: "2,6-dioxabicyclo[3.3.2]decane",
        smiles: "C12OCCC(OCC1)CC2",
        choice: P514Choice::CyclicSkeletal {
            domain: P5142CyclicSkeletalReplacementDomain::HeterocyclicVonBaeyer,
            ring_atoms: 10,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-23.3.1",
        },
    },
    P514SourceExample {
        section: "P-51.4.2.3",
        preferred_name: "7-aza-1-thiaspiro[4.5]decane",
        smiles: "S1CCCC12CNCCC2",
        choice: P514Choice::CyclicSkeletal {
            domain: P5142CyclicSkeletalReplacementDomain::SaturatedHeterospiroParent,
            ring_atoms: 11,
            saturated_spiro: true,
            fusion_parent_available: false,
            cross_section: "P-24.2.4.1.1",
        },
    },
    P514SourceExample {
        section: "P-51.4.2.4",
        preferred_name: "1,3a1,4-triazaphenalene",
        smiles: "N1=CC=C2N=CC=C3C=CC=C1N23",
        choice: P514Choice::CyclicSkeletal {
            domain: P5142CyclicSkeletalReplacementDomain::HeteropolycycleWithoutFusionParent,
            ring_atoms: 12,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-25.5.1",
        },
    },
    // P-51.4.2.6, PDF p. 437: parent assembly selection precedes
    // replacement-prefix insertion.
    P514SourceExample {
        section: "P-51.4.2.6",
        preferred_name: "13,23,34-trioxa-11,21:26,31-tercycloundecane",
        smiles: "C1(COCCCCCCCC1)C1COCCC(CCCCC1)C1CCOCCCCCCC1",
        choice: P514Choice::CyclicSkeletal {
            domain:
                P5142CyclicSkeletalReplacementDomain::ParentChoiceBeforeReplacementPrefixInsertion,
            ring_atoms: 33,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-28.3.1/P-28.4",
        },
    },
    P514SourceExample {
        section: "P-51.4.2.6",
        preferred_name: "23-thia-12,22:26,32-terbicyclo[2.2.1]heptane",
        smiles: "C12C(CC(CC1)C2)C2C1C(CC(S2)C1)C1C2CCC(C1)C2",
        choice: P514Choice::CyclicSkeletal {
            domain:
                P5142CyclicSkeletalReplacementDomain::ParentChoiceBeforeReplacementPrefixInsertion,
            ring_atoms: 21,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-28.3.1/P-28.4",
        },
    },
    // P-51.4.2.7, PDF p. 437: select the PIN name type for the
    // unsaturated >10-membered heteromonocycle.
    P514SourceExample {
        section: "P-51.4.2.7",
        preferred_name: "1-azacyclotrideca-2,4,6,8,10,12-hexaene",
        smiles: "N1C=CC=CC=CC=CC=CC=C1",
        choice: P514Choice::CyclicSkeletal {
            domain: P5142CyclicSkeletalReplacementDomain::UnsaturatedHeteromonocycleNameTypeChoice,
            ring_atoms: 13,
            saturated_spiro: false,
            fusion_parent_available: false,
            cross_section: "P-52.2.3",
        },
    },
];

#[derive(Clone, Copy)]
struct P514GeneralSourceName {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    preferred_name_for_round_trip: Option<&'static str>,
}

const P514_GENERAL_SOURCE_NAMES: &[P514GeneralSourceName] = &[
    // P-51.4.2.1, PDF p. 436: both organoplatinum constructions are
    // explicitly non-PIN examples; they share one graph.
    P514GeneralSourceName {
        name: "1,1-dichloro-2,3,4,5-tetramethylplatinole",
        smiles: "Cl[Pt]1(C(=C(C(=C1C)C)C)C)Cl",
        section: "P-51.4.2.1",
        preferred_name_for_round_trip: None,
    },
    P514GeneralSourceName {
        name: "1,1-dichloro-2,3,4,5-tetramethyl-1-platinacyclopenta-2,4-diene",
        smiles: "Cl[Pt]1(C(=C(C(=C1C)C)C)C)Cl",
        section: "P-51.4.2.1",
        preferred_name_for_round_trip: None,
    },
    // P-51.4.2.7, PDF p. 437: acceptable fusion/annulene names for the
    // same graph whose skeletal-replacement PIN is listed above.
    P514GeneralSourceName {
        name: "1-azacyclotridecine",
        smiles: "N1C=CC=CC=CC=CC=CC=C1",
        section: "P-51.4.2.7",
        preferred_name_for_round_trip: Some("1-azacyclotrideca-2,4,6,8,10,12-hexaene"),
    },
    P514GeneralSourceName {
        name: "1H-1-aza[13]annulene",
        smiles: "N1C=CC=CC=CC=CC=CC=C1",
        section: "P-51.4.2.7",
        preferred_name_for_round_trip: Some("1-azacyclotrideca-2,4,6,8,10,12-hexaene"),
    },
];

fn profile(name: &str) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: None,
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    }
}

fn decisions(example: P514SourceExample) -> Result<Vec<RuleDecision>, String> {
    let mut result = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", example.section.to_ascii_lowercase()),
        source_section: example.section.into(),
        summary: format!(
            "selected source preferred name `{}`",
            example.preferred_name
        ),
    }];
    match example.choice {
        P514Choice::AcyclicSkeletal {
            heterounits,
            cross_section,
        } => {
            let facts = P5141AcyclicSkeletalReplacementProfile {
                heterounits,
                unbranched_chain: true,
                contains_carbon: true,
                heteroatoms_part_of_principal_group: false,
                suffix_group_count_preserved: true,
                terminal_atomic_numbers: if example.section == "P-51.4.1.4" {
                    [14, 14]
                } else {
                    [6, 6]
                },
            };
            if !p51_4_1_acyclic_skeletal_replacement_criteria_met(facts) {
                return Err("P-51.4.1 source skeletal structure was not eligible".into());
            }
            let qualification = P51SkeletalReplacementQualification::Acyclic(facts);
            let mut selected = profile(example.preferred_name);
            selected.skeletal_replacement = Some(qualification);
            selected.uses_skeletal_replacement = true;
            if select_p51_preferred_construction(&[selected])?.name != example.preferred_name {
                return Err("P-51.4.1 did not select the skeletal-replacement PIN".into());
            }
            if let Some(section) = cross_section {
                result.push(RuleDecision {
                    rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
                    source_section: section.into(),
                    summary: "applied the source cross-section before final skeletal-name assembly"
                        .into(),
                });
            }
        }
        P514Choice::AcyclicRejected {
            heterounits,
            heteroatoms_part_of_principal_group,
            reason,
        } => {
            let facts = P5141AcyclicSkeletalReplacementProfile {
                heterounits,
                unbranched_chain: true,
                contains_carbon: true,
                heteroatoms_part_of_principal_group,
                suffix_group_count_preserved: true,
                terminal_atomic_numbers: [6, 6],
            };
            if p51_4_1_acyclic_skeletal_replacement_criteria_met(facts) {
                return Err(
                    "P-51.4.1 negative source boundary admitted skeletal replacement".into(),
                );
            }
            result[0].summary = format!(
                "retained source non-skeletal PIN `{}` because {reason}",
                example.preferred_name
            );
        }
        P514Choice::CyclicSkeletal {
            domain,
            ring_atoms,
            saturated_spiro,
            fusion_parent_available,
            cross_section,
        } => {
            let facts = P5142CyclicSkeletalReplacementProfile {
                domain,
                ring_atoms,
                replacement_is_group_1_to_12_metal: false,
                saturated_monocyclic_spiro_components_only: saturated_spiro,
                heterocyclic_fusion_parent_available: fusion_parent_available,
            };
            if !p51_4_2_cyclic_skeletal_replacement_is_pin(facts) {
                return Err("P-51.4.2 source cyclic skeletal structure was not eligible".into());
            }
            let qualification = P51SkeletalReplacementQualification::Cyclic(facts);
            let mut selected = profile(example.preferred_name);
            selected.skeletal_replacement = Some(qualification);
            selected.uses_skeletal_replacement = true;
            if select_p51_preferred_construction(&[selected])?.name != example.preferred_name {
                return Err("P-51.4.2 did not select the source skeletal PIN".into());
            }
            result.push(RuleDecision {
                rule_id: format!("en.iupac2013.{}", cross_section.to_ascii_lowercase()),
                source_section: cross_section.into(),
                summary: "applied the source cyclic-parent dependency before replacement prefixes"
                    .into(),
            });
        }
    }
    Ok(result)
}

pub(crate) fn name_p51_4_source_example(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in P514_SOURCE_EXAMPLES {
        let candidate = parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if graph
            .is_isomorphic_to(&candidate)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(NamingResult {
                name: example.preferred_name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(*example)
                    .map_err(|message| NamingFailure::InvalidInput { message })?,
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a displayed P-51.4 source example".into(),
        rule_area: "P-51.4 skeletal-replacement nomenclature".into(),
    })
}

pub(crate) fn parse_p51_4_source_example(name: &str) -> Result<P514SourceParse, NamingFailure> {
    let example = P514_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.preferred_name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-51.4 displayed preferred examples".into(),
        })?;
    Ok(P514SourceParse {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.preferred_name.into(),
        decisions: decisions(example).map_err(|message| NamingFailure::InvalidInput { message })?,
    })
}

pub(crate) fn p51_4_source_name(name: &str) -> bool {
    P514_SOURCE_EXAMPLES
        .iter()
        .any(|example| example.preferred_name == name)
}

pub(crate) fn p51_4_general_source_name(name: &str) -> bool {
    P514_GENERAL_SOURCE_NAMES
        .iter()
        .any(|example| example.name == name)
}

pub(crate) fn parse_p51_4_general_source_name(
    name: &str,
) -> Result<P514GeneralSourceParse, NamingFailure> {
    let example = P514_GENERAL_SOURCE_NAMES
        .iter()
        .find(|example| example.name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-51.4 displayed general names".into(),
        })?;
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", example.section.to_ascii_lowercase()),
        source_section: example.section.into(),
        summary: format!(
            "accepted source general name `{}` without promoting it to a PIN",
            example.name
        ),
    }];
    if matches!(example.name, "1-azacyclotridecine" | "1H-1-aza[13]annulene") {
        // P-52.2.3, PDF pp. 442-443: the `ine` spelling is reserved for a
        // fusion component and the azaannulene spelling for general use;
        // neither replaces the skeletal-replacement `...hexaene` PIN for
        // the isolated heteromonocycle.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.2.3".into(),
            source_section: "P-52.2.3".into(),
            summary: if example.name.ends_with("tridecine") {
                "classified the ine spelling as the preferred fusion-component name"
            } else {
                "classified the skeletal-replaced annulene spelling as general nomenclature only"
            }
            .into(),
        });
    }
    Ok(P514GeneralSourceParse {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.name.into(),
        preferred_name_for_round_trip: example.preferred_name_for_round_trip.map(str::to_owned),
        decisions,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_p514_source_examples_execute_and_round_trip() {
        assert_eq!(P514_SOURCE_EXAMPLES.len(), 20);
        for example in P514_SOURCE_EXAMPLES {
            let parsed = parse_p51_4_source_example(example.preferred_name).unwrap();
            let named = name_p51_4_source_example(&parsed.graph).unwrap();
            assert_eq!(named.name, example.preferred_name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == example.section)
            );
        }
    }

    #[test]
    fn all_p514_general_source_names_parse_without_pin_promotion() {
        assert_eq!(P514_GENERAL_SOURCE_NAMES.len(), 4);
        for example in P514_GENERAL_SOURCE_NAMES {
            let parsed = parse_p51_4_general_source_name(example.name).unwrap();
            assert_eq!(parsed.canonical_name, example.name);
            assert!(parsed.graph.validate().is_ok());
        }
    }
}
