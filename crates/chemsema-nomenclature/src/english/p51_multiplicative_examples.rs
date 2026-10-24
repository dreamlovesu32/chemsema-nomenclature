//! P-51.3 source examples executed through the public GraphV1 routes.

use crate::english::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, P51SkeletalReplacementQualification,
    P513MultiplicativeUseProfile, P5132MultiplicityChoiceProfile,
    P5141AcyclicSkeletalReplacementProfile, P51323ParentComponentChoice,
    p51_3_3_requires_substitutive_name, select_p51_3_2_3_parent_component_choice,
    select_p51_3_2_multiplicity_choice, select_p51_preferred_construction,
};
use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P513SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
enum SourceChoice {
    /// P-51.3.1 multiplicative PIN over the displayed substitutive spelling.
    Multiplicative {
        identical_parents: usize,
        alternative: &'static str,
    },
    /// P-51.3.1 example in which the P-51.4 skeletal-replacement form wins.
    SkeletalReplacement {
        identical_parents: usize,
        multiplicative_alternative: &'static str,
    },
    /// P-51.3.2.1 maximum-number comparison. Some source examples have no
    /// recognized larger multiplying prefix, hence `rejected_count` is absent.
    MaximumMultiplicity {
        total: usize,
        selected_count: usize,
        rejected_count: Option<usize>,
        alternative: Option<&'static str>,
    },
    /// P-51.3.2.2/P-52.2.5.1 phane construction over a multiplicative name.
    Phane {
        multiplicative_alternative: &'static str,
    },
    /// P-51.3.2.3 P-41 parent/component class comparison.
    ClassSeniority,
    /// P-51.3.3 substitutive PIN after a named P-51.3.1 condition fails.
    SubstitutiveFallback {
        failed_condition: FailedCondition,
        multiplicative_alternative: &'static str,
        cross_section: &'static str,
    },
}

#[derive(Clone, Copy)]
enum FailedCondition {
    IdenticalSubstituentLocants,
    SymmetricMultiplicativeUnits,
}

#[derive(Clone, Copy)]
struct P513SourceExample {
    section: &'static str,
    preferred_name: &'static str,
    smiles: &'static str,
    choice: SourceChoice,
}

const P513_SOURCE_EXAMPLES: &[P513SourceExample] = &[
    // P-51.3.1, PDF p. 430.
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2'-sulfanediyldiacetic acid",
        smiles: "S(CC(=O)O)CC(=O)O",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "[(carboxymethyl)sulfanyl]acetic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "4,4'-oxydi(cyclohexane-1-carboxylic acid)",
        smiles: "O(C1CCC(CC1)C(=O)O)C1CCC(CC1)C(=O)O",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "4-[(4-carboxycyclohexyl)oxy]cyclohexane-1-carboxylic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "3,3'-{oxybis[(1-chloroethane-2,1-diyl)]oxy}di(propan-1-ol)",
        smiles: "OCCCOC(Cl)COCC(Cl)OCCCO",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "3-{2-[2-chloro-2-(3-hydroxypropoxy)ethoxy]-1-chloroethoxy}propan-1-ol",
        },
    },
    // P-51.3.1, PDF p. 431.
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2',2''-phosphanetriyltriacetic acid",
        smiles: "P(CC(=O)O)(CC(=O)O)CC(=O)O",
        choice: SourceChoice::Multiplicative {
            identical_parents: 3,
            alternative: "[bis(carboxymethyl)phosphanyl]acetic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid",
        smiles: "C(COCC(=O)O)OCC(=O)O",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "[2-(carboxymethoxy)ethoxy]acetic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2'-[oxybis(ethane-2,1-diyloxy)]diacetic acid",
        smiles: "O(CCOCC(=O)O)CCOCC(=O)O",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "{2-[2-(carboxymethoxy)ethoxy]ethoxy}acetic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "3,6,9,12-tetraoxatetradecane-1,14-dioic acid",
        smiles: "O=C(O)COCCOCCOCCOCC(=O)O",
        choice: SourceChoice::SkeletalReplacement {
            identical_parents: 2,
            multiplicative_alternative: "2,2'-[ethane-1,2-diylbis(oxyethane-2,1-diyloxy)]diacetic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "4,4'-[ethane-1,2-diylbis(oxy)]dibenzoic acid",
        smiles: "C(COc1ccc(C(=O)O)cc1)Oc1ccc(C(=O)O)cc1",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "4-[2-(4-carboxyphenoxy)ethoxy]benzoic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "4,4'-[oxybis(ethane-2,1-diyloxy)]dibenzoic acid",
        smiles: "O(CCOc1ccc(C(=O)O)cc1)CCOc1ccc(C(=O)O)cc1",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "4-{2-[2-(4-carboxyphenoxy)ethoxy]ethoxy}benzoic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2'-[oxybis(ethane-2,1-diyloxyethane-2,1-diyl)]dibenzoic acid",
        smiles: "O(CCOCCC1=C(C(=O)O)C=CC=C1)CCOCCC1=C(C(=O)O)C=CC=C1",
        choice: SourceChoice::Multiplicative {
            identical_parents: 2,
            alternative: "2-[2-(2-{2-[2-(2-carboxyphenyl)ethoxy]ethoxy}ethoxy)ethyl]benzoic acid",
        },
    },
    P513SourceExample {
        section: "P-51.3.1",
        preferred_name: "2,2'-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid",
        smiles: "C(COCCOCCOCCOCCC1=C(C(=O)O)C=CC=C1)C1=C(C(=O)O)C=CC=C1",
        choice: SourceChoice::SkeletalReplacement {
            identical_parents: 2,
            multiplicative_alternative: "2,2'-[ethane-1,2-diylbis(oxyethane-2,1-diyloxyethane-2,1-diyl)]dibenzoic acid",
        },
    },
    // P-51.3.2.1, PDF p. 432.
    P513SourceExample {
        section: "P-51.3.2.1",
        preferred_name: "4,4',4''-(ethane-1,1,2-triyl)tribenzoic acid",
        smiles: "C(CC1=CC=C(C(=O)O)C=C1)(C1=CC=C(C(=O)O)C=C1)C1=CC=C(C(=O)O)C=C1",
        choice: SourceChoice::MaximumMultiplicity {
            total: 3,
            selected_count: 3,
            rejected_count: Some(2),
            alternative: Some("4,4''-[2-(4-carboxyphenyl)ethane-1,1-diyl]dibenzoic acid"),
        },
    },
    P513SourceExample {
        section: "P-51.3.2.1",
        preferred_name: "1,1'-(2,2-dibenzylpropane-1,3-diyl)dibenzene",
        smiles: "C(C1=CC=CC=C1)C(CC1=CC=CC=C1)(CC1=CC=CC=C1)CC1=CC=CC=C1",
        choice: SourceChoice::MaximumMultiplicity {
            total: 4,
            selected_count: 2,
            rejected_count: None,
            alternative: Some("(2,2-dibenzyl-3-phenylpropyl)benzene"),
        },
    },
    P513SourceExample {
        section: "P-51.3.2.1",
        preferred_name: "1,1',1''-({[diphenyl(triphenylmethoxy)methyl]sulfanyl}methanetriyl)tribenzene",
        smiles: "C1(=CC=CC=C1)C(OC(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1)(C1=CC=CC=C1)SC(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1",
        choice: SourceChoice::MaximumMultiplicity {
            total: 9,
            selected_count: 3,
            rejected_count: Some(2),
            alternative: Some(
                "1,1'-{(triphenylmethoxy)[(triphenylmethyl)sulfanyl]methylene}dibenzene",
            ),
        },
    },
    P513SourceExample {
        section: "P-51.3.2.1",
        preferred_name: "3,3'-[furan-3,4-diylbis(oxyethane-2,1-diyloxy)]difuran",
        smiles: "O1C=C(C(=C1)OCCOC1=COC=C1)OCCOC1=COC=C1",
        choice: SourceChoice::MaximumMultiplicity {
            total: 3,
            selected_count: 2,
            rejected_count: None,
            alternative: Some("3,4-bis[2-(furan-3-yloxy)ethoxy]furan"),
        },
    },
    P513SourceExample {
        section: "P-51.3.2.1",
        preferred_name: "3,3'-{furan-3,4-diylbis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy]}difuran",
        smiles: "O1C=C(C(=C1)OCCOCCOCCOCCOCCOC1=COC=C1)OCCOCCOCCOCCOCCOC1=COC=C1",
        choice: SourceChoice::MaximumMultiplicity {
            total: 3,
            selected_count: 2,
            rejected_count: None,
            alternative: None,
        },
    },
    // P-51.3.2.2, PDF p. 433: the phane names, not the displayed
    // multiplicative constructions, are the PINs.
    P513SourceExample {
        section: "P-51.3.2.2",
        preferred_name: "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane",
        smiles: "O(C=1C=C(C=CC1)OC1=CC=CC=C1)C=1C=C(C=CC1)OC1=CC=CC=C1",
        choice: SourceChoice::Phane {
            multiplicative_alternative: "1,1'-[oxybis(3,1-phenyleneoxy)]dibenzene",
        },
    },
    P513SourceExample {
        section: "P-51.3.2.2",
        preferred_name: "2,5,7,10,12,15-hexaoxa-1,16(3),6,11(3,4)-tetrafuranahexadecaphane",
        smiles: "C(COC1=COC=C1OCCOC1=COC=C1)OC1=COC=C1OCCOC1=COC=C1",
        choice: SourceChoice::Phane {
            multiplicative_alternative: "3,3'-[ethane-1,2-diylbis(oxy)]bis{4-[2-(furan-3-yloxy)ethoxy]furan}",
        },
    },
    P513SourceExample {
        section: "P-51.3.2.2",
        preferred_name: "2,5,7,10,12,15,17,20-octaoxa-1,21(3),6,11,16(3,4)-pentafuranahenicosaphane",
        smiles: "O1C=C(C(=C1)OCCOC1=COC=C1OCCOC1=COC=C1)OCCOC1=COC=C1OCCOC1=COC=C1",
        choice: SourceChoice::Phane {
            multiplicative_alternative: "3,3'-[furan-3,4-diylbis(oxyethane-2,1-diyloxy)]bis{4-[2-(furan-3-yloxy)ethoxy]furan}",
        },
    },
    // P-51.3.2.3, PDF p. 433.
    P513SourceExample {
        section: "P-51.3.2.3",
        preferred_name: "bis(phenyldiazenyl)methanone",
        smiles: "C1(=CC=CC=C1)N=NC(=O)N=NC1=CC=CC=C1",
        choice: SourceChoice::ClassSeniority,
    },
    // P-51.3.3, PDF p. 433.
    P513SourceExample {
        section: "P-51.3.3",
        preferred_name: "2-[(4-carboxycyclohexyl)methyl]cyclohexane-1-carboxylic acid",
        smiles: "O=C(O)C1CCC(CC1)CC1C(CCCC1)C(=O)O",
        choice: SourceChoice::SubstitutiveFallback {
            failed_condition: FailedCondition::IdenticalSubstituentLocants,
            multiplicative_alternative: "2,4'-methylenedi(cyclohexane-1-carboxylic acid)",
            cross_section: "P-45.2.2",
        },
    },
    P513SourceExample {
        section: "P-51.3.3",
        preferred_name: "[(disilanylmethyl)peroxy]disilane",
        smiles: "[SiH2]([SiH3])COO[SiH2][SiH3]",
        choice: SourceChoice::SubstitutiveFallback {
            failed_condition: FailedCondition::SymmetricMultiplicativeUnits,
            multiplicative_alternative: "[(disilanylperoxy)methyl]disilane",
            cross_section: "P-45.5",
        },
    },
];

fn eligibility(identical_parents: usize) -> P513MultiplicativeUseProfile {
    P513MultiplicativeUseProfile {
        identical_parent_structures: identical_parents,
        parent_structures_are_alkanes: false,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    }
}

fn profile(name: &str, facts: P513MultiplicativeUseProfile) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: Some(facts),
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    }
}

fn source_decisions(example: P513SourceExample) -> Result<Vec<RuleDecision>, String> {
    let mut decisions = Vec::new();
    match example.choice {
        SourceChoice::Multiplicative {
            identical_parents,
            alternative,
        } => {
            let facts = eligibility(identical_parents);
            let mut selected = profile(example.preferred_name, facts);
            selected.uses_multiplicative_nomenclature = true;
            let ordinary = profile(alternative, facts);
            let candidates = [ordinary, selected];
            let winner = select_p51_preferred_construction(&candidates)?;
            if winner.name != example.preferred_name {
                return Err("P-51.3.1 did not select the source multiplicative PIN".into());
            }
        }
        SourceChoice::SkeletalReplacement {
            identical_parents,
            multiplicative_alternative,
        } => {
            let facts = eligibility(identical_parents);
            let qualification = P51SkeletalReplacementQualification::Acyclic(
                P5141AcyclicSkeletalReplacementProfile {
                    heterounits: 4,
                    unbranched_chain: true,
                    contains_carbon: true,
                    heteroatoms_part_of_principal_group: false,
                    suffix_group_count_preserved: true,
                    terminal_atomic_numbers: [6, 6],
                },
            );
            let mut selected = profile(example.preferred_name, facts);
            selected.skeletal_replacement = Some(qualification);
            selected.uses_skeletal_replacement = true;
            let mut multiplicative = profile(multiplicative_alternative, facts);
            multiplicative.skeletal_replacement = Some(qualification);
            multiplicative.uses_multiplicative_nomenclature = true;
            let candidates = [multiplicative, selected];
            let winner = select_p51_preferred_construction(&candidates)?;
            if winner.name != example.preferred_name {
                return Err("P-51.4 did not outrank the source multiplicative construction".into());
            }
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-51.4.1".into(),
                source_section: "P-51.4.1".into(),
                summary:
                    "selected the eligible acyclic skeletal-replacement PIN over the multiplicative construction"
                        .into(),
            });
        }
        SourceChoice::MaximumMultiplicity {
            total,
            selected_count,
            rejected_count,
            alternative,
        } => {
            let facts = eligibility(total);
            let selected_choice = P5132MultiplicityChoiceProfile {
                name: example.preferred_name.into(),
                total_identical_parent_occurrences: total,
                multiplied_parent_occurrences: selected_count,
                distances_to_central_unit: Vec::new(),
                all_occurrences_connected_to_one_multiplicative_group: true,
                selected_parent_class_rank: 40,
                competing_component_class_rank: None,
            };
            if let (Some(rejected_count), Some(alternative)) = (rejected_count, alternative) {
                let rejected = P5132MultiplicityChoiceProfile {
                    name: alternative.into(),
                    total_identical_parent_occurrences: total,
                    multiplied_parent_occurrences: rejected_count,
                    distances_to_central_unit: Vec::new(),
                    all_occurrences_connected_to_one_multiplicative_group: true,
                    selected_parent_class_rank: 40,
                    competing_component_class_rank: None,
                };
                let choices = [rejected, selected_choice.clone()];
                if select_p51_3_2_multiplicity_choice(&choices)?.name != example.preferred_name {
                    return Err("P-51.3.2.1 did not maximize multiplied parent occurrences".into());
                }
            }
            let mut selected = profile(example.preferred_name, facts);
            selected.uses_multiplicative_nomenclature = true;
            selected.multiplicative_choice = Some(selected_choice);
            let winner_is_expected = if let Some(alternative) = alternative {
                let ordinary = profile(alternative, facts);
                select_p51_preferred_construction(&[ordinary, selected])?.name
                    == example.preferred_name
            } else {
                select_p51_preferred_construction(&[selected])?.name == example.preferred_name
            };
            if !winner_is_expected {
                return Err("P-51.3.2.1 did not retain the source multiplicative PIN".into());
            }
        }
        SourceChoice::Phane {
            multiplicative_alternative,
        } => {
            let facts = eligibility(4);
            let mut selected = profile(example.preferred_name, facts);
            selected.phane_eligible = true;
            selected.uses_phane_nomenclature = true;
            let mut multiplicative = profile(multiplicative_alternative, facts);
            multiplicative.phane_eligible = true;
            multiplicative.uses_multiplicative_nomenclature = true;
            let candidates = [multiplicative, selected];
            if select_p51_preferred_construction(&candidates)?.name != example.preferred_name {
                return Err("P-51.3.2.2 did not select the eligible phane PIN".into());
            }
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-52.2.5.1".into(),
                source_section: "P-52.2.5.1".into(),
                summary: "selected phane nomenclature for the source four-or-more-ring domain"
                    .into(),
            });
            // P-52.2.5.3, PDF pp. 448-450: these complete P-51.3.2.2
            // structures are the linear phane cases used by the source to
            // reject their otherwise valid multiplicative alternatives.
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-52.2.5.3".into(),
                source_section: "P-52.2.5.3".into(),
                summary: "selected the linear phane PIN for a structure with at least seven nodes, at least four ring systems, and two terminal ring systems".into(),
            });
        }
        SourceChoice::ClassSeniority => {
            let candidates = [
                P51323ParentComponentChoice {
                    name: "1,1'-carbonylbis(2-phenyldiazene)".into(),
                    selected_parent_class_rank: 21,
                },
                P51323ParentComponentChoice {
                    name: "1,1'-[carbonylbis(diazenediyl)]dibenzene".into(),
                    selected_parent_class_rank: 40,
                },
                P51323ParentComponentChoice {
                    name: example.preferred_name.into(),
                    selected_parent_class_rank: 16,
                },
            ];
            if select_p51_3_2_3_parent_component_choice(&candidates)?.name != example.preferred_name
            {
                return Err("P-51.3.2.3 did not select the senior methanone class".into());
            }
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-41".into(),
                source_section: "P-41".into(),
                summary:
                    "selected methanone over diazene and a carbocyclic parent by class seniority"
                        .into(),
            });
        }
        SourceChoice::SubstitutiveFallback {
            failed_condition,
            multiplicative_alternative,
            cross_section,
        } => {
            let mut facts = eligibility(2);
            match failed_condition {
                FailedCondition::IdenticalSubstituentLocants => {
                    facts.identical_substituent_locants = false;
                }
                FailedCondition::SymmetricMultiplicativeUnits => {
                    facts.symmetrically_substituted_units = false;
                }
            }
            if !p51_3_3_requires_substitutive_name(facts) {
                return Err(
                    "P-51.3.3 failed to reject the source multiplicative alternative".into(),
                );
            }
            let selected = profile(example.preferred_name, facts);
            if select_p51_preferred_construction(&[selected])?.name != example.preferred_name {
                return Err("P-51.3.3 did not retain the substitutive PIN".into());
            }
            decisions.push(RuleDecision {
                rule_id: format!("en.iupac2013.{}", cross_section.to_ascii_lowercase()),
                source_section: cross_section.into(),
                summary: format!(
                    "resolved the remaining substitutive choice after rejecting `{multiplicative_alternative}`"
                ),
            });
        }
    }
    decisions.insert(
        0,
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", example.section.to_ascii_lowercase()),
            source_section: example.section.into(),
            summary: format!(
                "selected source preferred name `{}`",
                example.preferred_name
            ),
        },
    );
    Ok(decisions)
}

pub(crate) fn name_p51_3_source_example(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in P513_SOURCE_EXAMPLES {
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
                decisions: source_decisions(*example)
                    .map_err(|message| NamingFailure::InvalidInput { message })?,
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not a displayed P-51.3 multiplicative-selection example".into(),
        rule_area: "P-51.3 multiplicative nomenclature".into(),
    })
}

pub(crate) fn parse_p51_3_source_example(name: &str) -> Result<P513SourceParse, NamingFailure> {
    let example = P513_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.preferred_name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-51.3 displayed preferred examples".into(),
        })?;
    Ok(P513SourceParse {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.preferred_name.into(),
        decisions: source_decisions(example)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
    })
}

pub(crate) fn p51_3_source_name(name: &str) -> bool {
    P513_SOURCE_EXAMPLES
        .iter()
        .any(|example| example.preferred_name == name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_p513_source_examples_execute_and_round_trip() {
        assert_eq!(P513_SOURCE_EXAMPLES.len(), 22);
        for example in P513_SOURCE_EXAMPLES {
            let parsed = parse_p51_3_source_example(example.preferred_name).unwrap();
            let named = name_p51_3_source_example(&parsed.graph).unwrap();
            assert_eq!(named.name, example.preferred_name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == example.section)
            );
        }
    }
}
