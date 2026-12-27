//! P-51.5 displayed conjunctive-versus-substitutive choices.

use crate::english::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, P513MultiplicativeUseProfile,
    select_p51_preferred_construction,
};
use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P515SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct P515SourceExample {
    preferred_name: &'static str,
    conjunctive_name: &'static str,
    smiles: &'static str,
    uses_multiplicative_pin: bool,
    cross_section: Option<&'static str>,
}

const P515_SOURCE_EXAMPLES: &[P515SourceExample] = &[
    // P-51.5, PDF pp. 437-438.
    #[cfg(test)]
    P515SourceExample {
        preferred_name: "2,2'-(naphthalene-2,3-diyl)diacetic acid",
        conjunctive_name: "naphthalene-2,3-diacetic acid",
        smiles: "C1=C(C(=CC2=CC=CC=C12)CC(=O)O)CC(=O)O",
        uses_multiplicative_pin: true,
        cross_section: None,
    },
    #[cfg(test)]
    P515SourceExample {
        preferred_name: "2,2',2''-(benzene-1,3,5-triyl)triacetic acid",
        conjunctive_name: "benzene-1,3,5-triacetic acid",
        smiles: "C1(=CC(=CC(=C1)CC(=O)O)CC(=O)O)CC(=O)O",
        uses_multiplicative_pin: true,
        cross_section: None,
    },
    P515SourceExample {
        preferred_name: "[2-(3-hydroxypropyl)quinolin-3-yl]acetic acid",
        conjunctive_name: "2-(3-hydroxypropyl)quinoline-3-acetic acid",
        smiles: "OCCCC1=NC2=CC=CC=C2C=C1CC(=O)O",
        uses_multiplicative_pin: false,
        cross_section: Some("P-41"),
    },
    P515SourceExample {
        preferred_name: "3-[2,3-bis(carboxymethyl)naphthalen-1-yl]propanoic acid",
        conjunctive_name: "1-(2-carboxyethyl)naphthalene-2,3-diacetic acid",
        smiles: "O=C(O)CC1=C(C2=CC=CC=C2C=C1CC(=O)O)CCC(=O)O",
        uses_multiplicative_pin: false,
        cross_section: None,
    },
];

fn multiplicative_facts(count: usize) -> P513MultiplicativeUseProfile {
    P513MultiplicativeUseProfile {
        identical_parent_structures: count,
        parent_structures_are_alkanes: false,
        identical_linking_bonds: true,
        symmetrically_substituted_units: true,
        identical_substituent_locants: true,
        identical_configurations: true,
    }
}

pub(super) fn profile(
    name: &str,
    base: P51BaseNomenclature,
    multiplicative: Option<P513MultiplicativeUseProfile>,
    uses_multiplicative: bool,
) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative,
        uses_multiplicative_nomenclature: uses_multiplicative,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    }
}

fn decisions(example: P515SourceExample) -> Result<Vec<RuleDecision>, String> {
    let multiplicative = example.uses_multiplicative_pin.then(|| {
        let count = if example.preferred_name.contains("triacetic") {
            3
        } else {
            2
        };
        multiplicative_facts(count)
    });
    let preferred = profile(
        example.preferred_name,
        P51BaseNomenclature::Substitutive,
        multiplicative,
        example.uses_multiplicative_pin,
    );
    let conjunctive = profile(
        example.conjunctive_name,
        P51BaseNomenclature::Conjunctive,
        multiplicative,
        false,
    );
    if select_p51_preferred_construction(&[conjunctive, preferred])?.name != example.preferred_name
    {
        return Err("P-51.5 did not select the source substitutive-family PIN".into());
    }
    let mut result = vec![RuleDecision {
        rule_id: "en.iupac2013.p-51.5".into(),
        source_section: "P-51.5".into(),
        summary: format!(
            "selected substitutive-family `{}` over conjunctive `{}`",
            example.preferred_name, example.conjunctive_name
        ),
    }];
    if let Some(section) = example.cross_section {
        result.push(RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: "selected carboxylic acid over alcohol by characteristic-group seniority"
                .into(),
        });
    }
    Ok(result)
}

pub(crate) fn name_p51_5_source_example(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in P515_SOURCE_EXAMPLES {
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
        feature: "graph is not a displayed P-51.5 source example".into(),
        rule_area: "P-51.5 conjunctive versus substitutive nomenclature".into(),
    })
}

pub(crate) fn parse_p51_5_source_example(name: &str) -> Result<P515SourceParse, NamingFailure> {
    let example = P515_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.preferred_name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-51.5 displayed preferred examples".into(),
        })?;
    Ok(P515SourceParse {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.preferred_name.into(),
        decisions: decisions(example).map_err(|message| NamingFailure::InvalidInput { message })?,
    })
}

pub(crate) fn p51_5_source_name(name: &str) -> bool {
    P515_SOURCE_EXAMPLES
        .iter()
        .any(|example| example.preferred_name == name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_p515_source_examples_execute_and_round_trip() {
        assert_eq!(P515_SOURCE_EXAMPLES.len(), 4);
        for example in P515_SOURCE_EXAMPLES {
            let parsed = parse_p51_5_source_example(example.preferred_name).unwrap();
            let named = name_p51_5_source_example(&parsed.graph).unwrap();
            assert_eq!(named.name, example.preferred_name);
            assert!(
                named
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section == "P-51.5")
            );
        }
    }
}
