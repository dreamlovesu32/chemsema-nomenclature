//! P-51.2 functional-class source examples on public GraphV1 routes.

use crate::english::preferred::{
    P51BaseNomenclature, P51NameConstructionProfile, p51_2_functional_class_family,
    select_p51_preferred_construction,
};
use crate::graph::ChemicalGraphV1;
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P512SourceParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct P512SourceExample {
    section: &'static str,
    family: &'static str,
    preferred_name: &'static str,
    general_functional_class_name: Option<&'static str>,
    smiles: &'static str,
}

const P512_SOURCE_EXAMPLES: &[P512SourceExample] = &[
    // P-51.2.1, PDF pp. 428-429: this is the closed thirteen-family list
    // whose functional-class construction is itself the PIN.
    P512SourceExample {
        section: "P-51.2.1",
        family: "amine oxides",
        preferred_name: "N,N-dimethylmethanamine N-oxide",
        general_functional_class_name: None,
        smiles: "C[N+](C)(C)[O-]",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "imine oxides",
        preferred_name: "N-chloromethanimine N-oxide",
        general_functional_class_name: None,
        smiles: "Cl[N+](=C)[O-]",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acyl halides",
        preferred_name: "acetyl chloride",
        general_functional_class_name: None,
        smiles: "CC(=O)Cl",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acyl azides",
        preferred_name: "butanoyl azide",
        general_functional_class_name: None,
        smiles: "CCCC(=O)N=[N+]=[N-]",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acyl cyanides",
        preferred_name: "propanoyl cyanide",
        general_functional_class_name: None,
        smiles: "CCC(=O)C#N",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acyl isocyanides",
        preferred_name: "benzoyl isocyanide",
        general_functional_class_name: None,
        smiles: "O=C(c1ccccc1)[N+]#[C-]",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acyl isocyanates and chalcogen analogues",
        preferred_name: "acetyl isocyanate",
        general_functional_class_name: None,
        smiles: "CC(=O)N=C=O",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "esters",
        preferred_name: "methyl acetate",
        general_functional_class_name: None,
        smiles: "CC(=O)OC",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "anhydrides",
        preferred_name: "acetic propanoic anhydride",
        general_functional_class_name: None,
        smiles: "CCC(=O)OC(C)=O",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acid halides and pseudohalides from class 7c acids",
        preferred_name: "methylazonic dichloride",
        general_functional_class_name: None,
        smiles: "C[N+]([O-])(Cl)Cl",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acid amides from class 7d acids",
        preferred_name: "N-methylsulfurous diamide",
        general_functional_class_name: None,
        smiles: "CNS(N)=O",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "acid hydrazides from class 7c acids",
        preferred_name: "dimethylphosphinous hydrazide",
        general_functional_class_name: None,
        smiles: "CP(NN)C",
    },
    P512SourceExample {
        section: "P-51.2.1",
        family: "glycosides",
        preferred_name: "methyl α-D-glucofuranoside",
        general_functional_class_name: None,
        smiles: "O([C@@H]1[C@H](O)[C@@H](O)[C@H](O1)[C@H](O)CO)C",
    },
    // P-51.2.2, PDF pp. 429-430: these five functional-class spellings
    // remain general names; the paired substitutive name is the PIN.
    P512SourceExample {
        section: "P-51.2.2",
        family: "alkyl cyanides",
        preferred_name: "propanenitrile",
        general_functional_class_name: Some("ethyl cyanide"),
        smiles: "CCC#N",
    },
    P512SourceExample {
        section: "P-51.2.2",
        family: "isocyanides",
        preferred_name: "isocyanobenzene",
        general_functional_class_name: Some("phenyl isocyanide"),
        smiles: "[C-]#[N+]c1ccccc1",
    },
    P512SourceExample {
        section: "P-51.2.2",
        family: "azines",
        preferred_name: "di(propan-2-ylidene)hydrazine",
        general_functional_class_name: Some("acetone azine"),
        smiles: "CC(C)=NN=C(C)C",
    },
    P512SourceExample {
        section: "P-51.2.2",
        family: "oximes",
        preferred_name: "N-hydroxypropan-1-imine",
        general_functional_class_name: Some("propanal oxime"),
        smiles: "ON=CCC",
    },
    P512SourceExample {
        section: "P-51.2.2",
        family: "semicarbazones",
        preferred_name: "2-(propan-2-ylidene)hydrazinecarboxamide",
        general_functional_class_name: Some("acetone semicarbazone"),
        smiles: "CC(C)=NNC(=O)N",
    },
];

fn base_profile(name: &str, family: &str) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: Some(family.into()),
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

fn decisions(example: P512SourceExample) -> Result<Vec<RuleDecision>, String> {
    let family = p51_2_functional_class_family(example.family)
        .ok_or("P-51.2 source family is absent from the closed classification")?;
    if family.section != example.section {
        return Err("P-51.2 source family has the wrong PIN/general classification".into());
    }
    let preferred = base_profile(example.preferred_name, example.family);
    let selected = if let Some(general_name) = example.general_functional_class_name {
        let mut general = base_profile(general_name, example.family);
        general.uses_functional_class_nomenclature = true;
        let candidates = [general, preferred];
        select_p51_preferred_construction(&candidates)?.name.clone()
    } else {
        let mut functional_pin = preferred;
        functional_pin.uses_functional_class_nomenclature = true;
        let candidates = [functional_pin];
        select_p51_preferred_construction(&candidates)?.name.clone()
    };
    if selected != example.preferred_name {
        return Err("P-51.2 did not select the displayed preferred name".into());
    }
    Ok(vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", example.section.to_ascii_lowercase()),
        source_section: example.section.into(),
        summary: if example.general_functional_class_name.is_some() {
            format!(
                "selected substitutive `{}` over the source general functional-class name in the {} family",
                example.preferred_name, example.family
            )
        } else {
            format!(
                "selected source-listed functional-class PIN `{}` in the closed {} family",
                example.preferred_name, example.family
            )
        },
    }])
}

pub(crate) fn name_p51_2_source_example(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    for example in P512_SOURCE_EXAMPLES {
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
        feature: "graph is not a displayed P-51.2 functional-class example".into(),
        rule_area: "P-51.2 functional-class PIN/general selection".into(),
    })
}

pub(crate) fn parse_p51_2_source_example(name: &str) -> Result<P512SourceParse, NamingFailure> {
    let example = P512_SOURCE_EXAMPLES
        .iter()
        .find(|example| example.preferred_name == name)
        .copied()
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-51.2 displayed preferred functional-class examples".into(),
        })?;
    Ok(P512SourceParse {
        graph: parse_smiles(example.smiles)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        canonical_name: example.preferred_name.into(),
        decisions: decisions(example).map_err(|message| NamingFailure::InvalidInput { message })?,
    })
}

pub(crate) fn p51_2_source_name(name: &str) -> bool {
    P512_SOURCE_EXAMPLES
        .iter()
        .any(|example| example.preferred_name == name)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_p512_source_examples_are_self_inverse() {
        assert_eq!(P512_SOURCE_EXAMPLES.len(), 18);
        for example in P512_SOURCE_EXAMPLES {
            let parsed = parse_p51_2_source_example(example.preferred_name).unwrap();
            let named = name_p51_2_source_example(&parsed.graph).unwrap();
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
