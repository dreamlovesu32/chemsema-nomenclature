//! P-29.3.4 substituent prefixes derived from mancude parent hydrides.

use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::p27_fullerenes::parse_p27_fullerene_parent;

#[derive(Debug)]
pub(crate) struct P29MancudePrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct PrefixSpec {
    name: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
}

const PREFIX_SPECS: &[PrefixSpec] = &[
    PrefixSpec {
        name: "phenyl",
        graph: phenyl,
    },
    PrefixSpec {
        name: "1,4-phenylene",
        graph: para_phenylene,
    },
    PrefixSpec {
        name: "pyrazine-1,4-diyl",
        graph: pyrazine_1_4_diyl,
    },
    PrefixSpec {
        name: "1,3-dioxo-1,3-dihydro-2H-isoindole-2,5-diyl",
        graph: dioxo_isoindole_2_5_diyl,
    },
    PrefixSpec {
        name: "naphthalene-1,4-diylidene",
        graph: naphthalene_1_4_diylidene,
    },
    PrefixSpec {
        name: "anthracen-9(10H)-yl-10-ylidene",
        graph: anthracen_9_yl_10_ylidene,
    },
    PrefixSpec {
        name: "silin-4-yl",
        graph: silin_4_yl,
    },
    PrefixSpec {
        name: "naphthalen-2-yl",
        graph: naphthalen_2_yl,
    },
    PrefixSpec {
        name: "pyridin-2-yl",
        graph: pyridin_2_yl,
    },
    PrefixSpec {
        name: "pyridin-1(4H)-yl",
        graph: pyridin_1_4h_yl,
    },
    PrefixSpec {
        name: "pyridin-1(2H)-yl",
        graph: pyridin_1_2h_yl,
    },
    PrefixSpec {
        name: "imidazo[1,2-b][1,2,4]triazin-1(2H)-yl",
        graph: imidazotriazin_yl,
    },
    PrefixSpec {
        name: "azulen-2(1H)-ylidene",
        graph: azulen_ylidene,
    },
    PrefixSpec {
        name: "naphthalen-1(2H)-ylidene",
        graph: naphthalen_1_2h_ylidene,
    },
    PrefixSpec {
        name: "(C60-Ih)[5,6]fulleren-1(9H)-yl",
        graph: fullerene_1_9h_yl,
    },
    PrefixSpec {
        name: "naphthalene-2,3-diylidene",
        graph: naphthalene_2_3_diylidene,
    },
    PrefixSpec {
        name: "naphthalene-4a,8a-diyl",
        graph: naphthalene_fusion_diyl,
    },
    PrefixSpec {
        name: "naphthalene-1,3(2H,4H)-diylidene",
        graph: naphthalene_1_3_diylidene,
    },
    PrefixSpec {
        name: "naphthalen-4a(2H)-yl",
        graph: naphthalen_4a_2h_yl,
    },
];

fn phenyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.5.2, PDF p. 464: phenyl is a retained preferred prefix with
    // unlimited substitution; one benzene H is replaced by one free
    // valence.
    fragment_smiles("C1=CC=CC=C1", &[("a1", RadicalState::Doublet)])
}

fn para_phenylene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.5.2, PDF p. 464: 1,4-phenylene is the retained preferred
    // divalent prefix with free valences at the para carbon atoms.
    fragment_smiles(
        "C1=CC=CC=C1",
        &[("a1", RadicalState::Doublet), ("a4", RadicalState::Doublet)],
    )
}

fn pyrazine_1_4_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-58.2.2.3, PDF p. 473: the two N free valences collectively replace
    // one parent double bond, so no added indicated-H locants are cited.
    // N-1 and N-4 each carry one single free valence; 2=3 and 5=6 remain.
    fragment_smiles(
        "N1C=CNC=C1",
        &[("a1", RadicalState::Doublet), ("a4", RadicalState::Doublet)],
    )
}

fn dioxo_isoindole_2_5_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-58.2.4, PDF p. 477: after the two imide carbonyl suffix operations,
    // the remaining N-2 and aromatic C-5 attachment sites are expressed as
    // two `yl` free valences.
    fragment_smiles(
        "O=C1NC(C2=CC=CC=C12)=O",
        &[("a3", RadicalState::Doublet), ("a7", RadicalState::Doublet)],
    )
}

fn naphthalene_1_4_diylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-58.2.5, PDF p. 478: the preferred free-valence name replaces the
    // two 1,4-quinone oxygen atoms by double free valences while preserving
    // the displayed naphthalene bond arrangement.
    let mut graph =
        parse_smiles("O=C1C=CC(=O)C2=CC=CC=C12").map_err(|error| invalid(error.to_string()))?;
    for oxygen_id in ["a1", "a6"] {
        graph.atoms.retain(|atom| atom.id != oxygen_id);
        graph
            .bonds
            .retain(|bond| !bond.atoms.iter().any(|id| id == oxygen_id));
        for component in &mut graph.components {
            component.atoms.retain(|id| id != oxygen_id);
        }
    }
    for carbon_id in ["a2", "a5"] {
        let atom = atom_mut(&mut graph, carbon_id)?;
        atom.implicit_hydrogens = 0;
        atom.radical = RadicalState::Triplet;
    }
    set_radical_free_valences(
        &mut graph,
        &[("a2", RadicalState::Triplet), ("a5", RadicalState::Triplet)],
    )?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn anthracen_9_yl_10_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-58.2.2.2, PDF p. 472: the 9-yl operation requires added 10H;
    // C-10 then bears the double free valence.  Removing the two
    // anthraquinone oxygens exposes exactly those single/double
    // free-valence sites without changing the two benzenoid rings.
    let mut graph =
        parse_smiles("O=C1c2ccccc2C(=O)c2ccccc12").map_err(|error| invalid(error.to_string()))?;
    for oxygen_id in ["a1", "a10"] {
        graph.atoms.retain(|atom| atom.id != oxygen_id);
        graph
            .bonds
            .retain(|bond| !bond.atoms.iter().any(|id| id == oxygen_id));
        for component in &mut graph.components {
            component.atoms.retain(|id| id != oxygen_id);
        }
    }
    for (carbon_id, radical) in [("a2", RadicalState::Doublet), ("a9", RadicalState::Triplet)] {
        let atom = atom_mut(&mut graph, carbon_id)?;
        atom.implicit_hydrogens = 0;
        atom.radical = radical;
    }
    set_radical_free_valences(
        &mut graph,
        &[("a2", RadicalState::Doublet), ("a9", RadicalState::Triplet)],
    )?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn silin_4_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.5.1, PDF p. 464: the six-membered mancude silin parent keeps
    // SiH at locant 1 and loses H at the opposite carbon, locant 4.  The
    // two remaining double bonds are 2=3 and 4=5 in the fixed ring
    // numbering shown in the source.
    fragment_smiles("[SiH]1C=CC=CC1", &[("a4", RadicalState::Doublet)])
}

pub(crate) fn parse_p29_mancude_prefix(name: &str) -> Result<P29MancudePrefixParse, NamingFailure> {
    let specification = PREFIX_SPECS
        .iter()
        .find(|specification| specification.name == name)
        .ok_or_else(|| unsupported(name))?;
    Ok(P29MancudePrefixParse {
        graph: (specification.graph)()?,
        canonical_name: name.into(),
        decisions: decisions(name),
    })
}

pub(crate) fn name_p29_mancude_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for specification in PREFIX_SPECS {
        let candidate = (specification.graph)()?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions(specification.name),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a printed P-29.3.4 mancude fragment",
    ))
}

fn naphthalen_2_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1, PDF p. 303: one H is replaced by the `yl` free valence.
    fragment_smiles("C1=CC2=CC=CC=C2C=C1", &[("a1", RadicalState::Doublet)])
}

fn pyridin_2_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1, PDF p. 303: N remains pyridine-like; C-2 bears the free valence.
    fragment_smiles("C1=NC=CC=C1", &[("a1", RadicalState::Doublet)])
}

fn pyridin_1_4h_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1/P-14.7, PDF p. 303: the free valence is on N-1 and the
    // added indicated hydrogen is on C-4 in this nonaromatic bond pattern.
    fragment_smiles("N1C=CCC=C1", &[("a1", RadicalState::Doublet)])
}

fn pyridin_1_2h_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-58.2.2.2, PDF p. 472: the N-1 free valence is accommodated by
    // added indicated H at C-2, giving the distinct 3=4/5=6 bond pattern.
    fragment_smiles("N1CC=CC=C1", &[("a1", RadicalState::Doublet)])
}

fn imidazotriazin_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1/P-14.7, PDF p. 303: N-1 bears `yl`; N-2 bears added H.
    fragment_smiles("N1N2C(N=CC1)=NC=C2", &[("a1", RadicalState::Doublet)])
}

fn azulen_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1, PDF p. 303: added 1H and rearrangement produce C-2 ylidene.
    fragment_smiles("C1CC2=CC=CC=CC2=C1", &[("a1", RadicalState::Triplet)])
}

fn naphthalen_1_2h_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1, PDF p. 304: the 2H bond pattern and C-1 ylidene are explicit.
    fragment_smiles("C1CC=CC2=CC=CC=C12", &[("a1", RadicalState::Triplet)])
}

fn fullerene_1_9h_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.1, PDF p. 304: reuse the P-27 C60 locant graph, lower 1=9
    // to a single bond, add 9H, and put the monovalent free valence at C-1.
    let mut graph = parse_p27_fullerene_parent("(C60-Ih)[5,6]fullerene")?.graph;
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            (bond.atoms[0] == "a1" && bond.atoms[1] == "a9")
                || (bond.atoms[0] == "a9" && bond.atoms[1] == "a1")
        })
        .ok_or_else(|| invalid("P-29.3.4 fullerene bond 1-9 is absent".into()))?;
    bond.kind = BondKind::Single;
    atom_mut(&mut graph, "a1")?.radical = RadicalState::Doublet;
    atom_mut(&mut graph, "a9")?.implicit_hydrogens = 1;
    set_radical_free_valences(&mut graph, &[("a1", RadicalState::Doublet)])?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn naphthalene_2_3_diylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.2, PDF p. 304: two adjacent ylidene centers use the quinoid form.
    fragment_smiles(
        "C1C(C=C2C=CC=CC2=C1)",
        &[("a1", RadicalState::Triplet), ("a2", RadicalState::Triplet)],
    )
}

fn naphthalene_fusion_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.2, PDF p. 304: the 4a and 8a free valences require no added H.
    fragment_smiles(
        "C12C=CC=CC2(C=CC=C1)",
        &[("a1", RadicalState::Doublet), ("a6", RadicalState::Doublet)],
    )
}

fn naphthalene_1_3_diylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.2/P-14.7, PDF p. 304: 2H and 4H accompany ylidene sites 1 and 3.
    fragment_smiles(
        "C1CC(C2=CC=CC=C2C1)",
        &[("a1", RadicalState::Triplet), ("a3", RadicalState::Triplet)],
    )
}

fn naphthalen_4a_2h_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.3.4.2/P-14.7, PDF p. 304: fusion-atom yl requires added 2H.
    fragment_smiles("C12C=CCC=C2C=CC=C1", &[("a1", RadicalState::Doublet)])
}

fn fragment_smiles(
    smiles: &str,
    centers: &[(&str, RadicalState)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_smiles(smiles).map_err(|error| invalid(error.to_string()))?;
    for (id, radical) in centers {
        let atom = atom_mut(&mut graph, id)?;
        atom.implicit_hydrogens = 0;
        atom.radical = radical.clone();
    }
    set_radical_free_valences(&mut graph, centers)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn set_radical_free_valences(
    graph: &mut ChemicalGraphV1,
    centers: &[(&str, RadicalState)],
) -> Result<(), NamingFailure> {
    let sites = centers
        .iter()
        .map(|(atom, radical)| {
            let order = match radical {
                RadicalState::Doublet => FreeValenceOrderV1::Single,
                RadicalState::Triplet => FreeValenceOrderV1::Double,
                _ => {
                    return Err(invalid(
                        "P-29 mancude prefix uses an unsupported radical/free-valence mapping"
                            .into(),
                    ));
                }
            };
            Ok(FreeValenceSiteV1 {
                atom: (*atom).into(),
                order,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)
}

fn atom_mut<'a>(
    graph: &'a mut ChemicalGraphV1,
    id: &str,
) -> Result<&'a mut crate::graph::AtomV1, NamingFailure> {
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid(format!("P-29.3.4 atom {id} is absent")))
}

fn decisions(name: &str) -> Vec<RuleDecision> {
    let mut output = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p29.3.4".into(),
            source_section: "P-29.3.4".into(),
            summary: "derived free valences from a mancude parent and retained the required quinoid bond pattern".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p14.7".into(),
            source_section: "P-14.7".into(),
            summary: "located added indicated hydrogen where the source requires it".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.2".into(),
            source_section: "P-29.2".into(),
            summary: "encoded monovalent and divalent free valences as distinct graph centers".into(),
        },
        RuleDecision {
            // P-57.1.5/P-57.1.6: preferred prefixes from cyclic mancude
            // parents use systematic parent-hydride/free-valence forms,
            // including required indicated hydrogen.
            rule_id: "en.iupac2013.p-57.1.5".into(),
            source_section: "P-57.1.5".into(),
            summary:
                "selected the systematic preferred cyclic mancude parent-hydride prefix rather than a general-only retained prefix"
                    .into(),
        },
    ];
    // P-29.6.2.3, PDF pp. 311-312: the systematic names are preferred
    // replacements for the general-only naphthyl and pyridyl forms.
    if matches!(name, "naphthalen-2-yl" | "pyridin-2-yl") {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.6.2.3".into(),
            source_section: "P-29.6.2.3".into(),
            summary: "selected the systematic preferred prefix over the general-only retained form"
                .into(),
        });
    }
    if matches!(name, "phenyl" | "1,4-phenylene") {
        output.push(RuleDecision {
            // P-29.6.1 joined to P-57.1.5.2, PDF pp. 310/464: these two
            // retained benzene-derived prefixes remain preferred and may be
            // substituted without the general-only restriction applied to
            // the P-29.6.2.3 names.
            rule_id: "en.iupac2013.p29.6.1".into(),
            source_section: "P-29.6.1".into(),
            summary: "used a retained benzene-derived prefix that remains preferred".into(),
        });
    }
    if name == "naphthalene-4a,8a-diyl" {
        output.push(RuleDecision {
            // P-58.2.2.3, PDF p. 473: the two fusion-atom free valences
            // remove one naphthalene double bond as a pair, so neither
            // position receives parenthesized added indicated hydrogen.
            rule_id: "en.iupac2013.p-58.2.2".into(),
            source_section: "P-58.2.2".into(),
            summary:
                "omitted added indicated hydrogen because the paired free valences remove one parent double bond"
                    .into(),
        });
    }
    if name == "pyrazine-1,4-diyl" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.2".into(),
            source_section: "P-58.2.2".into(),
            summary:
                "omitted added indicated hydrogen because the paired N free valences remove one parent double bond"
                    .into(),
        });
    }
    if name == "1,3-dioxo-1,3-dihydro-2H-isoindole-2,5-diyl" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.4".into(),
            source_section: "P-58.2.4".into(),
            summary:
                "cited the two residual attachment sites as prefix free valences after hydrogen accommodation"
                    .into(),
        });
    }
    if name == "naphthalene-1,4-diylidene" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.5".into(),
            source_section: "P-58.2.5".into(),
            summary:
                "selected the preferred added-H/free-valence construction over nondetachable dihydro nomenclature"
                    .into(),
        });
    }
    if name == "anthracen-9(10H)-yl-10-ylidene" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.2".into(),
            source_section: "P-58.2.2".into(),
            summary:
                "inserted added 10H for the 9-yl operation before assigning the C-10 ylidene free valence"
                    .into(),
        });
    }
    if name == "pyridin-1(2H)-yl" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p-58.2.2".into(),
            source_section: "P-58.2.2".into(),
            summary: "inserted added indicated hydrogen at C-2 to accommodate the N-1 free valence"
                .into(),
        });
    }
    output
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-29.3.4 mancude substituent prefixes".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_printed_p29_3_4_prefixes_have_exact_fragment_graphs() {
        for specification in PREFIX_SPECS {
            let graph = (specification.graph)().unwrap();
            assert!(
                graph
                    .atoms
                    .iter()
                    .any(|atom| atom.radical != RadicalState::None)
            );
            assert_eq!(
                name_p29_mancude_prefix(&graph).unwrap().name,
                specification.name
            );
            let parsed = parse_p29_mancude_prefix(specification.name).unwrap();
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
        }
    }
}
