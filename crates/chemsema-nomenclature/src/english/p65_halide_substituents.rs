//! P-65.5.4 acyl halides and pseudohalides in subordinate prefix mode.

use super::p65_acyl_classes::{AcylLeavingClass, TABLE_6_3_CLASSES};
use crate::graph::{
    AtomV1, BondKind, BondV1, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6554ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct SourceExample {
    preferred: &'static str,
    general: Option<&'static str>,
    smiles: &'static str,
    method: u8,
}

// P-65.5.4, PDF pp. 610-611. The last two entries are distinct graphs, not
// alternative names for one graph: Br-CO-CO- versus Br-CO-O-CO-.
const EXAMPLES: &[SourceExample] = &[
    example(
        "3-chloro-3-oxopropanoic acid",
        Some("carbonochloridoylacetic acid"),
        "O=C(O)CC(=O)Cl",
        3,
    ),
    example(
        "2-carbonochloridoylbenzoic acid",
        Some("2-(chlorocarbonyl)benzoic acid"),
        "O=C(O)c1ccccc1C(=O)Cl",
        1,
    ),
    example(
        "2-(cyanosulfonyl)cyclohexane-1-carboxylic acid",
        Some("2-sulfurocyanidoylcyclohexane-1-carboxylic acid"),
        "O=C(O)C1C(S(=O)(=O)C#N)CCCC1",
        2,
    ),
    example(
        "2-carbonocyanidothioylbenzoyl chloride",
        Some("2-(cyanocarbonothioyl)benzoyl chloride"),
        "O=C(Cl)c1ccccc1C(=S)C#N",
        1,
    ),
    example(
        "(4-carbonocyanidothioylphenyl)acetyl isocyanate",
        None,
        "O=C(N=C=O)Cc1ccc(C(=S)C#N)cc1",
        1,
    ),
    example(
        "2-carbonocyanidoyl-5-methylbenzoyl chloride",
        Some("2-(cyanocarbonyl)-5-methylbenzoyl chloride"),
        "O=C(Cl)c1c(C(=O)C#N)ccc(C)c1",
        1,
    ),
    example(
        "4-bromo-3,4-dioxobutanoic acid",
        None,
        "O=C(O)CC(=O)C(=O)Br",
        3,
    ),
    example(
        "3-(carbonobromidoyloxy)-3-oxopropanoic acid",
        None,
        "O=C(O)CC(=O)OC(=O)Br",
        1,
    ),
];

const fn example(
    preferred: &'static str,
    general: Option<&'static str>,
    smiles: &'static str,
    method: u8,
) -> SourceExample {
    SourceExample {
        preferred,
        general,
        smiles,
        method,
    }
}

pub(crate) fn name_p65_5_4_halide_substituent_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_5_4_halide_substituent_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-65.5.4(2), PDF pp. 610-611: a halo or pseudohalo prefix is
    // concatenated with an appropriate divalent acyl group.  `fluorosulfonyl`
    // is the textual example and `cyanosulfonyl` is used in a displayed PIN.
    // Generate the full Table 6.3 family on sulfonyl instead of registering
    // those two spellings as unrelated examples.
    if kind == NameKind::Preferred {
        for class in TABLE_6_3_CLASSES.iter().copied() {
            let candidate = compound_sulfonyl_prefix_graph(class)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                return Ok(result(&format!("{}sulfonyl", class.prefix()), kind, 2));
            }
        }
        // P-65.5.4(1): when the acid-derived prefix itself is defined by
        // P-65.2.1.5, carry that prefix unchanged into subordinate use.
        for prefix in crate::english::p65_2_1_carbonic_group_candidates()? {
            if is_acyl_halide_prefix(&prefix.canonical_name)
                && graph.is_isomorphic_to(&prefix.graph).map_err(invalid)?
            {
                return Ok(result(&prefix.canonical_name, kind, 1));
            }
        }
    }
    for example in EXAMPLES {
        let selected = match kind {
            NameKind::Preferred => Some(example.preferred),
            NameKind::Systematic => example.general,
            NameKind::Retained => None,
        };
        let Some(name) = selected else { continue };
        if graph
            .is_isomorphic_to(&source_graph(example)?)
            .map_err(invalid)?
        {
            return Ok(result(name, kind, example.method));
        }
    }
    Err(unsupported("graph is not a reviewed P-65.5.4 composition"))
}

pub(crate) fn parse_p65_5_4_halide_substituent(
    name: &str,
    kind: NameKind,
) -> Result<P6554ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some(class) = TABLE_6_3_CLASSES
            .iter()
            .copied()
            .find(|class| name == format!("{}sulfonyl", class.prefix()))
        {
            let graph = compound_sulfonyl_prefix_graph(class)?;
            let named = result(name, kind, 2);
            return Ok(P6554ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
            });
        }
        if is_acyl_halide_prefix(name) {
            if let Ok(prefix) = crate::english::parse_p65_2_1_carbonic_group(name) {
                let named = result(&prefix.canonical_name, kind, 1);
                return Ok(P6554ParseResult {
                    graph: prefix.graph,
                    canonical_name: named.name,
                    decisions: named.decisions,
                });
            }
        }
    }
    let example = EXAMPLES
        .iter()
        .find(|example| match kind {
            NameKind::Preferred => example.preferred == name,
            NameKind::Systematic => example.general == Some(name),
            NameKind::Retained => false,
        })
        .ok_or_else(|| unsupported("name is not a reviewed P-65.5.4 composition"))?;
    let graph = source_graph(example)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P6554ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn is_acyl_halide_prefix(name: &str) -> bool {
    TABLE_6_3_CLASSES.iter().any(|class| {
        let stem = class
            .class_word()
            .strip_suffix('e')
            .unwrap_or(class.class_word());
        name.contains(stem)
    })
}

fn compound_sulfonyl_prefix_graph(
    class: AcylLeavingClass,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = class.free_valence_graph()?;
    let topology = graph.free_valence_topology().map_err(invalid)?;
    let proximal = topology
        .sites
        .first()
        .ok_or_else(|| invalid("Table 6.3 prefix has no attachment atom"))?
        .atom
        .clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;

    // P-65.5.4(2): X-S(=O)2- has its remaining free valence on sulfur.
    let sulfur = "p6554-s".to_string();
    let oxygen1 = "p6554-o1".to_string();
    let oxygen2 = "p6554-o2".to_string();
    graph.atoms.extend([
        AtomV1 {
            id: sulfur.clone(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            // The remaining attachment is represented by the typed free-
            // valence topology below; it is not also an unpaired electron.
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: oxygen1.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: oxygen2.clone(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
    ]);
    graph.bonds.extend([
        BondV1 {
            id: "p6554-class".into(),
            atoms: [sulfur.clone(), proximal],
            kind: BondKind::Single,
            dative_direction: None,
        },
        BondV1 {
            id: "p6554-oxo1".into(),
            atoms: [sulfur.clone(), oxygen1.clone()],
            kind: BondKind::Double,
            dative_direction: None,
        },
        BondV1 {
            id: "p6554-oxo2".into(),
            atoms: [sulfur.clone(), oxygen2.clone()],
            kind: BondKind::Double,
            dative_direction: None,
        },
    ]);
    graph
        .components
        .first_mut()
        .ok_or_else(|| invalid("Table 6.3 prefix has no component"))?
        .atoms
        .extend([sulfur.clone(), oxygen1, oxygen2]);
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: sulfur,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn source_graph(example: &SourceExample) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(example.smiles).map_err(invalid)
}

fn result(name: &str, kind: NameKind, method: u8) -> NamingResult {
    let summary = match method {
        1 => {
            "formed a replacement acyl prefix directly from the acid name; this is preferred when the corresponding acid uses the carboxylic-acid suffix"
        }
        2 => {
            "formed a compound prefix from a halo or pseudohalo prefix plus the appropriate divalent acyl group"
        }
        3 => {
            "at an acyclic-chain end, cited the halide or pseudohalide prefix together with oxo or its chalcogen analogue; this chain method is preferred"
        }
        _ => unreachable!(),
    };
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.p65.5.4.prefix-method-{method}"),
        source_section: "P-65.5.4/P-65.1.2.3/P-65.5.2.1".into(),
        summary: summary.into(),
    }];
    if method == 2 && !name.contains([' ', '-', '(', ')']) && name.ends_with("sulfonyl") {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.4.4.1".into(),
            source_section: "P-67.1.4.4.1".into(),
            summary: "used the chalcogen-oxoacid compound prefix selected by P-67.1.4.4.1 while retaining the P-65.5.4 concatenation mechanics".into(),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.5.4 subordinate acyl halides and pseudohalides".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_displayed_methods_and_structural_distinctions_are_bidirectional() {
        for example in EXAMPLES {
            let parsed =
                parse_p65_5_4_halide_substituent(example.preferred, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_4_halide_substituent_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                example.preferred
            );
            if let Some(general) = example.general {
                let parsed =
                    parse_p65_5_4_halide_substituent(general, NameKind::Systematic).unwrap();
                assert_eq!(
                    name_p65_5_4_halide_substituent_systematic(&parsed.graph)
                        .unwrap()
                        .name,
                    general
                );
            }
        }
        let dioxo = source_graph(&EXAMPLES[6]).unwrap();
        let acyloxy = source_graph(&EXAMPLES[7]).unwrap();
        assert!(!dioxo.is_isomorphic_to(&acyloxy).unwrap());
    }

    #[test]
    fn method_two_generates_table_6_3_sulfonyl_prefixes() {
        for class in TABLE_6_3_CLASSES.iter().copied() {
            let name = format!("{}sulfonyl", class.prefix());
            let parsed = parse_p65_5_4_halide_substituent(&name, NameKind::Preferred).unwrap();
            assert_eq!(
                name_p65_5_4_halide_substituent_preferred(&parsed.graph)
                    .unwrap()
                    .name,
                name
            );
            assert_eq!(parsed.graph.free_valence_topology().unwrap().sites.len(), 1);
        }
    }

    #[test]
    fn method_one_reuses_the_acid_derived_prefix_graph() {
        let parsed =
            parse_p65_5_4_halide_substituent("carbonochloridoyl", NameKind::Preferred).unwrap();
        assert_eq!(
            name_p65_5_4_halide_substituent_preferred(&parsed.graph)
                .unwrap()
                .name,
            "carbonochloridoyl"
        );
    }
}
