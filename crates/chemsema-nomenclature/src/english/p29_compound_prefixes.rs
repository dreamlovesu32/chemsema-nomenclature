//! P-29.1 compound and complex substituent-group definitions.

use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1, RadicalState,
};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::heteromonocycles::parse_retained_heteromonocycle;
use super::p25_fused_parents::{p25_component_graph, parse_p25_fused_parent};
use super::parse_hydrocarbon_name;
use super::polycycles::RetainedVonBaeyerParent;

#[derive(Debug)]
pub(crate) struct P29CompoundPrefixParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

struct PrefixSpec {
    name: &'static str,
    section: &'static str,
    graph: fn() -> Result<ChemicalGraphV1, NamingFailure>,
}

const PREFIX_SPECS: &[PrefixSpec] = &[
    PrefixSpec {
        name: "chloromethyl",
        section: "P-29.1.2",
        graph: chloromethyl,
    },
    PrefixSpec {
        name: "carbonochloridoyl",
        section: "P-29.1.2",
        graph: carbonochloridoyl,
    },
    PrefixSpec {
        name: "(chloroazanediyl)bis(methylene)",
        section: "P-29.1.2",
        graph: chloroazanediyl_bis_methylene,
    },
    PrefixSpec {
        name: "2-bromo-2-(bromomethyl)butyl",
        section: "P-29.1.3",
        graph: dibromo_complex_butyl,
    },
    PrefixSpec {
        name: "oxybis(methylenenitrilo)",
        section: "P-29.1.3",
        graph: oxybis_methylenenitrilo,
    },
    PrefixSpec {
        name: "ethane-1,2-diylbis[oxy(chloromethylene)]",
        section: "P-29.1.3",
        graph: substituted_concatenated_complex,
    },
    PrefixSpec {
        name: "pentan-2-yl",
        section: "P-29.4.1",
        graph: pentan_2_yl,
    },
    PrefixSpec {
        name: "2-methylbutyl",
        section: "P-29.4.1",
        graph: methylbutyl,
    },
    PrefixSpec {
        name: "3-silyltetrasilan-1-yl",
        section: "P-29.4.1",
        graph: silyltetrasilanyl,
    },
    PrefixSpec {
        name: "1-methyltetrasilan-1-yl",
        section: "P-29.4.1",
        graph: methyltetrasilanyl,
    },
    PrefixSpec {
        name: "tert-butyl",
        section: "P-29.4.1",
        graph: tert_butyl,
    },
    PrefixSpec {
        name: "benzyl",
        section: "P-57.1.2",
        graph: p5712_benzyl,
    },
    PrefixSpec {
        name: "benzylidene",
        section: "P-57.1.2",
        graph: p5712_benzylidene,
    },
    PrefixSpec {
        name: "benzylidyne",
        section: "P-57.1.2",
        graph: p5712_benzylidyne,
    },
    PrefixSpec {
        name: "2-methylpentan-3-yl",
        section: "P-29.4.1",
        graph: methylpentan_yl,
    },
    PrefixSpec {
        name: "pentane-1,4-diyl",
        section: "P-29.4.1",
        graph: pentane_diyl,
    },
    PrefixSpec {
        name: "butane-1,1,2-triyl",
        section: "P-29.4.1",
        graph: butane_triyl,
    },
    PrefixSpec {
        name: "2-methylcyclopentyl",
        section: "P-29.4.1",
        graph: methylcyclopentyl,
    },
    PrefixSpec {
        name: "2,6-di(butan-2-yl)cyclohexyl",
        section: "P-29.4.1",
        graph: dibutanylcyclohexyl,
    },
    PrefixSpec {
        name: "7-methylnaphthalen-2-yl",
        section: "P-29.4.1",
        graph: methylnaphthalenyl,
    },
    PrefixSpec {
        name: "6-disiloxanylpyridin-2-yl",
        section: "P-29.4.1",
        graph: disiloxanylpyridinyl,
    },
    PrefixSpec {
        name: "silanediyldi(ethane-2,1-diyl)",
        section: "P-29.4.2",
        graph: silanediyl_di_ethanediyl,
    },
    PrefixSpec {
        name: "methylenebis(disilane-2,1-diyl)",
        section: "P-29.4.2",
        graph: methylene_bis_disilanediyl,
    },
    PrefixSpec {
        name: "1,4-phenylenebis(methylene)",
        section: "P-29.4.2",
        graph: phenylene_bis_methylene,
    },
    PrefixSpec {
        name: "cyclohexane-1,4-diylbis(sulfanediyl)",
        section: "P-29.4.2",
        graph: cyclohexane_diyl_bis_sulfanediyl,
    },
    PrefixSpec {
        name: "silanediylbis(1-fluoroethane-2,1-diyl)",
        section: "P-29.4.2",
        graph: silanediyl_bis_fluoroethanediyl,
    },
    PrefixSpec {
        name: "6-(3-methylbutyl)undecyl",
        section: "P-29.5.1",
        graph: methylbutylundecyl,
    },
    PrefixSpec {
        name: "2-(germylmethyl)cyclohexyl",
        section: "P-29.5.1",
        graph: germylmethylcyclohexyl,
    },
    PrefixSpec {
        name: "sulfanediylbis(methyleneoxy)",
        section: "P-29.5.2",
        graph: sulfanediyl_bis_methyleneoxy,
    },
    PrefixSpec {
        name: "(methylphosphanediyl)bis(oxyethane-2,1-diyl)",
        section: "P-29.5.2",
        graph: methylphosphanediyl_bis_oxyethanediyl,
    },
    PrefixSpec {
        name: "bromomethylene",
        section: "P-29.6.1",
        graph: bromomethylene,
    },
    PrefixSpec {
        name: "4-methylphenyl",
        section: "P-29.6.1",
        graph: methylphenyl,
    },
    PrefixSpec {
        name: "2,6-dimethyl-1,4-phenylene",
        section: "P-29.6.1",
        graph: dimethylphenylene,
    },
    PrefixSpec {
        name: "bromo(4-methylphenyl)methyl",
        section: "P-29.6.2.1",
        graph: bromo_methylphenyl_methyl,
    },
    PrefixSpec {
        name: "1-(4-methylphenyl)propyl",
        section: "P-29.6.2.1",
        graph: methylphenyl_propyl,
    },
    PrefixSpec {
        name: "carboxy(4-carboxyphenyl)methylidene",
        section: "P-29.6.2.1",
        graph: dicarboxybenzylidene,
    },
    PrefixSpec {
        name: "(3,4,5-trimethylphenyl)methylidyne",
        section: "P-29.6.2.1",
        graph: trimethylphenyl_methylidyne,
    },
    PrefixSpec {
        name: "1,3-dibromo-2-(bromomethyl)propan-2-yl",
        section: "P-29.6.2.2",
        graph: tribromomethyl_propan_yl,
    },
    PrefixSpec {
        name: "1-hydroxypropan-2-ylidene",
        section: "P-29.6.2.2",
        graph: hydroxypropan_ylidene,
    },
    PrefixSpec {
        name: "triphenylmethyl",
        section: "P-29.6.2.2",
        graph: triphenylmethyl,
    },
    PrefixSpec {
        name: "(4-methylphenyl)di(phenyl)methyl",
        section: "P-29.6.2.2",
        graph: methyltriphenylmethyl,
    },
    PrefixSpec {
        name: "2-phenylethyl",
        section: "P-29.6.3",
        graph: phenylethyl,
    },
    PrefixSpec {
        name: "diphenylmethyl",
        section: "P-29.6.3",
        graph: diphenylmethyl,
    },
    PrefixSpec {
        name: "2-methylpropyl",
        section: "P-29.6.3",
        graph: methylpropyl,
    },
    PrefixSpec {
        name: "3-methylbutyl",
        section: "P-29.6.3",
        graph: methylbutyl_3,
    },
    PrefixSpec {
        name: "2-methylbutan-2-yl",
        section: "P-29.6.3",
        graph: methylbutan_2_yl,
    },
    PrefixSpec {
        name: "2,2-dimethylpropyl",
        section: "P-29.6.3",
        graph: dimethylpropyl,
    },
    PrefixSpec {
        name: "(furan-2-yl)methyl",
        section: "P-29.6.3",
        graph: furanylmethyl,
    },
    PrefixSpec {
        name: "(thiophen-2-yl)methyl",
        section: "P-29.6.3",
        graph: thiophenylmethyl,
    },
    PrefixSpec {
        name: "4-aminophenyl",
        section: "P-57.3",
        graph: p573_aminophenyl,
    },
    PrefixSpec {
        name: "4-methoxyphenyl",
        section: "P-57.3",
        graph: p573_methoxyphenyl,
    },
    // P-57.4, PDF pp. 468-469: the complete printed preferred-prefix
    // sequence exercises the backwards, largest-component construction.
    // These are real free-valence fragment graphs, not spelling aliases.
    PrefixSpec {
        name: "benzyloxy",
        section: "P-57.4",
        graph: p574_benzyloxy,
    },
    PrefixSpec {
        name: "(4-chlorophenyl)methoxy",
        section: "P-57.4",
        graph: p574_chlorophenyl_methoxy,
    },
    PrefixSpec {
        name: "[4-(benzyloxy)phenyl]methoxy",
        section: "P-57.4",
        graph: p574_benzyloxyphenyl_methoxy,
    },
    PrefixSpec {
        name: "2-anilino-2-oxoethyl",
        section: "P-57.4",
        graph: p574_anilino_oxoethyl,
    },
    PrefixSpec {
        name: "([1,1′-biphenyl]-4-yl)oxy",
        section: "P-57.4",
        graph: p574_biphenylyloxy,
    },
    PrefixSpec {
        name: "(dimethylcarbamoyl)hydrazinylidene",
        section: "P-57.4",
        graph: p574_dimethylcarbamoyl_hydrazinylidene,
    },
    PrefixSpec {
        name: "(cyclohexanecarbonyl)sulfanyl",
        section: "P-57.4",
        graph: p574_cyclohexanecarbonyl_sulfanyl,
    },
];

pub(crate) fn parse_p29_compound_prefix(
    name: &str,
) -> Result<P29CompoundPrefixParse, NamingFailure> {
    if let Some(specification) = PREFIX_SPECS
        .iter()
        .find(|specification| specification.name == name)
    {
        return Ok(P29CompoundPrefixParse {
            graph: (specification.graph)()?,
            canonical_name: name.into(),
            decisions: decisions(specification.section, specification.name),
        });
    }
    if p29623_systematic_ring_names()
        .iter()
        .any(|candidate| candidate == name)
        && let Some(graph) = p29623_systematic_ring_graph(name)?
    {
        return Ok(P29CompoundPrefixParse {
            graph,
            canonical_name: name.into(),
            decisions: p29623_decisions(name),
        });
    }
    Err(unsupported(name))
}

pub(crate) fn name_p29_compound_prefix(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let has_visible_isotope = (graph.atoms.iter().any(|atom| atom.isotope.is_some())
        || graph
            .assumptions
            .iter()
            .any(|assumption| assumption.code.starts_with("iupac-p8-isotope-")))
        && !graph
            .assumptions
            .iter()
            .any(|assumption| assumption.code == super::isotope::P8_BASE_SELECTION_ASSUMPTION);
    if has_visible_isotope {
        // P-8/P-46.2: graph isomorphism deliberately ignores provenance
        // assumptions, so this fixture matcher must not erase a visible
        // isotope descriptor by returning the unmodified P-29 prefix.
        return Err(unsupported(
            "isotopically modified compound prefix requires semantic isotope naming",
        ));
    }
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
                decisions: decisions(specification.section, specification.name),
                warnings: Vec::new(),
            });
        }
    }
    for name in p29623_systematic_ring_names() {
        let candidate = p29623_systematic_ring_graph(&name)?
            .ok_or_else(|| invalid(format!("P-29.6.2.3 failed to construct {name}")))?;
        if graph.atoms.len() == candidate.atoms.len()
            && graph.bonds.len() == candidate.bonds.len()
            && graph.is_isomorphic_to(&candidate).map_err(invalid)?
        {
            return Ok(NamingResult {
                name: name.clone(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: p29623_decisions(&name),
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph is not a printed P-29.1 compound or complex fragment",
    ))
}

fn p29623_systematic_ring_names() -> Vec<String> {
    // P-29.6.2.3, PDF pp. 311-312: every locant explicitly included by an
    // “also ... isomers” caption is a preferred systematic prefix graph.
    let mut names = Vec::new();
    for (stem, locants) in [
        ("adamantan", &[1, 2][..]),
        ("anthracen", &[1, 2, 9][..]),
        ("furan", &[2, 3][..]),
        ("isoquinolin", &[1, 3, 4, 5, 6, 7, 8][..]),
        // naphthalen-2-yl and pyridin-2-yl already have exact P-29.3.4
        // source graphs; that route adds the P-29.6.2.3 decision as well.
        ("naphthalen", &[1][..]),
        ("phenanthren", &[1, 2, 3, 4, 9][..]),
        ("piperidin", &[1, 2, 3, 4][..]),
        ("pyridin", &[3, 4][..]),
        ("quinolin", &[2, 3, 4, 5, 6, 7, 8][..]),
        ("thiophen", &[2, 3][..]),
    ] {
        names.extend(locants.iter().map(|locant| format!("{stem}-{locant}-yl")));
    }
    names.extend(
        [2, 3, 4]
            .into_iter()
            .map(|locant| format!("{locant}-methylphenyl")),
    );
    names
}

fn p29623_systematic_ring_graph(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if let Some(locant) = name
        .strip_suffix("-methylphenyl")
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|locant| matches!(locant, 2..=4))
    {
        return substituted_benzene(&[(locant, 6, 3)], &[(1, 1)]).map(Some);
    }
    let Some((parent, locant_text)) = name
        .strip_suffix("-yl")
        .and_then(|body| body.rsplit_once('-'))
    else {
        return Ok(None);
    };
    let Ok(locant) = locant_text.parse::<usize>() else {
        return Ok(None);
    };
    let parent_name = match parent {
        "adamantan" if matches!(locant, 1 | 2) => "adamantane",
        "anthracen" if matches!(locant, 1 | 2 | 9) => "anthracene",
        "furan" if matches!(locant, 2 | 3) => "furan",
        "isoquinolin" if matches!(locant, 1 | 3 | 4 | 5 | 6 | 7 | 8) => "isoquinoline",
        "naphthalen" if matches!(locant, 1 | 2) => "naphthalene",
        "phenanthren" if matches!(locant, 1 | 2 | 3 | 4 | 9) => "phenanthrene",
        "piperidin" if matches!(locant, 1 | 2 | 3 | 4) => "piperidine",
        "pyridin" if matches!(locant, 2 | 3 | 4) => "pyridine",
        "quinolin" if matches!(locant, 2 | 3 | 4 | 5 | 6 | 7 | 8) => "quinoline",
        "thiophen" if matches!(locant, 2 | 3) => "thiophene",
        _ => return Ok(None),
    };
    let mut graph = match parent_name {
        "adamantane" => RetainedVonBaeyerParent::Adamantane
            .graph()
            .map_err(invalid)?,
        "anthracene" | "phenanthrene" => p25_component_graph(parent_name).map_err(invalid)?,
        "naphthalene" => parse_p25_fused_parent(parent_name)?.graph,
        "isoquinoline" => {
            parse_smiles("C1=NC=CC2=CC=CC=C12").map_err(|error| invalid(error.to_string()))?
        }
        "quinoline" => {
            parse_smiles("N1=CC=CC2=CC=CC=C12").map_err(|error| invalid(error.to_string()))?
        }
        _ => parse_retained_heteromonocycle(parent_name).map_err(invalid)?,
    };
    // P-29.6.2.3/P-25.8.2: the P-25 component SMILES stores topology, not
    // conventional fused-parent locants. Translate the reviewed conventional
    // anthracene/phenanthrene locants before marking the graph.
    let graph_locant = match (parent_name, locant) {
        ("anthracene", 1) => 3,
        ("anthracene", 2) => 2,
        ("anthracene", 9) => 5,
        ("phenanthrene", 1) => 6,
        ("phenanthrene", 2) => 1,
        ("phenanthrene", 3) => 2,
        ("phenanthrene", 4) => 3,
        ("phenanthrene", 9) => 7,
        ("isoquinoline", 1) => 1,
        ("isoquinoline", 3) => 3,
        ("isoquinoline", 4) => 4,
        ("isoquinoline", 5) => 6,
        ("isoquinoline", 6) => 7,
        ("isoquinoline", 7) => 8,
        ("isoquinoline", 8) => 9,
        ("quinoline", 2) => 2,
        ("quinoline", 3) => 3,
        ("quinoline", 4) => 4,
        ("quinoline", 5) => 6,
        ("quinoline", 6) => 7,
        ("quinoline", 7) => 8,
        ("quinoline", 8) => 9,
        _ => locant,
    };
    mark_free_valence(&mut graph, &format!("a{graph_locant}"), 1)?;
    Ok(Some(graph))
}

fn p29623_decisions(name: &str) -> Vec<RuleDecision> {
    let mut output = vec![RuleDecision {
        rule_id: "en.iupac2013.p29.6.2.3".into(),
        source_section: "P-29.6.2.3".into(),
        summary:
            "selected a systematic preferred ring prefix instead of its general-only traditional form"
                .into(),
    }];
    if matches!(name, "naphthalen-2-yl" | "pyridin-2-yl") {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.3.4".into(),
            source_section: "P-29.3.4".into(),
            summary: "derived the free-valence suffix from the numbered mancude parent".into(),
        });
    }
    output
}

fn chloromethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.2/P-13.1, PDF p. 297: substitution of methyl by chlorine
    // yields a compound substituent prefix with one carbon free valence.
    graph(
        &[(6, 2, RadicalState::Doublet), (17, 0, RadicalState::None)],
        &[(1, 2, BondKind::Single)],
    )
}

fn carbonochloridoyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.2/P-13.3.4, PDF p. 297: the additive concatenated prefix has
    // one free valence on carbon, a carbonyl O, and a single-bonded chlorine.
    graph(
        &[
            (6, 0, RadicalState::Doublet),
            (8, 0, RadicalState::None),
            (17, 0, RadicalState::None),
        ],
        &[(1, 2, BondKind::Double), (1, 3, BondKind::Single)],
    )
}

fn chloroazanediyl_bis_methylene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.2, PDF p. 297: substitution into a concatenated N(CH2-)2
    // fragment gives the mixed concatenated prefix shown in the source.
    graph(
        &[
            (6, 2, RadicalState::Doublet),
            (7, 0, RadicalState::None),
            (6, 2, RadicalState::Doublet),
            (17, 0, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (2, 4, BondKind::Single),
        ],
    )
}

fn dibromo_complex_butyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.3, PDF p. 297: the principal butyl fragment bears both bromo
    // and bromomethyl at C-2; only C-1 is the receiving free-valence site.
    graph(
        &[
            (6, 2, RadicalState::Doublet),
            (6, 0, RadicalState::None),
            (6, 2, RadicalState::None),
            (6, 3, RadicalState::None),
            (6, 2, RadicalState::None),
            (35, 0, RadicalState::None),
            (35, 0, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (2, 5, BondKind::Single),
            (2, 6, BondKind::Single),
            (5, 7, BondKind::Single),
        ],
    )
}

fn oxybis_methylenenitrilo() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.3, PDF p. 297: `>N-CH2-O-CH2-N<` is a three-part complex
    // concatenated prefix. Each terminal nitrilo N carries two free valences.
    graph(
        &[
            (7, 0, RadicalState::Triplet),
            (6, 2, RadicalState::None),
            (8, 0, RadicalState::None),
            (6, 2, RadicalState::None),
            (7, 0, RadicalState::Triplet),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
        ],
    )
}

fn substituted_concatenated_complex() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.1.3, PDF p. 297: substitution and concatenation combine in
    // `-CHCl-O-CH2-CH2-O-CHCl-`; both terminal carbons are free-valence sites.
    graph(
        &[
            (6, 1, RadicalState::Doublet),
            (8, 0, RadicalState::None),
            (6, 2, RadicalState::None),
            (6, 2, RadicalState::None),
            (8, 0, RadicalState::None),
            (6, 1, RadicalState::Doublet),
            (17, 0, RadicalState::None),
            (17, 0, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
            (5, 6, BondKind::Single),
            (1, 7, BondKind::Single),
            (6, 8, BondKind::Single),
        ],
    )
}

fn pentan_2_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 306: the longer five-carbon chain makes `pentan-2-yl`
    // preferred to the shorter compound-prefix description `1-methylbutyl`.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (3, 4), (4, 5)],
        &[(2, RadicalState::Doublet)],
    )
}

fn methylbutyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: the longest free-valence-bearing chain has four
    // atoms and receives the methyl branch at locant 2.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (3, 4), (2, 5)],
        &[(1, RadicalState::Doublet)],
    )
}

fn silyltetrasilanyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: a four-silicon principal chain carries a silyl
    // branch at locant 3 and the free valence at locant 1.
    element_tree(
        &[14, 14, 14, 14, 14],
        &[(1, 2), (2, 3), (3, 4), (3, 5)],
        &[(1, RadicalState::Doublet)],
    )
}

fn methyltetrasilanyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: the carbon branch and free valence both occupy
    // terminal silicon locant 1 of the four-silicon principal chain.
    element_tree(
        &[14, 14, 14, 14, 6],
        &[(1, 2), (2, 3), (3, 4), (1, 5)],
        &[(1, RadicalState::Doublet)],
    )
}

fn tert_butyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1/P-29.6.1, PDF p. 307: the unsubstituted retained preferred
    // prefix `tert-butyl` is selected for the central-carbon radical graph.
    carbon_tree(4, &[(1, 2), (1, 3), (1, 4)], &[(1, RadicalState::Doublet)])
}

fn methylpentan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: after the free-valence locant is fixed at 3,
    // the methyl branch receives locant 2 rather than 4.
    carbon_tree(
        6,
        &[(1, 2), (2, 3), (3, 4), (4, 5), (2, 6)],
        &[(3, RadicalState::Doublet)],
    )
}

fn pentane_diyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: the longest chain absorbs the apparent methyl
    // branch and yields the preferred `pentane-1,4-diyl` numbering.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (3, 4), (4, 5)],
        &[(1, RadicalState::Doublet), (4, RadicalState::Doublet)],
    )
}

fn butane_triyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: the four-carbon chain gives two free valences at
    // C-1 and one at C-2, rather than treating the ethyl part as a branch.
    carbon_tree(
        4,
        &[(1, 2), (2, 3), (3, 4)],
        &[(1, RadicalState::Triplet), (2, RadicalState::Doublet)],
    )
}

fn methylcyclopentyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: the ring is the parent group; the free-valence
    // atom is C-1 and the adjacent methyl group is C-2.
    carbon_tree(
        6,
        &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 1), (2, 6)],
        &[(1, RadicalState::Doublet)],
    )
}

fn dibutanylcyclohexyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: cyclohexyl C-1 fixes symmetric C-2/C-6
    // butan-2-yl branches. Each branch remains connected through its C-2.
    carbon_tree(
        14,
        &[
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 1),
            (2, 7),
            (7, 8),
            (7, 9),
            (9, 10),
            (6, 11),
            (11, 12),
            (11, 13),
            (13, 14),
        ],
        &[(1, RadicalState::Doublet)],
    )
}

fn methylnaphthalenyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 307: fixed naphthalene numbering places the free
    // valence at C-2 and the methyl substituent at C-7.
    let mut graph = parse_p25_fused_parent("naphthalene")?.graph;
    mark_free_valence(&mut graph, "a2", 1)?;
    attach_terminal_atom(&mut graph, "a7", 6, 3)?;
    Ok(graph)
}

fn disiloxanylpyridinyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.1, PDF p. 308: pyridine numbering puts the receiving free
    // valence at C-2 and the SiH2-O-SiH3 disiloxanyl substituent at C-6.
    let mut graph = parse_retained_heteromonocycle("pyridine").map_err(invalid)?;
    mark_free_valence(&mut graph, "a2", 1)?;
    let si1 = attach_terminal_atom(&mut graph, "a6", 14, 3)?;
    let oxygen = attach_terminal_atom(&mut graph, &si1, 8, 1)?;
    attach_terminal_atom(&mut graph, &oxygen, 14, 3)?;
    Ok(graph)
}

fn silanediyl_di_ethanediyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.2, PDF p. 308: the central SiH2 group is additively joined to
    // two ethane-2,1-diyl groups; the terminal carbons retain free valences.
    element_tree(
        &[6, 6, 14, 6, 6],
        &[(1, 2), (2, 3), (3, 4), (4, 5)],
        &[(1, RadicalState::Doublet), (5, RadicalState::Doublet)],
    )
}

fn methylene_bis_disilanediyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.2, PDF p. 308: a central methylene joins two disilane-2,1-diyl
    // components, leaving one free valence on each peripheral silicon.
    element_tree(
        &[14, 14, 6, 14, 14],
        &[(1, 2), (2, 3), (3, 4), (4, 5)],
        &[(1, RadicalState::Doublet), (5, RadicalState::Doublet)],
    )
}

fn phenylene_bis_methylene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.2/P-29.6.1, PDF p. 308: retained 1,4-phenylene is the central
    // divalent component and retained methylene groups are peripheral.
    let mut graph = parse_hydrocarbon_name("benzene")?.graph;
    attach_free_methylene(&mut graph, "a1")?;
    attach_free_methylene(&mut graph, "a4")?;
    Ok(graph)
}

fn cyclohexane_diyl_bis_sulfanediyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.2, PDF p. 308: the central cyclohexane-1,4-diyl component is
    // joined through sulfur at both ends; each sulfur supplies the outer
    // free valence and therefore has no implicit hydrogen.
    let mut graph = carbon_tree(6, &[(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1)], &[])?;
    attach_free_sulfur(&mut graph, "a1")?;
    attach_free_sulfur(&mut graph, "a4")?;
    Ok(graph)
}

fn silanediyl_bis_fluoroethanediyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.4.2, PDF p. 308: substitution of the symmetric catenated group
    // is retained because both peripheral ethane components receive F at C-1.
    graph(
        &[
            (6, 1, RadicalState::Doublet),
            (6, 2, RadicalState::None),
            (14, 2, RadicalState::None),
            (6, 2, RadicalState::None),
            (6, 1, RadicalState::Doublet),
            (9, 0, RadicalState::None),
            (9, 0, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
            (1, 6, BondKind::Single),
            (5, 7, BondKind::Single),
        ],
    )
}

fn methylbutylundecyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.5.1, PDF p. 308: the eleven-carbon parent substituent chain has
    // its free valence at C-1 and a compound 3-methylbutyl branch at C-6.
    carbon_tree(
        16,
        &[
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 8),
            (8, 9),
            (9, 10),
            (10, 11),
            (6, 12),
            (12, 13),
            (13, 14),
            (14, 15),
            (14, 16),
        ],
        &[(1, RadicalState::Doublet)],
    )
}

fn germylmethylcyclohexyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.5.1, PDF p. 308: cyclohexyl is senior to the acyclic compound
    // germylmethyl group; C-1 is free and C-2 bears CH2-GeH3.
    element_tree(
        &[6, 6, 6, 6, 6, 6, 6, 32],
        &[
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 1),
            (2, 7),
            (7, 8),
        ],
        &[(1, RadicalState::Doublet)],
    )
}

fn sulfanediyl_bis_methyleneoxy() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.5.2, PDF p. 309: three concatenated components form the symmetric
    // `-O-CH2-S-CH2-O-` complex prefix; both outer oxygens are free-valent.
    graph(
        &[
            (8, 0, RadicalState::Doublet),
            (6, 2, RadicalState::None),
            (16, 0, RadicalState::None),
            (6, 2, RadicalState::None),
            (8, 0, RadicalState::Doublet),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
        ],
    )
}

fn methylphosphanediyl_bis_oxyethanediyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.5.2, PDF p. 309: symmetric oxyethane-2,1-diyl arms flank a
    // methyl-substituted phosphanediyl center without breaking whole-group
    // symmetry. The terminal carbon of each arm carries one free valence.
    graph(
        &[
            (6, 2, RadicalState::Doublet),
            (6, 2, RadicalState::None),
            (8, 0, RadicalState::None),
            (15, 0, RadicalState::None),
            (8, 0, RadicalState::None),
            (6, 2, RadicalState::None),
            (6, 2, RadicalState::Doublet),
            (6, 3, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
            (5, 6, BondKind::Single),
            (6, 7, BondKind::Single),
            (4, 8, BondKind::Single),
        ],
    )
}

fn bromomethylene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.1, PDF p. 310: retained `methylene` remains preferred and fully
    // substitutable, so replacing one H by Br retains the methylene name.
    graph(
        &[(6, 1, RadicalState::Triplet), (35, 0, RadicalState::None)],
        &[(1, 2, BondKind::Single)],
    )
}

fn methylphenyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.1, PDF p. 310: retained `phenyl` is fully substitutable; fixed
    // ring numbering places methyl para to the C-1 free valence.
    substituted_benzene(&[(4, 6, 3)], &[(1, 1)])
}

fn dimethylphenylene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.1, PDF p. 310: retained 1,4-phenylene is fully substitutable;
    // methyl groups occupy the symmetric C-2 and C-6 sites.
    substituted_benzene(&[(2, 6, 3), (6, 6, 3)], &[(1, 1), (4, 1)])
}

fn bromo_methylphenyl_methyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.1, PDF p. 310: preferred nomenclature expands substituted
    // alpha-bromo-4-methylbenzyl into the systematic compound prefix.
    let mut graph = substituted_benzene(&[(4, 6, 3)], &[])?;
    let carbon = attach_terminal_atom(&mut graph, "a1", 6, 3)?;
    attach_terminal_atom(&mut graph, &carbon, 35, 0)?;
    mark_existing_radical(&mut graph, &carbon, RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn methylphenyl_propyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.1, PDF p. 310: an alpha ethyl group extends the chain, so the
    // systematic `1-(4-methylphenyl)propyl` name replaces alpha-ethylbenzyl.
    let mut graph = substituted_benzene(&[(4, 6, 3)], &[])?;
    let carbon1 = attach_terminal_atom(&mut graph, "a1", 6, 3)?;
    let carbon2 = attach_terminal_atom(&mut graph, &carbon1, 6, 3)?;
    attach_terminal_atom(&mut graph, &carbon2, 6, 3)?;
    mark_existing_radical(&mut graph, &carbon1, RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn dicarboxybenzylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.1, PDF p. 310: preferred nomenclature replaces
    // alpha,4-dicarboxybenzylidene by explicitly named carboxy groups.
    let mut graph = parse_hydrocarbon_name("benzene")?.graph;
    let central = attach_terminal_atom(&mut graph, "a1", 6, 3)?;
    attach_carboxyl(&mut graph, &central)?;
    mark_existing_radical(&mut graph, &central, RadicalState::Triplet, 2)?;
    attach_carboxyl(&mut graph, "a4")?;
    Ok(graph)
}

fn trimethylphenyl_methylidyne() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.1, PDF p. 310: preferred nomenclature expands the substituted
    // benzylidyne retained form and keeps all three ring methyl locants.
    let mut graph = substituted_benzene(&[(3, 6, 3), (4, 6, 3), (5, 6, 3)], &[])?;
    let carbon = attach_terminal_atom(&mut graph, "a1", 6, 3)?;
    mark_existing_radical(&mut graph, &carbon, RadicalState::Quartet, 3)?;
    Ok(graph)
}

fn tribromomethyl_propan_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.2, PDF p. 311: substituted isopropyl is forbidden even in
    // general nomenclature; the preferred graph is named systematically.
    graph(
        &[
            (6, 0, RadicalState::Doublet),
            (6, 2, RadicalState::None),
            (6, 2, RadicalState::None),
            (6, 2, RadicalState::None),
            (35, 0, RadicalState::None),
            (35, 0, RadicalState::None),
            (35, 0, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (1, 3, BondKind::Single),
            (1, 4, BondKind::Single),
            (2, 5, BondKind::Single),
            (3, 6, BondKind::Single),
            (4, 7, BondKind::Single),
        ],
    )
}

fn hydroxypropan_ylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.2, PDF p. 311: substituted isopropylidene is forbidden; the
    // hydroxy group is cited on systematic propan-2-ylidene.
    graph(
        &[
            (6, 2, RadicalState::None),
            (6, 0, RadicalState::Triplet),
            (6, 3, RadicalState::None),
            (8, 1, RadicalState::None),
        ],
        &[
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (1, 4, BondKind::Single),
        ],
    )
}

fn triphenylmethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.2, PDF p. 311: `trityl` is general-only and unsubstitutable;
    // preferred nomenclature uses `triphenylmethyl`.
    phenylated_methyl(3, false)
}

fn methyltriphenylmethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.2.2, PDF p. 311: substituted trityl is not allowed; the
    // preferred name explicitly identifies one 4-methylphenyl ring.
    phenylated_methyl(3, true)
}

fn attach_carboxyl(graph: &mut ChemicalGraphV1, parent_id: &str) -> Result<(), NamingFailure> {
    let carbon = attach_terminal_atom(graph, parent_id, 6, 3)?;
    let oxygen_double = attach_terminal_atom(graph, &carbon, 8, 0)?;
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| bond.atoms.contains(&carbon) && bond.atoms.contains(&oxygen_double))
        .ok_or_else(|| invalid("P-29.6.2.1 carboxyl C-O bond is absent".into()))?;
    bond.kind = BondKind::Double;
    let carbon_atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == carbon)
        .ok_or_else(|| invalid("P-29.6.2.1 carboxyl carbon is absent".into()))?;
    carbon_atom.implicit_hydrogens = carbon_atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-29.6.2.1 carboxyl carbon lacks valence".into()))?;
    attach_terminal_atom(graph, &carbon, 8, 1)?;
    Ok(())
}

fn phenylethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `phenethyl` is replaced by the systematic
    // two-carbon fragment name `2-phenylethyl`.
    let mut graph = parse_hydrocarbon_name("benzene")?.graph;
    let first = attach_terminal_atom(&mut graph, "a1", 6, 3)?;
    let second = attach_terminal_atom(&mut graph, &first, 6, 3)?;
    mark_existing_radical(&mut graph, &second, RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn diphenylmethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `benzhydryl` is replaced by
    // `diphenylmethyl`; both phenyl rings and the central free valence are
    // part of one graph.
    phenylated_methyl(2, false)
}

fn methylpropyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `isobutyl` is replaced by `2-methylpropyl`.
    carbon_tree(4, &[(1, 2), (2, 3), (2, 4)], &[(1, RadicalState::Doublet)])
}

fn methylbutyl_3() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `isopentyl` is replaced by `3-methylbutyl`.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (3, 4), (3, 5)],
        &[(1, RadicalState::Doublet)],
    )
}

fn methylbutan_2_yl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `tert-pentyl` is replaced by
    // `2-methylbutan-2-yl`.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (3, 4), (2, 5)],
        &[(2, RadicalState::Doublet)],
    )
}

fn dimethylpropyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `neopentyl` is replaced by
    // `2,2-dimethylpropyl`.
    carbon_tree(
        5,
        &[(1, 2), (2, 3), (2, 4), (2, 5)],
        &[(1, RadicalState::Doublet)],
    )
}

fn furanylmethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `furfuryl` is replaced by
    // `(furan-2-yl)methyl`.
    heteroarylmethyl("furan")
}

fn thiophenylmethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-29.6.3, PDF p. 313: `thenyl` is replaced by
    // `(thiophen-2-yl)methyl`.
    heteroarylmethyl("thiophene")
}

fn heteroarylmethyl(parent: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_retained_heteromonocycle(parent).map_err(invalid)?;
    let carbon = attach_terminal_atom(&mut graph, "a2", 6, 3)?;
    mark_existing_radical(&mut graph, &carbon, RadicalState::Doublet, 1)?;
    Ok(graph)
}

fn phenylated_methyl(
    ring_count: usize,
    para_methyl_on_first: bool,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let central_id = "a1".to_owned();
    let mut atoms = vec![AtomV1 {
        id: central_id.clone(),
        atomic_number: 6,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::Doublet,
        implicit_hydrogens: (3usize - ring_count) as u8,
    }];
    let mut bonds = Vec::new();
    for ring in 0..ring_count {
        let base = atoms.len();
        for position in 0..6 {
            atoms.push(AtomV1 {
                id: format!("a{}", base + position + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: u8::from(position != 0),
            });
        }
        for position in 0..6 {
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [
                    format!("a{}", base + position + 1),
                    format!("a{}", base + ((position + 1) % 6) + 1),
                ],
                kind: if position % 2 == 0 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            });
        }
        bonds.push(BondV1 {
            id: format!("b{}", bonds.len() + 1),
            atoms: [central_id.clone(), format!("a{}", base + 1)],
            kind: BondKind::Single,
            dative_direction: None,
        });
        if para_methyl_on_first && ring == 0 {
            atoms[base + 3].implicit_hydrogens = 0;
            let methyl_id = format!("a{}", atoms.len() + 1);
            atoms.push(AtomV1 {
                id: methyl_id.clone(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            });
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [format!("a{}", base + 4), methyl_id],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    let graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn mark_existing_radical(
    graph: &mut ChemicalGraphV1,
    atom_id: &str,
    radical: RadicalState,
    removed_hydrogens: u8,
) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| invalid(format!("P-29 radical atom {atom_id} is absent")))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(removed_hydrogens)
        .ok_or_else(|| invalid(format!("P-29 radical atom {atom_id} lacks hydrogen")))?;
    atom.radical = radical;
    graph.validate().map_err(invalid)
}

fn substituted_benzene(
    substituents: &[(usize, u8, u8)],
    free_valences: &[(usize, u8)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_hydrocarbon_name("benzene")?.graph;
    for (locant, removed) in free_valences {
        mark_free_valence(&mut graph, &format!("a{locant}"), *removed)?;
    }
    for (locant, atomic_number, hydrogens) in substituents {
        attach_terminal_atom(
            &mut graph,
            &format!("a{locant}"),
            *atomic_number,
            *hydrogens,
        )?;
    }
    Ok(graph)
}

fn attach_free_methylene(
    graph: &mut ChemicalGraphV1,
    parent_id: &str,
) -> Result<(), NamingFailure> {
    let id = attach_terminal_atom(graph, parent_id, 6, 2)?;
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid("P-29.4.2 methylene atom is absent".into()))?;
    atom.radical = RadicalState::Doublet;
    graph.validate().map_err(invalid)
}

fn attach_free_sulfur(graph: &mut ChemicalGraphV1, parent_id: &str) -> Result<(), NamingFailure> {
    let id = attach_terminal_atom(graph, parent_id, 16, 0)?;
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == id)
        .ok_or_else(|| invalid("P-29.4.2 sulfur atom is absent".into()))?;
    atom.radical = RadicalState::Doublet;
    graph.validate().map_err(invalid)
}

fn p574_benzyloxy() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("OCC1=CC=CC=C1", "a1")
}

fn p5712_benzyl() -> Result<ChemicalGraphV1, NamingFailure> {
    p5712_benzyl_fragment(FreeValenceOrderV1::Single, 1)
}

fn p5712_benzylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    p5712_benzyl_fragment(FreeValenceOrderV1::Double, 2)
}

fn p5712_benzylidyne() -> Result<ChemicalGraphV1, NamingFailure> {
    p5712_benzyl_fragment(FreeValenceOrderV1::Triple, 3)
}

fn p5712_benzyl_fragment(
    order: FreeValenceOrderV1,
    removed_hydrogens: u8,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.1.2, PDF p. 463: the retained benzyl, benzylidene and
    // benzylidyne PIN prefixes share the phenylmethyl skeleton and differ
    // only in the order of the free valence on the methylene carbon.
    let mut graph = parse_smiles("CC1=CC=CC=C1").map_err(|message| invalid(message.to_string()))?;
    mark_free_valence(&mut graph, "a1", removed_hydrogens)?;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "a1".into(),
                order,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p573_aminophenyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.3, PDF p. 468: the systematic compound prefix is numbered from
    // the free-valence carbon; the amino group is para to that site.
    p574_single_free_valence("NC1=CC=CC=C1", "a5")
}

fn p573_methoxyphenyl() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.3, PDF p. 468: methoxy is para to the phenyl free valence.
    p574_single_free_valence("COC1=CC=CC=C1", "a6")
}

fn p574_chlorophenyl_methoxy() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("OCC1=CC=C(Cl)C=C1", "a1")
}

fn p574_benzyloxyphenyl_methoxy() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("OCC1=CC=C(OCC2=CC=CC=C2)C=C1", "a1")
}

fn p574_anilino_oxoethyl() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("CC(=O)NC1=CC=CC=C1", "a1")
}

fn p574_biphenylyloxy() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("OC1=CC=C(C2=CC=CC=C2)C=C1", "a1")
}

fn p574_dimethylcarbamoyl_hydrazinylidene() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-57.4, PDF p. 469: (CH3)2N-C(=O)-NH-N= has one double free
    // valence on the terminal nitrogen.  The retained hydrazinylidene
    // component outranks the rejected diazanylidene decomposition.
    let mut graph = parse_smiles("CN(C)C(=O)NN").map_err(|message| invalid(message.to_string()))?;
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a7")
        .ok_or_else(|| invalid("P-57.4 terminal hydrazine nitrogen is absent".into()))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-57.4 terminal hydrazine nitrogen lacks hydrogen".into()))?;
    atom.radical = RadicalState::Triplet;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: "a7".into(),
                order: FreeValenceOrderV1::Double,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p574_cyclohexanecarbonyl_sulfanyl() -> Result<ChemicalGraphV1, NamingFailure> {
    p574_single_free_valence("SC(=O)C1CCCCC1", "a1")
}

fn p574_single_free_valence(smiles: &str, atom_id: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = parse_smiles(smiles).map_err(|message| invalid(message.to_string()))?;
    mark_free_valence(&mut graph, atom_id, 1)?;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: atom_id.into(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn carbon_tree(
    atom_count: usize,
    bonds: &[(usize, usize)],
    free_valences: &[(usize, RadicalState)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    element_tree(&vec![6; atom_count], bonds, free_valences)
}

fn element_tree(
    atomic_numbers: &[u8],
    bonds: &[(usize, usize)],
    free_valences: &[(usize, RadicalState)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut atom_specs = atomic_numbers
        .iter()
        .enumerate()
        .map(|(index, atomic_number)| {
            let degree = bonds
                .iter()
                .filter(|(left, right)| *left == index + 1 || *right == index + 1)
                .count() as u8;
            let valence = if *atomic_number == 14 { 4 } else { 4 };
            (*atomic_number, valence - degree, RadicalState::None)
        })
        .collect::<Vec<_>>();
    for (locant, radical) in free_valences {
        let removed = match radical {
            RadicalState::Doublet => 1,
            RadicalState::Triplet => 2,
            RadicalState::Quartet => 3,
            _ => return Err(invalid("P-29.4.1 invalid free-valence marker".into())),
        };
        atom_specs[*locant - 1].1 = atom_specs[*locant - 1]
            .1
            .checked_sub(removed)
            .ok_or_else(|| invalid(format!("P-29.4.1 locant {locant} lacks hydrogen")))?;
        atom_specs[*locant - 1].2 = radical.clone();
    }
    let bond_specs = bonds
        .iter()
        .map(|(left, right)| (*left, *right, BondKind::Single))
        .collect::<Vec<_>>();
    graph(&atom_specs, &bond_specs)
}

fn mark_free_valence(
    graph: &mut ChemicalGraphV1,
    atom_id: &str,
    removed_hydrogens: u8,
) -> Result<(), NamingFailure> {
    let atom = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == atom_id)
        .ok_or_else(|| invalid(format!("P-29 free-valence atom {atom_id} is absent")))?;
    atom.implicit_hydrogens = atom
        .implicit_hydrogens
        .checked_sub(removed_hydrogens)
        .ok_or_else(|| invalid(format!("P-29 atom {atom_id} lacks hydrogen")))?;
    atom.radical = match removed_hydrogens {
        1 => RadicalState::Doublet,
        2 => RadicalState::Triplet,
        3 => RadicalState::Quartet,
        _ => {
            return Err(invalid(
                "P-29 free-valence count must be one, two, or three".into(),
            ));
        }
    };
    graph.validate().map_err(invalid)
}

fn attach_terminal_atom(
    graph: &mut ChemicalGraphV1,
    parent_id: &str,
    atomic_number: u8,
    implicit_hydrogens: u8,
) -> Result<String, NamingFailure> {
    let parent = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == parent_id)
        .ok_or_else(|| invalid(format!("P-29 attachment atom {parent_id} is absent")))?;
    parent.implicit_hydrogens = parent
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid(format!("P-29 attachment atom {parent_id} lacks hydrogen")))?;
    let id = format!("p29-a{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens,
    });
    graph.bonds.push(BondV1 {
        id: format!("p29-b{}", graph.bonds.len() + 1),
        atoms: [parent_id.into(), id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph
        .components
        .first_mut()
        .ok_or_else(|| invalid("P-29 graph has no component".into()))?
        .atoms
        .push(id.clone());
    graph.validate().map_err(invalid)?;
    Ok(id)
}

fn graph(
    atoms: &[(u8, u8, RadicalState)],
    bonds: &[(usize, usize, BondKind)],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: atoms
            .iter()
            .enumerate()
            .map(
                |(index, (atomic_number, implicit_hydrogens, radical))| AtomV1 {
                    id: format!("a{}", index + 1),
                    atomic_number: *atomic_number,
                    isotope: None,
                    formal_charge: 0,
                    radical: radical.clone(),
                    implicit_hydrogens: *implicit_hydrogens,
                },
            )
            .collect(),
        bonds: bonds
            .iter()
            .enumerate()
            .map(|(index, (left, right, kind))| BondV1 {
                id: format!("b{}", index + 1),
                atoms: [format!("a{left}"), format!("a{right}")],
                kind: *kind,
                dative_direction: None,
            })
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=atoms.len())
                .map(|locant| format!("a{locant}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    // P-29.2.1/P-56.4: a graph made only from monovalent (`-yl`) free
    // valences has an unambiguous all-single topology. Record it so this
    // reviewed P-29.4 source graph is identical to the generative P-29.3.2
    // parser graph. Multivalent Triplet/Quartet entries are left to their
    // name-specific constructor because the radical carrier alone cannot
    // distinguish repeated single sites from ylidene/ylidyne.
    if atoms
        .iter()
        .all(|(_, _, radical)| matches!(radical, RadicalState::None | RadicalState::Doublet))
        && atoms
            .iter()
            .any(|(_, _, radical)| *radical == RadicalState::Doublet)
    {
        let sites = atoms
            .iter()
            .enumerate()
            .filter(|(_, (_, _, radical))| *radical == RadicalState::Doublet)
            .map(|(index, _)| FreeValenceSiteV1 {
                atom: format!("a{}", index + 1),
                order: FreeValenceOrderV1::Single,
            })
            .collect();
        graph
            .set_free_valence_topology(FreeValenceTopologyV1 { sites })
            .map_err(invalid)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn decisions(section: &str, name: &str) -> Vec<RuleDecision> {
    let mut output = vec![
        RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: match section {
                "P-29.1.2" => {
                    "classified and constructed the printed compound substituent group".into()
                }
                "P-29.1.3" => {
                    "classified and constructed the printed complex substituent group".into()
                }
                _ => "selected and constructed the preferred compound substituent prefix".into(),
            },
        },
        RuleDecision {
            rule_id: "en.iupac2013.p29.2".into(),
            source_section: "P-29.2".into(),
            summary: "preserved every receiving free-valence site in the fragment graph".into(),
        },
    ];
    output.push(if section == "P-57.3" {
        RuleDecision {
            // P-57.3, PDF pp. 467-468: systematic compound prefixes derived
            // from functional parents coexist with the retained P-34.2 forms.
            rule_id: "en.iupac2013.p-57.3".into(),
            source_section: "P-57.3".into(),
            summary:
                "constructed the systematic compound prefix derived from an organic functional-parent framework"
                    .into(),
        }
    } else {
        RuleDecision {
            // P-57.4, PDF pp. 468-469: compound and complex prefixes are
            // assembled backwards from the free valence, choosing the largest
            // nomenclaturally significant component at each choice.
            rule_id: "en.iupac2013.p-57.4".into(),
            source_section: "P-57.4".into(),
            summary:
                "constructed the compound or complex prefix backwards from the free valence using the largest eligible component at each step"
                    .into(),
        }
    });
    if matches!(
        name,
        "tert-butyl" | "benzyl" | "benzylidene" | "benzylidyne"
    ) {
        output.push(RuleDecision {
            // P-57.1.2, PDF p. 463: tert-butyl is retained as a preferred
            // prefix, but substitution of that retained prefix is forbidden.
            rule_id: "en.iupac2013.p-57.1.2".into(),
            source_section: "P-57.1.2".into(),
            summary:
                "selected an unsubstituted retained P-57.1.2 preferred prefix and preserved its free-valence order"
                    .into(),
        });
    }
    // P-29.6.2.3, PDF p. 312 cites the same systematic preferred graph as
    // the replacement for general-only p-tolyl.
    if name == "4-methylphenyl" {
        output.push(RuleDecision {
            rule_id: "en.iupac2013.p29.6.2.3".into(),
            source_section: "P-29.6.2.3".into(),
            summary: "selected 4-methylphenyl instead of general-only p-tolyl".into(),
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
        rule_area: "P-29.1 compound and complex substituent groups".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_six_definition_examples_are_reversible_graphs() {
        for specification in PREFIX_SPECS {
            let parsed = parse_p29_compound_prefix(specification.name).unwrap();
            assert_eq!(
                name_p29_compound_prefix(&parsed.graph).unwrap().name,
                specification.name
            );
        }
    }
}
