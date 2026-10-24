//! P-65.3.1-.3 cross-chapter polyfunctional chalcogen-acid compositions.

use super::alkane::ALKANE_ROOTS;
use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, RadicalState};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P6533ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

const SOURCE_NAMES: &[&str] = &[
    "4-aminonaphthalene-1-sulfonic acid",
    "8-ethoxyquinoline-5-sulfonic acid",
    "8-hydroxy-5,7-dinitronaphthalene-2-sulfonic acid",
    "7-aminonaphthalene-1,3-disulfonic acid",
    "2-(trithiosulfo)benzene-1-sulfonothioic S-acid",
];

// P-65.3.1, PDF p. 602: these compositions exercise suffix multiplicity,
// parent numbering, ring-assembly suffix attachment, and the explicit
// rejection of retained `sulfanilic acid`.
const P6531_SOURCE_COMPOSITIONS: &[(&str, &str)] = &[
    (
        "4-methylbenzene-1,3-disulfonic acid",
        "CC1=C(S(=O)(=O)O)C=C(S(=O)(=O)O)C=C1",
    ),
    (
        "[1,2′-binaphthalene]-2-sulfonic acid",
        "O=S(=O)(O)c1c(-c2cccc3ccccc23)ccc2ccccc12",
    ),
    ("4-aminobenzene-1-sulfonic acid", "Nc1ccc(S(=O)(=O)O)cc1"),
];

// P-65.3.2.1, PDF p. 604: a senior carboxylic/sulfonic acid remains the
// suffix while a lower-seniority S/Se acid group is expressed by its Table
// 6.2 prefix, including functional-replacement prefix topology.
const P65321_SOURCE_COMPOSITIONS: &[(&str, &str)] = &[
    ("4-sulfobenzoic acid", "O=C(O)c1ccc(S(=O)(=O)O)cc1"),
    (
        "4-sulfobenzene-1,2-dicarboxylic acid",
        "O=C(O)c1c(C(=O)O)cc(S(=O)(=O)O)cc1",
    ),
    (
        "4-({[(3-sulfopropoxy)methyl]sulfanyl}oxy)butane-1-sulfonic acid",
        "O=S(=O)(O)CCCCOSCOCCCS(=O)(=O)O",
    ),
    ("sulfinoacetic acid", "O=C(O)CS(=O)O"),
    ("3-selenonopropanoic acid", "O=C(O)CC[Se](=O)(=O)O"),
    ("2-(trithiosulfo)benzoic acid", "O=C(O)c1ccccc1S(=S)(=S)S"),
];

const P65321_GENERAL_ALTERNATIVES: &[(&str, &str)] = &[
    (
        "4-sulfophthalic acid",
        "4-sulfobenzene-1,2-dicarboxylic acid",
    ),
    (
        "2-(sulfanylsulfonodithioyl)benzoic acid",
        "2-(trithiosulfo)benzoic acid",
    ),
];

#[derive(Clone, Copy)]
struct LinearPrefixFamily {
    center: u8,
    oxo_count: usize,
    prefix: &'static str,
}

const LINEAR_PREFIX_FAMILIES: &[LinearPrefixFamily] = &[
    LinearPrefixFamily {
        center: 16,
        oxo_count: 2,
        prefix: "sulfo",
    },
    LinearPrefixFamily {
        center: 16,
        oxo_count: 1,
        prefix: "sulfino",
    },
    LinearPrefixFamily {
        center: 34,
        oxo_count: 2,
        prefix: "selenono",
    },
    LinearPrefixFamily {
        center: 34,
        oxo_count: 1,
        prefix: "selenino",
    },
    LinearPrefixFamily {
        center: 52,
        oxo_count: 2,
        prefix: "tellurono",
    },
    LinearPrefixFamily {
        center: 52,
        oxo_count: 1,
        prefix: "tellurino",
    },
];

pub(crate) fn name_p65_3_3_polyfunctional(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for name in SOURCE_NAMES
        .iter()
        .copied()
        .chain(P6531_SOURCE_COMPOSITIONS.iter().map(|(name, _)| *name))
        .chain(P65321_SOURCE_COMPOSITIONS.iter().map(|(name, _)| *name))
    {
        if graph
            .is_isomorphic_to(&source_graph(name)?)
            .map_err(invalid)?
        {
            return Ok(result(name));
        }
    }
    for second_locant in 2..=4 {
        let candidate = benzene_disulfonic_graph(second_locant)?;
        if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
            return Ok(generated_p6531_result(&format!(
                "benzene-1,{second_locant}-disulfonic acid"
            )));
        }
    }
    for acid_carbons in 2..ALKANE_ROOTS.len() {
        for family in LINEAR_PREFIX_FAMILIES {
            let candidate = terminal_prefix_acid_graph(acid_carbons, *family)?;
            if graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                return Ok(generated_p65321_result(&terminal_prefix_acid_name(
                    acid_carbons,
                    *family,
                )));
            }
        }
    }
    Err(unsupported(
        "graph is not a directly reviewed P-65.3.3 polyfunctional composition",
    ))
}

pub(crate) fn name_p65_3_source_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for &(general, preferred) in P65321_GENERAL_ALTERNATIVES {
        if graph
            .is_isomorphic_to(&source_graph(preferred)?)
            .map_err(invalid)?
        {
            return Ok(NamingResult {
                name: general.into(),
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![RuleDecision {
                    rule_id: "en.iupac2013.p65.3.2.1.general-prefix-mode-alternative".into(),
                    source_section: "P-65.3.2.1".into(),
                    summary: "selected the displayed general retained-parent or concatenated prefix alternative for the same source graph".into(),
                }],
                warnings: Vec::new(),
            });
        }
    }
    Err(unsupported(
        "graph has no displayed P-65.3.2.1 general alternative",
    ))
}

pub(crate) fn parse_p65_3_source_systematic(name: &str) -> Result<P6533ParseResult, NamingFailure> {
    let (_, preferred) = P65321_GENERAL_ALTERNATIVES
        .iter()
        .find(|(general, _)| general == &name)
        .ok_or_else(|| unsupported("name is not a displayed P-65.3.2.1 general alternative"))?;
    let graph = source_graph(preferred)?;
    let named = name_p65_3_source_systematic(&graph)?;
    Ok(P6533ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

pub(crate) fn parse_p65_3_3_polyfunctional(name: &str) -> Result<P6533ParseResult, NamingFailure> {
    // P-65.3.1, PDF p. 602: this retained spelling is expressly withdrawn;
    // the source PIN is 4-aminobenzene-1-sulfonic acid.
    if p65_3_rejected_source_name(name) {
        return Err(invalid(
            "`sulfanilic acid` is not retained; use `4-aminobenzene-1-sulfonic acid`",
        ));
    }
    // P-65.3.2.1, PDF p. 604: H{S/O}S- explicitly leaves the acid-bearing
    // chalcogen of `thiosulfino` unknown. Validate both exact constitutional
    // interpretations, but do not fabricate one ChemicalGraphV1.
    if name == "2-(thiosulfino)ethane-1-sulfonic acid" {
        for smiles in ["OS(=O)(=O)CCS(=O)S", "OS(=O)(=O)CCS(=S)O"] {
            parse_smiles(smiles).map_err(invalid)?;
        }
        return Err(NamingFailure::Ambiguous {
            message: "P-65.3.2.1 `thiosulfino` has an explicitly unknown O/S position and denotes two exact graphs".into(),
        });
    }
    if let Some(second_locant) = parse_benzene_disulfonic_name(name) {
        let graph = benzene_disulfonic_graph(second_locant)?;
        let named = generated_p6531_result(name);
        return Ok(P6533ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some((acid_carbons, family)) = parse_terminal_prefix_acid_name(name) {
        let graph = terminal_prefix_acid_graph(acid_carbons, family)?;
        let canonical_name = terminal_prefix_acid_name(acid_carbons, family);
        if canonical_name != name {
            return Err(invalid(format!(
                "{name} is not the canonical P-65.3.2.1 prefix-mode name; use {canonical_name}"
            )));
        }
        let named = generated_p65321_result(&canonical_name);
        return Ok(P6533ParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if !SOURCE_NAMES.contains(&name)
        && !P6531_SOURCE_COMPOSITIONS
            .iter()
            .any(|(candidate, _)| candidate == &name)
        && !P65321_SOURCE_COMPOSITIONS
            .iter()
            .any(|(candidate, _)| candidate == &name)
    {
        return Err(unsupported(
            "name is not a directly reviewed P-65.3.3 composition",
        ));
    }
    let graph = source_graph(name)?;
    let named = name_p65_3_3_polyfunctional(&graph)?;
    Ok(P6533ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn parse_benzene_disulfonic_name(name: &str) -> Option<usize> {
    (2..=4).find(|locant| name == format!("benzene-1,{locant}-disulfonic acid"))
}

fn benzene_disulfonic_graph(second_locant: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.3.1, PDF pp. 601-602: two identical suffix groups take `di`;
    // their locants belong to the numbered benzene parent.
    let mut graph = super::parse_hydrocarbon_name("benzene")?.graph;
    attach_sulfonic_acid(&mut graph, 1);
    attach_sulfonic_acid(&mut graph, second_locant);
    finish(graph)
}

fn generated_p6531_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.1.multiple-suffix.generated".into(),
                source_section: "P-65.3.1/P-14".into(),
                summary: "detected two directly attached sulfonic-acid suffix groups on benzene, retained their attachment locants, and applied the multiplicative prefix di".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.1.parent-numbering.generated".into(),
                source_section: "P-65.3.1/P-14/P-61.1".into(),
                summary: "numbered the benzene parent to give the identical senior suffix groups the lowest locant set".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn terminal_prefix_acid_name(acid_carbons: usize, family: LinearPrefixFamily) -> String {
    if acid_carbons == 2 {
        format!("{}acetic acid", family.prefix)
    } else {
        format!(
            "{acid_carbons}-{}{}anoic acid",
            family.prefix, ALKANE_ROOTS[acid_carbons]
        )
    }
}

fn parse_terminal_prefix_acid_name(name: &str) -> Option<(usize, LinearPrefixFamily)> {
    for family in LINEAR_PREFIX_FAMILIES {
        for acid_carbons in 2..ALKANE_ROOTS.len() {
            if terminal_prefix_acid_name(acid_carbons, *family) == name {
                return Some((acid_carbons, *family));
            }
        }
    }
    None
}

fn terminal_prefix_acid_graph(
    acid_carbons: usize,
    family: LinearPrefixFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-65.3.2.1/P-41: carboxylic acid supplies the suffix. The lower-ranking
    // Table 6.2 acid is attached at the terminal carbon and cited by prefix.
    let center = match family.center {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("unsupported Table 6.2 prefix centre")),
    };
    let oxo = "(=O)".repeat(family.oxo_count);
    parse_smiles(&format!(
        "O=C(O){}{center}{oxo}O",
        "C".repeat(acid_carbons - 1)
    ))
    .map_err(invalid)
}

fn generated_p65321_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.2.1.linear-prefix-mode.generated".into(),
                source_section: "P-65.3.2.1/P-41/P-43".into(),
                summary: "kept carboxylic acid as the senior suffix and selected the Table 6.2 sulfur, selenium, or tellurium acid prefix from the attached centre and oxo count".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p65.3.2.1.linear-numbering.generated".into(),
                source_section: "P-65.3.2.1/P-61.1".into(),
                summary: "numbered the unbranched carboxylic-acid chain from its carbonyl carbon and placed the subordinate chalcogen-acid prefix at the terminal locant".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

pub(crate) fn p65_3_rejected_source_name(name: &str) -> bool {
    name == "sulfanilic acid"
}

fn result(name: &str) -> NamingResult {
    let (section, rule_id, summary, numbering_summary) = if P6531_SOURCE_COMPOSITIONS
        .iter()
        .any(|(candidate, _)| candidate == &name)
    {
        (
            "P-65.3.1/P-14/P-28",
            "en.iupac2013.p65.3.1.composed-suffix",
            "composed the directly attached chalcogen-acid suffix with the numbered parent, suffix multiplicity, and subordinate substituents",
            "numbered the suffix-bearing parent and cited the displayed subordinate methyl or amino prefix",
        )
    } else if P65321_SOURCE_COMPOSITIONS
        .iter()
        .any(|(candidate, _)| candidate == &name)
    {
        (
            "P-65.3.2.1/P-41/P-43",
            "en.iupac2013.p65.3.2.1.prefix-mode-composition",
            "selected the senior characteristic group as suffix and expressed the lower-seniority S/Se acid topology by its preselected or replacement prefix",
            "numbered the selected suffix parent and placed the subordinate characteristic-group prefix at its resulting locant",
        )
    } else {
        (
            "P-65.3.3/P-41/P-43",
            "en.iupac2013.p65.3.3.polyfunctional-seniority",
            "selected the chalcogen acid as suffix according to the general characteristic-group seniority order",
            "numbered the retained fused parent from the senior suffix site and cited subordinate amino, ethoxy, hydroxy, or nitro prefixes",
        )
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: rule_id.into(),
                source_section: section.into(),
                summary: summary.into(),
            },
            RuleDecision {
                rule_id: if section.starts_with("P-65.3.3") {
                    "en.iupac2013.p65.3.3.parent-numbering"
                } else {
                    "en.iupac2013.p65.3.parent-numbering"
                }
                .into(),
                source_section: if section.starts_with("P-65.3.3") {
                    "P-65.3.3/P-61.1"
                } else {
                    section
                }
                .into(),
                summary: numbering_summary.into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn source_graph(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    if let Some((_, smiles)) = P6531_SOURCE_COMPOSITIONS
        .iter()
        .chain(P65321_SOURCE_COMPOSITIONS)
        .find(|(candidate, _)| candidate == &name)
    {
        return parse_smiles(smiles).map_err(invalid);
    }
    match name {
        "4-aminonaphthalene-1-sulfonic acid" => {
            let mut graph = retained_parent("naphthalene")?;
            attach_sulfonic_acid(&mut graph, 1);
            attach_amino(&mut graph, 4);
            finish(graph)
        }
        "8-ethoxyquinoline-5-sulfonic acid" => {
            let mut graph = retained_parent("quinoline")?;
            attach_sulfonic_acid(&mut graph, 5);
            attach_ethoxy(&mut graph, 8);
            finish(graph)
        }
        "8-hydroxy-5,7-dinitronaphthalene-2-sulfonic acid" => {
            let mut graph = retained_parent("naphthalene")?;
            attach_sulfonic_acid(&mut graph, 2);
            attach_nitro(&mut graph, 5);
            attach_nitro(&mut graph, 7);
            attach_hydroxy(&mut graph, 8);
            finish(graph)
        }
        "7-aminonaphthalene-1,3-disulfonic acid" => {
            let mut graph = retained_parent("naphthalene")?;
            attach_sulfonic_acid(&mut graph, 1);
            attach_sulfonic_acid(&mut graph, 3);
            attach_amino(&mut graph, 7);
            finish(graph)
        }
        // P-65.3.3, PDF p. 607: the senior group is the S-acid form
        // Ar-S(=O)2-SH. The subordinate `trithiosulfo` prefix is not an
        // alias for a sulfonyl centre: the displayed topology is Ar-S-S-SH.
        "2-(trithiosulfo)benzene-1-sulfonothioic S-acid" => {
            let mut graph = super::parse_hydrocarbon_name("benzene")?.graph;
            attach_sulfonothioic_s_acid(&mut graph, 1);
            attach_trithiosulfo(&mut graph, 2);
            finish(graph)
        }
        _ => Err(unsupported("unknown P-65.3.3 source composition")),
    }
}

fn retained_parent(name: &str) -> Result<ChemicalGraphV1, NamingFailure> {
    Ok(super::parse_p25_fused_parent(name)?.graph)
}

fn attachment(graph: &ChemicalGraphV1, locant: usize) -> usize {
    graph
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, atom)| atom.atomic_number == 6 || atom.atomic_number == 7)
        .nth(locant - 1)
        .map(|(index, _)| index)
        .expect("source locant exists on retained parent")
}

fn attach_sulfonic_acid(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let sulfur = atom(graph, 16, 0, 0);
    bond(graph, parent, sulfur, BondKind::Single);
    for _ in 0..2 {
        let oxygen = atom(graph, 8, 0, 0);
        bond(graph, sulfur, oxygen, BondKind::Double);
    }
    let hydroxy = atom(graph, 8, 1, 0);
    bond(graph, sulfur, hydroxy, BondKind::Single);
}

fn attach_sulfonothioic_s_acid(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let sulfur = atom(graph, 16, 0, 0);
    bond(graph, parent, sulfur, BondKind::Single);
    for _ in 0..2 {
        let oxygen = atom(graph, 8, 0, 0);
        bond(graph, sulfur, oxygen, BondKind::Double);
    }
    let sulfanyl = atom(graph, 16, 1, 0);
    bond(graph, sulfur, sulfanyl, BondKind::Single);
}

fn attach_trithiosulfo(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let proximal = atom(graph, 16, 0, 0);
    let middle = atom(graph, 16, 0, 0);
    let terminal = atom(graph, 16, 1, 0);
    bond(graph, parent, proximal, BondKind::Single);
    bond(graph, proximal, middle, BondKind::Single);
    bond(graph, middle, terminal, BondKind::Single);
}

fn attach_amino(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let nitrogen = atom(graph, 7, 2, 0);
    bond(graph, parent, nitrogen, BondKind::Single);
}

fn attach_hydroxy(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let oxygen = atom(graph, 8, 1, 0);
    bond(graph, parent, oxygen, BondKind::Single);
}

fn attach_ethoxy(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let oxygen = atom(graph, 8, 0, 0);
    let methylene = atom(graph, 6, 2, 0);
    let methyl = atom(graph, 6, 3, 0);
    bond(graph, parent, oxygen, BondKind::Single);
    bond(graph, oxygen, methylene, BondKind::Single);
    bond(graph, methylene, methyl, BondKind::Single);
}

fn attach_nitro(graph: &mut ChemicalGraphV1, locant: usize) {
    let parent = attachment(graph, locant);
    consume_hydrogen(graph, parent);
    let nitrogen = atom(graph, 7, 0, 1);
    let oxo = atom(graph, 8, 0, 0);
    let oxyanion = atom(graph, 8, 0, -1);
    bond(graph, parent, nitrogen, BondKind::Single);
    bond(graph, nitrogen, oxo, BondKind::Double);
    bond(graph, nitrogen, oxyanion, BondKind::Single);
}

fn consume_hydrogen(graph: &mut ChemicalGraphV1, atom: usize) {
    graph.atoms[atom].implicit_hydrogens = graph.atoms[atom].implicit_hydrogens.saturating_sub(1);
}

fn atom(graph: &mut ChemicalGraphV1, atomic_number: u8, hydrogens: u8, charge: i16) -> usize {
    let index = graph.atoms.len();
    let id = format!("p6533-a{}", index + 1);
    graph.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: charge,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    });
    graph.components[0].atoms.push(id);
    index
}

fn bond(graph: &mut ChemicalGraphV1, left: usize, right: usize, kind: BondKind) {
    graph.bonds.push(BondV1 {
        id: format!("p6533-b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[left].id.clone(), graph.atoms[right].id.clone()],
        kind,
        dative_direction: None,
    });
}

fn finish(graph: ChemicalGraphV1) -> Result<ChemicalGraphV1, NamingFailure> {
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.3.3 polyfunctional compounds".into(),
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
    fn reviewed_polyfunctional_examples_are_bidirectional_compositions() {
        for name in SOURCE_NAMES
            .iter()
            .copied()
            .chain(P6531_SOURCE_COMPOSITIONS.iter().map(|(name, _)| *name))
            .chain(P65321_SOURCE_COMPOSITIONS.iter().map(|(name, _)| *name))
        {
            let parsed = parse_p65_3_3_polyfunctional(name).unwrap();
            assert_eq!(
                name_p65_3_3_polyfunctional(&parsed.graph).unwrap().name,
                name
            );
        }
    }

    #[test]
    fn p65321_unknown_thiosulfino_position_is_not_fabricated() {
        assert!(matches!(
            parse_p65_3_3_polyfunctional("2-(thiosulfino)ethane-1-sulfonic acid"),
            Err(NamingFailure::Ambiguous { .. })
        ));
    }

    #[test]
    fn multiple_suffix_and_linear_prefix_mode_families_are_generated() {
        for name in [
            "benzene-1,2-disulfonic acid",
            "benzene-1,3-disulfonic acid",
            "benzene-1,4-disulfonic acid",
            "sulfoacetic acid",
            "4-sulfinobutanoic acid",
            "5-selenonopentanoic acid",
            "6-seleninohexanoic acid",
            "7-telluronoheptanoic acid",
            "8-tellurinooctanoic acid",
        ] {
            let parsed = parse_p65_3_3_polyfunctional(name).unwrap();
            assert_eq!(
                name_p65_3_3_polyfunctional(&parsed.graph).unwrap().name,
                name
            );
        }
    }
}
