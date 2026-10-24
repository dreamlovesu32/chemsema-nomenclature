use super::p69_multicenter::V2Builder;
use crate::graph::BondKind;
use crate::graph_v2::ChemicalGraphV2;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P694ParseResultV2 {
    pub graph: ChemicalGraphV2,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Source {
    Platinole,
    Silaferrolane,
    Titanabicycle,
    Iridabenzene,
    Platinaanthracene,
    Platinabicycle,
    Platinacyclobutane,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    source: Source,
    method: &'static str,
}

const SPECS: &[Spec] = &[
    spec(
        "1,1-dichloro-2,3,4,5-tetramethylplatinole",
        Source::Platinole,
        "hantzsch-widman",
    ),
    spec(
        "1,1-dichloro-2,3,4,5-tetramethyl-1-platinacyclopenta-2,4-diene",
        Source::Platinole,
        "skeletal-replacement",
    ),
    spec(
        "2,2,2,2-tetracarbonyl-1,1-dichloro-1,2-silaferrolane",
        Source::Silaferrolane,
        "hantzsch-widman",
    ),
    spec(
        "2,2,2,2-tetracarbonyl-1,1-dichloro-1-sila-2-ferracyclopentane",
        Source::Silaferrolane,
        "skeletal-replacement",
    ),
    spec(
        "6,6-di(η⁵-cyclopenta-2,4-dien-1-ido)-6-titanabicyclo[3.2.0]heptane",
        Source::Titanabicycle,
        "skeletal-replacement",
    ),
    spec(
        "6,6-di(η⁵-cyclopenta-2,4-dien-1-yl)-6-titanabicyclo[3.2.0]heptane",
        Source::Titanabicycle,
        "skeletal-replacement",
    ),
    spec(
        "6,6-di(η⁵-cyclopentadienyl)-6-titanabicyclo[3.2.0]heptane",
        Source::Titanabicycle,
        "skeletal-replacement",
    ),
    spec(
        "1-carbonyl-3,5-dimethyl-1,1-bis(triethylphosphane)-1-iridabenzene",
        Source::Iridabenzene,
        "skeletal-replacement",
    ),
    spec(
        "9,9-[methylenebis(dimethylphosphane)]-10H-9-platinaanthracene",
        Source::Platinaanthracene,
        "skeletal-replacement",
    ),
    spec(
        "2,5-dimethoxy-7,7-bis(triphenylphosphane)-7-platinabicyclo[4.1.1]octane",
        Source::Platinabicycle,
        "skeletal-replacement",
    ),
    spec(
        "methyl 3-[1-iodo-1-methyl-1,1-bis(triethylphosphane)platinan-3-yl]-2-methylpropanoate",
        Source::Platinacyclobutane,
        "hantzsch-widman",
    ),
    spec(
        "methyl 3-[1-iodido-1-methanido-1,1-bis(triethylphosphane)platinetan-3-yl]-2-methylpropanoate",
        Source::Platinacyclobutane,
        "hantzsch-widman",
    ),
    spec(
        "methyl 3-[1-iodo-1-methyl-1,1-bis(triethylphosphane)-1-platinacyclobutan-3-yl]-2-methylpropanoate",
        Source::Platinacyclobutane,
        "skeletal-replacement",
    ),
];

pub fn p69_4_source_names() -> Vec<&'static str> {
    SPECS.iter().map(|spec| spec.name).collect()
}

// P-69.4, PDF pp. 781-782: extend Hantzsch-Widman using zero
// standard valence for the metal, or select a hydrocarbon ring and apply
// nondetachable skeletal-replacement "a" prefixes. Detachable prefixes
// and ligand names then adjust the parent to the observed formula.
// P-69.4 / P-12.4: structural nonmatch is not a failed chemical construction.
pub fn name_p69_4_graph_v2(graph: &ChemicalGraphV2) -> Result<NamingResult, NamingFailure> {
    attempt_p69_4_graph_v2(graph).into_result(|| {
        unsupported("not a graph-backed P-69.4 source or supported simple monometallacycle")
    })
}

pub(crate) fn attempt_p69_4_graph_v2(
    graph: &ChemicalGraphV2,
) -> crate::family::FamilyAttempt<NamingResult> {
    crate::family::FamilyAttempt::from_recognition(recognize_p69_4_graph_v2(graph))
}

fn recognize_p69_4_graph_v2(
    graph: &ChemicalGraphV2,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for spec in SPECS {
        let source = source_graph(spec.source);
        if graph == &source || graph.is_isomorphic_to(&source).map_err(invalid)? {
            return Ok(Some(result(spec)));
        }
    }
    if let Some((metal, ring_size, saturation, ligand, ligand_count)) =
        halogen_liganded_monometallacycle(graph)?
    {
        let name = halogen_liganded_name(
            metal,
            ring_size,
            saturation,
            ligand,
            ligand_count,
            "hantzsch-widman",
        )
        .expect("recognized liganded metallacycle has a reviewed name");
        return Ok(Some(generated_liganded_result(&name, "hantzsch-widman")));
    }
    if let Some((metal, ring_size)) = saturated_monometallacycle(graph)? {
        return Ok(Some(generated_result(
            &hantzsch_widman_saturated_name(metal, ring_size)
                .expect("recognized generated metallacycle has a reviewed name"),
            "hantzsch-widman",
        )));
    }
    if let Some((metal, ring_size)) = unsaturated_monometallacycle(graph)? {
        return Ok(Some(generated_result(
            &hantzsch_widman_unsaturated_name(metal, ring_size)
                .expect("recognized generated metallacycle has a reviewed name"),
            "hantzsch-widman",
        )));
    }
    Ok(None)
}

pub fn parse_p69_4_name_v2(name: &str) -> Result<P694ParseResultV2, NamingFailure> {
    if let Some(spec) = SPECS.iter().find(|spec| spec.name == name) {
        let named = result(spec);
        return Ok(P694ParseResultV2 {
            graph: source_graph(spec.source),
            canonical_name: named.name,
            decisions: named.decisions,
            kind: NameKind::Systematic,
        });
    }
    if let Ok(parsed) = parse_halogen_liganded_monometallacycle(name) {
        return Ok(parsed);
    }
    parse_saturated_monometallacycle(name)
}

// P-69.4 admits Groups 2-12 for skeletal replacement. These terms are
// transcribed from Red Book 2005 Table X, the inorganic source used by this
// chapter. Both Group 3 branches used by P-69.5 are retained. Copernicium is
// deliberately absent: it was named after Table X was published and the
// cited source supplies no reviewed `a` term for element 112.
const REVIEWED_METAL_A_PREFIXES: &[(u8, &str)] = &[
    // Group 2
    (4, "berylla"),
    (12, "magnesa"),
    (20, "calca"),
    (38, "stronta"),
    (56, "bara"),
    (88, "rada"),
    // Group 3, including both historical branches represented in P-69.5
    (21, "scanda"),
    (39, "yttra"),
    (57, "lanthana"),
    (71, "lutea"),
    (89, "actina"),
    (103, "lawrenca"),
    // Groups 4-12
    (22, "titana"),
    (40, "zircona"),
    (72, "hafna"),
    (104, "rutherforda"),
    (23, "vanada"),
    (41, "nioba"),
    (73, "tantala"),
    (105, "dubna"),
    (24, "chroma"),
    (42, "molybda"),
    (74, "tungsta"),
    (106, "seaborga"),
    (25, "mangana"),
    (43, "techneta"),
    (75, "rhena"),
    (107, "bohra"),
    (26, "ferra"),
    (44, "ruthena"),
    (76, "osma"),
    (108, "hassa"),
    (27, "cobalta"),
    (45, "rhoda"),
    (77, "irida"),
    (109, "meitnera"),
    (28, "nickela"),
    (46, "pallada"),
    (78, "platina"),
    (110, "darmstadta"),
    (29, "cupra"),
    (47, "argenta"),
    (79, "aura"),
    (111, "roentgena"),
    (30, "zinca"),
    (48, "cadma"),
    (80, "mercura"),
];

const SATURATED_HW_STEMS: &[(usize, &str)] = &[
    (3, "irane"),
    (4, "etane"),
    (5, "olane"),
    (6, "inane"),
    (7, "epane"),
    (8, "ocane"),
    (9, "onane"),
    (10, "ecane"),
];

const SATURATED_CYCLOALKANES: &[(usize, &str)] = &[
    (3, "cyclopropane"),
    (4, "cyclobutane"),
    (5, "cyclopentane"),
    (6, "cyclohexane"),
    (7, "cycloheptane"),
    (8, "cyclooctane"),
    (9, "cyclononane"),
    (10, "cyclodecane"),
];

const UNSATURATED_HW_STEMS: &[(usize, &str)] = &[
    (3, "irene"),
    (4, "ete"),
    (5, "ole"),
    (6, "ine"),
    (7, "epine"),
    (8, "ocine"),
    (9, "onine"),
    (10, "ecine"),
];

const UNSATURATED_CYCLOALKENES: &[(usize, &str)] = &[
    (3, "cycloprop-2-ene"),
    (4, "cyclobut-2-ene"),
    (5, "cyclopenta-2,4-diene"),
    (6, "cyclohexa-2,4-diene"),
    (7, "cyclohepta-2,4,6-triene"),
    (8, "cycloocta-2,4,6-triene"),
    (9, "cyclonona-2,4,6,8-tetraene"),
    (10, "cyclodeca-2,4,6,8-tetraene"),
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum SimpleRingSaturation {
    Saturated,
    Unsaturated,
}

const SIMPLE_HALOGEN_LIGANDS: &[(u8, &str)] =
    &[(9, "fluoro"), (17, "chloro"), (35, "bromo"), (53, "iodo")];

fn hantzsch_widman_saturated_name(metal: u8, ring_size: usize) -> Option<String> {
    let prefix = REVIEWED_METAL_A_PREFIXES
        .iter()
        .find_map(|(atomic_number, prefix)| (*atomic_number == metal).then_some(*prefix))?;
    let stem = SATURATED_HW_STEMS
        .iter()
        .find_map(|(size, stem)| (*size == ring_size).then_some(*stem))?;
    Some(format!("{}{stem}", prefix.trim_end_matches('a')))
}

fn skeletal_replacement_saturated_name(metal: u8, ring_size: usize) -> Option<String> {
    let prefix = REVIEWED_METAL_A_PREFIXES
        .iter()
        .find_map(|(atomic_number, prefix)| (*atomic_number == metal).then_some(*prefix))?;
    let parent = SATURATED_CYCLOALKANES
        .iter()
        .find_map(|(size, parent)| (*size == ring_size).then_some(*parent))?;
    Some(format!("1-{prefix}{parent}"))
}

fn hantzsch_widman_unsaturated_name(metal: u8, ring_size: usize) -> Option<String> {
    let prefix = REVIEWED_METAL_A_PREFIXES
        .iter()
        .find_map(|(atomic_number, prefix)| (*atomic_number == metal).then_some(*prefix))?;
    let stem = UNSATURATED_HW_STEMS
        .iter()
        .find_map(|(size, stem)| (*size == ring_size).then_some(*stem))?;
    Some(format!("{}{stem}", prefix.trim_end_matches('a')))
}

fn skeletal_replacement_unsaturated_name(metal: u8, ring_size: usize) -> Option<String> {
    let prefix = REVIEWED_METAL_A_PREFIXES
        .iter()
        .find_map(|(atomic_number, prefix)| (*atomic_number == metal).then_some(*prefix))?;
    let parent = UNSATURATED_CYCLOALKENES
        .iter()
        .find_map(|(size, parent)| (*size == ring_size).then_some(*parent))?;
    Some(format!("1-{prefix}{parent}"))
}

fn halogen_liganded_name(
    metal: u8,
    ring_size: usize,
    saturation: SimpleRingSaturation,
    ligand: u8,
    ligand_count: usize,
    method: &str,
) -> Option<String> {
    let ligand_name = SIMPLE_HALOGEN_LIGANDS
        .iter()
        .find_map(|(atomic_number, name)| (*atomic_number == ligand).then_some(*name))?;
    let multiplier = match ligand_count {
        1 => "",
        2 => "di",
        3 => "tri",
        4 => "tetra",
        _ => return None,
    };
    let locants = std::iter::repeat_n("1", ligand_count)
        .collect::<Vec<_>>()
        .join(",");
    let ligand_prefix = format!("{locants}-{multiplier}{ligand_name}");
    let parent = match (method, saturation) {
        ("hantzsch-widman", SimpleRingSaturation::Saturated) => {
            hantzsch_widman_saturated_name(metal, ring_size)?
        }
        ("hantzsch-widman", SimpleRingSaturation::Unsaturated) => {
            hantzsch_widman_unsaturated_name(metal, ring_size)?
        }
        ("skeletal-replacement", SimpleRingSaturation::Saturated) => {
            skeletal_replacement_saturated_name(metal, ring_size)?
        }
        ("skeletal-replacement", SimpleRingSaturation::Unsaturated) => {
            skeletal_replacement_unsaturated_name(metal, ring_size)?
        }
        _ => return None,
    };
    Some(if method == "hantzsch-widman" {
        format!("{ligand_prefix}{parent}")
    } else {
        format!("{ligand_prefix}-{parent}")
    })
}

fn parse_halogen_liganded_monometallacycle(name: &str) -> Result<P694ParseResultV2, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.4 name is empty or has outer whitespace"));
    }
    for &(ligand, _) in SIMPLE_HALOGEN_LIGANDS {
        for ligand_count in 1..=4 {
            let marker = halogen_liganded_name(
                78,
                5,
                SimpleRingSaturation::Unsaturated,
                ligand,
                ligand_count,
                "hantzsch-widman",
            )
            .expect("reviewed ligand marker can be rendered");
            let parent = hantzsch_widman_unsaturated_name(78, 5)
                .expect("platinum five-membered marker parent");
            let prefix = marker
                .strip_suffix(&parent)
                .expect("marker contains its parent");
            let Some(remainder) = name.strip_prefix(prefix) else {
                continue;
            };
            let (method, parent_name) = if let Some(parent_name) = remainder.strip_prefix('-') {
                ("skeletal-replacement", parent_name)
            } else {
                ("hantzsch-widman", remainder)
            };
            let base = parse_saturated_monometallacycle(parent_name)?;
            let (metal, ring_size, saturation) = simple_monometallacycle_properties(&base.graph)?
                .ok_or_else(|| {
                unsupported("P-69.4 ligand prefix lacks a simple ring parent")
            })?;
            let canonical_name = halogen_liganded_name(
                metal,
                ring_size,
                saturation,
                ligand,
                ligand_count,
                "hantzsch-widman",
            )
            .expect("parsed liganded metallacycle has a reviewed canonical name");
            let parsed = generated_liganded_result(name, method);
            return Ok(P694ParseResultV2 {
                graph: halogen_liganded_monometallacycle_graph(
                    metal,
                    ring_size,
                    saturation,
                    ligand,
                    ligand_count,
                ),
                canonical_name,
                decisions: parsed.decisions,
                kind: NameKind::Systematic,
            });
        }
    }
    Err(unsupported(
        "not a supported halogen-liganded simple monometallacycle name",
    ))
}

fn parse_saturated_monometallacycle(name: &str) -> Result<P694ParseResultV2, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid("P-69.4 name is empty or has outer whitespace"));
    }
    for &(metal, _) in REVIEWED_METAL_A_PREFIXES {
        for &(ring_size, _) in SATURATED_HW_STEMS {
            let hw = hantzsch_widman_saturated_name(metal, ring_size)
                .expect("reviewed metal and Hantzsch-Widman stem combine");
            let skeletal = skeletal_replacement_saturated_name(metal, ring_size)
                .expect("reviewed metal and cycloalkane parent combine");
            if name == hw || name == skeletal {
                let method = if name == hw {
                    "hantzsch-widman"
                } else {
                    "skeletal-replacement"
                };
                let parsed = generated_result(name, method);
                return Ok(P694ParseResultV2 {
                    graph: saturated_monometallacycle_graph(metal, ring_size),
                    canonical_name: hw,
                    decisions: parsed.decisions,
                    kind: NameKind::Systematic,
                });
            }
        }
        for &(ring_size, _) in UNSATURATED_HW_STEMS {
            let hw = hantzsch_widman_unsaturated_name(metal, ring_size)
                .expect("reviewed metal and unsaturated Hantzsch-Widman stem combine");
            let skeletal = skeletal_replacement_unsaturated_name(metal, ring_size)
                .expect("reviewed metal and unsaturated cycloalkene parent combine");
            if name == hw || name == skeletal {
                let method = if name == hw {
                    "hantzsch-widman"
                } else {
                    "skeletal-replacement"
                };
                let parsed = generated_result(name, method);
                return Ok(P694ParseResultV2 {
                    graph: unsaturated_monometallacycle_graph(metal, ring_size),
                    canonical_name: hw,
                    decisions: parsed.decisions,
                    kind: NameKind::Systematic,
                });
            }
        }
    }
    Err(unsupported("not a supported simple monometallacycle name"))
}

fn saturated_monometallacycle(
    graph: &ChemicalGraphV2,
) -> Result<Option<(u8, usize)>, NamingFailure> {
    if !graph.interactions.is_empty()
        || !graph.stereo.is_empty()
        || graph.components.len() != 1
        || graph.components[0].count != 1
    {
        return Ok(None);
    }
    let metals = graph
        .atoms
        .iter()
        .filter(|atom| {
            REVIEWED_METAL_A_PREFIXES
                .iter()
                .any(|(metal, _)| *metal == atom.atomic_number)
        })
        .collect::<Vec<_>>();
    if metals.len() != 1 || !(3..=10).contains(&graph.atoms.len()) {
        return Ok(None);
    }
    let metal = metals[0].atomic_number;
    let ring_size = graph.atoms.len();
    let canonical = saturated_monometallacycle_graph(metal, ring_size);
    if graph == &canonical || graph.is_isomorphic_to(&canonical).map_err(invalid)? {
        Ok(Some((metal, ring_size)))
    } else {
        Ok(None)
    }
}

fn saturated_monometallacycle_graph(metal: u8, ring_size: usize) -> ChemicalGraphV2 {
    simple_monometallacycle_graph(metal, ring_size, SimpleRingSaturation::Saturated, None)
}

fn simple_monometallacycle_graph(
    metal: u8,
    ring_size: usize,
    saturation: SimpleRingSaturation,
    ligands: Option<(u8, usize)>,
) -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("m1", metal, 0, 0);
    let carbons = (2..=ring_size)
        .map(|locant| format!("c{locant}"))
        .collect::<Vec<_>>();
    for (offset, carbon) in carbons.iter().enumerate() {
        let locant = offset + 2;
        let paired = locant % 2 == 0 && locant + 1 <= ring_size || locant % 2 == 1 && locant > 2;
        b.atom(
            carbon,
            6,
            if saturation == SimpleRingSaturation::Unsaturated && paired {
                1
            } else {
                2
            },
            0,
        );
    }
    b.bond("m1", &carbons[0], BondKind::Single);
    for (offset, pair) in carbons.windows(2).enumerate() {
        let left_locant = offset + 2;
        b.bond(
            &pair[0],
            &pair[1],
            if saturation == SimpleRingSaturation::Unsaturated && left_locant % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    b.bond(
        carbons.last().expect("ring has carbon atoms"),
        "m1",
        BondKind::Single,
    );
    if let Some((ligand, count)) = ligands {
        for index in 1..=count {
            let id = format!("x{index}");
            b.atom(&id, ligand, 0, 0);
            b.bond("m1", &id, BondKind::Single);
        }
    }
    b.finish()
}

fn unsaturated_monometallacycle(
    graph: &ChemicalGraphV2,
) -> Result<Option<(u8, usize)>, NamingFailure> {
    if !graph.interactions.is_empty()
        || !graph.stereo.is_empty()
        || graph.components.len() != 1
        || graph.components[0].count != 1
    {
        return Ok(None);
    }
    let metals = graph
        .atoms
        .iter()
        .filter(|atom| {
            REVIEWED_METAL_A_PREFIXES
                .iter()
                .any(|(metal, _)| *metal == atom.atomic_number)
        })
        .collect::<Vec<_>>();
    if metals.len() != 1 || !(3..=10).contains(&graph.atoms.len()) {
        return Ok(None);
    }
    let metal = metals[0].atomic_number;
    let ring_size = graph.atoms.len();
    let canonical = unsaturated_monometallacycle_graph(metal, ring_size);
    if graph == &canonical || graph.is_isomorphic_to(&canonical).map_err(invalid)? {
        Ok(Some((metal, ring_size)))
    } else {
        Ok(None)
    }
}

fn unsaturated_monometallacycle_graph(metal: u8, ring_size: usize) -> ChemicalGraphV2 {
    simple_monometallacycle_graph(metal, ring_size, SimpleRingSaturation::Unsaturated, None)
}

fn simple_monometallacycle_properties(
    graph: &ChemicalGraphV2,
) -> Result<Option<(u8, usize, SimpleRingSaturation)>, NamingFailure> {
    if let Some((metal, ring_size)) = saturated_monometallacycle(graph)? {
        return Ok(Some((metal, ring_size, SimpleRingSaturation::Saturated)));
    }
    if let Some((metal, ring_size)) = unsaturated_monometallacycle(graph)? {
        return Ok(Some((metal, ring_size, SimpleRingSaturation::Unsaturated)));
    }
    Ok(None)
}

fn halogen_liganded_monometallacycle(
    graph: &ChemicalGraphV2,
) -> Result<Option<(u8, usize, SimpleRingSaturation, u8, usize)>, NamingFailure> {
    if !graph.interactions.is_empty()
        || !graph.stereo.is_empty()
        || graph.components.len() != 1
        || graph.components[0].count != 1
    {
        return Ok(None);
    }
    let metals = graph
        .atoms
        .iter()
        .filter(|atom| {
            REVIEWED_METAL_A_PREFIXES
                .iter()
                .any(|(metal, _)| *metal == atom.atomic_number)
        })
        .collect::<Vec<_>>();
    if metals.len() != 1 {
        return Ok(None);
    }
    let metal = metals[0].atomic_number;
    let ligands = graph
        .atoms
        .iter()
        .filter(|atom| {
            SIMPLE_HALOGEN_LIGANDS
                .iter()
                .any(|(ligand, _)| *ligand == atom.atomic_number)
        })
        .collect::<Vec<_>>();
    if ligands.is_empty()
        || ligands.len() > 4
        || ligands
            .iter()
            .any(|atom| atom.atomic_number != ligands[0].atomic_number)
        || graph.atoms.iter().any(|atom| {
            atom.atomic_number != 6
                && atom.atomic_number != metal
                && atom.atomic_number != ligands[0].atomic_number
        })
    {
        return Ok(None);
    }
    let ring_size = graph.atoms.len() - ligands.len();
    if !(3..=10).contains(&ring_size) {
        return Ok(None);
    }
    for saturation in [
        SimpleRingSaturation::Saturated,
        SimpleRingSaturation::Unsaturated,
    ] {
        let canonical = halogen_liganded_monometallacycle_graph(
            metal,
            ring_size,
            saturation,
            ligands[0].atomic_number,
            ligands.len(),
        );
        if graph == &canonical || graph.is_isomorphic_to(&canonical).map_err(invalid)? {
            return Ok(Some((
                metal,
                ring_size,
                saturation,
                ligands[0].atomic_number,
                ligands.len(),
            )));
        }
    }
    Ok(None)
}

fn halogen_liganded_monometallacycle_graph(
    metal: u8,
    ring_size: usize,
    saturation: SimpleRingSaturation,
    ligand: u8,
    ligand_count: usize,
) -> ChemicalGraphV2 {
    simple_monometallacycle_graph(metal, ring_size, saturation, Some((ligand, ligand_count)))
}

fn generated_liganded_result(name: &str, method: &str) -> NamingResult {
    let mut result = generated_result(name, method);
    result.decisions[1].summary =
        "represented the ring metal with zero standard valence and named each explicit metal-bound halogen with a detachable ligand prefix".into();
    result.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-69.4.detachable-modification".into(),
        source_section: "P-69.4".into(),
        summary: "applied the represented metal-ligand name and multiplicity at metal locant 1"
            .into(),
    });
    result
}

fn generated_result(name: &str, method: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: format!("en.iupac2013.p-69.4.{method}"),
                source_section: "P-69.4".into(),
                summary: if method == "hantzsch-widman" {
                    "extended the Hantzsch-Widman system to the represented zero-standard-valence metal and selected the applicable Table 2.5 ring stem".into()
                } else {
                    "selected the hydrocarbon ring parent with the represented saturation and replaced locant 1 by the metal with its nondetachable a prefix".into()
                },
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.4.zero-standard-valence".into(),
                source_section: "P-69.4".into(),
                summary: "represented the ring metal with zero standard valence and no unrepresented hydrogen or detachable ligand".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Systematic,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: format!("en.iupac2013.p-69.4.{}", spec.method),
                source_section: "P-69.4".into(),
                summary: format!("constructed the metallacyclic parent by the {} method", spec.method),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-69.4.detachable-modification".into(),
                source_section: "P-69.4".into(),
                summary: "applied detachable substituent and metal-ligand names to the represented formula".into(),
            },
        ],
        warnings: Vec::new(),
    }
}

fn source_graph(source: Source) -> ChemicalGraphV2 {
    match source {
        Source::Platinole => platinole(),
        Source::Silaferrolane => silaferrolane(),
        Source::Titanabicycle => titanabicycle(),
        Source::Iridabenzene => iridabenzene(),
        Source::Platinaanthracene => platinaanthracene(),
        Source::Platinabicycle => platinabicycle(),
        Source::Platinacyclobutane => platinacyclobutane(),
    }
}

fn methyl(b: &mut V2Builder, parent: &str, id: &str) {
    b.atom(id, 6, 3, 0);
    b.bond(parent, id, BondKind::Single);
}

fn halogen(b: &mut V2Builder, parent: &str, id: &str, z: u8) {
    b.atom(id, z, 0, 0);
    b.bond(parent, id, BondKind::Single);
}

fn carbonyl(b: &mut V2Builder, parent: &str, stem: &str) {
    let c = format!("{stem}c");
    let o = format!("{stem}o");
    b.atom(&c, 6, 0, 0);
    b.atom(&o, 8, 0, 0);
    b.bond(parent, &c, BondKind::Single);
    b.bond(&c, &o, BondKind::Triple);
}

fn phosphane(b: &mut V2Builder, metal: &str, stem: &str, phenyl: bool) {
    let p = format!("{stem}p");
    b.atom(&p, 15, 0, 0);
    b.bond(metal, &p, BondKind::Single);
    for branch in 1..=3 {
        if phenyl {
            let ring = b.ring(&format!("{stem}ph{branch}"), 6, 0);
            b.bond(&p, &ring[0], BondKind::Single);
        } else {
            let c1 = format!("{stem}e{branch}a");
            let c2 = format!("{stem}e{branch}b");
            b.atom(&c1, 6, 2, 0);
            b.atom(&c2, 6, 3, 0);
            b.bond(&p, &c1, BondKind::Single);
            b.bond(&c1, &c2, BondKind::Single);
        }
    }
}

fn platinole() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("pt", 78, 0, 0);
    for index in 2..=5 {
        let c = format!("c{index}");
        b.atom(&c, 6, 0, 0);
        methyl(&mut b, &c, &format!("me{index}"));
    }
    for (left, right, kind) in [
        ("pt", "c2", BondKind::Single),
        ("c2", "c3", BondKind::Double),
        ("c3", "c4", BondKind::Single),
        ("c4", "c5", BondKind::Double),
        ("c5", "pt", BondKind::Single),
    ] {
        b.bond(left, right, kind);
    }
    halogen(&mut b, "pt", "cl1", 17);
    halogen(&mut b, "pt", "cl2", 17);
    b.finish()
}

fn silaferrolane() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("si", 14, 0, 0);
    b.atom("fe", 26, 0, 0);
    for index in 3..=5 {
        b.atom(&format!("c{index}"), 6, 2, 0);
    }
    for (left, right) in [
        ("si", "fe"),
        ("fe", "c3"),
        ("c3", "c4"),
        ("c4", "c5"),
        ("c5", "si"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    halogen(&mut b, "si", "cl1", 17);
    halogen(&mut b, "si", "cl2", 17);
    for index in 1..=4 {
        carbonyl(&mut b, "fe", &format!("co{index}"));
    }
    b.finish()
}

fn titanabicycle() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("ti", 22, 0, 0);
    for index in [1, 2, 3, 4, 5, 7] {
        b.atom(&format!("c{index}"), 6, 2, 0);
    }
    for (left, right) in [
        ("c1", "c2"),
        ("c2", "c3"),
        ("c3", "c4"),
        ("c4", "ti"),
        ("c1", "c5"),
        ("c5", "c7"),
        ("c7", "ti"),
        ("c1", "ti"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    for stem in ["a", "d"] {
        let cp = b.ring(stem, 5, -1);
        b.coordinate(&format!("{stem}eta5"), &cp, &["ti"]);
    }
    b.finish()
}

fn iridabenzene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("ir", 77, 0, 0);
    for index in 2..=6 {
        b.atom(&format!("c{index}"), 6, 1, 0);
    }
    for (left, right) in [
        ("ir", "c2"),
        ("c2", "c3"),
        ("c3", "c4"),
        ("c4", "c5"),
        ("c5", "c6"),
        ("c6", "ir"),
    ] {
        b.bond(left, right, BondKind::Aromatic);
    }
    for index in [3, 5] {
        let c = format!("c{index}");
        b.set_hydrogens(&c, 0);
        methyl(&mut b, &c, &format!("me{index}"));
    }
    carbonyl(&mut b, "ir", "co");
    phosphane(&mut b, "ir", "pa", false);
    phosphane(&mut b, "ir", "pb", false);
    b.finish()
}

fn platinaanthracene() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("pt", 78, 0, 0);
    let left = b.ring("l", 6, 0);
    let right = b.ring("r", 6, 0);
    b.atom("c10", 6, 2, 0);
    b.bond(&left[1], "pt", BondKind::Single);
    b.bond("pt", &right[0], BondKind::Single);
    b.bond(&left[2], "c10", BondKind::Single);
    b.bond("c10", &right[5], BondKind::Single);
    b.atom("bridge", 6, 2, 0);
    for stem in ["pa", "pb"] {
        let p = format!("{stem}p");
        b.atom(&p, 15, 0, 0);
        b.bond("pt", &p, BondKind::Single);
        b.bond("bridge", &p, BondKind::Single);
        methyl(&mut b, &p, &format!("{stem}m1"));
        methyl(&mut b, &p, &format!("{stem}m2"));
    }
    b.finish()
}

fn platinabicycle() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("pt", 78, 0, 0);
    for index in [1, 2, 3, 4, 5, 6, 8] {
        b.atom(&format!("c{index}"), 6, 2, 0);
    }
    for (left, right) in [
        ("c1", "c2"),
        ("c2", "c3"),
        ("c3", "c4"),
        ("c4", "c5"),
        ("c5", "c6"),
        ("c6", "pt"),
        ("pt", "c1"),
        ("c1", "c8"),
        ("c8", "pt"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    for index in [2, 5] {
        let c = format!("c{index}");
        let o = format!("o{index}");
        b.set_hydrogens(&c, 1);
        b.atom(&o, 8, 0, 0);
        b.bond(&c, &o, BondKind::Single);
        methyl(&mut b, &o, &format!("ome{index}"));
    }
    phosphane(&mut b, "pt", "pa", true);
    phosphane(&mut b, "pt", "pb", true);
    b.finish()
}

fn platinacyclobutane() -> ChemicalGraphV2 {
    let mut b = V2Builder::new();
    b.atom("pt", 78, 0, 0);
    for index in 2..=4 {
        b.atom(&format!("c{index}"), 6, 2, 0);
    }
    for (left, right) in [("pt", "c2"), ("c2", "c3"), ("c3", "c4"), ("c4", "pt")] {
        b.bond(left, right, BondKind::Single);
    }
    halogen(&mut b, "pt", "i", 53);
    methyl(&mut b, "pt", "ptme");
    phosphane(&mut b, "pt", "pa", false);
    phosphane(&mut b, "pt", "pb", false);
    b.set_hydrogens("c3", 1);
    for (id, z, h) in [
        ("side1", 6, 2),
        ("side2", 6, 1),
        ("sideme", 6, 3),
        ("co", 6, 0),
        ("oxo", 8, 0),
        ("ester", 8, 0),
        ("esterme", 6, 3),
    ] {
        b.atom(id, z, h, 0);
    }
    for (left, right) in [
        ("c3", "side1"),
        ("side1", "side2"),
        ("side2", "sideme"),
        ("side2", "co"),
        ("co", "ester"),
        ("ester", "esterme"),
    ] {
        b.bond(left, right, BondKind::Single);
    }
    b.bond("co", "oxo", BondKind::Double);
    b.finish()
}

const fn spec(name: &'static str, source: Source, method: &'static str) -> Spec {
    Spec {
        name,
        source,
        method,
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
        rule_area: "P-69.4 metallacycles".into(),
    }
}
