use super::p67_polyacid_derivatives::GraphBuilder;
use super::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use super::alkane::ALKANE_ROOTS;
use super::parent_hydrides::{
    AcyclicParentFamily, ParentHydrideDesignation, name_acyclic_parent_hydride,
    parse_acyclic_parent_hydride,
};
use crate::graph::{
    BondKind, ChemicalGraphV1, FreeValenceOrderV1, FreeValenceSiteV1, FreeValenceTopologyV1,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P682Group14ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

const NAMES: &[&str] = &[
    "digermoxane",
    "tridecastannane",
    "trigermaselenane",
    "docosasiloxane",
    "diplumbatellurane",
    "2,5,8,11-tetrasiladodecane",
    "tetrastannetane",
    "1,3,2-dithiagermolane",
    "1,3,5,7,2,4,6,8-tetroxatetragermocane",
    "2,4,6,8,9,10-hexathia-1,3,5,7-tetrasilaadamantane",
    "5-silaspiro[4.5]decane",
    "silyl",
    "germyl",
    "stannyl",
    "plumbyl",
    "silanediyl",
    "germanediyl",
    "stannanediyl",
    "plumbanediyl",
    "silanylylidene",
    "germanylylidene",
    "stannanylylidene",
    "plumbanylylidene",
    "silanetriyl",
    "germanetriyl",
    "stannanetriyl",
    "plumbanetriyl",
    "silanediylidene",
    "germanediylidene",
    "stannanediylidene",
    "plumbanediylidene",
    "silanetetrayl",
    "germanetetrayl",
    "stannanetetrayl",
    "plumbanetetrayl",
    "silylidene",
    "germylidene",
    "stannylidene",
    "plumbylidene",
    "germylidyne",
    "stannylidyne",
    "silylidyne",
    "plumbylidyne",
    "disilanyl",
    "trigerman-1-ylidene",
    "disilane-1,2-diyl",
    "disilane-1,1-diyl",
    "hexasilinanyl",
    "2-benzosilin-2-yl",
    "digermene",
    "1,2,3,4-tetrahydrogermine",
    "trihydroxysilyl",
    "dihydroxy(sulfanyl)silyl",
    "silanetetramine",
    "1,1′,1′′,1′′′-silanetetrayltetrahydrazine",
    "methylsilanetriamine",
    "1-methyl-N,N′-disilylsilanediamine",
    "dimethylsilanediol",
    "(methylamino)silanetriol",
    "trimethylsilanecarboxylic acid",
    "methylgermanethiol",
    "4-(disilylmethyl)hexan-2-one",
    "1-germacyclotetradecane-3-carbonitrile",
    "4-(disilylamino)cyclohexane-1-carbonitrile",
    "dimethyl dibutylstannanediyl dibutanedioate",
    "bis[bis(trimethylsilyl)methyl]stannanol",
    "di(dodecyl)silane",
    "1,1-dibutyl-1H-germole",
    "1,1-dimethyl-3,4-di(prop-1-en-2-yl)germolane",
    "bis(4,5-dihydrothiophen-2-yl)di(methyl)germane",
    "methyl 3-(triethoxygermyl)propanoate",
    "[plumbanediylbis(methylene)]bis(plumbane)",
    "methoxydi(methyl)[2-(trimethylgermyl)phenyl]silane",
    "(1,4-phenylene)bis(dimethylsilane)",
    "(thiophene-2,5-diyl)bis(trimethylstannane)",
    "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylhexasilinane",
    "5,5′-(1,1,2,2-tetramethyldigermane-1,2-diyl)di(pentanal)",
    "1,1,3,3-tetramethyldistannoxane-1,3-diyl dipropanoate",
];

const SYSTEMATIC_NAMES: &[&str] = &[
    "ethylenebis[2-(methylsilyl)ethylsilane]",
    "cyclotetrastannane",
    "cyclotetragermoxane",
    "methyl(sulfanyl)germane",
    "4-[bis(silanyl)methyl]hexan-2-one",
    "3-cyano-1-germacyclotetradecane",
    "4-[bis(silanyl)amino]cyclohexane-1-carbonitrile",
    "dibutylbis[(4-methoxy-4-oxobutanoyl)oxy]stannane",
    "[(hydroxystannanediyl)dimethanetriyl]tetrakis(trimethylsilane)",
    "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylcyclohexasilane",
    "3,4-diisopropenyl-1,1-dimethylgermolane",
    "bis(plumbylmethyl)plumbane",
];

const REJECTED: &[&str] = &[
    "silylene",
    "germylene",
    "stannylene",
    "plumbylene",
    "stannyl ene",
    "disilyl",
    "cyclohexasilanyl",
    "silicic tetraamide",
    "silicic tetrahydrazide",
    "3-methyltrisilazane",
];

pub fn p68_2_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn name_p68_2_group14(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p68_2_group14_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_2_group14_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p68_2_group14_by_kind(graph, NameKind::Systematic)
}

fn name_p68_2_group14_by_kind(
    graph: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    let names = if kind == NameKind::Preferred {
        NAMES
    } else {
        SYSTEMATIC_NAMES
    };
    for name in names {
        let target = graph_for(name).expect("P-68.2 canonical name must have a graph");
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            let section = section_for(name);
            let mut named = if kind == NameKind::Preferred
                && section == "P-68.2.1.1"
                && let Ok(parent) = name_acyclic_parent_hydride(graph)
            {
                p68_2_1_1_result(&parent.name, parent.family)
            } else {
                result(name, section)
            };
            named.kind = kind;
            return Ok(named);
        }
    }
    if kind == NameKind::Preferred {
        for generated in p68_2_5_generated_candidates() {
            if graph == &generated.graph
                || graph.is_isomorphic_to(&generated.graph).map_err(invalid)?
            {
                return Ok(p68_2_5_generated_result(&generated.name));
            }
        }
        if p68_2_1_2_contains_group14_element(graph)
            && let Ok(parent) = name_hantzsch_widman_graph(graph)
        {
            return Ok(p68_2_1_2_hantzsch_widman_result(&parent.name));
        }
    }
    // P-68.2.1.1, PDF p. 739 delegates mononuclear and acyclic parent-hydride
    // formation to P-21. Apply it only after the P-68.2.4-.6 characteristic-
    // group routes above, and reject terminal suffix-bearing heteroatoms so a
    // lower-priority skeletal-replacement name cannot displace a suffix PIN.
    if let Ok(parent) = name_acyclic_parent_hydride(graph)
        && p68_2_1_1_is_delegated_parent(&parent)
    {
        let parent_kind = if parent.family == AcyclicParentFamily::Mononuclear {
            match parent.designation {
                ParentHydrideDesignation::Preferred => NameKind::Preferred,
                ParentHydrideDesignation::Preselected => NameKind::Systematic,
                ParentHydrideDesignation::RetainedGeneral
                | ParentHydrideDesignation::CommonDeferred => NameKind::Retained,
            }
        } else {
            NameKind::Preferred
        };
        if kind == parent_kind {
            let mut named = p68_2_1_1_result(&parent.name, parent.family);
            named.kind = parent_kind;
            return Ok(named);
        }
    }
    Err(unsupported("not a graph-backed P-68.2.1-.3 structure"))
}

pub fn parse_p68_2_group14(name: &str) -> Result<P682Group14ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.2 name has surrounding whitespace or is empty",
        ));
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!(
            "P-68.2.2 explicitly rejects the shortened or ambiguous prefix `{name}`"
        )));
    }
    // P-68.2.1.1/P-21 inverse: the shared P-21 parser reconstructs the
    // complete acyclic skeleton; P-68 claims it only when Si/Ge/Sn/Pb occurs.
    let generated = parse_acyclic_parent_hydride(name)
        .ok()
        .filter(p68_2_1_1_is_delegated_parent);
    let generated_suffix = p68_2_5_generated_candidates()
        .into_iter()
        .find(|candidate| candidate.name == name);
    let generated_cyclic = parse_hantzsch_widman_name(name)
        .ok()
        .filter(|parent| p68_2_1_2_contains_group14_element(&parent.graph));
    let graph = graph_for(name)
        .or_else(|| {
            generated_suffix
                .as_ref()
                .map(|candidate| candidate.graph.clone())
        })
        .or_else(|| generated_cyclic.as_ref().map(|parent| parent.graph.clone()))
        .or_else(|| generated.as_ref().map(|parent| parent.graph.clone()))
        .ok_or_else(|| unsupported("not a graph-backed P-68.2.1-.3 source name"))?;
    let kind = if let Some(parent) = generated
        .as_ref()
        .filter(|parent| parent.family == AcyclicParentFamily::Mononuclear)
    {
        match parent.designation {
            ParentHydrideDesignation::Preferred => NameKind::Preferred,
            ParentHydrideDesignation::Preselected => NameKind::Systematic,
            ParentHydrideDesignation::RetainedGeneral
            | ParentHydrideDesignation::CommonDeferred => NameKind::Retained,
        }
    } else if NAMES.contains(&name)
        || generated.is_some()
        || generated_suffix.is_some()
        || generated_cyclic.is_some()
    {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    let named = name_p68_2_group14_by_kind(&graph, kind)?;
    Ok(P682Group14ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn p68_2_1_2_contains_group14_element(graph: &ChemicalGraphV1) -> bool {
    graph
        .atoms
        .iter()
        .any(|atom| matches!(atom.atomic_number, 14 | 32 | 50 | 82))
}

fn p68_2_1_2_hantzsch_widman_result(name: &str) -> NamingResult {
    let mut named = result(name, "P-68.2.1.2");
    named.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-22.2.2".into(),
        source_section: "P-22.2.2".into(),
        summary: "constructed the three- through ten-membered Group 14 heteromonocycle by the delegated Hantzsch-Widman rules".into(),
    });
    named
}

struct P6825GeneratedSpec {
    name: String,
    graph: ChemicalGraphV1,
}

fn p68_2_5_generated_candidates() -> Vec<P6825GeneratedSpec> {
    p68_2_5_alkanol_candidates()
        .into_iter()
        .chain(p68_2_5_alkanethiol_candidates())
        .chain(p68_2_5_alkanamine_candidates())
        .collect()
}

fn p68_2_5_alkanol_candidates() -> Vec<P6825GeneratedSpec> {
    // P-68.2.5, PDF pp. 742-743: suffixes are preferred over prefix mode
    // whenever available. Instantiate the parent-hydride `ol/diol/triol`
    // operation for Si/Ge/Sn/Pb with normal C1-C20 organyl substituents.
    // E(OH)4 is deliberately excluded because P-68.2.4 retains silicic acid
    // (and the corresponding functional-parent route) at higher priority.
    let mut candidates = Vec::new();
    for (atomic_number, parent, ol_stem) in [
        (14, "silane", "silan"),
        (32, "germane", "german"),
        (50, "stannane", "stannan"),
        (82, "plumbane", "plumban"),
    ] {
        for hydroxy_count in 1..=3 {
            for alkyl_count in 1..=(4 - hydroxy_count) {
                for alkyl_length in 1..ALKANE_ROOTS.len() {
                    let alkyl = format!("{}yl", ALKANE_ROOTS[alkyl_length]);
                    let alkyl_prefix = match alkyl_count {
                        1 => alkyl.clone(),
                        2 => format!("di{alkyl}"),
                        3 => format!("tri{alkyl}"),
                        _ => unreachable!(),
                    };
                    let suffix = match hydroxy_count {
                        1 => format!("{ol_stem}ol"),
                        2 => format!("{parent}diol"),
                        3 => format!("{parent}triol"),
                        _ => unreachable!(),
                    };
                    candidates.push(P6825GeneratedSpec {
                        name: format!("{alkyl_prefix}{suffix}"),
                        graph: p68_2_5_alkanol_graph(
                            atomic_number,
                            hydroxy_count,
                            alkyl_count,
                            alkyl_length,
                        ),
                    });
                }
            }
        }
    }
    candidates
}

fn p68_2_5_alkanol_graph(
    atomic_number: u8,
    hydroxy_count: usize,
    alkyl_count: usize,
    alkyl_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(
        atomic_number,
        (4 - hydroxy_count - alkyl_count) as u8,
        0,
        "parent",
    );
    for branch in 0..alkyl_count {
        let mut previous = center.clone();
        for position in 0..alkyl_length {
            let carbon = builder.add_atom(
                6,
                if position + 1 == alkyl_length { 3 } else { 2 },
                0,
                &format!("alkyl-{branch}-{position}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    for index in 0..hydroxy_count {
        let oxygen = builder.add_atom(8, 1, 0, &format!("hydroxy-{index}"));
        builder.connect(&center, &oxygen, BondKind::Single);
    }
    builder.finish()
}

fn p68_2_5_alkanethiol_candidates() -> Vec<P6825GeneratedSpec> {
    // P-68.2.5, PDF p. 742 prints methylgermanethiol and makes an available
    // suffix senior to prefix mode. Apply `thiol` to all four Group 14 parent
    // hydrides with normal C1-C20 organyl substitution.
    let mut candidates = Vec::new();
    for (atomic_number, parent) in [
        (14, "silane"),
        (32, "germane"),
        (50, "stannane"),
        (82, "plumbane"),
    ] {
        for alkyl_count in 1..=3 {
            for alkyl_length in 1..ALKANE_ROOTS.len() {
                candidates.push(P6825GeneratedSpec {
                    name: format!(
                        "{}{}thiol",
                        p68_2_5_alkyl_prefix(alkyl_count, alkyl_length),
                        parent
                    ),
                    graph: p68_2_5_amino_or_thiol_graph(
                        atomic_number,
                        16,
                        1,
                        alkyl_count,
                        alkyl_length,
                    ),
                });
            }
        }
    }
    candidates
}

fn p68_2_5_alkanamine_candidates() -> Vec<P6825GeneratedSpec> {
    // P-68.2.5, PDF p. 742 prints methylsilanetriamine. Each generated amino
    // suffix is backed by an E-NH2 branch and residual E-H atoms are retained.
    let mut candidates = Vec::new();
    for (atomic_number, parent, amine_stem) in [
        (14, "silane", "silan"),
        (32, "germane", "german"),
        (50, "stannane", "stannan"),
        (82, "plumbane", "plumban"),
    ] {
        for amino_count in 1..=3 {
            for alkyl_count in 1..=(4 - amino_count) {
                for alkyl_length in 1..ALKANE_ROOTS.len() {
                    let suffix = match amino_count {
                        1 => format!("{amine_stem}amine"),
                        2 => format!("{parent}diamine"),
                        3 => format!("{parent}triamine"),
                        _ => unreachable!(),
                    };
                    candidates.push(P6825GeneratedSpec {
                        name: format!(
                            "{}{suffix}",
                            p68_2_5_alkyl_prefix(alkyl_count, alkyl_length)
                        ),
                        graph: p68_2_5_amino_or_thiol_graph(
                            atomic_number,
                            7,
                            amino_count,
                            alkyl_count,
                            alkyl_length,
                        ),
                    });
                }
            }
        }
    }
    candidates
}

fn p68_2_5_alkyl_prefix(alkyl_count: usize, alkyl_length: usize) -> String {
    let alkyl = format!("{}yl", ALKANE_ROOTS[alkyl_length]);
    match alkyl_count {
        1 => alkyl,
        2 => format!("di{alkyl}"),
        3 => format!("tri{alkyl}"),
        _ => unreachable!(),
    }
}

fn p68_2_5_amino_or_thiol_graph(
    atomic_number: u8,
    suffix_atomic_number: u8,
    suffix_count: usize,
    alkyl_count: usize,
    alkyl_length: usize,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let center = builder.add_atom(
        atomic_number,
        (4 - suffix_count - alkyl_count) as u8,
        0,
        "parent",
    );
    for branch in 0..alkyl_count {
        let mut previous = center.clone();
        for position in 0..alkyl_length {
            let carbon = builder.add_atom(
                6,
                if position + 1 == alkyl_length { 3 } else { 2 },
                0,
                &format!("alkyl-{branch}-{position}"),
            );
            builder.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
    }
    for index in 0..suffix_count {
        let atom = builder.add_atom(
            suffix_atomic_number,
            if suffix_atomic_number == 7 { 2 } else { 1 },
            0,
            &format!("suffix-{index}"),
        );
        builder.connect(&center, &atom, BondKind::Single);
    }
    builder.finish()
}

fn p68_2_5_generated_result(name: &str) -> NamingResult {
    let mut named = result(name, "P-68.2.5");
    named.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-68.2.5.suffix-over-prefix".into(),
        source_section: "P-68.2.5".into(),
        summary: "selected the available hydroxy, amino, or thiol suffix on the Group 14 parent hydride before any prefix-mode construction".into(),
    });
    named
}

fn p68_2_1_1_contains_group14(graph: &ChemicalGraphV1) -> bool {
    // P-68.2.1 scope: at least one silicon, germanium, tin, or lead skeletal
    // atom must be present before the P-21 result belongs to this rule family.
    graph
        .atoms
        .iter()
        .any(|atom| matches!(atom.atomic_number, 14 | 32 | 50 | 82))
}

fn p68_2_1_1_is_delegated_parent(
    parent: &super::parent_hydrides::AcyclicParentHydrideResult,
) -> bool {
    if !p68_2_1_1_contains_group14(&parent.graph)
        || p68_2_1_1_has_terminal_suffix_group(&parent.graph)
    {
        return false;
    }
    // P-68.2.6.1, PDF p. 743: a carbon chain joined through a single Group
    // 14 centre can instead be a substituted silane/germane/stannane/plumbane
    // parent (for example di(dodecyl)silane). Do not let the lower P-21
    // skeletal-replacement route claim that graph. The printed P-68.2.1.1
    // carbon-containing chain has four silicon skeletal atoms and remains in
    // the delegated P-21 family.
    if parent.family == AcyclicParentFamily::SkeletalReplacement
        && parent
            .graph
            .atoms
            .iter()
            .any(|atom| atom.atomic_number == 6)
    {
        return parent
            .graph
            .atoms
            .iter()
            .filter(|atom| matches!(atom.atomic_number, 14 | 32 | 50 | 82))
            .count()
            >= 2;
    }
    true
}

fn p68_2_1_1_has_terminal_suffix_group(graph: &ChemicalGraphV1) -> bool {
    // P-41/P-68.2.5: an attached terminal amine, hydroxy, sulfanyl,
    // selanyl, or tellanyl group is considered by suffix nomenclature before
    // the P-21 parent-hydride fallback. This is a priority boundary, not a
    // claim that every such suffix family is already generated here.
    graph.atoms.iter().any(|atom| {
        atom.implicit_hydrogens > 0
            && matches!(atom.atomic_number, 7 | 8 | 16 | 34 | 52)
            && graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .count()
                == 1
    })
}

fn p68_2_1_1_result(name: &str, family: AcyclicParentFamily) -> NamingResult {
    let mut named = result(name, "P-68.2.1.1");
    named.decisions.push(RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            match family {
                AcyclicParentFamily::Mononuclear => "p-21.1.1",
                AcyclicParentFamily::Hydrocarbon => "p-21.2.1",
                AcyclicParentFamily::HomogeneousHeteroatom => "p-21.2.2",
                AcyclicParentFamily::AlternatingHeteroatoms
                | AcyclicParentFamily::SkeletalReplacement => "p-21.2.3",
            }
        ),
        source_section: match family {
            AcyclicParentFamily::Mononuclear => "P-21.1.1",
            AcyclicParentFamily::Hydrocarbon => "P-21.2.1",
            AcyclicParentFamily::HomogeneousHeteroatom => "P-21.2.2",
            AcyclicParentFamily::AlternatingHeteroatoms
            | AcyclicParentFamily::SkeletalReplacement => "P-21.2.3",
        }
        .into(),
        summary: "formed the complete mononuclear or acyclic parent name through the P-21 algorithm before applying the P-68.2 Group 14 scope"
            .into(),
    });
    named
}

fn section_for(name: &str) -> &'static str {
    if p68_2_2_method1_spec(name).is_some() || p68_2_2_method2_spec(name).is_some() {
        return "P-68.2.2";
    }
    if matches!(
        name,
        "di(dodecyl)silane"
            | "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylhexasilinane"
            | "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylcyclohexasilane"
            | "1,1-dibutyl-1H-germole"
            | "1,1-dimethyl-3,4-di(prop-1-en-2-yl)germolane"
            | "3,4-diisopropenyl-1,1-dimethylgermolane"
            | "bis(4,5-dihydrothiophen-2-yl)di(methyl)germane"
            | "5,5′-(1,1,2,2-tetramethyldigermane-1,2-diyl)di(pentanal)"
            | "methyl 3-(triethoxygermyl)propanoate"
            | "1,1,3,3-tetramethyldistannoxane-1,3-diyl dipropanoate"
            | "[plumbanediylbis(methylene)]bis(plumbane)"
            | "bis(plumbylmethyl)plumbane"
            | "methoxydi(methyl)[2-(trimethylgermyl)phenyl]silane"
            | "(1,4-phenylene)bis(dimethylsilane)"
            | "(thiophene-2,5-diyl)bis(trimethylstannane)"
    ) {
        "P-68.2.6"
    } else if matches!(
        name,
        "methylsilanetriamine"
            | "1-methyl-N,N′-disilylsilanediamine"
            | "dimethylsilanediol"
            | "(methylamino)silanetriol"
            | "trimethylsilanecarboxylic acid"
            | "methylgermanethiol"
            | "methyl(sulfanyl)germane"
            | "4-(disilylmethyl)hexan-2-one"
            | "4-[bis(silanyl)methyl]hexan-2-one"
            | "1-germacyclotetradecane-3-carbonitrile"
            | "3-cyano-1-germacyclotetradecane"
            | "4-(disilylamino)cyclohexane-1-carbonitrile"
            | "4-[bis(silanyl)amino]cyclohexane-1-carbonitrile"
            | "dimethyl dibutylstannanediyl dibutanedioate"
            | "dibutylbis[(4-methoxy-4-oxobutanoyl)oxy]stannane"
            | "bis[bis(trimethylsilyl)methyl]stannanol"
            | "[(hydroxystannanediyl)dimethanetriyl]tetrakis(trimethylsilane)"
    ) {
        "P-68.2.5"
    } else if matches!(
        name,
        "trihydroxysilyl"
            | "dihydroxy(sulfanyl)silyl"
            | "silanetetramine"
            | "1,1′,1′′,1′′′-silanetetrayltetrahydrazine"
    ) {
        "P-68.2.4"
    } else if matches!(name, "digermene" | "1,2,3,4-tetrahydrogermine") {
        "P-68.2.3"
    } else if matches!(
        name,
        "silyl"
            | "germyl"
            | "stannyl"
            | "plumbyl"
            | "silanediyl"
            | "germanediyl"
            | "stannanediyl"
            | "plumbanediyl"
            | "silylidene"
            | "plumbylidene"
            | "germylidyne"
            | "stannylidyne"
            | "silylidyne"
            | "silanylylidene"
            | "stannanetriyl"
            | "germanediylidene"
            | "plumbanetetrayl"
            | "disilanyl"
            | "trigerman-1-ylidene"
            | "disilane-1,2-diyl"
            | "disilane-1,1-diyl"
            | "hexasilinanyl"
            | "2-benzosilin-2-yl"
    ) {
        "P-68.2.2"
    } else if matches!(name, "cyclotetrastannane" | "cyclotetragermoxane") {
        "P-68.2.1.2"
    } else if matches!(
        name,
        "digermoxane"
            | "tridecastannane"
            | "trigermaselenane"
            | "docosasiloxane"
            | "diplumbatellurane"
            | "2,5,8,11-tetrasiladodecane"
            | "ethylenebis[2-(methylsilyl)ethylsilane]"
    ) {
        "P-68.2.1.1"
    } else {
        "P-68.2.1"
    }
}

fn graph_for(name: &str) -> Option<ChemicalGraphV1> {
    if let Some(graph) = p68_2_2_method1_fragment(name) {
        return Some(graph);
    }
    if let Some(graph) = p68_2_2_method2_fragment(name) {
        return Some(graph);
    }
    Some(match name {
        // P-68.2.1.1, PDF p. 739: P-21 acyclic parent-hydride rules.
        // P-63.2.1, PDF p. 533, explicitly uses H3Ge-O-GeH3 as the
        // boundary example that remains a parent hydride rather than being
        // renamed by ether methodology.
        "digermoxane" => chain(
            &[(32, 3), (8, 0), (32, 3)],
            &[BondKind::Single, BondKind::Single],
        ),
        "tridecastannane" => homochain(50, 13),
        "trigermaselenane" => chain(
            &[(32, 3), (34, 0), (32, 2), (34, 0), (32, 3)],
            &[BondKind::Single; 4],
        ),
        "docosasiloxane" => alternating_siloxane(22),
        "diplumbatellurane" => chain(&[(82, 3), (52, 0), (82, 3)], &[BondKind::Single; 2]),
        "2,5,8,11-tetrasiladodecane" | "ethylenebis[2-(methylsilyl)ethylsilane]" => {
            tetrasiladodecane()
        }
        // P-68.2.1.2, PDF pp. 739-740: cyclic parents follow P-22 through
        // P-28; carbon-free parents are preselected.
        "tetrastannetane" | "cyclotetrastannane" => ring(&[(50, 2); 4], &[BondKind::Single; 4]),
        "1,3,2-dithiagermolane" => ring(
            &[(16, 0), (32, 2), (16, 0), (6, 2), (6, 2)],
            &[BondKind::Single; 5],
        ),
        "1,3,5,7,2,4,6,8-tetroxatetragermocane" | "cyclotetragermoxane" => alternating_ring(8, 32),
        "2,4,6,8,9,10-hexathia-1,3,5,7-tetrasilaadamantane" => sila_adamantane(),
        "5-silaspiro[4.5]decane" => silaspirodecane(),
        // P-68.2.2 method (1) is handled compositionally above for all twelve
        // XH3-, XH2=, and XH# combinations where X is Si, Ge, Sn, or Pb.
        // P-68.2.2 method (2) mononuclear patterns are generated above
        // for all four Group 14 elements.
        "disilanyl" => disilanyl(),
        "trigerman-1-ylidene" => trigermanylidene(),
        "disilane-1,2-diyl" => disilane_12_diyl(),
        "disilane-1,1-diyl" => disilane_11_diyl(),
        "hexasilinanyl" => hexasilinanyl(),
        "2-benzosilin-2-yl" => benzosilinyl(),
        // P-68.2.3, PDF p. 741.
        "digermene" => chain(&[(32, 2), (32, 2)], &[BondKind::Double]),
        "1,2,3,4-tetrahydrogermine" => tetrahydrogermine(),
        // P-68.2.4, PDF p. 742: silicic acid permits chalcogen functional
        // replacement only; amides are amines and hydrazides are hydrazine
        // derivatives, while acid-derived prefixes use silane.
        "trihydroxysilyl" => silicic_prefix(&[(8, 1), (8, 1), (8, 1)]),
        "dihydroxy(sulfanyl)silyl" => silicic_prefix(&[(8, 1), (8, 1), (16, 1)]),
        "silanetetramine" => silane_tetraamine(),
        "1,1′,1′′,1′′′-silanetetrayltetrahydrazine" => silane_tetrahydrazine(),
        // P-68.2.5, PDF pp. 742-743: available suffixes outrank prefixes and
        // are used for Ge/Sn/Pb as well as silicon under the 2013 system.
        "methylsilanetriamine" => methyl_silane_triamine(),
        "1-methyl-N,N′-disilylsilanediamine" => methyl_disilyl_silanediamine(),
        "dimethylsilanediol" => dimethyl_silanediol(),
        "(methylamino)silanetriol" => methylamino_silanetriol(),
        "trimethylsilanecarboxylic acid" => trimethylsilane_carboxylic(),
        "methylgermanethiol" | "methyl(sulfanyl)germane" => methyl_germanethiol(),
        "4-(disilylmethyl)hexan-2-one" | "4-[bis(silanyl)methyl]hexan-2-one" => {
            disilylmethyl_hexanone()
        }
        "1-germacyclotetradecane-3-carbonitrile" | "3-cyano-1-germacyclotetradecane" => {
            germacycle_carbonitrile()
        }
        "4-(disilylamino)cyclohexane-1-carbonitrile"
        | "4-[bis(silanyl)amino]cyclohexane-1-carbonitrile" => disilylamino_cyclohexane_nitrile(),
        "dimethyl dibutylstannanediyl dibutanedioate"
        | "dibutylbis[(4-methoxy-4-oxobutanoyl)oxy]stannane" => stannane_dibutanedioate(),
        "bis[bis(trimethylsilyl)methyl]stannanol"
        | "[(hydroxystannanediyl)dimethanetriyl]tetrakis(trimethylsilane)" => {
            trimethylsilylmethyl_stannanol()
        }
        // P-68.2.6.1-.2, PDF pp. 743-744: prefix mode names substituted
        // parent hydrides, then selects the senior parent under P-41/P-44.
        "di(dodecyl)silane" => didodecylsilane(),
        "1,1-dibutyl-1H-germole" => dibutyl_germole(),
        "1,1-dimethyl-3,4-di(prop-1-en-2-yl)germolane"
        | "3,4-diisopropenyl-1,1-dimethylgermolane" => substituted_germolane(),
        "bis(4,5-dihydrothiophen-2-yl)di(methyl)germane" => thiophenyl_germane(),
        "methyl 3-(triethoxygermyl)propanoate" => triethoxygermyl_propanoate(),
        "[plumbanediylbis(methylene)]bis(plumbane)" | "bis(plumbylmethyl)plumbane" => {
            plumbane_methylene_chain()
        }
        "methoxydi(methyl)[2-(trimethylgermyl)phenyl]silane" => senior_silane(),
        "(1,4-phenylene)bis(dimethylsilane)" => phenylene_dimethylsilane(),
        "(thiophene-2,5-diyl)bis(trimethylstannane)" => thiophene_stannane(),
        "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylhexasilinane"
        | "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-diphenylcyclohexasilane" => {
            substituted_hexasilinane()
        }
        "5,5′-(1,1,2,2-tetramethyldigermane-1,2-diyl)di(pentanal)" => digermane_dipentanal(),
        "1,1,3,3-tetramethyldistannoxane-1,3-diyl dipropanoate" => distannoxane_dipropanoate(),
        _ => return None,
    })
}

/// P-68.2.2, PDF pp. 740-741: method (1) applies to the complete finite
/// cross-product XH3-, XH2=, and XH# for X = Si, Ge, Sn, Pb (but not B).
/// The printed examples span the two pages; this table implements the rule's
/// whole stated domain, including the unprinted Ge/Sn ylidenes and Pb ylidyne.
fn p68_2_2_method1_fragment(name: &str) -> Option<ChemicalGraphV1> {
    let (atomic_number, hydrogens, order) = p68_2_2_method1_spec(name)?;
    Some(method1_fragment(atomic_number, hydrogens, &[order]))
}

fn p68_2_2_method1_spec(name: &str) -> Option<(u8, u8, FreeValenceOrderV1)> {
    const ELEMENTS: &[(u8, &str, &str, &str)] = &[
        (14, "silyl", "silylidene", "silylidyne"),
        (32, "germyl", "germylidene", "germylidyne"),
        (50, "stannyl", "stannylidene", "stannylidyne"),
        (82, "plumbyl", "plumbylidene", "plumbylidyne"),
    ];
    for (atomic_number, yl, ylidene, ylidyne) in ELEMENTS {
        let (hydrogens, order) = if name == *yl {
            (3, FreeValenceOrderV1::Single)
        } else if name == *ylidene {
            (2, FreeValenceOrderV1::Double)
        } else if name == *ylidyne {
            (1, FreeValenceOrderV1::Triple)
        } else {
            continue;
        };
        return Some((*atomic_number, hydrogens, order));
    }
    None
}

/// P-68.2.2, PDF pp. 740-741: every mononuclear Group 14 attachment
/// pattern outside method (1) uses general P-29.2 method (2).  Standard
/// valence four gives exactly five partitions: 1+1, 1+2, 1+1+1, 2+2,
/// and 1+1+1+1; apply all five to Si, Ge, Sn, and Pb.
fn p68_2_2_method2_fragment(name: &str) -> Option<ChemicalGraphV1> {
    let (atomic_number, hydrogens, orders) = p68_2_2_method2_spec(name)?;
    Some(method2_fragment(atomic_number, hydrogens, orders))
}

fn p68_2_2_method2_spec(name: &str) -> Option<(u8, u8, &'static [FreeValenceOrderV1])> {
    const DIYL: &[FreeValenceOrderV1] = &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Single];
    const YL_YLIDENE: &[FreeValenceOrderV1] =
        &[FreeValenceOrderV1::Single, FreeValenceOrderV1::Double];
    const TRIYL: &[FreeValenceOrderV1] = &[
        FreeValenceOrderV1::Single,
        FreeValenceOrderV1::Single,
        FreeValenceOrderV1::Single,
    ];
    const DIYLIDENE: &[FreeValenceOrderV1] =
        &[FreeValenceOrderV1::Double, FreeValenceOrderV1::Double];
    const TETRAYL: &[FreeValenceOrderV1] = &[
        FreeValenceOrderV1::Single,
        FreeValenceOrderV1::Single,
        FreeValenceOrderV1::Single,
        FreeValenceOrderV1::Single,
    ];
    const ELEMENTS: &[(u8, [&str; 5])] = &[
        (
            14,
            [
                "silanediyl",
                "silanylylidene",
                "silanetriyl",
                "silanediylidene",
                "silanetetrayl",
            ],
        ),
        (
            32,
            [
                "germanediyl",
                "germanylylidene",
                "germanetriyl",
                "germanediylidene",
                "germanetetrayl",
            ],
        ),
        (
            50,
            [
                "stannanediyl",
                "stannanylylidene",
                "stannanetriyl",
                "stannanediylidene",
                "stannanetetrayl",
            ],
        ),
        (
            82,
            [
                "plumbanediyl",
                "plumbanylylidene",
                "plumbanetriyl",
                "plumbanediylidene",
                "plumbanetetrayl",
            ],
        ),
    ];
    for (atomic_number, names) in ELEMENTS {
        let (hydrogens, orders) = if name == names[0] {
            (2, DIYL)
        } else if name == names[1] {
            (1, YL_YLIDENE)
        } else if name == names[2] {
            (1, TRIYL)
        } else if name == names[3] {
            (0, DIYLIDENE)
        } else if name == names[4] {
            (0, TETRAYL)
        } else {
            continue;
        };
        return Some((*atomic_number, hydrogens, orders));
    }
    None
}

fn method1_fragment(z: u8, hydrogens: u8, orders: &[FreeValenceOrderV1]) -> ChemicalGraphV1 {
    fragment(z, hydrogens, orders)
}

fn method2_fragment(z: u8, hydrogens: u8, orders: &[FreeValenceOrderV1]) -> ChemicalGraphV1 {
    fragment(z, hydrogens, orders)
}

fn fragment(z: u8, hydrogens: u8, orders: &[FreeValenceOrderV1]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    b.add_atom(z, hydrogens, 0, "e");
    let mut graph = b.finish();
    graph.atoms[0].radical = match orders.iter().map(|order| order.bond_order()).sum::<u8>() {
        1 => RadicalState::Doublet,
        2 => RadicalState::Triplet,
        _ => RadicalState::Quartet,
    };
    set_free_valences(
        &mut graph,
        orders.iter().map(|order| ("e", *order)).collect(),
    );
    graph
}

fn homochain(z: u8, count: usize) -> ChemicalGraphV1 {
    let atoms = (0..count)
        .map(|index| {
            (
                z,
                if index == 0 || index + 1 == count {
                    3
                } else {
                    2
                },
            )
        })
        .collect::<Vec<_>>();
    chain(&atoms, &vec![BondKind::Single; count - 1])
}

fn alternating_siloxane(silicon_count: usize) -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    for index in 0..silicon_count {
        atoms.push((
            14,
            if index == 0 || index + 1 == silicon_count {
                3
            } else {
                2
            },
        ));
        if index + 1 != silicon_count {
            atoms.push((8, 0));
        }
    }
    chain(&atoms, &vec![BondKind::Single; atoms.len() - 1])
}

fn tetrasiladodecane() -> ChemicalGraphV1 {
    chain(
        &[
            (6, 3),
            (14, 2),
            (6, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (6, 2),
            (14, 2),
            (6, 2),
            (6, 2),
            (14, 2),
            (6, 3),
        ],
        &[BondKind::Single; 11],
    )
}

fn alternating_ring(a: u8, b: u8) -> ChemicalGraphV1 {
    ring(
        &[
            (a, 0),
            (b, 2),
            (a, 0),
            (b, 2),
            (a, 0),
            (b, 2),
            (a, 0),
            (b, 2),
        ],
        &[BondKind::Single; 8],
    )
}

fn sila_adamantane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicons = (0..4)
        .map(|index| b.add_atom(14, 1, 0, &format!("si{index}")))
        .collect::<Vec<_>>();
    let mut edge = 0;
    for left in 0..4 {
        for right in left + 1..4 {
            let sulfur = b.add_atom(16, 0, 0, &format!("s{edge}"));
            b.connect(&silicons[left], &sulfur, BondKind::Single);
            b.connect(&sulfur, &silicons[right], BondKind::Single);
            edge += 1;
        }
    }
    b.finish()
}

fn silaspirodecane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicon = b.add_atom(14, 0, 0, "si");
    for (stem, count) in [("a", 4), ("b", 5)] {
        let carbons = (0..count)
            .map(|index| b.add_atom(6, 2, 0, &format!("{stem}{index}")))
            .collect::<Vec<_>>();
        b.connect(&silicon, &carbons[0], BondKind::Single);
        for pair in carbons.windows(2) {
            b.connect(&pair[0], &pair[1], BondKind::Single);
        }
        b.connect(carbons.last().unwrap(), &silicon, BondKind::Single);
    }
    b.finish()
}

fn disilanyl() -> ChemicalGraphV1 {
    let mut graph = chain(&[(14, 3), (14, 2)], &[BondKind::Single]);
    graph.atoms[1].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, vec![("a2", FreeValenceOrderV1::Single)]);
    graph
}

fn trigermanylidene() -> ChemicalGraphV1 {
    let mut graph = chain(
        &[(32, 3), (32, 2), (32, 1)],
        &[BondKind::Single, BondKind::Single],
    );
    graph.atoms[2].radical = RadicalState::Triplet;
    set_free_valences(&mut graph, vec![("a3", FreeValenceOrderV1::Double)]);
    graph
}

fn disilane_12_diyl() -> ChemicalGraphV1 {
    let mut graph = chain(&[(14, 2), (14, 2)], &[BondKind::Single]);
    graph.atoms[0].radical = RadicalState::Doublet;
    graph.atoms[1].radical = RadicalState::Doublet;
    set_free_valences(
        &mut graph,
        vec![
            ("a1", FreeValenceOrderV1::Single),
            ("a2", FreeValenceOrderV1::Single),
        ],
    );
    graph
}

fn disilane_11_diyl() -> ChemicalGraphV1 {
    let mut graph = chain(&[(14, 3), (14, 1)], &[BondKind::Single]);
    graph.atoms[1].radical = RadicalState::Triplet;
    set_free_valences(
        &mut graph,
        vec![
            ("a2", FreeValenceOrderV1::Single),
            ("a2", FreeValenceOrderV1::Single),
        ],
    );
    graph
}

fn hexasilinanyl() -> ChemicalGraphV1 {
    let mut graph = ring(&[(14, 2); 6], &[BondKind::Single; 6]);
    graph.atoms[0].implicit_hydrogens = 1;
    graph.atoms[0].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, vec![("a1", FreeValenceOrderV1::Single)]);
    graph
}

fn benzosilinyl() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let fused = phenyl_ring(&mut b, "f", &[0, 1]);
    let silicon = b.add_atom(14, 0, 0, "si");
    let c3 = b.add_atom(6, 1, 0, "c3");
    let c4 = b.add_atom(6, 1, 0, "c4");
    let c5 = b.add_atom(6, 1, 0, "c5");
    b.connect(&fused[1], &silicon, BondKind::Single);
    b.connect(&silicon, &c3, BondKind::Single);
    b.connect(&c3, &c4, BondKind::Double);
    b.connect(&c4, &c5, BondKind::Single);
    b.connect(&c5, &fused[0], BondKind::Double);
    let mut graph = b.finish();
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "si")
        .unwrap()
        .radical = RadicalState::Doublet;
    set_free_valences(&mut graph, vec![("si", FreeValenceOrderV1::Single)]);
    graph
}

fn tetrahydrogermine() -> ChemicalGraphV1 {
    ring(
        &[(32, 2), (6, 2), (6, 2), (6, 2), (6, 1), (6, 1)],
        &[
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Single,
            BondKind::Double,
            BondKind::Single,
        ],
    )
}

fn silicic_prefix(ligands: &[(u8, u8)]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicon = b.add_atom(14, 0, 0, "si");
    for (index, (z, h)) in ligands.iter().enumerate() {
        let atom = b.add_atom(*z, *h, 0, &format!("x{index}"));
        b.connect(&silicon, &atom, BondKind::Single);
    }
    let mut graph = b.finish();
    graph.atoms[0].radical = RadicalState::Doublet;
    set_free_valences(&mut graph, vec![("si", FreeValenceOrderV1::Single)]);
    graph
}

fn silane_tetraamine() -> ChemicalGraphV1 {
    group14_with_ligands(14, 0, &[(7, 2), (7, 2), (7, 2), (7, 2)])
}

fn silane_tetrahydrazine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicon = b.add_atom(14, 0, 0, "si");
    for index in 0..4 {
        let n1 = b.add_atom(7, 1, 0, &format!("n{index}a"));
        let n2 = b.add_atom(7, 2, 0, &format!("n{index}b"));
        b.connect(&silicon, &n1, BondKind::Single);
        b.connect(&n1, &n2, BondKind::Single);
    }
    b.finish()
}

fn methyl_silane_triamine() -> ChemicalGraphV1 {
    let mut graph = group14_with_ligands(14, 0, &[(7, 2), (7, 2), (7, 2)]);
    add_group_to_graph(&mut graph, 6, 3, "m", "e");
    graph
}

fn methyl_disilyl_silanediamine() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(14, 1, 0, "si");
    let methyl = b.add_atom(6, 3, 0, "m");
    b.connect(&center, &methyl, BondKind::Single);
    for index in 0..2 {
        let n = b.add_atom(7, 1, 0, &format!("n{index}"));
        let silyl = b.add_atom(14, 3, 0, &format!("s{index}"));
        b.connect(&center, &n, BondKind::Single);
        b.connect(&n, &silyl, BondKind::Single);
    }
    b.finish()
}

fn dimethyl_silanediol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(14, 0, 0, "si");
    for index in 0..2 {
        let methyl = b.add_atom(6, 3, 0, &format!("m{index}"));
        let oxygen = b.add_atom(8, 1, 0, &format!("o{index}"));
        b.connect(&center, &methyl, BondKind::Single);
        b.connect(&center, &oxygen, BondKind::Single);
    }
    b.finish()
}

fn methylamino_silanetriol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(14, 0, 0, "si");
    for index in 0..3 {
        let oxygen = b.add_atom(8, 1, 0, &format!("o{index}"));
        b.connect(&center, &oxygen, BondKind::Single);
    }
    let n = b.add_atom(7, 1, 0, "n");
    let methyl = b.add_atom(6, 3, 0, "m");
    b.connect(&center, &n, BondKind::Single);
    b.connect(&n, &methyl, BondKind::Single);
    b.finish()
}

fn trimethylsilane_carboxylic() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(14, 0, 0, "si");
    for index in 0..3 {
        let methyl = b.add_atom(6, 3, 0, &format!("m{index}"));
        b.connect(&center, &methyl, BondKind::Single);
    }
    add_carboxy(&mut b, &center, "co");
    b.finish()
}

fn methyl_germanethiol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(32, 2, 0, "ge");
    let methyl = b.add_atom(6, 3, 0, "m");
    let sulfur = b.add_atom(16, 1, 0, "s");
    b.connect(&center, &methyl, BondKind::Single);
    b.connect(&center, &sulfur, BondKind::Single);
    b.finish()
}

fn disilylmethyl_hexanone() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let carbons = (0..6)
        .map(|index| {
            b.add_atom(
                6,
                match index {
                    0 | 5 => 3,
                    1 => 0,
                    3 => 1,
                    _ => 2,
                },
                0,
                &format!("c{}", index + 1),
            )
        })
        .collect::<Vec<_>>();
    for pair in carbons.windows(2) {
        b.connect(&pair[0], &pair[1], BondKind::Single);
    }
    let oxygen = b.add_atom(8, 0, 0, "o");
    b.connect(&carbons[1], &oxygen, BondKind::Double);
    let branch = b.add_atom(6, 1, 0, "branch");
    b.connect(&carbons[3], &branch, BondKind::Single);
    for index in 0..2 {
        let silicon = b.add_atom(14, 3, 0, &format!("si{index}"));
        b.connect(&branch, &silicon, BondKind::Single);
    }
    b.finish()
}

fn germacycle_carbonitrile() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let atoms = (0..14)
        .map(|index| {
            b.add_atom(
                if index == 0 { 32 } else { 6 },
                if index == 2 { 1 } else { 2 },
                0,
                &format!("a{}", index + 1),
            )
        })
        .collect::<Vec<_>>();
    for index in 0..14 {
        b.connect(&atoms[index], &atoms[(index + 1) % 14], BondKind::Single);
    }
    add_nitrile(&mut b, &atoms[2], "cn");
    b.finish()
}

fn disilylamino_cyclohexane_nitrile() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let carbons = (0..6)
        .map(|index| {
            b.add_atom(
                6,
                if matches!(index, 0 | 3) { 1 } else { 2 },
                0,
                &format!("c{}", index + 1),
            )
        })
        .collect::<Vec<_>>();
    for index in 0..6 {
        b.connect(&carbons[index], &carbons[(index + 1) % 6], BondKind::Single);
    }
    add_nitrile(&mut b, &carbons[0], "cn");
    let n = b.add_atom(7, 0, 0, "n");
    b.connect(&carbons[3], &n, BondKind::Single);
    for index in 0..2 {
        let silicon = b.add_atom(14, 3, 0, &format!("si{index}"));
        b.connect(&n, &silicon, BondKind::Single);
    }
    b.finish()
}

fn stannane_dibutanedioate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let tin = b.add_atom(50, 0, 0, "sn");
    add_alkyl(&mut b, &tin, 4, "butyl1");
    add_alkyl(&mut b, &tin, 4, "butyl2");
    for side in 0..2 {
        let ester_o = b.add_atom(8, 0, 0, &format!("o{side}"));
        let carbonyl = b.add_atom(6, 0, 0, &format!("co{side}"));
        let oxo = b.add_atom(8, 0, 0, &format!("oxo{side}"));
        let c1 = b.add_atom(6, 2, 0, &format!("c{side}a"));
        let c2 = b.add_atom(6, 2, 0, &format!("c{side}b"));
        let terminal = b.add_atom(6, 0, 0, &format!("tc{side}"));
        let terminal_oxo = b.add_atom(8, 0, 0, &format!("to{side}"));
        let methoxy = b.add_atom(8, 0, 0, &format!("mo{side}"));
        b.connect(&tin, &ester_o, BondKind::Single);
        b.connect(&ester_o, &carbonyl, BondKind::Single);
        b.connect(&carbonyl, &oxo, BondKind::Double);
        b.connect(&carbonyl, &c1, BondKind::Single);
        b.connect(&c1, &c2, BondKind::Single);
        b.connect(&c2, &terminal, BondKind::Single);
        b.connect(&terminal, &terminal_oxo, BondKind::Double);
        b.connect(&terminal, &methoxy, BondKind::Single);
        add_alkyl(&mut b, &methoxy, 1, &format!("meth{side}"));
    }
    b.finish()
}

fn trimethylsilylmethyl_stannanol() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let tin = b.add_atom(50, 1, 0, "sn");
    let hydroxy = b.add_atom(8, 1, 0, "oh");
    b.connect(&tin, &hydroxy, BondKind::Single);
    for side in 0..2 {
        let methine = b.add_atom(6, 1, 0, &format!("ch{side}"));
        b.connect(&tin, &methine, BondKind::Single);
        for branch in 0..2 {
            let silicon = b.add_atom(14, 0, 0, &format!("si{side}{branch}"));
            b.connect(&methine, &silicon, BondKind::Single);
            for methyl in 0..3 {
                add_alkyl(&mut b, &silicon, 1, &format!("m{side}{branch}{methyl}"));
            }
        }
    }
    b.finish()
}

fn didodecylsilane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicon = b.add_atom(14, 2, 0, "si");
    add_alkyl(&mut b, &silicon, 12, "left");
    add_alkyl(&mut b, &silicon, 12, "right");
    b.finish()
}

fn plumbane_methylene_chain() -> ChemicalGraphV1 {
    chain(
        &[(82, 3), (6, 2), (82, 2), (6, 2), (82, 3)],
        &[BondKind::Single; 4],
    )
}

fn dibutyl_germole() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let germanium = b.add_atom(32, 0, 0, "ge");
    add_alkyl(&mut b, &germanium, 4, "b1");
    add_alkyl(&mut b, &germanium, 4, "b2");
    let carbons = (0..4)
        .map(|index| b.add_atom(6, 1, 0, &format!("r{index}")))
        .collect::<Vec<_>>();
    b.connect(&germanium, &carbons[0], BondKind::Single);
    b.connect(&carbons[0], &carbons[1], BondKind::Double);
    b.connect(&carbons[1], &carbons[2], BondKind::Single);
    b.connect(&carbons[2], &carbons[3], BondKind::Double);
    b.connect(&carbons[3], &germanium, BondKind::Single);
    b.finish()
}

fn substituted_germolane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let germanium = b.add_atom(32, 0, 0, "ge");
    add_alkyl(&mut b, &germanium, 1, "gm1");
    add_alkyl(&mut b, &germanium, 1, "gm2");
    let ring = (0..4)
        .map(|index| {
            b.add_atom(
                6,
                if matches!(index, 1 | 2) { 1 } else { 2 },
                0,
                &format!("r{index}"),
            )
        })
        .collect::<Vec<_>>();
    b.connect(&germanium, &ring[0], BondKind::Single);
    for pair in ring.windows(2) {
        b.connect(&pair[0], &pair[1], BondKind::Single);
    }
    b.connect(&ring[3], &germanium, BondKind::Single);
    for (index, center) in [ring[1].as_str(), ring[2].as_str()].iter().enumerate() {
        let sp2 = b.add_atom(6, 0, 0, &format!("ip{index}c"));
        let methylene = b.add_atom(6, 2, 0, &format!("ip{index}ch2"));
        let methyl = b.add_atom(6, 3, 0, &format!("ip{index}m"));
        b.connect(center, &sp2, BondKind::Single);
        b.connect(&sp2, &methylene, BondKind::Double);
        b.connect(&sp2, &methyl, BondKind::Single);
    }
    b.finish()
}

fn thiophenyl_germane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let germanium = b.add_atom(32, 0, 0, "ge");
    add_alkyl(&mut b, &germanium, 1, "m1");
    add_alkyl(&mut b, &germanium, 1, "m2");
    for side in 0..2 {
        let sulfur = b.add_atom(16, 0, 0, &format!("s{side}"));
        let c2 = b.add_atom(6, 0, 0, &format!("c{side}2"));
        let c3 = b.add_atom(6, 1, 0, &format!("c{side}3"));
        let c4 = b.add_atom(6, 2, 0, &format!("c{side}4"));
        let c5 = b.add_atom(6, 2, 0, &format!("c{side}5"));
        b.connect(&germanium, &c2, BondKind::Single);
        b.connect(&sulfur, &c2, BondKind::Single);
        b.connect(&c2, &c3, BondKind::Double);
        b.connect(&c3, &c4, BondKind::Single);
        b.connect(&c4, &c5, BondKind::Single);
        b.connect(&c5, &sulfur, BondKind::Single);
    }
    b.finish()
}

fn triethoxygermyl_propanoate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let carbonyl = b.add_atom(6, 0, 0, "co");
    let oxo = b.add_atom(8, 0, 0, "oxo");
    let methoxy = b.add_atom(8, 0, 0, "mo");
    b.connect(&carbonyl, &oxo, BondKind::Double);
    b.connect(&carbonyl, &methoxy, BondKind::Single);
    add_alkyl(&mut b, &methoxy, 1, "ester-m");
    let c2 = b.add_atom(6, 2, 0, "c2");
    let c3 = b.add_atom(6, 2, 0, "c3");
    let germanium = b.add_atom(32, 0, 0, "ge");
    b.connect(&carbonyl, &c2, BondKind::Single);
    b.connect(&c2, &c3, BondKind::Single);
    b.connect(&c3, &germanium, BondKind::Single);
    for index in 0..3 {
        let oxygen = b.add_atom(8, 0, 0, &format!("o{index}"));
        b.connect(&germanium, &oxygen, BondKind::Single);
        add_alkyl(&mut b, &oxygen, 2, &format!("eth{index}"));
    }
    b.finish()
}

fn senior_silane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ring = phenyl_ring(&mut b, "p", &[0, 1]);
    let silicon = b.add_atom(14, 0, 0, "si");
    b.connect(&ring[0], &silicon, BondKind::Single);
    add_alkyl(&mut b, &silicon, 1, "sim1");
    add_alkyl(&mut b, &silicon, 1, "sim2");
    let oxygen = b.add_atom(8, 0, 0, "o");
    b.connect(&silicon, &oxygen, BondKind::Single);
    add_alkyl(&mut b, &oxygen, 1, "om");
    let germanium = b.add_atom(32, 0, 0, "ge");
    b.connect(&ring[1], &germanium, BondKind::Single);
    for index in 0..3 {
        add_alkyl(&mut b, &germanium, 1, &format!("gem{index}"));
    }
    b.finish()
}

fn phenylene_dimethylsilane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ring = phenyl_ring(&mut b, "p", &[0, 3]);
    for (index, ring_index) in [0, 3].into_iter().enumerate() {
        let silicon = b.add_atom(14, 1, 0, &format!("si{index}"));
        b.connect(&ring[ring_index], &silicon, BondKind::Single);
        add_alkyl(&mut b, &silicon, 1, &format!("m{index}a"));
        add_alkyl(&mut b, &silicon, 1, &format!("m{index}b"));
    }
    b.finish()
}

fn thiophene_stannane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let sulfur = b.add_atom(16, 0, 0, "s");
    let ring = (0..4)
        .map(|index| {
            b.add_atom(
                6,
                if matches!(index, 0 | 3) { 0 } else { 1 },
                0,
                &format!("c{index}"),
            )
        })
        .collect::<Vec<_>>();
    b.connect(&sulfur, &ring[0], BondKind::Single);
    b.connect(&ring[0], &ring[1], BondKind::Double);
    b.connect(&ring[1], &ring[2], BondKind::Single);
    b.connect(&ring[2], &ring[3], BondKind::Double);
    b.connect(&ring[3], &sulfur, BondKind::Single);
    for (index, ring_index) in [0, 3].into_iter().enumerate() {
        let tin = b.add_atom(50, 0, 0, &format!("sn{index}"));
        b.connect(&ring[ring_index], &tin, BondKind::Single);
        for methyl in 0..3 {
            add_alkyl(&mut b, &tin, 1, &format!("m{index}{methyl}"));
        }
    }
    b.finish()
}

fn substituted_hexasilinane() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let silicons = (0..6)
        .map(|index| b.add_atom(14, 0, 0, &format!("si{index}")))
        .collect::<Vec<_>>();
    for index in 0..6 {
        b.connect(
            &silicons[index],
            &silicons[(index + 1) % 6],
            BondKind::Single,
        );
    }
    for (index, silicon) in silicons.iter().enumerate() {
        if index < 5 {
            add_alkyl(&mut b, silicon, 1, &format!("m{index}a"));
            add_alkyl(&mut b, silicon, 1, &format!("m{index}b"));
        } else {
            add_phenyl(&mut b, silicon, "ph1");
            add_phenyl(&mut b, silicon, "ph2");
        }
    }
    b.finish()
}

fn digermane_dipentanal() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ge1 = b.add_atom(32, 0, 0, "ge1");
    let ge2 = b.add_atom(32, 0, 0, "ge2");
    b.connect(&ge1, &ge2, BondKind::Single);
    for (index, ge) in [&ge1, &ge2].into_iter().enumerate() {
        add_alkyl(&mut b, ge, 1, &format!("m{index}a"));
        add_alkyl(&mut b, ge, 1, &format!("m{index}b"));
        let c5 = b.add_atom(6, 2, 0, &format!("p{index}5"));
        b.connect(ge, &c5, BondKind::Single);
        let mut previous = c5;
        for locant in (2..=4).rev() {
            let carbon = b.add_atom(6, 2, 0, &format!("p{index}{locant}"));
            b.connect(&previous, &carbon, BondKind::Single);
            previous = carbon;
        }
        let aldehyde = b.add_atom(6, 1, 0, &format!("p{index}1"));
        let oxygen = b.add_atom(8, 0, 0, &format!("p{index}o"));
        b.connect(&previous, &aldehyde, BondKind::Single);
        b.connect(&aldehyde, &oxygen, BondKind::Double);
    }
    b.finish()
}

fn distannoxane_dipropanoate() -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let sn1 = b.add_atom(50, 0, 0, "sn1");
    let bridge = b.add_atom(8, 0, 0, "bridge");
    let sn2 = b.add_atom(50, 0, 0, "sn2");
    b.connect(&sn1, &bridge, BondKind::Single);
    b.connect(&bridge, &sn2, BondKind::Single);
    for (index, tin) in [&sn1, &sn2].into_iter().enumerate() {
        add_alkyl(&mut b, tin, 1, &format!("m{index}a"));
        add_alkyl(&mut b, tin, 1, &format!("m{index}b"));
        let ester_o = b.add_atom(8, 0, 0, &format!("o{index}"));
        let carbonyl = b.add_atom(6, 0, 0, &format!("co{index}"));
        let oxo = b.add_atom(8, 0, 0, &format!("oxo{index}"));
        b.connect(tin, &ester_o, BondKind::Single);
        b.connect(&ester_o, &carbonyl, BondKind::Single);
        b.connect(&carbonyl, &oxo, BondKind::Double);
        add_alkyl(&mut b, &carbonyl, 2, &format!("ethyl{index}"));
    }
    b.finish()
}

fn add_phenyl(b: &mut GraphBuilder, center: &str, stem: &str) {
    let ring = phenyl_ring(b, stem, &[0]);
    b.connect(center, &ring[0], BondKind::Single);
}

fn add_alkyl(b: &mut GraphBuilder, center: &str, count: usize, stem: &str) {
    let mut previous = center.to_string();
    for index in 0..count {
        let carbon = b.add_atom(
            6,
            if index + 1 == count { 3 } else { 2 },
            0,
            &format!("{stem}{index}"),
        );
        b.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
}

fn phenyl_ring(b: &mut GraphBuilder, stem: &str, substituted: &[usize]) -> Vec<String> {
    let ids = (0..6)
        .map(|index| {
            b.add_atom(
                6,
                if substituted.contains(&index) { 0 } else { 1 },
                0,
                &format!("{stem}{index}"),
            )
        })
        .collect::<Vec<_>>();
    for index in 0..6 {
        b.connect(
            &ids[index],
            &ids[(index + 1) % 6],
            if index % 2 == 0 {
                BondKind::Double
            } else {
                BondKind::Single
            },
        );
    }
    ids
}

fn group14_with_ligands(z: u8, hydrogens: u8, ligands: &[(u8, u8)]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let center = b.add_atom(z, hydrogens, 0, "e");
    for (index, (ligand_z, ligand_h)) in ligands.iter().enumerate() {
        let ligand = b.add_atom(*ligand_z, *ligand_h, 0, &format!("l{index}"));
        b.connect(&center, &ligand, BondKind::Single);
    }
    b.finish()
}

fn add_group_to_graph(graph: &mut ChemicalGraphV1, z: u8, hydrogens: u8, id: &str, center: &str) {
    let atom = crate::graph::AtomV1 {
        id: id.into(),
        atomic_number: z,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: hydrogens,
    };
    graph.atoms.push(atom);
    graph.components[0].atoms.push(id.into());
    graph.bonds.push(crate::graph::BondV1 {
        id: format!("extra-{id}"),
        atoms: [center.into(), id.into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
}

fn add_carboxy(b: &mut GraphBuilder, center: &str, stem: &str) {
    let carbon = b.add_atom(6, 0, 0, &format!("{stem}c"));
    let oxo = b.add_atom(8, 0, 0, &format!("{stem}o"));
    let hydroxy = b.add_atom(8, 1, 0, &format!("{stem}oh"));
    b.connect(center, &carbon, BondKind::Single);
    b.connect(&carbon, &oxo, BondKind::Double);
    b.connect(&carbon, &hydroxy, BondKind::Single);
}

fn add_nitrile(b: &mut GraphBuilder, center: &str, stem: &str) {
    let carbon = b.add_atom(6, 0, 0, &format!("{stem}c"));
    let nitrogen = b.add_atom(7, 0, 0, &format!("{stem}n"));
    b.connect(center, &carbon, BondKind::Single);
    b.connect(&carbon, &nitrogen, BondKind::Triple);
}

fn chain(atoms: &[(u8, u8)], bonds: &[BondKind]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for (index, kind) in bonds.iter().enumerate() {
        b.connect(&ids[index], &ids[index + 1], *kind);
    }
    b.finish()
}

fn ring(atoms: &[(u8, u8)], bonds: &[BondKind]) -> ChemicalGraphV1 {
    let mut b = GraphBuilder::default();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, (z, h))| b.add_atom(*z, *h, 0, &format!("a{}", index + 1)))
        .collect::<Vec<_>>();
    for index in 0..ids.len() {
        b.connect(&ids[index], &ids[(index + 1) % ids.len()], bonds[index]);
    }
    b.finish()
}

fn set_free_valences(graph: &mut ChemicalGraphV1, sites: Vec<(&str, FreeValenceOrderV1)>) {
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: sites
                .into_iter()
                .map(|(atom, order)| FreeValenceSiteV1 {
                    atom: atom.into(),
                    order,
                })
                .collect(),
        })
        .expect("P-68.2 free-valence atom must exist");
}

fn result(name: &str, section: &str) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: match section {
            "P-68.2.1" => {
                "formed the Group 14 acyclic or cyclic parent hydride under P-21 through P-28"
            }
            "P-68.2.2" => {
                "distinguished P-29.2 method (1) mononuclear prefixes from method (2) free-valence topologies"
            }
            "P-68.2.4" => {
                "limited silicic-acid functional replacement to chalcogens and classified nominal amides/hydrazides as amine/hydrazine derivatives"
            }
            "P-68.2.5" => {
                "used the available senior suffix rather than a prefix, including for germanium, tin, and lead"
            }
            "P-68.2.6" => {
                "used prefix mode for a substituted parent hydride and selected the senior Group 14 parent under P-41/P-44"
            }
            _ => {
                "used the ene ending for a double bond or detachable hydro prefixes for mancude-ring saturation"
            }
        }
        .into(),
    }];
    if name == "digermoxane" {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.2.1".into(),
            source_section: "P-63.2.1".into(),
            summary:
                "kept the heteroatom chain as the preselected parent hydride instead of applying ether nomenclature"
                    .into(),
        });
    }
    if matches!(
        name,
        "trihydroxysilyl" | "aminodichlorosilyl" | "trimethoxysilyl" | "dihydroxy(sulfanyl)silyl"
    ) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.4.2".into(),
            source_section: "P-67.1.4.2".into(),
            summary: "derived the silicon prefix substitutively from silane as required for the P-67 noncarbon-acid prefix route".into(),
        });
    }
    if matches!(
        name,
        "silanetetramine" | "1,1′,1′′,1′′′-silanetetrayltetrahydrazine"
    ) {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-67.1.2.6".into(),
            source_section: "P-67.1.2.6".into(),
            summary: "applied the P-67 borane/silane exception that names nominal acid amides or hydrazides as amine or hydrazine derivatives".into(),
        });
    }
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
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
        rule_area: "P-68.2.1-.3 Group 14 compounds".into(),
    }
}

#[cfg(test)]
mod p63_2_1_boundary_tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn digermoxane_remains_a_parent_hydride_in_both_public_directions() {
        let engine = EnglishIupac2013Engine;
        let parsed = engine
            .parse_name(&NameInput {
                name: "digermoxane".into(),
                language: NamingLanguage::English,
                kind: Some(NameKind::Preferred),
            })
            .unwrap();
        assert!(
            parsed
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.2.1")
        );
        let named = engine
            .name_graph(
                &parsed.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                },
            )
            .unwrap();
        assert_eq!(named.name, "digermoxane");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.2.1")
        );
    }
}
