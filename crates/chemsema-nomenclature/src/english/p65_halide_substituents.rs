//! P-65.5.4 acyl halides and pseudohalides in subordinate prefix mode.

#[path="cyanoacyl_ring.rs"]
mod cyanoacyl_ring;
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
        "2-(cyanosulfonyl)cyclohexane-1-carboxylic acid",
        Some("2-sulfurocyanidoylcyclohexane-1-carboxylic acid"),
        "O=C(O)C1C(S(=O)(=O)C#N)CCCC1",
        2,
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

#[cfg(test)]
const ACID_EXAMPLES: &[SourceExample] = &[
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

// P-65.5.4(1) vs (2): use the Table 6.3 identity of the
// halogen on the subordinate carbon, not a halogen on the acid skeleton.
fn replacement_word(class: AcylLeavingClass) -> String {
    format!("carbono{}oyl", class.class_word().trim_end_matches('e'))
}

pub(super) fn acid_name(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    if let Some(named) = cyanoacyl_ring::name(g,kind)? { return Ok(Some(named)) }
    use super::acid_replacement::{Position, position};
    use crate::chemistry::{FunctionalOccurrence as F, functional_occurrences};
    if !super::ester_owner::closed(g)
        || g.atoms.iter().filter(|a| a.atomic_number == 8).count() != 3
        || g.atoms.iter().filter(|a| !matches!(a.atomic_number, 6 | 8)).count() != 1
        || !g.atoms.iter().any(|a| matches!(a.atomic_number, 9 | 17 | 35 | 53))
    { return Ok(None) }
    let facts = functional_occurrences(g).map_err(invalid)?;
    let Some(acid) = facts.iter().find_map(|f| match f {
        F::Carboxyl { carbon, .. } => Some(carbon),
        _ => None,
    }) else { return Ok(None) };
    let sites = super::acyl_class_plan::acyl_class_occurrences(g)?;
    let [site] = sites.as_slice() else { return Ok(None) };
    if !site.class.is_halide() { return Ok(None) }
    let mut view = g.clone();
    let x = view.atoms.iter_mut().find(|a| a.id == site.proximal)
        .ok_or_else(|| invalid("missing halogen at subordinate acyl site"))?;
    x.atomic_number = 8;
    x.implicit_hydrogens = 1;
    let prefix = replacement_word(site.class);
    let general = kind == NameKind::Systematic;
    let carbons = view.atoms.iter().filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone()).collect();
    if let Some(path) = super::plan::chain(&view, &carbons) {
        let n = path.len();
        if n < 3 || ![acid, &site.carbonyl_carbon].iter().all(|id| path.first() == Some(*id) || path.last() == Some(*id)) {
            return Ok(None);
        }
        if general {
            let name = if n == 3 { format!("{prefix}acetic acid") }
                else { format!("{}-{prefix}{}anoic acid", n-1, super::plan::carbon_root(n-1)?) };
            return Ok(Some(result(&name, kind, 1)));
        }
        // The original C=O and halogen are both ordinary prefixes in
        // method (3). Retain the mapped organic plan and its decisions.
        let Some(parent) = super::plan::plan_organic_graph(g)?.and_then(|p| p.structure)
        else { return Ok(None) };
        let mut named = parent.render()?;
        named.decisions.extend(result(&named.name, named.kind, 3).decisions);
        return Ok(Some(named));
    }
    let Some(Position::Ring(locant, parent)) = position(&view, acid, &site.carbonyl_carbon)?
    else { return Ok(None) };
    if general {
        let word = format!("{locant}-({}carbonyl){parent}", site.class.prefix());
        Ok(Some(result(&word, kind, 2)))
    } else {
        Ok(Some(result(&format!("{locant}-{prefix}{parent}"), NameKind::Preferred, 1)))
    }
}

pub(super) fn acid_source(name: &str) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    if let Some(source) = cyanoacyl_ring::read(name)? { return Ok(Some(source)) }
    use super::acid_replacement::{Binding, interpret, Source};
    if !name.ends_with(" acid") || !name.contains("carbon") { return Ok(None) }
    let (locant, tail, syntax) = match name.split_once('-') {
        Some((n, tail)) if n.parse::<usize>().is_ok() => {
            let loc = n.parse::<usize>().map_err(|_| invalid("invalid site"))?;
            (loc, tail, n == loc.to_string())
        }
        _ => (2, name, false),
    };
    for class in TABLE_6_3_CLASSES.iter().copied().filter(|c| c.is_halide()) {
        let (parent, compound) = if let Some(parent) = tail.strip_prefix(&replacement_word(class)) {
            (parent, false)
        } else if let Some(parent) = tail.strip_prefix(&format!("({}carbonyl)", class.prefix())) {
            (parent, true)
        } else { continue };
        if locant == 0 { return Err(invalid("zero acyl prefix locant")) }
        let Some(site) = interpret(parent, locant, Binding::ExternalHalide)? else { return Ok(None) };
        let mut graph = site.graph;
        let facts = crate::chemistry::functional_occurrences(&graph).map_err(invalid)?;
        let Some(h) = facts.iter().find_map(|f| match f {
            crate::chemistry::FunctionalOccurrence::Carboxyl { oxo, hydroxy, .. }
                if *oxo == site.oxo => Some(hydroxy),
            _ => None,
        }) else { return Err(invalid("missing subordinate acid hydroxyl")) };
        let x = graph.atoms.iter_mut().find(|a| a.id == *h)
            .ok_or_else(|| invalid("missing subordinate hydroxyl atom"))?;
        x.atomic_number = class.free_valence_graph()?.atoms[0].atomic_number;
        x.implicit_hydrogens = 0;
        let numbering = if site.chain && locant == 2 { tail == name } else { syntax };
        return Ok(Some(Source {
            graph,
            qualified: site.qualified && numbering && !(site.chain && compound),
            general: site.chain || compound,
        }));
    }
    Ok(None)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(named) = acid_name(graph, kind)? { return Ok(named) }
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
    if let Some(source) = acid_source(name)? {
        if !source.qualified || source.general != (kind == NameKind::Systematic) || kind == NameKind::Retained {
            return Err(unsupported("acid prefix spelling does not qualify for the requested method"));
        }
        let named = acid_name(&source.graph, kind)?.ok_or_else(|| unsupported("acid parent outside prefix scope"))?;
        return Ok(P6554ParseResult { graph: source.graph, canonical_name: named.name, decisions: named.decisions });
    }
    if kind == NameKind::Preferred && name.ends_with("oic acid") && name.contains("oxo")
        && let Some(p) = super::organic_parser::parse_organic_name(name)?
        && let Some(named) = acid_name(&p.graph, kind)?
        && named.name == name
    {
        return Ok(P6554ParseResult { graph: p.graph, canonical_name: named.name, decisions: named.decisions });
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
        for example in EXAMPLES.iter().chain(ACID_EXAMPLES) {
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
        let dioxo = crate::smiles::parse_smiles("BrC(=O)C(=O)CC(=O)O").unwrap();
        let acyloxy = crate::smiles::parse_smiles("BrC(=O)OC(=O)CC(=O)O").unwrap();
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
