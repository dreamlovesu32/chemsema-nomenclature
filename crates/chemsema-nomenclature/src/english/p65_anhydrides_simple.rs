//! P-65.7.0-.2 anhydride definition, symmetric anhydrides, and mixed
//! anhydrides.

use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug)]
pub(crate) struct P65702ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
enum Method {
    Symmetric,
    RetainedSymmetric,
    MixedAlphabetical,
    RetainedMixed,
    MixedExceptionalAcid,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    method: Method,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "benzenecarbothioic anhydride",
        "S=C(c1ccccc1)OC(=S)c1ccccc1",
        Method::Symmetric,
    ),
    general(
        "thiobenzoic anhydride",
        "S=C(c1ccccc1)OC(=S)c1ccccc1",
        Method::RetainedSymmetric,
    ),
    pin(
        "propanethioic anhydride",
        "CCC(=S)OC(=S)CC",
        Method::Symmetric,
    ),
    pin(
        "benzenesulfonic anhydride",
        "O=S(=O)(c1ccccc1)OS(=O)(=O)c1ccccc1",
        Method::Symmetric,
    ),
    pin(
        "2-chloroethane-1-sulfinic anhydride",
        "ClCCS(=O)OS(=O)CCCl",
        Method::Symmetric,
    ),
    pin(
        "benzenesulfinic ethanesulfonic anhydride",
        "O=S(c1ccccc1)OS(=O)(=O)CC",
        Method::MixedAlphabetical,
    ),
    pin(
        "benzoic ethanethioic anhydride",
        "O=C(c1ccccc1)OC(=S)C",
        Method::MixedAlphabetical,
    ),
    general(
        "benzoic thioacetic anhydride",
        "O=C(c1ccccc1)OC(=S)C",
        Method::RetainedMixed,
    ),
    pin(
        "chloroacetic 4-nitrobenzene-1-sulfonic anhydride",
        "ClCC(=O)OS(=O)(=O)c1ccc([N+](=O)[O-])cc1",
        Method::MixedAlphabetical,
    ),
    pin(
        "acetic cyanic anhydride",
        "CC(=O)OC#N",
        Method::MixedExceptionalAcid,
    ),
    pin(
        "benzoic phosphinous anhydride",
        "O=C(c1ccccc1)O[PH2]",
        Method::MixedExceptionalAcid,
    ),
    pin(
        "acetic boric monoanhydride",
        "CC(=O)OB(O)O",
        Method::MixedExceptionalAcid,
    ),
];

const fn pin(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: Method) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        method,
    }
}

pub(crate) fn has_p65_7_0_anhydride_linkage(graph: &ChemicalGraphV1) -> bool {
    graph.atoms.iter().any(|junction| {
        matches!(junction.atomic_number, 8 | 16 | 34 | 52)
            && graph
                .bonds
                .iter()
                .filter(|bond| {
                    bond.kind == BondKind::Single
                        && other_atom(bond, &junction.id)
                            .is_some_and(|atom| is_acyl_center(graph, atom))
                })
                .count()
                >= 2
    })
}

fn is_acyl_center(graph: &ChemicalGraphV1, id: &str) -> bool {
    let Some(center) = graph.atoms.iter().find(|atom| atom.id == id) else {
        return false;
    };
    matches!(center.atomic_number, 6 | 16)
        && graph.bonds.iter().any(|bond| {
            bond.kind == BondKind::Double
                && other_atom(bond, id).is_some_and(|other| {
                    graph.atoms.iter().any(|atom| {
                        atom.id == other && matches!(atom.atomic_number, 8 | 16 | 34 | 52)
                    })
                })
        })
}

fn other_atom<'a>(bond: &'a crate::graph::BondV1, atom: &str) -> Option<&'a str> {
    if bond.atoms[0] == atom {
        Some(&bond.atoms[1])
    } else if bond.atoms[1] == atom {
        Some(&bond.atoms[0])
    } else {
        None
    }
}

pub(crate) fn name_p65_7_0_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p65_7_0_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if kind == NameKind::Preferred && has_p65_7_0_anhydride_linkage(graph) {
        if let Some(named) = super::acid_replacement::oxygen_derivative(graph, kind)? {
            return Ok(named);
        }
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            if !matches!(source.method, Method::MixedExceptionalAcid)
                && !has_p65_7_0_anhydride_linkage(graph)
            {
                return Err(invalid(
                    "source graph lacks the expected acyl/chalcogenyl-junction linkage",
                ));
            }
            return Ok(result(source));
        }
    }
    Err(unsupported("graph is not a reviewed P-65.7.1-.2 anhydride"))
}

pub(crate) fn parse_p65_7_0_2(
    name: &str,
    kind: NameKind,
) -> Result<P65702ParseResult, NamingFailure> {
    if kind == NameKind::Preferred {
        if let Some(source) = read_carboxylic_anhydride(name)? {
            let named = super::acid_replacement::oxygen_derivative(&source.graph, kind)?
                .ok_or_else(|| unsupported("expected a separating oxygen"))?;
            if !source.qualified || named.name != name {
                return Err(invalid(format!(
                    "unqualified acid components or order in {name}"
                )));
            }
            return Ok(P65702ParseResult {
                graph: source.graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not a reviewed P-65.7.1-.2 anhydride"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P65702ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

// P-65.7.0: two local ester occurrences can describe one oxygen.
// Only a separating junction between monobasic acids belongs here.
pub(super) fn from_facts(
    g: &ChemicalGraphV1,
    facts: &[crate::chemistry::FunctionalOccurrence],
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    use crate::chemistry::FunctionalOccurrence as F;

    let linked = super::acid_replacement::junctions(facts);
    if linked.is_empty()
        || facts
            .iter()
            .any(|f| matches!(f, F::Carboxyl { .. } | F::Peroxycarboxyl { .. }))
    {
        return Ok(None);
    }
    if let Some(units) = super::p66_aldehydes::diformic_units(g, &linked) {
        return super::p66_aldehydes::diformic_result(units, kind).map(Some);
    }
    use super::ester_owner::ester_assembly::EsterComponents;
    let bridge_facts = facts
        .iter()
        .filter(|f| matches!(f,F::Ester {oxygen,..} if linked.contains_key(oxygen.as_str())))
        .cloned()
        .collect::<Vec<_>>();
    let Some(parts) = EsterComponents::from_facts(g, &bridge_facts)? else {
        return Ok(None);
    };
    // Removing both directions of each junction must isolate the
    // oxygen and exactly one more acid component per bridge.
    if parts.components.len() != 2 * linked.len() + 1 {
        return Ok(None);
    }
    let mut formyl = 0;
    for site in &parts.sites {
        let atom = g
            .atoms
            .iter()
            .find(|a| a.id == site.carbon)
            .ok_or_else(|| invalid("missing acyl carbon"))?;
        let residue = g
            .bonds
            .iter()
            .filter(|b| b.kind == BondKind::Single)
            .filter_map(|b| other_atom(b, &site.carbon))
            .filter(|id| *id != site.oxygen)
            .collect::<Vec<_>>();
        match (atom.implicit_hydrogens, residue.as_slice()) {
            (1, []) => formyl += 1,
            (0, [root])
                if g.atoms
                    .iter()
                    .any(|a| a.id == *root && a.atomic_number == 6) =>
            {
                ()
            }
            _ => return Ok(None),
        }
    }
    if linked.len() > 1 {
        return super::p65_polyanhydrides::from_ports(g, &parts, kind);
    }
    let Some((&oxygen, sites)) = linked.first_key_value() else {
        return Ok(None);
    };
    let mut acids = Vec::new();
    for site in &parts.sites {
        let acid = parts.acid_reference(g, site.acid_component)?;
        let Some(parent) = acid_plan(&acid, &[(&site.carbon, oxygen)])? else {
            return Ok(None);
        };
        acids.push((
            crate::chemistry::normalized_benzene_representation(&acid).map_err(invalid)?,
            parent.render()?,
        ));
    }
    let symmetric = acids[0].0.is_isomorphic_to(&acids[1].0).map_err(invalid)?;
    let mut stems = acids
        .iter()
        .map(|(_, acid)| {
            acid.name
                .strip_suffix(" acid")
                .ok_or_else(|| unsupported("expected a monobasic acid name"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    if symmetric != (stems[0] == stems[1]) {
        return Err(unsupported(
            "acid names do not distinguish the two mapped groups",
        ));
    }
    if symmetric {
        stems.truncate(1);
    } else {
        use super::preferred::compare_iupac_alphanumerical_names;
        let order = compare_iupac_alphanumerical_names(stems[0], stems[1]);
        if order.is_eq() {
            return Err(unsupported("mixed acid citation order unresolved"));
        }
        if order.is_gt() {
            stems.swap(0, 1);
        }
    }
    let mut named = generated_anhydride_result(&format!("{} anhydride", stems.join(" ")));
    named.decisions[0].summary.push_str(&format!(
        "; oxygen {oxygen} links {} and {}",
        sites[0], sites[1]
    ));
    if formyl == 2 {
        named.decisions[0].source_section.push_str("/P-66.6.2/P-41");
        named.decisions[0]
            .summary
            .push_str(". The common oxygen makes both formyl sites an anhydride");
    }
    for (_, acid) in acids {
        named.decisions.extend(acid.decisions);
    }
    Ok(Some(named))
}

pub(super) fn acid_plan(
    acid: &ChemicalGraphV1,
    sites: &[(&str, &str)],
) -> Result<Option<super::plan::MappedNamePlan>, NamingFailure> {
    use crate::chemistry::FunctionalOccurrence as F;
    let Some(parent) = super::plan::plan_organic_graph(acid)?.and_then(|p| p.structure) else {
        return Ok(None);
    };
    let actual = parent
        .groups()
        .iter()
        .filter_map(|a| match &a.occurrence {
            F::Carboxyl {
                carbon, hydroxy, ..
            } if a.role == super::plan::GroupRole::PrincipalAcid => {
                Some((carbon.as_str(), hydroxy.as_str()))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    if actual.len() != sites.len() || !sites.iter().all(|s| actual.contains(s)) {
        return Ok(None);
    }
    if let Some(issue) = parent.preferred_issue() {
        return Err(issue);
    }
    Ok(Some(parent))
}

fn read_carboxylic_anhydride(
    name: &str,
) -> Result<Option<super::acid_replacement::Source>, NamingFailure> {
    use super::ester_owner::ester_assembly::attach_fragments;
    use super::organic_parser::{OrganicPrincipalGroupAtoms as Group, parse_organic_name};
    let Some(body) = name.strip_suffix(" anhydride") else {
        return Ok(None);
    };
    // P-65.7.7.1(2): a single dibasic stem closes one ring. Its
    // retained symmetry omissions belong to the cyclic source grammar.
    if !body.contains(' ') && (body.ends_with("anedioic")
        || super::organic_parser::retained_diacid_source_parent(&format!("{body} acid")).is_some())
    {
        return Ok(None);
    }
    let words = body.split(' ').collect::<Vec<_>>();
    let (left, right) = match words.as_slice() {
        [one] => (*one, *one),
        [a, b] => (*a, *b),
        _ => return Ok(None),
    };
    let read = |stem: &str| parse_organic_name(&format!("{stem} acid"));
    let Some(a) = read(left)? else {
        return Ok(None);
    };
    let Some(mut b) = read(right)? else {
        return Ok(None);
    };
    // A single external ring carboxyl uses the locanted site
    // collection. Admit exactly one actual acid site on either side.
    let site = |group| match group {
        Some(Group::Acid {
            carbon, hydroxy, ..
        }) => Some((carbon, hydroxy)),
        Some(Group::Polyacid { mut sites }) if sites.len() == 1 => {
            sites.pop().map(|(c, _, h)| (c, h))
        }
        _ => None,
    };
    let (Some((_, port)), Some((carbon, hydroxy))) =
        (site(a.principal_group), site(b.principal_group))
    else {
        return Ok(None);
    };
    let qualified = [&a.ast, &b.ast]
        .iter()
        .all(|ast| !ast.unqualified_syntax && !ast.general_form);
    super::acid_replacement::remove_terminal(&mut b.graph, &hydroxy);
    let graph = attach_fragments(&a.graph, &[&port], &[(b.graph, carbon)], &[0])?;
    Ok(Some(super::acid_replacement::Source {
        graph,
        qualified,
        general: false,
    }))
}

pub(crate) fn parse_carboxylic_anhydride(
    input: &crate::NameInput,
    context: crate::NameInterpretationContext,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<crate::NameParseResult>, NamingFailure> {
    let Some(source) = read_carboxylic_anhydride(&input.name)? else {
        return Ok(None);
    };
    super::acid_replacement::finish(
        input,
        context,
        evidence,
        source,
        "P-65.7.0/P-65.7.1/P-65.7.2",
        super::acid_replacement::oxygen_derivative,
    )
}

fn generated_anhydride_result(name: &str) -> NamingResult {
    let mixed = name
        .strip_suffix(" anhydride")
        .is_some_and(|body| body.contains(' '));
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: if mixed {
                "en.iupac2013.p65.7.mixed-alphabetical"
            } else {
                "en.iupac2013.p65.7.symmetric"
            }
            .into(),
            source_section: if mixed {
                "P-65.7.0/P-65.7.2"
            } else {
                "P-65.7.0/P-65.7.1"
            }
            .into(),
            summary: if mixed {
                "reconstructed two different monobasic acid residues, ordered their acid names alphabetically, and appended anhydride"
            } else {
                "recognized two identical monobasic acid residues on one oxygen junction and replaced acid by anhydride"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    let (section, method, summary) = match source.method {
        Method::Symmetric => (
            "P-65.7.0/P-65.7.1",
            "symmetric",
            "recognized two identical acid-derived acyl groups on one junction atom and replaced acid by the class term anhydride",
        ),
        Method::RetainedSymmetric => (
            "P-65.7.1",
            "retained-symmetric",
            "recognized the displayed retained-acid-derived general alternative without preferred status",
        ),
        Method::MixedAlphabetical => (
            "P-65.7.0/P-65.7.2",
            "mixed-alphabetical",
            "recognized different monobasic acid residues, cited their acid names without the word acid in alphabetical order, and appended anhydride",
        ),
        Method::RetainedMixed => (
            "P-65.7.2",
            "retained-mixed",
            "recognized the displayed retained thioacid component as a general alternative",
        ),
        Method::MixedExceptionalAcid => (
            "P-65.7.2/P-65.2",
            "mixed-exceptional-acid",
            "formed the mixed anhydride with carbonic, cyanic, or inorganic acid and used monoanhydride when the number of linkages required specification",
        ),
    };
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p65.7.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.7.0-.2 anhydrides".into(),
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
    fn source_graphs_are_valid_and_ordinary_anhydrides_are_detected() {
        for source in SOURCE_NAMES {
            let graph = source_graph(source).unwrap();
            let named = name_with_kind(&graph, source.kind).unwrap();
            assert_eq!(named.kind, source.kind);
        }
        assert!(has_p65_7_0_anhydride_linkage(
            &crate::smiles::parse_smiles("CC(=O)OC(=O)C").unwrap()
        ));
    }

    #[test]
    fn linear_symmetric_and_mixed_anhydrides_are_generated() {
        for name in [
            "pentanoic anhydride",
            "butanoic heptanoic anhydride",
            "acetic pentanoic anhydride",
        ] {
            let parsed = parse_p65_7_0_2(name, NameKind::Preferred).unwrap();
            assert_eq!(name_p65_7_0_2_preferred(&parsed.graph).unwrap().name, name);
        }
        assert!(matches!(
            parse_p65_7_0_2("heptanoic butanoic anhydride", NameKind::Preferred),
            Err(NamingFailure::InvalidInput { .. })
        ));
    }
}
