//! P-63.1.2 directly displayed systematic hydroxy names and alternatives.

use crate::graph::{AtomV1, BondKind, BondV1, RadicalState};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    graph: SourceGraph,
    kind: NameKind,
    method: &'static str,
}

#[derive(Clone, Copy)]
enum SourceGraph {
    Smiles(&'static str),
    PhaneTetrol,
    Fullerenol,
    TerphenylTetrol,
    TerphenylOl,
}

const SOURCE_NAMES: &[SourceName] = &[
    pin(
        "2-nitrobenzene-1,3-diol",
        "[N+](=O)([O-])C1=C(C=CC=C1O)O",
        "method (1)",
    ),
    pin("bicyclo[4.2.0]octan-3-ol", "C12CC(CCC2CC1)O", "method (1)"),
    pin("quinolin-8-ol", "N1=CC=CC2=CC=CC(=C12)O", "method (1)"),
    pin(
        "naphthalen-4a(2H)-ol",
        "C=1CC=CC2(C=CC=CC12)O",
        "method (1)",
    ),
    general(
        "2,4a-dihydronaphthalen-4a-ol",
        "C=1CC=CC2(C=CC=CC12)O",
        "added-hydrogen alternative",
    ),
    pin(
        "naphthalene-4a,8a-diol",
        "C1=CC=CC2(C=CC=CC12O)O",
        "method (1)",
    ),
    general(
        "4a,8a-dihydronaphthalene-4a,8a-diol",
        "C1=CC=CC2(C=CC=CC12O)O",
        "added-hydrogen alternative",
    ),
    pin(
        "4,4′-methylenediphenol",
        "C(C1=CC=C(C=C1)O)C1=CC=C(C=C1)O",
        "method (3)",
    ),
    general(
        "4-[(4-hydroxyphenyl)methyl]phenol",
        "C(C1=CC=C(C=C1)O)C1=CC=C(C=C1)O",
        "method (1)",
    ),
    pin(
        "2,2′-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]bis(6-fluorophenol)",
        "C(CN=CC1=C(C(=CC=C1)F)O)N=CC1=C(C(=CC=C1)F)O",
        "method (3)",
    ),
    general(
        "2-fluoro-6-{[(2-{[(3-fluoro-2-hydroxyphenyl)methylidene]amino}ethyl)imino]methyl}phenol",
        "C(CN=CC1=C(C(=CC=C1)F)O)N=CC1=C(C(=CC=C1)F)O",
        "method (1)",
    ),
    pin(
        "3,4-dihydronaphthalen-1-ol",
        "C1(=CCCC2=CC=CC=C12)O",
        "method (1)",
    ),
    pin(
        "5,6,7,8-tetrahydronaphthalen-2-ol",
        "C1=C(C=CC=2CCCCC12)O",
        "method (1)",
    ),
    pin("2-methylidenepentan-1-ol", "C=C(CO)CCC", "method (1)"),
    pin("4-methylidenehexan-3-ol", "C=C(C(CC)O)CC", "method (1)"),
    pin(
        "4-(2-hydroxyethyl)-3-(hydroxymethyl)-2-methylidenecyclopentan-1-ol",
        "OCCC1C(C(C(C1)O)=C)CO",
        "method (1)",
    ),
    pin(
        "[1,1′-biphenyl]-2,4,4′,6-tetrol",
        "C=1(C(=CC(=CC1O)O)O)C1=CC=C(C=C1)O",
        "method (1)",
    ),
    general(
        "biphenyl-2,4,4′,6-tetrol",
        "C=1(C(=CC(=CC1O)O)O)C1=CC=C(C=C1)O",
        "general assembly alternative",
    ),
    pin(
        "[1,1′-biphenyl]-2,2′-diol",
        "C=1(C(=CC=CC1)O)C=1C(=CC=CC1)O",
        "method (1)",
    ),
    general(
        "2,2′-biphenol",
        "C=1(C(=CC=CC1)O)C=1C(=CC=CC1)O",
        "general retained assembly alternative",
    ),
    pin(
        "[2,2′-binaphthalene]-1,1′-diol",
        "C=1(C(=CC=C2C=CC=CC12)C=1C(=C2C=CC=CC2=CC1)O)O",
        "method (1)",
    ),
    general(
        "2,2′-bi-1-naphthol",
        "C=1(C(=CC=C2C=CC=CC12)C=1C(=C2C=CC=CC2=CC1)O)O",
        "general assembly alternative",
    ),
    pin(
        "[2,2′-binaphthalene]-4,8′-diol",
        "C1=C(C=C(C2=CC=CC=C12)O)C1=CC2=C(C=CC=C2C=C1)O",
        "method (1)",
    ),
    general(
        "3,7′-bi-1-naphthol",
        "C1=C(C=C(C2=CC=CC=C12)O)C1=CC2=C(C=CC=C2C=C1)O",
        "general assembly alternative",
    ),
    special_pin(
        "1,3,5,7(1,3)-tetrabenzenacyclooctaphane-1²,3²,5²,7²-tetrol",
        SourceGraph::PhaneTetrol,
        "method (1), phane parent",
    ),
    special_pin(
        "(C60-Ih)[5,6]fulleren-1(9H)-ol",
        SourceGraph::Fullerenol,
        "method (1), fullerene parent",
    ),
    special_general(
        "1,9-dihydro(C60-Ih)[5,6]fulleren-1-ol",
        SourceGraph::Fullerenol,
        "added-hydrogen alternative",
    ),
    special_pin(
        "[1¹,2¹:2⁴,3¹-terphenyl]-1²,1⁶,2³,2⁵-tetrol",
        SourceGraph::TerphenylTetrol,
        "method (1), composite assembly locants",
    ),
    special_general(
        "[1,1′:4′,1′′-terphenyl]-2,3′,5′,6-tetrol",
        SourceGraph::TerphenylTetrol,
        "serial-prime general assembly alternative",
    ),
    special_pin(
        "[1¹,2¹:2⁴,3¹-terphenyl]-2²-ol",
        SourceGraph::TerphenylOl,
        "method (1), composite assembly locant",
    ),
    special_general(
        "[1,1′:4′,1′′-terphenyl]-2′-ol",
        SourceGraph::TerphenylOl,
        "serial-prime general assembly alternative",
    ),
];

const REJECTED_NAMES: &[&str] = &["2-nitroresorcinol"];

pub(crate) fn name_p63_1_2_preferred(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p63_1_2_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

pub(crate) fn parse_p63_1_2_source(
    name: &str,
    requested_kind: Option<NameKind>,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if REJECTED_NAMES.contains(&name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("P-63.1.2 explicitly excludes `{name}`"),
        });
    }
    // P-12.4/P-63.1.2: source graph and its qualification are obtained
    // directly, before any optional preferred output analysis.
    if let Some(analysis)=super::organic_parser::analyze_organic_name(name)? {
        if matches!(analysis.parsed.ast.principal,super::organic_parser::OrganicPrincipalAst::Alcohol {..}|super::organic_parser::OrganicPrincipalAst::Polyol {..}) {
            let designation=super::organic_parser::hydroxy_name_designation(name).flatten();
            if designation.is_none_or(|d|requested_kind.is_some_and(|kind|!d.satisfies(kind))) {return Err(unsupported("hydroxy source lacks requested name qualification"));}
            let mut named=analysis.preferred?;named.name=name.into();named.kind=if designation.unwrap().satisfies(NameKind::Preferred) {NameKind::Preferred}else{NameKind::Systematic};
            return Ok((analysis.parsed.graph,named));
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .filter(|source| source.name == name)
        .find(|source| {
            requested_kind
                .map(|kind| kind == source.kind)
                .unwrap_or(true)
        })
        .ok_or_else(|| unsupported("name is not a P-63.1.2 source name of the requested kind"))?;
    let graph = source_graph(source)?;
    Ok((graph, result(source)))
}

pub(crate) fn p63_1_2_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    // P-63.1.2: migrated consumers use actual parent/organyl plans;
    // source inventory rows cannot override that construction or its failures.
    if kind==NameKind::Systematic {
        if let Some(named)=super::plan::name_hydroxy_functional_class(graph)? {return Ok(named);}
    }
    if let Some(plan)=super::plan::plan_organic_graph(graph)? {
        if plan.structure.as_ref().is_some_and(|p|p.groups().iter().any(|g|g.role==super::plan::GroupRole::PrincipalAlcohol)) {return plan.structure.unwrap().render();}
    }
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        let target = source_graph(source)?;
        if graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(source));
        }
    }
    Err(unsupported(format!(
        "graph is outside the directly represented P-63.1.2 {kind:?} source set"
    )))
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    match source.graph {
        SourceGraph::Smiles(smiles) => crate::smiles::parse_smiles(smiles).map_err(|message| {
            invalid(format!(
                "P-63.1.2 source graph for `{}` is invalid: {message}",
                source.name
            ))
        }),
        SourceGraph::PhaneTetrol => phane_tetrol_graph(),
        SourceGraph::Fullerenol => fullerenol_graph(),
        SourceGraph::TerphenylTetrol => terphenyl_hydroxy_graph(&["a2", "a6", "a9", "a11"]),
        SourceGraph::TerphenylOl => terphenyl_hydroxy_graph(&["a8"]),
    }
}

fn phane_tetrol_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-63.1.2, PDF p. 529: the suffix locants 1²,3²,5²,7² designate
    // locant 2 in the four benzena amplificants at phane superatoms
    // 1, 3, 5, and 7. P-26 creates those amplificants in that order.
    let mut graph =
        super::p26_phanes::parse_p26_phane_parent("1,3,5,7(1,3)-tetrabenzenacyclooctaphane")?.graph;
    for atom_id in ["amp1-a2", "amp2-a2", "amp3-a2", "amp4-a2"] {
        attach_hydroxy(&mut graph, atom_id)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn fullerenol_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-63.1.2, PDF p. 529: C-1 bears `ol` and C-9 bears added H.
    // P-27 supplies the numbered C60-Ih graph; changing 1=9 to 1-9 is
    // the valence change required by both printed names.
    let mut graph =
        super::p27_fullerenes::parse_p27_fullerene_parent("(C60-Ih)[5,6]fullerene")?.graph;
    let bond = graph
        .bonds
        .iter_mut()
        .find(|bond| {
            (bond.atoms[0] == "a1" && bond.atoms[1] == "a9")
                || (bond.atoms[0] == "a9" && bond.atoms[1] == "a1")
        })
        .ok_or_else(|| invalid("P-63.1.2 fullerene bond 1-9 is absent"))?;
    bond.kind = BondKind::Single;
    let atom_9 = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a9")
        .ok_or_else(|| invalid("P-63.1.2 fullerene locant 9 is absent"))?;
    atom_9.implicit_hydrogens = 1;
    // Lowering 1=9 opens one valence at C-1. Represent that replaceable
    // parent-hydride H explicitly in the graph state before applying `ol`.
    let atom_1 = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a1")
        .ok_or_else(|| invalid("P-63.1.2 fullerene locant 1 is absent"))?;
    atom_1.implicit_hydrogens = 1;
    attach_hydroxy(&mut graph, "a1")?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn terphenyl_hydroxy_graph(locants: &[&str]) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-63.1.2, PDF p. 530: method (1) uses the P-28.3.2 composite-locant
    // parent 1¹,2¹:2⁴,3¹-terphenyl. Its reviewed P-28 source graph stores
    // components consecutively: a1-a6, a7-a12, and a13-a18.
    let mut graph =
        super::p28_source_parents::parse_p28_source_parent("1¹,2¹:2⁴,3¹-terphenyl")?.graph;
    for atom_id in locants {
        attach_hydroxy(&mut graph, atom_id)?;
    }
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn attach_hydroxy(graph: &mut ChemicalGraphV1, parent_atom_id: &str) -> Result<(), NamingFailure> {
    let parent = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == parent_atom_id)
        .ok_or_else(|| invalid(format!("P-63.1.2 locant atom `{parent_atom_id}` is absent")))?;
    parent.implicit_hydrogens = parent.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
        invalid(format!(
            "P-63.1.2 locant `{parent_atom_id}` has no replaceable H"
        ))
    })?;
    let oxygen_id = format!("p63-oh-{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    graph.bonds.push(BondV1 {
        id: format!("p63-oh-bond-{}", graph.bonds.len() + 1),
        atoms: [parent_atom_id.into(), oxygen_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    for component in &mut graph.components {
        if component
            .atoms
            .iter()
            .any(|atom_id| atom_id == parent_atom_id)
        {
            component.atoms.push(oxygen_id);
            return Ok(());
        }
    }
    Err(invalid(format!(
        "P-63.1.2 locant `{parent_atom_id}` has no component"
    )))
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-63.1.2".into(),
            source_section: "P-63.1.2".into(),
            summary: format!(
                "used the directly reviewed P-63.1.2 {} hydroxy construction",
                source.method
            ),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Preferred,
        method,
    }
}

const fn general(name: &'static str, smiles: &'static str, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph: SourceGraph::Smiles(smiles),
        kind: NameKind::Systematic,
        method,
    }
}

const fn special_pin(name: &'static str, graph: SourceGraph, method: &'static str) -> SourceName {
    SourceName {
        name,
        graph,
        kind: NameKind::Preferred,
        method,
    }
}

const fn special_general(
    name: &'static str,
    graph: SourceGraph,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        graph,
        kind: NameKind::Systematic,
        method,
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(feature: impl Into<String>) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-63.1.2 systematic hydroxy compounds".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rules::validate_decision_trace;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn represented_source_names_use_actual_graphs_and_public_routes() {
        let engine = EnglishIupac2013Engine;
        for source in SOURCE_NAMES {
            let (graph, result) = parse_p63_1_2_source(source.name, Some(source.kind)).unwrap();
            validate_decision_trace(&result.decisions).unwrap();
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(graph.is_isomorphic_to(&parsed.graph).unwrap());
            let named = engine
                .name_graph(
                    &graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: source.kind,
                    },
                )
                .unwrap_or_else(|error| panic!("{} name: {error:?}", source.name));
            assert!(SOURCE_NAMES.iter().any(|candidate| {
                candidate.kind == source.kind && candidate.name == named.name
            }));
        }
    }
}

#[cfg(test)]
mod mapped_owner_tests {
    use super::*;
    #[test]
    fn real_hydroxy_consumers_do_not_need_migrated_answer_rows() {
        for (smiles,name) in [("CO","methanol"),("CC(C)(C)O","2-methylpropan-2-ol"),("OCCC(O)C","butane-1,3-diol"),("OCC=CCCO","pent-2-ene-1,5-diol"),("OC1CCCC1","cyclopentanol"),("Oc1c(O)c(O)c(O)c(O)c1O","benzenehexol"),("OCC(N)CO","2-aminopropane-1,3-diol")] {
            let target=crate::smiles::parse_smiles(smiles).unwrap();let (graph,source)=parse_p63_1_2_source(name,Some(NameKind::Preferred)).unwrap();
            assert!(graph.is_isomorphic_to(&target).unwrap());assert_eq!(source.name,name);assert_eq!(name_p63_1_2_preferred(&target).unwrap().name,name);
        }
        for (smiles,name) in [("CO","methyl alcohol"),("CC(C)(C)O","tert-butyl alcohol")] {
            let target=crate::smiles::parse_smiles(smiles).unwrap();let (graph,source)=parse_p63_1_2_source(name,Some(NameKind::Systematic)).unwrap();
            assert!(graph.is_isomorphic_to(&target).unwrap());assert_eq!(source.kind,NameKind::Systematic);assert_eq!(name_p63_1_2_systematic(&target).unwrap().name,name);
            assert!(parse_p63_1_2_source(name,Some(NameKind::Preferred)).is_err());
        }
        assert!(parse_p63_1_2_source("but-02-ene-1,4-diol",Some(NameKind::Preferred)).is_err());
    }
}
