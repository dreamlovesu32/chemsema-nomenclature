use super::p67_polyacid_derivatives::GraphBuilder;
use crate::graph::{BondKind, ChemicalGraphV1};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P68311ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct Spec {
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    kind: NameKind,
}

const SPECS: &[Spec] = &[
    // P-68.3.1.1.1.1, PDF pp. 745-746: N-substituted hydroxylamines use
    // the senior amine or amide/sulfonamide parent.
    general("N-methylhydroxylamine", "CNO", "P-68.3.1.1.1.1"),
    general("N,N-dimethylhydroxylamine", "CN(C)O", "P-68.3.1.1.1.1"),
    pin("N-hydroxysilanamine", "[SiH3]NO", "P-68.3.1.1.1.1"),
    general("N-silylhydroxylamine", "[SiH3]NO", "P-68.3.1.1.1.1"),
    pin("N-hydroxyboranamine", "[BH2]NO", "P-68.3.1.1.1.1"),
    general("N-boranylhydroxylamine", "[BH2]NO", "P-68.3.1.1.1.1"),
    pin(
        "N-hydroxymethanesulfonamide",
        "CS(=O)(=O)NO",
        "P-68.3.1.1.1.1",
    ),
    // P-68.3.1.1.1.2-.3, PDF p. 746: O-substitution is explicit; the
    // discouraged alkoxyamine/peroxyamide reinterpretation is not used.
    pin(
        "O-(methanesulfinyl)hydroxylamine",
        "NOS(=O)C",
        "P-68.3.1.1.1.2",
    ),
    pin("N-(aminooxy)methanamine", "CNON", "P-68.3.1.1.1.2"),
    general("N,O-dimethylhydroxylamine", "CNOC", "P-68.3.1.1.1.3"),
    general(
        "O-ethyl-N-phenylhydroxylamine",
        "CCONc1ccccc1",
        "P-68.3.1.1.1.3",
    ),
    // P-68.3.1.1.1.4-.5, PDF pp. 746-747: hydroxylamine exceptionally
    // accepts an O-located suffix; a senior external function uses a prefix.
    pin(
        "hydroxylamine-O-sulfonic acid",
        "NOS(=O)(=O)O",
        "P-68.3.1.1.1.4",
    ),
    pin(
        "hydroxylamine-O-carboxylic acid",
        "NOC(=O)O",
        "P-68.3.1.1.1.4",
    ),
    pin("hydroxylamine-O-carboxamide", "NOC(=O)N", "P-68.3.1.1.1.4"),
    pin("4-(hydroxyamino)phenol", "ONc1ccc(O)cc1", "P-68.3.1.1.1.5"),
    pin("2-(aminooxy)ethan-1-amine", "NCCON", "P-68.3.1.1.1.5"),
    pin("[(aminooxy)methyl]hydrazine", "NNCON", "P-68.3.1.1.1.5"),
    pin(
        "3,3′-(hydroxyazanediyl)dibenzoic acid",
        "ON(c1cccc(C(=O)O)c1)c1cccc(C(=O)O)c1",
        "P-68.3.1.1.1.5",
    ),
    // P-68.3.1.1.1.6, PDF p. 747.
    pin("thiohydroxylamine", "NS", "P-68.3.1.1.1.6"),
    pin("selenohydroxylamine", "N[SeH]", "P-68.3.1.1.1.6"),
    pin("tellurohydroxylamine", "N[TeH]", "P-68.3.1.1.1.6"),
    pin("N-sulfanylmethanamine", "CNS", "P-68.3.1.1.1.6"),
    pin("N-selanylmethanamine", "CN[SeH]", "P-68.3.1.1.1.6"),
    pin("N-tellanylmethanamine", "CN[TeH]", "P-68.3.1.1.1.6"),
    general("N-methyl(thiohydroxylamine)", "CNS", "P-68.3.1.1.1.6"),
    general(
        "N-methyl(selenohydroxylamine)",
        "CN[SeH]",
        "P-68.3.1.1.1.6",
    ),
    general(
        "N-methyl(tellurohydroxylamine)",
        "CN[TeH]",
        "P-68.3.1.1.1.6",
    ),
    pin("N-sulfanylacetamide", "CC(=O)NS", "P-68.3.1.1.1.6"),
    pin("N-selanylacetamide", "CC(=O)N[SeH]", "P-68.3.1.1.1.6"),
    pin("N-tellanylacetamide", "CC(=O)N[TeH]", "P-68.3.1.1.1.6"),
    pin("S-methyl(thiohydroxylamine)", "NSC", "P-68.3.1.1.1.6"),
    pin(
        "Se-methyl(selenohydroxylamine)",
        "N[Se]C",
        "P-68.3.1.1.1.6",
    ),
    pin(
        "Te-methyl(tellurohydroxylamine)",
        "N[Te]C",
        "P-68.3.1.1.1.6",
    ),
    // P-68.3.1.1.2, PDF p. 748: PINs are N-hydroxy/N-alkoxy imines;
    // the oxime class name remains available only in general nomenclature.
    pin("N-hydroxypentan-2-imine", "CC(=NO)CCC", "P-68.3.1.1.2"),
    general(
        "(pentan-2-ylidene)hydroxylamine",
        "CC(=NO)CCC",
        "P-68.3.1.1.2",
    ),
    general("pentan-2-one oxime", "CC(=NO)CCC", "P-68.3.1.1.2"),
    pin("N-ethoxypropan-1-imine", "CCC=NOCC", "P-68.3.1.1.2"),
    general("propanal O-ethyloxime", "CCC=NOCC", "P-68.3.1.1.2"),
    pin(
        "N2,N3-dihydroxybutane-2,3-diimine",
        "CC(=NO)C(=NO)C",
        "P-68.3.1.1.2",
    ),
    general(
        "(butane-2,3-diylidene)bis(hydroxylamine)",
        "CC(=NO)C(=NO)C",
        "P-68.3.1.1.2",
    ),
    general("butane-2,3-dione dioxime", "CC(=NO)C(=NO)C", "P-68.3.1.1.2"),
    pin(
        "3-(hydroxyimino)butan-2-one",
        "CC(=O)C(=NO)C",
        "P-68.3.1.1.2",
    ),
    general("butane-2,3-dione oxime", "CC(=O)C(=NO)C", "P-68.3.1.1.2"),
    pin(
        "4-(hydroxyimino)-1-methylcyclohexa-2,5-diene-1-carboxylic acid",
        "C1(C)(C(=O)O)C=CC(=NO)C=C1",
        "P-68.3.1.1.2",
    ),
    pin(
        "4-[(ethoxyimino)methyl]benzene-1-sulfonic acid",
        "CCON=Cc1ccc(S(=O)(=O)O)cc1",
        "P-68.3.1.1.2",
    ),
    pin("3-(hydroxyimino)butanal", "CC(=NO)CC=O", "P-68.3.1.1.2"),
    pin(
        "2-(hydroxyimino)pentan-3-one",
        "CC(=NO)C(=O)CC",
        "P-68.3.1.1.2",
    ),
    general(
        "pentane-2,3-dione 2-oxime",
        "CC(=NO)C(=O)CC",
        "P-68.3.1.1.2",
    ),
    pin(
        "N2,N4-diphenoxypentane-2,4-diimine",
        "CC(=NOc1ccccc1)CC(=NOc1ccccc1)C",
        "P-68.3.1.1.2",
    ),
    general(
        "pentane-2,4-dione bis(O-phenyloxime)",
        "CC(=NOc1ccccc1)CC(=NOc1ccccc1)C",
        "P-68.3.1.1.2",
    ),
    // P-68.3.1.1.3, PDF pp. 748-749: nitrolic/nitrosolic acids are
    // pseudoketone oximes; preferred forms remain N-hydroxy imines.
    pin(
        "N-hydroxy-1-nitropropan-1-imine",
        "CCC(=NO)[N+](=O)[O-]",
        "P-68.3.1.1.3",
    ),
    general(
        "N-(1-nitropropylidene)hydroxylamine",
        "CCC(=NO)[N+](=O)[O-]",
        "P-68.3.1.1.3",
    ),
    general(
        "1-nitropropanal oxime",
        "CCC(=NO)[N+](=O)[O-]",
        "P-68.3.1.1.3",
    ),
    general(
        "1-nitropropan-1-one oxime",
        "CCC(=NO)[N+](=O)[O-]",
        "P-68.3.1.1.3",
    ),
    pin(
        "N-hydroxy-1-nitrosoethan-1-imine",
        "CC(=NO)N=O",
        "P-68.3.1.1.3",
    ),
    pin(
        "N-(1-nitrosoethylidene)hydroxylamine",
        "CC(=NO)N=O",
        "P-68.3.1.1.3",
    ),
    general("1-nitrosoacetaldehyde oxime", "CC(=NO)N=O", "P-68.3.1.1.3"),
    general("1-nitrosoethan-1-one oxime", "CC(=NO)N=O", "P-68.3.1.1.3"),
];

const REJECTED: &[&str] = &[
    "acetohydroxamic acid",
    "methoxyamine",
    "phenoxyamine",
    "azanyl benzoate",
    "azanyl methanesulfinate",
    "1-methyldiazoxane",
    "azanyl hydrogen sulfate",
    "azanyl hydrogen carbonate",
    "azanyl carbamate",
];

pub fn p68_3_1_1_rejected_name(name: &str) -> bool {
    REJECTED.contains(&name)
}

pub fn p68_3_1_1_source_names(kind: NameKind) -> Vec<&'static str> {
    SPECS
        .iter()
        .filter(|spec| spec.kind == kind)
        .map(|spec| spec.name)
        .collect()
}

pub fn name_p68_3_1_1_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Preferred)
}

pub fn name_p68_3_1_1_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_by_kind(graph, NameKind::Systematic)
}

// P-68.3.1.1.1.2/P-64.3.2: reuse the selected suffix and
// the complete N-O child rather than competing with an acid or amide.
fn aminooxy_parent(graph:&ChemicalGraphV1)->Result<Option<NamingResult>,NamingFailure> {
    if !graph.atoms.iter().any(|a|a.atomic_number==7) || !graph.bonds.iter().any(|b|b.kind==BondKind::Double) {return Ok(None);}
    let facts=crate::chemistry::functional_occurrences(graph).map_err(invalid)?;
    if !facts.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Carbonyl{carbon,oxygen}
        if super::plan::chalcogen_residue::aminooxy_ketone(graph,carbon,oxygen))) {return Ok(None);}
    let Some(parent)=super::plan::plan_organic_graph(graph)?.and_then(|p|p.structure) else{return Ok(None)};
    if !parent.groups().iter().any(|g|g.role==super::plan::GroupRole::PrincipalKetone) {return Ok(None);}
    parent.render().map(Some)
}

fn name_by_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(named)=aminooxy_parent(graph)? {return Ok(named);}
    // P-68.3.1.1.1.2: shared actual carbon/port maps replace the
    // previous normal-chain bounds and complete functional-link examples.
    if let Some(plan)=super::functional_link::plan_hydroxylamine_links(graph)? {let mut named=plan.render()?;named.kind=kind;return Ok(named);}
    // P-65.1.3.4/P-68.3.1.1.1: migrated N-O amides use the
    // complete shared N-child operation, not source example recognition.
    if let Some(plan)=super::amide_plan::plan_substituted_amide(graph)? {
        if plan.nitrogen_children().iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Hydroxy {..}|super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            let mut named=plan.render_for(kind)?;named.kind=kind;return Ok(named);
        }
    }
    if let Some(plan)=super::amine_plan::plan_neutral_amine_graph(graph)? {
        if plan.nitrogen_children().iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Hydroxy {..}|super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
            let mut named=plan.render()?;named.kind=kind;return Ok(named);
        }
    }
    if kind == NameKind::Preferred {
        if let Some((name, section)) = normal_alkyl_hydroxylamine_name(graph)? {
            return Ok(generated_result(&name, section));
        }
    }
    for spec in SPECS.iter().filter(|spec| spec.kind == kind) {
        let target = spec_graph(spec)?;
        if graph == &target || graph.is_isomorphic_to(&target).map_err(invalid)? {
            return Ok(result(spec));
        }
    }
    Err(unsupported(
        "not a graph-backed P-68.3.1.1 hydroxylamine/oxime structure",
    ))
}

pub fn parse_p68_3_1_1(name: &str) -> Result<P68311ParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-68.3.1.1 name has surrounding whitespace or is empty",
        ));
    }
    if name.starts_with("O-") && name.ends_with("hydroxylamine") {
        let input=crate::NameInput{name:name.into(),language:NamingLanguage::English,kind:Some(NameKind::Systematic)};
        if let Some(parsed)=super::functional_link::parse_public(&input,&mut None)? {
            return Ok(P68311ParseResult{graph:parsed.graph,canonical_name:parsed.canonical_name,decisions:parsed.decisions,kind:parsed.kind});
        }
    }
    // P-12/P-65.1.3.4: construct the direct N-O amide first; a
    // General hydroxamic source remains General rather than being discarded.
    let direct=match super::organic_parser::parse_organic_name(name) {Ok(p)=>p,Err(NamingFailure::Unsupported {..})=>None,Err(e)=>return Err(e)};
    if let Some(parsed)=direct {
        if matches!(parsed.ast.principal,super::organic_parser::OrganicPrincipalAst::Ketone{..})
            && let Some(named)=aminooxy_parent(&parsed.graph)? {
            if parsed.ast.unqualified_syntax {return Err(unsupported("unqualified aminooxy source"));}
            return Ok(P68311ParseResult{graph:parsed.graph,canonical_name:named.name,decisions:named.decisions,kind:named.kind});
        }
        if let Some(plan)=super::amide_plan::plan_substituted_amide(&parsed.graph)? {
            if plan.nitrogen_children().iter().any(|c|matches!(c.structure,super::plan::SubstituentStructure::Hydroxy {..}|super::plan::SubstituentStructure::ChalcogenEther {atomic_number:8,..})) {
                if parsed.ast.unqualified_syntax {return Err(unsupported("direct N-O source has unresolved exact spelling qualification"));}
                let named=plan.render_for(if parsed.ast.general_form {NameKind::Systematic}else{NameKind::Preferred})?;
                return Ok(P68311ParseResult {graph:parsed.graph,canonical_name:named.name,decisions:named.decisions,kind:if parsed.ast.general_form {NameKind::Systematic}else{NameKind::Preferred}});
            }
        }
    }
    if REJECTED.contains(&name) {
        return Err(invalid(format!(
            "P-68.3.1.1 explicitly rejects the name `{name}`"
        )));
    }
    if let Some((graph, section)) = parse_normal_alkyl_hydroxylamine_name(name) {
        let named = name_by_kind(&graph, NameKind::Preferred)?;
        return Ok(P68311ParseResult {
            graph,
            canonical_name: named.name,
            decisions: vec![RuleDecision {
                rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
                source_section: section.into(),
                summary: named.decisions[0].summary.clone(),
            }],
            kind: NameKind::Preferred,
        });
    }
    let spec = SPECS
        .iter()
        .find(|spec| spec.name == name)
        .ok_or_else(|| unsupported("not a P-68.3.1.1 source name"))?;
    let graph = spec_graph(spec)?;
    let named = name_by_kind(&graph, spec.kind)?;
    Ok(P68311ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind: spec.kind,
    })
}

/// P-68.3.1.1.1.1-.2, PDF pp. 745-746: a hydrocarbyl group on N is
/// named from the senior amine, whereas attachment through O is expressed
/// by an O locant on hydroxylamine.  Generate the unbranched C1-C4 series
/// from connectivity so C-N-O and N-O-C cannot collapse to one lookup.
fn normal_alkyl_hydroxylamine_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<(String, &'static str)>, NamingFailure> {
    for length in 1..=4 {
        for oxygen_substituted in [false, true] {
            let candidate = normal_alkyl_hydroxylamine_graph(length, oxygen_substituted);
            if graph == &candidate || graph.is_isomorphic_to(&candidate).map_err(invalid)? {
                let section = if oxygen_substituted {
                    "P-68.3.1.1.1.2"
                } else {
                    "P-68.3.1.1.1.1"
                };
                return Ok(Some((
                    render_normal_alkyl_hydroxylamine(length, oxygen_substituted),
                    section,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_normal_alkyl_hydroxylamine_name(
    name: &str,
) -> Option<(ChemicalGraphV1, &'static str)> {
    for length in 1..=4 {
        for oxygen_substituted in [false, true] {
            if name == render_normal_alkyl_hydroxylamine(length, oxygen_substituted) {
                return Some((
                    normal_alkyl_hydroxylamine_graph(length, oxygen_substituted),
                    if oxygen_substituted {
                        "P-68.3.1.1.1.2"
                    } else {
                        "P-68.3.1.1.1.1"
                    },
                ));
            }
        }
    }
    None
}

fn render_normal_alkyl_hydroxylamine(length: usize, oxygen_substituted: bool) -> String {
    if oxygen_substituted {
        let alkyl = match length {
            1 => "methyl",
            2 => "ethyl",
            3 => "propyl",
            4 => "butyl",
            _ => unreachable!(),
        };
        format!("O-{alkyl}hydroxylamine")
    } else {
        let amine = match length {
            1 => "methanamine",
            2 => "ethanamine",
            3 => "propan-1-amine",
            4 => "butan-1-amine",
            _ => unreachable!(),
        };
        format!("N-hydroxy{amine}")
    }
}

fn normal_alkyl_hydroxylamine_graph(
    length: usize,
    oxygen_substituted: bool,
) -> ChemicalGraphV1 {
    let mut builder = GraphBuilder::default();
    let nitrogen = builder.add_atom(7, if oxygen_substituted { 2 } else { 1 }, 0, "n");
    let oxygen = builder.add_atom(8, if oxygen_substituted { 0 } else { 1 }, 0, "o");
    builder.connect(&nitrogen, &oxygen, BondKind::Single);
    let attachment = if oxygen_substituted { &oxygen } else { &nitrogen };
    let mut previous = attachment.clone();
    for position in 0..length {
        let carbon = builder.add_atom(
            6,
            if position + 1 == length { 3 } else { 2 },
            0,
            &format!("c{position}"),
        );
        builder.connect(&previous, &carbon, BondKind::Single);
        previous = carbon;
    }
    builder.finish()
}

fn generated_result(name: &str, section: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: if section.ends_with(".1") {
                "selected the senior amine parent for N-substituted hydroxylamine"
            } else {
                "expressed hydrocarbyl substitution on hydroxylamine oxygen with an O locant"
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn spec_graph(spec: &Spec) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(spec.smiles).map_err(|message| {
        invalid(format!(
            "{} source structure `{}` could not be represented: {message}",
            spec.section, spec.name
        ))
    })
}

fn result(spec: &Spec) -> NamingResult {
    NamingResult {
        name: spec.name.into(),
        language: NamingLanguage::English,
        kind: spec.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", spec.section.to_ascii_lowercase()),
            source_section: spec.section.into(),
            summary: match spec.section {
                "P-68.3.1.1.1.1" => "selected the senior amine/amide parent for N-substituted hydroxylamine",
                "P-68.3.1.1.1.2" => "expressed substitution on hydroxylamine oxygen with an O locant",
                "P-68.3.1.1.1.3" => "treated N,O-disubstitution as an O-substituted amine",
                "P-68.3.1.1.1.4" => "attached the suffix exceptionally at hydroxylamine oxygen with an O locant",
                "P-68.3.1.1.1.5" => "used the hydroxyamino, hydroxyazanediyl, or aminooxy prefix before a senior function",
                "P-68.3.1.1.1.6" => "applied chalcogen functional replacement before hydroxylamine substitution",
                "P-68.3.1.1.2" => "formed the PIN as an N-hydroxy/N-alkoxy imine rather than a functional-class oxime",
                _ => "named the nitrolic or nitrosolic acid as the corresponding N-hydroxy pseudoketone imine",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

const fn pin(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        section,
        kind: NameKind::Preferred,
    }
}

const fn general(name: &'static str, smiles: &'static str, section: &'static str) -> Spec {
    Spec {
        name,
        smiles,
        section,
        kind: NameKind::Systematic,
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
        rule_area: "P-68.3.1.1 hydroxylamines, oximes, nitrolic/nitrosolic acids".into(),
    }
}
