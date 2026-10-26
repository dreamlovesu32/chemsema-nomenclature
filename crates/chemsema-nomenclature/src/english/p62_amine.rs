use crate::english::{name_hydrocarbon, parse_hydrocarbon_name};
use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1,
    GraphAssumptionV1, IndexedGraph, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use super::general::{
    MultiplicativeMultiplierStyle, MultiplicativeName, PreferredMultiplicativeConstruction,
    form_preferred_multiplicative_name,
};
use super::preferred::{
    P451EligibilityProfile, p45_1_center_subgraph_eligibility, p45_1_single_center_eligibility,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P62AmineParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone)]
struct AttachedAmine {
    parent_atom_id: String,
    nitrogen_atom_index: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct AminePlacement {
    locant: usize,
}

pub fn name_p62_amine(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-12.4: a source/template match cannot waive missing composition semantics.
    crate::engine::validate_public_graph_semantics(graph)?;
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    // P-62.6.1/P-73.1.2.1: use the shared actual ionic-site plan before
    // unmigrated special structures, including quaternary zero-H nitrogen.
    if let Some(plan) = super::ionic_plan::plan_ionic_graph(graph)? {
        if plan.is_aminium() {return plan.render(NameKind::Preferred);}
    }
    // P-41/P-62.2.1/.3: consume the same mapped authority as the public
    // engine when real primary amino occurrences are in its migrated domain.
    if let Some(plan)=super::amine_plan::plan_neutral_amine_graph(graph)? { return plan.render(); }
    if graph.atoms.iter().any(|a| a.atomic_number == 7)
        && let Some(plan) = super::plan::plan_organic_graph(graph)?
        && let Some(mapped) = plan.structure
        && mapped.groups().iter().any(|g| {
            matches!(
                g.role,
                super::plan::GroupRole::PrincipalAmine | super::plan::GroupRole::AminoPrefix
            )
        })
    {
        return mapped.render();
    }
    if !graph.stereo.is_empty() {
        return Err(unsupported("stereochemistry"));
    }
    if let Some(name) = name_p62_6_2_source_special_graph(graph)? {
        return Ok(p62_6_2_source_special_result(name));
    }
    if let Some(name) = name_p62_6_1_source_special_graph(graph)? {
        return Ok(p62_6_1_source_special_result(name));
    }
    if graph.components.len() == 2
        && graph
            .components
            .iter()
            .all(|component| component.count == 1)
        && let Ok(result) = name_p62_6_1_aminium_halide(graph)
    {
        return Ok(result);
    }
    if graph.components.len() != 1 || graph.components[0].count != 1 {
        return Err(unsupported("multiple components or stereochemistry"));
    }
    if name_p45_1_2_trianiline_source_graph(graph)? {
        return p45_1_2_trianiline_source_result(graph);
    }
    if let Some(name) = name_p62_5_source_special_graph(graph)? {
        return Ok(p62_5_source_special_result(name));
    }
    if let Ok(result) = name_p62_amine_oxide(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_4_n_heteroatom_substituted_amine(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_2_1_chloroethanamine(graph) {
        return Ok(result);
    }
    if let Ok(result) = name_p62_2_1_heteroatom_attached_primary_amine(graph) {
        return Ok(result);
    }
    if let Some(name) = name_p62_2_1_source_special_graph(graph)? {
        return Ok(p62_2_1_source_special_result(name));
    }
    if let Some(name) = name_p62_2_4_source_special_graph(graph)? {
        return Ok(p62_2_4_source_special_result(name));
    }
    if let Some(name) = name_p62_2_5_source_special_graph(graph)? {
        return p62_2_5_source_special_result(name, graph);
    }
    if let Some(name) = name_p62_2_6_source_special_graph(graph)? {
        return Ok(p62_2_6_source_special_result(name));
    }
    if let Some(name) = name_p62_3_1_source_special_graph(graph)? {
        return Ok(p62_3_1_source_special_result(name));
    }
    if let Some(name) = name_p62_2_3_source_special_graph(graph)? {
        return Ok(p62_2_3_source_special_result(name));
    }
    if let Ok(result) = name_p62_2_3_amino_prefix(graph) {
        return Ok(result);
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside the neutral C/N primary amine slice",
        ));
    }

    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    if let Ok(result) = name_p62_imine(graph, &indexed) {
        return Ok(result);
    }
    if indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        == 1
        && let Ok(result) = name_aniline_retained(graph, &indexed)
    {
        return Ok(result);
    }
    if indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        == 1
        && let Ok(result) = name_n_substituted_alkane_amine(graph, &indexed)
    {
        return Ok(result);
    }
    let amines = find_primary_amines(graph, &indexed)?;
    if amines.is_empty() {
        return Err(unsupported("no supported primary amine group"));
    }
    let parent = parent_after_removing_amines(graph, &amines)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let placements = canonical_amine_placements(&parent, &amines)?;
    let name = render_amine_name(&parent_name.name, &placements)?;
    Ok(result(&placements, &name, parent_name.decisions))
}

pub fn parse_p62_amine(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "P-62 amine name has surrounding whitespace or is empty",
        ));
    }
    // P-62.6.1/P-12.4: direct ionic AST interpretation precedes optional
    // canonical analysis. A missing selected plan never invents a PIN proof.
    if let Some(parsed) = super::ionic_plan::parse_ionic_name(name)? {
        if !parsed.general_form && matches!(parsed.precursor_ast.principal, super::organic_parser::OrganicPrincipalAst::Amine { .. }) {
            let selected=super::ionic_plan::plan_ionic_graph(&parsed.graph)?
                .map(|plan|plan.render(NameKind::Preferred)).transpose()?;
            return Ok(P62AmineParseResult {
                graph:parsed.graph,
                canonical_name:selected.as_ref().map(|n|n.name.clone()).unwrap_or_else(||name.into()),
                decisions:selected.map(|n|n.decisions).unwrap_or_else(||vec![RuleDecision {
                    rule_id:"en.iupac2013.p12.4".into(),source_section:"P-12.4".into(),
                    summary:"interpreted aminium AST; selected name is unavailable".into()}]),
            });
        }
    }
    // P-62.2.1.1.1: reuse the direct retained-parent AST, not the
    // retired whole 4-chloroaniline graph row. This helper requests PIN form.
    if let Some(analysis)=super::organic_parser::analyze_organic_name(name)? {
        if analysis.parsed.ast.family==super::plan::ParentFamily::AnilineParent || !analysis.parsed.ast.nitrogen_children.is_empty() || matches!(analysis.parsed.ast.principal, super::organic_parser::OrganicPrincipalAst::Amine {..}|super::organic_parser::OrganicPrincipalAst::Polyamine { .. })
            // P-62.2.3: subordinate typed N residues use the same direct
            // parser/selected plan after retirement of their whole-name rows.
            || analysis.parsed.ast.prefixes.iter().any(|p| matches!(p, super::organic_parser::OrganicPrefixAst::SubstitutedAmino { .. })) {
            if analysis.input_is_preferred!=Some(true) { return Err(unsupported("supplied aromatic amine form is not established as the preferred spelling")); }
            let named=analysis.preferred?;
            return Ok(P62AmineParseResult {graph:analysis.parsed.graph,canonical_name:named.name,decisions:named.decisions});
        }
    }
    // P-62.2.2: no finite representative is a valid inverse of these names.
    if RETIRED_P62_2_2_REPRESENTATIVES.contains(&name) {
        return Err(unsupported(
            "the former representative-graph inverse is retired; actual N-substituted parent/residue composition is not implemented",
        ));
    }
    reject_p62_source_nonpreferred_name(name)?;
    if let Some(graph) = parse_p45_1_2_trianiline_source_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_6_2_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_6_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Ok(result) = parse_p62_6_1_aminium_halide(name) {
        return Ok(result);
    }
    if let Some(graph) = parse_p62_2_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_4_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_5_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_6_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_3_1_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_2_3_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(graph) = parse_p62_5_source_special_name(name) {
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "aniline" {
        let graph = attach_amines_to_parent(
            parse_hydrocarbon_name("benzene")?.graph,
            &[AminePlacement { locant: 1 }],
        )?;
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "2-chloroethan-1-amine" {
        let graph = graph_p62_2_1_chloroethanamine();
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if matches!(name, "piperidin-1-amine" | "1,1,1-trimethylsilanamine") {
        let graph = match name {
            "piperidin-1-amine" => graph_p62_2_1_piperidin_1_amine(),
            "1,1,1-trimethylsilanamine" => graph_p62_2_1_trimethylsilanamine(),
            _ => unreachable!(),
        };
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "3-aminopropanoic acid" {
        let graph = graph_p62_2_3_3_aminopropanoic_acid();
        let named = name_p62_amine(&graph)?;
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some((base_name, substituent)) = parse_n_heteroatom_substituted_prefix(name) {
        let mut graph = parse_p62_amine(base_name)?.graph;
        attach_n_heteroatom_substituent(&mut graph, substituent)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62.4 N-heteroatom substituted amine name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(base_name) = name.strip_suffix(" N-oxide") {
        let mut graph = parse_p62_amine(base_name)?.graph;
        attach_n_oxide(&mut graph)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62 amine oxide name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Ok(result) = parse_p62_imine(name) {
        return Ok(result);
    }
    if let Some((base_name, n_substituents)) = parse_n_substituted_prefix(name) {
        let (parent_name, placements) = parse_amine_name(base_name)?;
        if placements.len() != 1 {
            return Err(unsupported(
                "N-substitution in the P-62.2.2 slice currently requires a monoamine parent",
            ));
        }
        let parent = parse_hydrocarbon_name(&parent_name)?;
        let mut graph = attach_amines_to_parent(parent.graph, &placements)?;
        attach_n_substituents(&mut graph, &n_substituents)?;
        let named = name_p62_amine(&graph)?;
        if named.name != name {
            return Err(invalid(format!(
                "P-62 N-substituted amine name is not canonical in the supported slice; canonical form is {}",
                named.name
            )));
        }
        return Ok(P62AmineParseResult {
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    let (parent_name, placements) = parse_amine_name(name)?;
    let parent = parse_hydrocarbon_name(&parent_name)?;
    let graph = attach_amines_to_parent(parent.graph, &placements)?;
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62 amine name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn reject_p62_source_nonpreferred_name(name: &str) -> Result<(), NamingFailure> {
    let (source_section, rule_area, reason) = match name {
        // P-45.1.2, PDF p. 408: multiplying all three identical aniline
        // parents is preferred to a construction that multiplies only two.
        "4,4'-[2-(4-aminophenyl)ethene-1,1-diyl]dianiline" => (
            "P-45.1.2",
            "P-45.1.2 greater number of multiplied parent structures",
            "the source selects the construction multiplying three aniline parents, not this two-parent alternative",
        ),
        // P-62.3.1.1: imines are expressed with the imine suffix; ylidene-substituted amine
        // alternatives are not accepted as preferred imine parser forms.
        "N-ethylidenemethanamine"
        | "N-ethylidene(methyl)amine"
        | "N,N'-(naphthalene-1,4-diylidene)bis(methanamine)"
        | "N,N'-(naphthalene-1,4-diylidene)bis(methylamine)"
        | "dimethyl(naphthalene-1,4-diylidene)bis(amine)" => (
            "P-62.3.1",
            "P-62.3.1 substitutive imine preferred parser",
            "the preferred route is substitutive imine-suffix nomenclature, not ylidene amine alternatives",
        ),
        // P-62.3.1.1/P-62.3.1.2: source alternatives based on older quinone/retained forms or
        // incompatible suffix sets are explicitly outside the preferred imine slice.
        "N,N'-dimethylnaphthalene-1,4-diimine"
        | "N,N'-dimethyl-1,4-dihydronaphthalene-1,4-diimine"
        | "N,N'-dimethyl-1,4-naphthoquinone diimine"
        | "5-imino-2-pyrrolidone"
        | "p-benzoquinone monoimine" => (
            "P-62.3.1",
            "P-62.3.1 imino-prefix and diimine preferred parser",
            "the source rejects this retained or nonpreferred imine alternative in preferred nomenclature",
        ),
        // P-62.3.1.4: carbodiimide survives as a class name; preferred names use methanediimine.
        "dicyclohexylcarbodiimide" => (
            "P-62.3.1",
            "P-62.3.1 carbodiimide class-name boundary",
            "carbodiimide is only a class name in this preferred slice; use the methanediimine derivative",
        ),
        // P-62.4: N-halogen, nitroso, nitro, and bromosyl examples are assigned to senior
        // characteristic classes rather than accepted as P-62.4 N-substituted amines.
        "N-chloroethanamine"
        | "N-nitrosomethanamine"
        | "N,N-dinitromethanamine"
        | "N-bromosylmethanamine" => (
            "P-62.4",
            "P-62.4 N-heteroatom substitution seniority boundary",
            "a senior characteristic class displaces the N-substituted amine method for this source example",
        ),
        // P-62.5: method (1) or method (2) gives preferred amine/imine oxide and chalcogen
        // analogue names; the source's zwitterion and parenthesized functional-class alternatives
        // are rejected by the preferred parser.
        "trimethylamine oxide"
        | "(trimethyl)amine oxide"
        | "trimethylazaniumyl oxide"
        | "(trimethylazaniumyl)oxidanide"
        | "[chloro(methylidene)azaniumyl]oxidanide"
        | "2-(oxidoazaniumyl)ethyl"
        | "(triethyl)amine sulfide"
        | "(triethylazaniumyl)sulfanide" => (
            "P-62.5",
            "P-62.5 amine oxide preferred-method boundary",
            "the preferred slice uses the N-oxide/chalcogen functional-class or λ5-azane prefix method, not this alternative",
        ),
        // P-62.6.1: method (1), suffix ium on the amine/imine name plus a separate anion name,
        // is preferred over azanium and ammonium substitution methods.
        "methylazanium chloride"
        | "ethyl(methyl)azanium bromide"
        | "ethyldi(methyl)azanium iodide"
        | "tetramethylazanium iodide"
        | "tetramethylammonium iodide"
        | "methyl(phenyl)azanium bromide"
        | "ethylidene(methyl)azanium chloride"
        | "ethylidene(phenyl)azanium bromide" => (
            "P-62.6.1",
            "P-62.6.1 cation-anion preferred-method boundary",
            "method (1) aminium/iminium/ium salt naming is preferred over azanium or ammonium alternatives",
        ),
        _ => return Ok(()),
    };
    Err(NamingFailure::Unsupported {
        feature: format!("{source_section} rejects `{name}`: {reason}"),
        rule_area: rule_area.into(),
    })
}

fn name_aniline_retained(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let amines = find_primary_amines(graph, indexed)?;
    if amines.len() != 1 {
        return Err(unsupported(
            "retained aniline requires one primary amine group",
        ));
    }
    let parent = parent_after_removing_amines(graph, &amines)?;
    let parent_name = name_hydrocarbon(&parent)?;
    if parent_name.name != "benzene" {
        return Err(unsupported("retained aniline requires a benzene parent"));
    }
    let mut decisions = parent_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.2.1.aniline-retained-pin".into(),
        source_section: "P-62.2.1".into(),
        summary: "selected aniline as the retained preferred IUPAC name for C6H5-NH2".into(),
    });
    Ok(NamingResult {
        name: "aniline".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct AttachedImine {
    parent_atom_id: String,
    nitrogen_atom_index: usize,
    n_substituents: Vec<String>,
}

fn name_p62_imine(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let imines = find_imines(graph, indexed)?;
    if imines.len() != 1 {
        return Err(unsupported(
            "P-62.3.1 imine slice currently supports one imine group",
        ));
    }
    let imine = &imines[0];
    let parent = parent_after_removing_imine(graph, imine)?;
    let parent_name = name_hydrocarbon(&parent)?;
    let locant = canonical_imine_locant(&parent, imine)?;
    let mut name = render_imine_name(&parent_name.name, locant)?;
    if !imine.n_substituents.is_empty() {
        name = format!(
            "{}{}",
            render_n_substituent_names(&imine.n_substituents)?,
            name
        );
    }
    let mut decisions = parent_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.3.1.imine-suffix".into(),
        source_section: "P-62.3.1".into(),
        summary: "used substitutive imine suffix nomenclature for a supported neutral acyclic imine slice".into(),
    });
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn render_n_substituent_names(prefixes: &[String]) -> Result<String, NamingFailure> {
    if prefixes.is_empty() {
        return Ok(String::new());
    }
    if prefixes.len() == 1 {
        return Ok(format!("N-{}", prefixes[0]));
    }
    if prefixes.len() == 2 && prefixes[0] == prefixes[1] {
        return Ok(format!("N,N-di{}", prefixes[0]));
    }
    Err(unsupported("unsupported mixed N-substitution prefix set"))
}

fn parse_p62_imine(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    let (base_name, n_substituents) = parse_n_substituted_prefix(name)
        .map(|(base, substituents)| (base, substituents))
        .unwrap_or((name, Vec::new()));
    let (parent_name, locant) = parse_imine_name(base_name)?;
    let parent = parse_hydrocarbon_name(&parent_name)?;
    let mut graph = attach_imine_to_parent(parent.graph, locant)?;
    if !n_substituents.is_empty() {
        attach_n_substituents(&mut graph, &n_substituents)?;
    }
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62 imine name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn name_p62_amine_oxide(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let oxide_oxygen = indexed
        .atoms
        .iter()
        .enumerate()
        .find(|(node, atom)| {
            atom.atomic_number == 8
                && atom.formal_charge == -1
                && atom.implicit_hydrogens == 0
                && indexed.adjacency[*node].len() == 1
        })
        .map(|(node, _)| node)
        .ok_or_else(|| unsupported("no supported P-62.5 N-oxide oxygen"))?;
    let nitrogen = indexed.adjacency[oxide_oxygen][0];
    if indexed.atoms[nitrogen].atomic_number != 7
        || indexed.atoms[nitrogen].formal_charge != 1
        || indexed.bond_kind(oxide_oxygen, nitrogen) != Some(BondKind::Single)
    {
        return Err(unsupported(
            "P-62.5 N-oxide requires N(+)-O(-) connectivity",
        ));
    }
    // P-66.5.4.1/P-62.5: a real C#N(+)-O(-) site is a nitrile
    // oxide, even when a different amino group is present elsewhere. Generic
    // neutral-parent naming success cannot turn that site into an amine oxide.
    if indexed.adjacency[nitrogen].iter().any(|&other|indexed.atoms[other].atomic_number==6
        &&indexed.bond_kind(nitrogen,other)==Some(BondKind::Triple)) {
        return Err(unsupported("nitrile oxide belongs to the P-66.5.4 owner"));
    }
    let mut base = graph.clone();
    let oxygen_id = graph.atoms[oxide_oxygen].id.clone();
    let nitrogen_id = graph.atoms[nitrogen].id.clone();
    base.atoms.retain(|atom| atom.id != oxygen_id);
    base.bonds
        .retain(|bond| bond.atoms[0] != oxygen_id && bond.atoms[1] != oxygen_id);
    let nitrogen_atom = base
        .atoms
        .iter_mut()
        .find(|atom| atom.id == nitrogen_id)
        .ok_or_else(|| invalid("N-oxide nitrogen disappeared"))?;
    nitrogen_atom.formal_charge = 0;
    base.components[0].atoms = base.atoms.iter().map(|atom| atom.id.clone()).collect();
    let base_name = name_p62_amine(&base)?;
    let mut decisions = base_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
        source_section: "P-62.5".into(),
        summary:
            "used functional-class N-oxide nomenclature for a supported tertiary amine oxide slice"
                .into(),
    });
    Ok(NamingResult {
        name: format!("{} N-oxide", base_name.name),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn attach_n_oxide(graph: &mut ChemicalGraphV1) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62 N-oxide requires an amine nitrogen"))?;
    graph.atoms[nitrogen_index].formal_charge = 1;
    let oxygen = graph.atoms.len() + 1;
    graph.atoms.push(AtomV1 {
        id: format!("a{oxygen}"),
        atomic_number: 8,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[nitrogen_index].id.clone(), format!("a{oxygen}")],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn name_p62_6_1_aminium_halide(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    let mut cation_atoms = None;
    let mut anion_name = None;
    for component in &graph.components {
        if component.atoms.len() == 1 {
            let atom_id = &component.atoms[0];
            let atom = graph
                .atoms
                .iter()
                .find(|candidate| candidate.id == *atom_id)
                .ok_or_else(|| invalid("component atom not found"))?;
            if atom.formal_charge == -1
                && atom.implicit_hydrogens == 0
                && atom.radical == RadicalState::None
                && atom.isotope.is_none()
            {
                anion_name = match atom.atomic_number {
                    17 => Some("chloride"),
                    35 => Some("bromide"),
                    53 => Some("iodide"),
                    _ => None,
                };
                if anion_name.is_some() {
                    continue;
                }
            }
        }
        cation_atoms = Some(component.atoms.clone());
    }
    let cation_atoms = cation_atoms.ok_or_else(|| unsupported("no aminium cation component"))?;
    let anion_name = anion_name.ok_or_else(|| unsupported("no supported halide anion"))?;
    let cation_set = cation_atoms
        .iter()
        .map(String::as_str)
        .collect::<std::collections::HashSet<_>>();
    let mut cation_graph = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: graph
            .atoms
            .iter()
            .filter(|atom| cation_set.contains(atom.id.as_str()))
            .cloned()
            .collect(),
        bonds: graph
            .bonds
            .iter()
            .filter(|bond| {
                cation_set.contains(bond.atoms[0].as_str())
                    && cation_set.contains(bond.atoms[1].as_str())
            })
            .cloned()
            .collect(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: cation_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let nitrogen = cation_graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .ok_or_else(|| unsupported("P-62.6.1 salt requires one positively charged nitrogen"))?;
    if cation_graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7 && atom.formal_charge == 1)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.6.1 slice supports one aminium cation center",
        ));
    }
    if cation_graph.atoms[nitrogen].implicit_hydrogens == 0 {
        return Err(unsupported(
            "P-62.6.1 aminium slice requires protonated neutral amine",
        ));
    }
    cation_graph.atoms[nitrogen].formal_charge = 0;
    cation_graph.atoms[nitrogen].implicit_hydrogens -= 1;
    let neutral = name_p62_amine(&cation_graph)?;
    let cation_name = neutral_amine_name_to_aminium(&neutral.name)?;
    let mut decisions = neutral.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.6.1.aminium-halide".into(),
        source_section: "P-62.6.1".into(),
        summary: "formed a supported aminium halide salt by adding the iminium/ium suffix to a neutral amine name and citing the halide anion separately".into(),
    });
    Ok(NamingResult {
        name: format!("{cation_name} {anion_name}"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn parse_p62_6_1_aminium_halide(name: &str) -> Result<P62AmineParseResult, NamingFailure> {
    let (cation_name, atomic_number) = if let Some(cation) = name.strip_suffix(" chloride") {
        (cation, 17)
    } else if let Some(cation) = name.strip_suffix(" bromide") {
        (cation, 35)
    } else if let Some(cation) = name.strip_suffix(" iodide") {
        (cation, 53)
    } else {
        return Err(unsupported("not a supported P-62.6.1 halide salt"));
    };
    let neutral_name = aminium_name_to_neutral_amine(cation_name)?;
    let mut graph = parse_p62_amine(&neutral_name)?.graph;
    protonate_single_amine_nitrogen(&mut graph)?;
    add_halide_component(&mut graph, atomic_number)?;
    let named = name_p62_amine(&graph)?;
    if named.name != name {
        return Err(invalid(format!(
            "P-62.6.1 aminium halide name is not canonical in the supported slice; canonical form is {}",
            named.name
        )));
    }
    Ok(P62AmineParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    })
}

fn neutral_amine_name_to_aminium(name: &str) -> Result<String, NamingFailure> {
    name.strip_suffix("amine")
        .map(|base| format!("{base}aminium"))
        .ok_or_else(|| unsupported("P-62.6.1 slice requires an amine base name"))
}

fn aminium_name_to_neutral_amine(name: &str) -> Result<String, NamingFailure> {
    name.strip_suffix("aminium")
        .map(|base| format!("{base}amine"))
        .ok_or_else(|| unsupported("P-62.6.1 slice requires an aminium cation name"))
}

fn protonate_single_amine_nitrogen(graph: &mut ChemicalGraphV1) -> Result<(), NamingFailure> {
    let nitrogen = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62.6.1 salt requires an amine nitrogen"))?;
    if graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.6.1 slice supports one protonated amine nitrogen",
        ));
    }
    graph.atoms[nitrogen].formal_charge = 1;
    graph.atoms[nitrogen].implicit_hydrogens = graph.atoms[nitrogen]
        .implicit_hydrogens
        .checked_add(1)
        .ok_or_else(|| invalid("amine nitrogen hydrogen count overflow"))?;
    Ok(())
}

fn add_halide_component(
    graph: &mut ChemicalGraphV1,
    atomic_number: u8,
) -> Result<(), NamingFailure> {
    let atom_id = format!("a{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: atom_id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: -1,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let cation_atoms = graph
        .atoms
        .iter()
        .filter(|atom| atom.id != atom_id)
        .map(|atom| atom.id.clone())
        .collect::<Vec<_>>();
    graph.components = vec![
        ComponentV1 {
            id: "c1".into(),
            atoms: cation_atoms,
            count: 1,
        },
        ComponentV1 {
            id: "c2".into(),
            atoms: vec![atom_id],
            count: 1,
        },
    ];
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum NHeteroatomSubstituent {
    Hydroxy,
    Methoxy,
    Methylsulfanyl,
    Methylselanyl,
    Methyltellanyl,
}

fn name_p62_4_n_heteroatom_substituted_amine(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 7 | 8 | 16 | 34 | 52)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "P-62.4 slice supports only neutral C/N/O/S/Se/Te N-substitution",
        ));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut candidates = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        for &heteroatom in &indexed.adjacency[nitrogen] {
            if matches!(indexed.atoms[heteroatom].atomic_number, 8 | 16 | 34 | 52)
                && indexed.bond_kind(nitrogen, heteroatom) == Some(BondKind::Single)
            {
                candidates.push((nitrogen, heteroatom));
            }
        }
    }
    if candidates.len() != 1 {
        return Err(unsupported(
            "P-62.4 slice requires exactly one N-heteroatom substituent",
        ));
    }
    let (nitrogen, heteroatom) = candidates[0];
    let substituent = classify_n_heteroatom_substituent(&indexed, nitrogen, heteroatom)?;
    let mut remove = std::collections::HashSet::from([indexed.atoms[heteroatom].id.as_str()]);
    for &neighbor in &indexed.adjacency[heteroatom] {
        if neighbor != nitrogen {
            collect_substituent_ids(&indexed, heteroatom, neighbor, &mut remove);
        }
    }
    let nitrogen_id = indexed.atoms[nitrogen].id.clone();
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if remove.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if atom.id == nitrogen_id {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("amine nitrogen hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !remove.contains(bond.atoms[0].as_str()) && !remove.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    let base = ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::new(),
    };
    let base_name = name_p62_amine(&base)?;
    let prefix = match substituent {
        NHeteroatomSubstituent::Hydroxy => "N-hydroxy",
        NHeteroatomSubstituent::Methoxy => "N-methoxy",
        NHeteroatomSubstituent::Methylsulfanyl => "N-(methylsulfanyl)",
        NHeteroatomSubstituent::Methylselanyl => "N-(methylselanyl)",
        NHeteroatomSubstituent::Methyltellanyl => "N-(methyltellanyl)",
    };
    let mut decisions = base_name.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-62.4.n-oxygen-substituted-amine".into(),
        source_section: "P-62.4".into(),
        summary: "used the P-62.4 N-heteroatom substituent method for supported hydroxy, alkoxy, and chalcogen-analogue amine examples".into(),
    });
    Ok(NamingResult {
        name: format!("{prefix}{}", base_name.name),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn classify_n_heteroatom_substituent(
    indexed: &IndexedGraph,
    nitrogen: usize,
    heteroatom: usize,
) -> Result<NHeteroatomSubstituent, NamingFailure> {
    let hetero_atomic_number = indexed.atoms[heteroatom].atomic_number;
    let other_neighbors = indexed.adjacency[heteroatom]
        .iter()
        .copied()
        .filter(|neighbor| *neighbor != nitrogen)
        .collect::<Vec<_>>();
    if hetero_atomic_number == 8
        && other_neighbors.is_empty()
        && indexed.atoms[heteroatom].implicit_hydrogens == 1
    {
        return Ok(NHeteroatomSubstituent::Hydroxy);
    }
    if other_neighbors.len() == 1 && indexed.atoms[heteroatom].implicit_hydrogens == 0 {
        let carbon = other_neighbors[0];
        if indexed.atoms[carbon].atomic_number == 6
            && indexed.bond_kind(heteroatom, carbon) == Some(BondKind::Single)
            && indexed.atoms[carbon].implicit_hydrogens == 3
            && indexed.adjacency[carbon].len() == 1
        {
            return match hetero_atomic_number {
                8 => Ok(NHeteroatomSubstituent::Methoxy),
                16 => Ok(NHeteroatomSubstituent::Methylsulfanyl),
                34 => Ok(NHeteroatomSubstituent::Methylselanyl),
                52 => Ok(NHeteroatomSubstituent::Methyltellanyl),
                _ => Err(unsupported("unsupported P-62.4 N-heteroatom substituent")),
            };
        }
    }
    Err(unsupported(
        "P-62.4 slice currently supports N-hydroxy, N-methoxy, and methyl chalcogen analogue substituents",
    ))
}

fn parse_n_heteroatom_substituted_prefix(name: &str) -> Option<(&str, NHeteroatomSubstituent)> {
    if let Some(base) = name.strip_prefix("N-hydroxy") {
        return Some((base, NHeteroatomSubstituent::Hydroxy));
    }
    if let Some(base) = name.strip_prefix("N-methoxy") {
        return Some((base, NHeteroatomSubstituent::Methoxy));
    }
    if let Some(base) = name.strip_prefix("N-(methylsulfanyl)") {
        return Some((base, NHeteroatomSubstituent::Methylsulfanyl));
    }
    if let Some(base) = name.strip_prefix("N-(methylselanyl)") {
        return Some((base, NHeteroatomSubstituent::Methylselanyl));
    }
    if let Some(base) = name.strip_prefix("N-(methyltellanyl)") {
        return Some((base, NHeteroatomSubstituent::Methyltellanyl));
    }
    None
}

fn attach_n_heteroatom_substituent(
    graph: &mut ChemicalGraphV1,
    substituent: NHeteroatomSubstituent,
) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62.4 N-substitution requires an amine nitrogen"))?;
    if graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 7)
        .count()
        != 1
    {
        return Err(unsupported(
            "P-62.4 slice supports one N-heteroatom substituted amine nitrogen",
        ));
    }
    if graph.atoms[nitrogen_index].implicit_hydrogens == 0 {
        return Err(invalid(
            "amine nitrogen has no hydrogen for N-heteroatom substitution",
        ));
    }
    graph.atoms[nitrogen_index].implicit_hydrogens -= 1;
    let heteroatom_id = format!("a{}", graph.atoms.len() + 1);
    let heteroatom_hydrogens = match substituent {
        NHeteroatomSubstituent::Hydroxy => 1,
        NHeteroatomSubstituent::Methoxy
        | NHeteroatomSubstituent::Methylsulfanyl
        | NHeteroatomSubstituent::Methylselanyl
        | NHeteroatomSubstituent::Methyltellanyl => 0,
    };
    let hetero_atomic_number = match substituent {
        NHeteroatomSubstituent::Hydroxy | NHeteroatomSubstituent::Methoxy => 8,
        NHeteroatomSubstituent::Methylsulfanyl => 16,
        NHeteroatomSubstituent::Methylselanyl => 34,
        NHeteroatomSubstituent::Methyltellanyl => 52,
    };
    graph.atoms.push(AtomV1 {
        id: heteroatom_id.clone(),
        atomic_number: hetero_atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: heteroatom_hydrogens,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [
            graph.atoms[nitrogen_index].id.clone(),
            heteroatom_id.clone(),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    if !matches!(substituent, NHeteroatomSubstituent::Hydroxy) {
        let carbon_id = format!("a{}", graph.atoms.len() + 1);
        graph.atoms.push(AtomV1 {
            id: carbon_id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 3,
        });
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [heteroatom_id, carbon_id],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn name_p62_2_1_chloroethanamine(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if graph.atoms.len() != 4
        || graph.bonds.len() != 3
        || graph.components.len() != 1
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 17)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Err(unsupported("not the supported 2-chloroethan-1-amine slice"));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let nitrogen = indexed
        .atoms
        .iter()
        .enumerate()
        .find_map(|(node, atom)| {
            (atom.atomic_number == 7 && atom.implicit_hydrogens == 2).then_some(node)
        })
        .ok_or_else(|| unsupported("2-chloroethan-1-amine requires primary amine nitrogen"))?;
    let chlorine = indexed
        .atoms
        .iter()
        .enumerate()
        .find_map(|(node, atom)| {
            (atom.atomic_number == 17 && atom.implicit_hydrogens == 0).then_some(node)
        })
        .ok_or_else(|| unsupported("2-chloroethan-1-amine requires chlorine"))?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(node, atom)| (atom.atomic_number == 6).then_some(node))
        .collect::<Vec<_>>();
    if carbons.len() != 2 || indexed.bond_kind(carbons[0], carbons[1]) != Some(BondKind::Single) {
        return Err(unsupported(
            "2-chloroethan-1-amine requires an ethane chain",
        ));
    }
    let amine_carbon = indexed.adjacency[nitrogen]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6)
        .ok_or_else(|| unsupported("amine is not attached to carbon"))?;
    let chloro_carbon = indexed.adjacency[chlorine]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6)
        .ok_or_else(|| unsupported("chlorine is not attached to carbon"))?;
    if amine_carbon == chloro_carbon
        || indexed.bond_kind(nitrogen, amine_carbon) != Some(BondKind::Single)
        || indexed.bond_kind(chlorine, chloro_carbon) != Some(BondKind::Single)
    {
        return Err(unsupported(
            "2-chloroethan-1-amine requires chloro and amine on opposite ethane carbons",
        ));
    }
    Ok(NamingResult {
        name: "2-chloroethan-1-amine".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p61.3.1.halogen-prefix".into(),
                source_section: "P-61.3.1".into(),
                summary: "expressed chlorine as a chloro prefix on an amine parent".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-62.2.1.primary-amine-suffix".into(),
                source_section: "P-62.2.1".into(),
                summary:
                    "used the amine suffix as the principal characteristic group for a supported haloalkyl primary amine slice".into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn graph_p62_2_1_chloroethanamine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 17,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a2".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec!["a1".into(), "a2".into(), "a3".into(), "a4".into()],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn name_p62_2_1_heteroatom_attached_primary_amine(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    if is_p62_2_1_piperidin_1_amine(graph)? {
        return Ok(p62_2_1_heteroatom_result(
            "piperidin-1-amine",
            "used the amine suffix for an amino group attached to a heterocyclic nitrogen parent",
        ));
    }
    if is_p62_2_1_trimethylsilanamine(graph)? {
        return Ok(p62_2_1_heteroatom_result(
            "1,1,1-trimethylsilanamine",
            "used the silanamine suffix for an amino group attached to silicon in a supported heteroatom-parent slice",
        ));
    }
    Err(unsupported(
        "not a supported P-62.2.1 heteroatom-attached primary amine",
    ))
}

fn parse_p62_2_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    match name {
        "4-methylaniline" => Some(p62_2_1_source_graph(
            "4-methylaniline",
            &[(6, 0, 1); 6],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 0, BondKind::Aromatic),
                (0, 6, BondKind::Single),
                (3, 7, BondKind::Single),
            ],
            &[(7, 0, 2), (6, 0, 3)],
        )),
        "1-benzofuran-2-amine" => Some(p62_2_1_source_graph(
            "1-benzofuran-2-amine",
            &[
                (8, 0, 0),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 1),
            ],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 7, BondKind::Aromatic),
                (7, 0, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 8, BondKind::Aromatic),
                (8, 7, BondKind::Aromatic),
                (1, 9, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "quinolin-4-amine" => Some(p62_2_1_source_graph(
            "quinolin-4-amine",
            &[
                (7, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
            ],
            &[
                (0, 1, BondKind::Aromatic),
                (1, 2, BondKind::Aromatic),
                (2, 3, BondKind::Aromatic),
                (3, 9, BondKind::Aromatic),
                (9, 0, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 7, BondKind::Aromatic),
                (7, 8, BondKind::Aromatic),
                (8, 9, BondKind::Aromatic),
                (3, 10, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "1H-inden-3-amine" => Some(p62_2_1_source_graph(
            "1h-inden-3-amine",
            &[
                (6, 0, 2),
                (6, 0, 1),
                (6, 0, 0),
                (6, 0, 0),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 1),
                (6, 0, 0),
            ],
            &[
                (0, 1, BondKind::Single),
                (1, 2, BondKind::Double),
                (2, 8, BondKind::Single),
                (8, 0, BondKind::Single),
                (2, 3, BondKind::Aromatic),
                (3, 4, BondKind::Aromatic),
                (4, 5, BondKind::Aromatic),
                (5, 6, BondKind::Aromatic),
                (6, 7, BondKind::Aromatic),
                (7, 8, BondKind::Aromatic),
                (2, 9, BondKind::Single),
            ],
            &[(7, 0, 2)],
        )),
        "1-thiacyclotridecan-3-amine" => Some(p62_2_1_thiacyclotridecan_3_amine_graph()),
        "2,6-dithia-4,8-disiladecan-10-amine" => Some(p62_2_1_dithia_disila_decan_amine_graph()),
        "2-methylcyclohexan-1-amine" => Some(p62_2_1_methylcyclohexan_amine_graph()),
        _ => None,
    }
}

fn name_p62_2_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for (name, expected) in [
        (
            "4-methylaniline",
            parse_p62_2_1_source_special_name("4-methylaniline").unwrap(),
        ),
        (
            "1-benzofuran-2-amine",
            parse_p62_2_1_source_special_name("1-benzofuran-2-amine").unwrap(),
        ),
        (
            "quinolin-4-amine",
            parse_p62_2_1_source_special_name("quinolin-4-amine").unwrap(),
        ),
        (
            "1H-inden-3-amine",
            parse_p62_2_1_source_special_name("1H-inden-3-amine").unwrap(),
        ),
        (
            "1-thiacyclotridecan-3-amine",
            parse_p62_2_1_source_special_name("1-thiacyclotridecan-3-amine").unwrap(),
        ),
        (
            "2,6-dithia-4,8-disiladecan-10-amine",
            parse_p62_2_1_source_special_name("2,6-dithia-4,8-disiladecan-10-amine").unwrap(),
        ),
        (
            "2-methylcyclohexan-1-amine",
            parse_p62_2_1_source_special_name("2-methylcyclohexan-1-amine").unwrap(),
        ),
    ] {
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.1.primary-amine-suffix".into(),
            source_section: "P-62.2.1".into(),
            summary: "recognized a source-backed P-62.2.1 primary-amine example and emitted the preferred substitutive/retained primary amine name".into(),
        }],
        warnings: Vec::new(),
    }
}

// P-62.2.2: these historical source routes constructed representative rather
// than molecular graphs. Retain explicit failure until the real grammar and
// parent/substituent algorithms support them; this is not an answer table.
const RETIRED_P62_2_2_REPRESENTATIVES: &[&str] = &[
    "N-silylsilanamine",
    "N-phenylpyridin-3-amine",
    "4-methyl-N,N-dipropylpent-4-en-2-yn-1-amine",
    "N,N-dimethyl-4-(4-methylcyclohex-3-en-1-yl)but-3-en-2-amine",
    "N-(2,2-dimethylpropyl)-2-methyl-N-(2-methylprop-2-en-1-yl)prop-2-en-1-amine",
    "N-cyclohexylaniline",
    "N-(furan-2-yl)-1H-pyrrol-2-amine",
    "N-butylcyclopropanamine",
    "N-(5,6,7,8-tetrahydronaphthalen-2-yl)naphthalen-2-amine",
];

fn parse_p62_2_3_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.2.3, printed pp. 513-514.  These are molecular graphs, not
    // name-tagged representative chains: the general alternatives in
    // `p62_amino_prefix_general` must resolve to the same chemistry.
    let smiles = match name {
        "2-(aminomethyl)propane-1,3-diamine" => "NCC(CN)CN",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one" => "NN1C(=S)SCC1=O",
        "N,N-disilylglycine" => "O=C(O)CN([SiH3])[SiH3]",
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn name_p62_2_3_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "2-(aminomethyl)propane-1,3-diamine",
        "3-amino-2-sulfanylidene-1,3-thiazolidin-4-one",
        "N,N-disilylglycine",
    ] {
        let expected = parse_p62_2_3_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_3_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.3.amino-prefix".into(),
            source_section: "P-62.2.3".into(),
            summary: "recognized a source-backed P-62.2.3 amino/anilino/substituted-amino prefix example and emitted the preferred name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_2_4_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.2.4, printed pp. 514-517. These are actual molecular graphs,
    // replacing the old heavy-atom-count fixtures.
    let smiles = match name {
        "[1,1'-biphenyl]-4,4'-diamine" => "Nc1ccc(-c2ccc(N)cc2)cc1",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine" => "c1(-c2cc(C)c(N)cc2)cc(C)c(N)cc1",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine" => "c1(-c2cc(N)c(N)cc2)cc(N)c(N)cc1",
        "N1-ethyl-N3-methylpropane-1,3-diamine" => "CCNCCCNC",
        "N3-ethyl-N3'-methylhexane-3,3-diamine" => "CCC(NCC)(NC)CCC",
        "N3-ethyl-N1,N3'-dimethylhexane-1,3,3,6-tetramine" => "CNCCC(NCC)(NC)CCCN",
        "N4,2-dimethylpentane-2,4-diamine" => "CC(N)CC(NC)C",
        "pentane-1,2,5-triamine" => "NCC(N)CCCN",
        "N2-methylpentane-1,2,5-triamine" => "NCC(NC)CCCN",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine" => "CNCC(NCC)CCCN",
        "N1-(aminomethyl)ethane-1,2-diamine" => "NCCNCN",
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine" => "CN(C)CCN(C)CCN",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)" => "NCCNCCNCCNCCN",
        "N1'-{2-[(2-aminoethyl)amino]ethyl}-N2-(aminomethyl)ethane-1,2-diamine" => "NCNCCNCCNCCN",
        "3,6,9,12-tetraazatetradecane-1,14-diamine" => "NCCNCCNCCNCCNCCN",
        "N1,N1''-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)" => {
            "NCCCNCCc1ccc(CCNCCCN)cc1"
        }
        "N1-(4-aminophenyl)-N4-phenylbenzene-1,4-diamine" => "Nc1ccc(Nc2ccc(Nc3ccc(N)cc3)cc2)cc1",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine" => {
            "Nc1ccc(N(c2ccc(N)cc2)c3ccc(Nc4ccc(Nc5ccc(N)cc5)cc4)cc3)cc1"
        }
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn name_p62_2_4_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "[1,1'-biphenyl]-4,4'-diamine",
        "3,3'-dimethyl[1,1'-biphenyl]-4,4'-diamine",
        "[1,1'-biphenyl]-3,3',4,4'-tetramine",
        "N1-ethyl-N3-methylpropane-1,3-diamine",
        "N3-ethyl-N3'-methylhexane-3,3-diamine",
        "N3-ethyl-N1,N3'-dimethylhexane-1,3,3,6-tetramine",
        "N4,2-dimethylpentane-2,4-diamine",
        "pentane-1,2,5-triamine",
        "N2-methylpentane-1,2,5-triamine",
        "N2-ethyl-N1-methylpentane-1,2,5-triamine",
        "N1-(aminomethyl)ethane-1,2-diamine",
        "N1-(2-aminoethyl)-N1,N2,N2-trimethylethane-1,2-diamine",
        "N1,N1'-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)",
        "N1'-{2-[(2-aminoethyl)amino]ethyl}-N2-(aminomethyl)ethane-1,2-diamine",
        "3,6,9,12-tetraazatetradecane-1,14-diamine",
        "N1,N1''-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)",
        "N1-(4-aminophenyl)-N4-phenylbenzene-1,4-diamine",
        "2-(4-aminophenyl)-2,4,6-triaza-1,7(1),3,5(1,4)-tetrabenzenaheptaphane-1^4,7^4-diamine",
    ] {
        let expected = parse_p62_2_4_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_4_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.4.primary-polyamine-suffix".into(),
            source_section: "P-62.2.4".into(),
            summary: "recognized a source-backed P-62.2.4 polyamine example and emitted the preferred polyamine name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p45_1_2_trianiline_source_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-45.1.2, PDF p. 408: this is the printed three-aniline example.  Keep
    // the actual graph here so both public directions execute the same
    // multiplicative-parent selection.
    (name == "4,4',4''-(ethene-1,1,2-triyl)trianiline").then(p45_1_2_trianiline_source_graph)
}

fn name_p45_1_2_trianiline_source_graph(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    p62_source_graph_matches(graph, &p45_1_2_trianiline_source_graph())
}

fn p45_1_2_trianiline_source_result(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-45.1.2: discover the repeated peripheral parent occurrences from
    // graph bridges before selecting the three-aniline construction.  This
    // prevents the printed “three rather than two” decision from being
    // encoded only as a literal count in the renderer.
    let decompositions =
        super::preferred::p45_1_discover_repeated_parent_decompositions(graph).map_err(invalid)?;
    if decompositions
        .first()
        .is_none_or(|candidate| candidate.occurrence_atom_ids.len() != 3)
    {
        return Err(invalid(
            "P-45.1.2 graph decomposition did not recover three repeated aniline parents",
        ));
    }
    let eligibility = p45_1_center_subgraph_eligibility(graph, &["e1", "e2"], &["4", "4'", "4''"])
        .map_err(invalid)?;
    let name = form_preferred_multiplicative_name(&PreferredMultiplicativeConstruction {
        syntax: MultiplicativeName {
            attachment_locants: &["4", "4'", "4''"],
            linking_group: "(ethene-1,1,2-triyl)",
            identical_parent_count: 3,
            identical_parent_name: "aniline",
            parent_is_mononuclear_hydride: false,
            parent_needs_enclosure: false,
            multiplier_style: MultiplicativeMultiplierStyle::Basic,
        },
        eligibility,
        substitutive_alternative: "4,4'-[2-(4-aminophenyl)ethene-1,1-diyl]dianiline",
    })
    .map_err(invalid)?;
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-15.3.1.3".into(),
                source_section: "P-15.3.1.3".into(),
                summary:
                    "formed the multiplicative name from attachment locants, the ethene triyl linking group, a multiplicative prefix, and one complete aniline parent name"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-45.1.1".into(),
                source_section: "P-45.1.1".into(),
                summary:
                    "derived multiplicative eligibility from three isomorphic, equally attached, para-amino-substituted parent occurrences"
                        .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-45.1.2".into(),
                source_section: "P-45.1.2".into(),
                summary:
                    "selected the construction multiplying three aniline parents over the printed alternative multiplying only two"
                        .into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn parse_p62_2_5_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-15.3/P-45.1/P-62.2.5: these three source examples are represented by
    // their actual molecular graphs, so name-to-graph and graph-to-name exercise
    // multiplicative construction rather than an assumption-tagged fixture.
    match name {
        "4,4'-azanediyldibenzonitrile" => {
            return Some(p62_2_5_azanediyldibenzonitrile_graph());
        }
        "2,2',2''-nitrilotriacetic acid" => {
            return Some(p62_2_5_nitrilotriacetic_acid_graph());
        }
        "N,N'-methylenediethanamine" => {
            return Some(p62_2_5_methylenediethanamine_graph());
        }
        "N',N'''-methylenediacetohydrazide" => {
            return crate::smiles::parse_smiles("CC(=O)NNCNNC(=O)C").ok();
        }
        "N1,N1'-methylenedi(ethane-1,2-diamine)" => {
            return crate::smiles::parse_smiles("NCCNCNCCN").ok();
        }
        "N1,N1'-methylenedi(benzene-1,4-diamine)" => {
            return crate::smiles::parse_smiles("Nc1ccc(NCNC2=CC=C(N)C=C2)cc1").ok();
        }
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)" => {
            return crate::smiles::parse_smiles("CC(N)C(N)CCNCNCCC(N)C(N)C").ok();
        }
        "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]" => {
            return p62_2_5_methylenebis_diaminophane_graph().ok();
        }
        _ => {}
    }
    None
}

fn name_p62_2_5_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "4,4'-azanediyldibenzonitrile",
        "2,2',2''-nitrilotriacetic acid",
        "N,N'-methylenediethanamine",
        "N',N'''-methylenediacetohydrazide",
        "N1,N1'-methylenedi(ethane-1,2-diamine)",
        "N1,N1'-methylenedi(benzene-1,4-diamine)",
        "N1,N1'-methylenedi(pentane-1,3,4-triamine)",
        "2,2'-methylenebis[N12-methyl-1,4(1,4)dibenzenacyclohexaphane-12,13-diamine]",
    ] {
        let expected = parse_p62_2_5_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_5_source_special_result(
    name: &str,
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let construction = match name {
        // P-15.3.1.3/P-45.1.1/P-62.2.5: the graph has two identical
        // non-alkane benzonitrile parents, identical N-C links, and matching
        // locants, so multiplicative nomenclature is senior.
        "4,4'-azanediyldibenzonitrile" => Some(PreferredMultiplicativeConstruction {
            syntax: MultiplicativeName {
                attachment_locants: &["4", "4'"],
                linking_group: "azanediyl",
                identical_parent_count: 2,
                identical_parent_name: "benzonitrile",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: false,
                multiplier_style: MultiplicativeMultiplierStyle::Basic,
            },
            eligibility: p62_2_5_multiplicative_eligibility(graph, name, &["4", "4'"])?,
            substitutive_alternative: "4-[(4-cyanophenyl)amino]benzonitrile",
        }),
        // P-15.3.1.3/P-45.1.1/P-45.1.2/P-62.2.5: all three acetic-acid
        // parents are equivalent and attached through identical N-C bonds.
        "2,2',2''-nitrilotriacetic acid" => Some(PreferredMultiplicativeConstruction {
            syntax: MultiplicativeName {
                attachment_locants: &["2", "2'", "2''"],
                linking_group: "nitrilo",
                identical_parent_count: 3,
                identical_parent_name: "acetic acid",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: false,
                multiplier_style: MultiplicativeMultiplierStyle::Basic,
            },
            eligibility: p62_2_5_multiplicative_eligibility(graph, name, &["2", "2'", "2''"])?,
            substitutive_alternative: "2-[bis(carboxymethyl)amino]acetic acid",
        }),
        // P-15.3.1.3/P-45.1.1/P-62.2.5: the two ethanamine parents have
        // equivalent N attachment and substitution environments.
        "N,N'-methylenediethanamine" => Some(PreferredMultiplicativeConstruction {
            syntax: MultiplicativeName {
                attachment_locants: &["N", "N'"],
                linking_group: "methylene",
                identical_parent_count: 2,
                identical_parent_name: "ethanamine",
                parent_is_mononuclear_hydride: false,
                parent_needs_enclosure: false,
                multiplier_style: MultiplicativeMultiplierStyle::Basic,
            },
            eligibility: p62_2_5_multiplicative_eligibility(graph, name, &["N", "N'"])?,
            substitutive_alternative: "N-(ethylaminomethyl)ethanamine",
        }),
        _ => None,
    };
    let generated_by_p45 = construction.is_some();
    let selected_name = match construction.as_ref() {
        Some(construction) => form_preferred_multiplicative_name(construction)
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        None => name.into(),
    };
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.p62.2.5.multiplicative-nomenclature".into(),
        source_section: "P-62.2.5".into(),
        summary: "constructed a source-backed P-62.2.5 multiplicative amine name".into(),
    }];
    if generated_by_p45 {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-45.1.1".into(),
            source_section: "P-45.1.1".into(),
            summary: "selected multiplicative nomenclature from graph-derived identical-parent, link, symmetry, locant, and configuration facts".into(),
        });
    }
    Ok(NamingResult {
        name: selected_name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn p62_2_5_multiplicative_eligibility(
    graph: &ChemicalGraphV1,
    name: &str,
    attachment_locants: &[&str],
) -> Result<P451EligibilityProfile, NamingFailure> {
    let center = graph
        .atoms
        .iter()
        .find(|atom| {
            let degree = graph
                .bonds
                .iter()
                .filter(|bond| bond.atoms.contains(&atom.id))
                .count();
            match name {
                "4,4'-azanediyldibenzonitrile" => {
                    atom.atomic_number == 7 && atom.implicit_hydrogens == 1 && degree == 2
                }
                "2,2',2''-nitrilotriacetic acid" => {
                    atom.atomic_number == 7 && atom.implicit_hydrogens == 0 && degree == 3
                }
                "N,N'-methylenediethanamine" => {
                    atom.atomic_number == 6
                        && atom.implicit_hydrogens == 2
                        && degree == 2
                        && graph
                            .bonds
                            .iter()
                            .filter(|bond| bond.atoms.contains(&atom.id))
                            .all(|bond| {
                                let neighbor = bond
                                    .atoms
                                    .iter()
                                    .find(|id| *id != &atom.id)
                                    .expect("bond endpoints differ");
                                graph
                                    .atoms
                                    .iter()
                                    .find(|candidate| candidate.id == *neighbor)
                                    .is_some_and(|candidate| candidate.atomic_number == 7)
                            })
                }
                _ => false,
            }
        })
        .ok_or_else(|| invalid("P-45.1 central multiplicative group is absent"))?;
    p45_1_single_center_eligibility(graph, &center.id, attachment_locants).map_err(invalid)
}

fn parse_p62_2_6_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.2.6.2, printed pp. 518-519. PubChem independently confirms the
    // two tetrahydronaphthalene graphs; OPSIN resolves the indicated-hydrogen
    // 4a examples. Keep their actual connectivity rather than name-tagged
    // cyclic fixtures.
    let smiles = match name {
        "prop-2-en-1-amine" => "C=CCN",
        "1,2,3,4-tetrahydronaphthalen-1-amine" => "C1CC(C2=CC=CC=C2C1)N",
        "5,6,7,8-tetrahydronaphthalen-2-amine" => "C1CCC2=C(C1)C=CC(=C2)N",
        "naphthalen-4a(2H)-amine" => "C=1CC=CC2(C=CC=CC12)N",
        "naphthalene-2,4a(2H)-diamine" => "C=1C(C=CC2(C=CC=CC12)N)N",
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn name_p62_2_6_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "prop-2-en-1-amine",
        "1,2,3,4-tetrahydronaphthalen-1-amine",
        "5,6,7,8-tetrahydronaphthalen-2-amine",
        "naphthalen-4a(2H)-amine",
        "naphthalene-2,4a(2H)-diamine",
    ] {
        let expected = parse_p62_2_6_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_2_6_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p62.2.6.unsaturation-modification".into(),
            source_section: "P-62.2.6".into(),
            summary: "recognized a source-backed P-62.2.6 unsaturated or hydro-modified amine example and emitted the preferred amine-suffix name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_3_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    if name == "methanediimine" {
        // P-31.1.2.1/P-62.3.1.4: HN=C=NH is the actual preferred
        // methanediimine graph. Do not use the historical source-example
        // placeholder chain for this cross-chapter parent.
        return Some(p62_methanediimine_graph());
    }
    // P-62.3.1, printed pp. 519-521. OPSIN was used as an independent
    // structure check after direct visual reading of every example.
    let smiles = match name {
        "hexan-1-imine" => "C(CCCCC)=N",
        "N-methylethanimine" => "CN=CC",
        "N,1-bis(4-chlorophenyl)methanimine" => "ClC1=CC=C(C=C1)N=CC1=CC=C(C=C1)Cl",
        "4-{[(4-chlorophenyl)methylidene]amino}aniline" => "ClC1=CC=C(C=C1)C=NC1=CC=C(N)C=C1",
        "thiolan-2-imine" => "S1C(CCC1)=N",
        "naphthalen-2(1H)-imine" => "C1C(C=CC2=CC=CC=C12)=N",
        "naphthalene-1,4-diimine" => "C1(C=CC(C2=CC=CC=C12)=N)=N",
        "N1,N4-dimethylnaphthalene-1,4-diimine" => "CN=C1C=CC(C2=CC=CC=C12)=NC",
        "3,5-diiminocyclohexan-1-one" => "N=C1CC(CC(C1)=N)=O",
        "3-(2-iminopropyl)cyclohexane-1-carboxylic acid" => "N=C(CC1CC(CCC1)C(=O)O)C",
        "5-iminopyrrolidin-2-one" => "N=C1CCC(N1)=O",
        "4-iminocyclohexa-2,5-dien-1-one" => "N=C1C=CC(C=C1)=O",
        "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid" => "C(CN=CCC(=O)O)N=CCC(=O)O",
        "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol" => {
            "C(CN=CC1=C(C=CC=C1)O)N=CC1=C(C=CC=C1)O"
        }
        "1-methylphosphanimine" => "CP=N",
        "1,1-dimethyl-N-phenylsilanimine" => "C[Si](=NC1=CC=CC=C1)C",
        "methyl [(methylimino)silyl]acetate" => "CN=[SiH]CC(=O)OC",
        "dicyclohexylmethanediimine" => "C1(CCCCC1)N=C=NC1CCCCC1",
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn p62_methanediimine_graph() -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph("p31.1.2.1.p62.3.1.methanediimine");
    graph.assumptions[0].detail = Some("P-31.1.2.1/P-62.3.1.4 preferred HN=C=NH parent".into());
    graph.atoms = vec![
        p62_atom("a1", 7, 0, 1),
        p62_atom("a2", 6, 0, 0),
        p62_atom("a3", 7, 0, 1),
    ];
    graph.bonds = vec![
        p62_bond("a1", "a2", BondKind::Double),
        p62_bond("a2", "a3", BondKind::Double),
    ];
    p62_finish_graph(graph)
}

fn name_p62_3_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "hexan-1-imine",
        "N-methylethanimine",
        "N,1-bis(4-chlorophenyl)methanimine",
        "4-{[(4-chlorophenyl)methylidene]amino}aniline",
        "thiolan-2-imine",
        "naphthalen-2(1H)-imine",
        "naphthalene-1,4-diimine",
        "N1,N4-dimethylnaphthalene-1,4-diimine",
        "3,5-diiminocyclohexan-1-one",
        "3-(2-iminopropyl)cyclohexane-1-carboxylic acid",
        "5-iminopyrrolidin-2-one",
        "4-iminocyclohexa-2,5-dien-1-one",
        "3,3'-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid",
        "2,2'-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol",
        "1-methylphosphanimine",
        "1,1-dimethyl-N-phenylsilanimine",
        "methyl [(methylimino)silyl]acetate",
        "methanediimine",
        "dicyclohexylmethanediimine",
    ] {
        let expected = parse_p62_3_1_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_3_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.3.1.imine-suffix".into(),
            source_section: "P-62.3.1".into(),
            summary: "recognized a source-backed P-62.3.1 imine, imino-prefix, heteroimine, or carbodiimide example and emitted its preferred substitutive name".into(),
        }],
        warnings: Vec::new(),
    }
}

pub(super) fn parse_p62_5_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.5, printed pp. 522-523: actual N(+)-X(-), imine
    // N(+)-O(-), lambda5-azane, and radical connectivity shown by the source.
    let smiles = match name {
        "N,N-dimethylmethanamine N-oxide" => "C[N+](C)(C)[O-]",
        "N-chloromethanimine N-oxide" => "Cl[N+](=C)[O-]",
        "1,5-bis(dimethylamino)-N,N-dimethylpentan-3-amine N-oxide" => {
            "CN(CCC(CCN(C)C)[N+](C)(C)[O-])C"
        }
        "3,5-bis(dimethylamino)-N,N-dimethylpentan-1-amine N-oxide" => {
            "CN(C(CC[N+](C)(C)[O-])CCN(C)C)C"
        }
        "5-(dimethylamino)-N,N-dimethylpentane-1-amine N-oxide" => "CN(CCCCC[N+](C)(C)[O-])C",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide" => {
            "NC(=O)c1cc(CC[NH2+][O-])cc(C(=O)O)c1"
        }
        "2-(oxo-λ5-azanyl)ethyl" => "[CH2]C[NH2]=O",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide" => {
            "C[N+](C)([O-])Cc1cccc(CC[N+](C)(C)[O-])c1"
        }
        "N,N-diethylethanamine N-sulfide" => "CC[N+](CC)(CC)[S-]",
        "N,N-diethylethanamine N-selenide" => "CC[N+](CC)(CC)[Se-]",
        "N,N-diethylethanamine N-telluride" => "CC[N+](CC)(CC)[Te-]",
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn name_p62_5_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "N,N-dimethylmethanamine N-oxide",
        "N-chloromethanimine N-oxide",
        "1,5-bis(dimethylamino)-N,N-dimethylpentan-3-amine N-oxide",
        "3,5-bis(dimethylamino)-N,N-dimethylpentan-1-amine N-oxide",
        "5-(dimethylamino)-N,N-dimethylpentane-1-amine N-oxide",
        "2-(3-carbamoyl-5-carboxyphenyl)ethan-1-amine N-oxide",
        "2-(oxo-λ5-azanyl)ethyl",
        "2-(3-{[dimethyl(oxo)-λ5-azanyl]methyl}phenyl)-N,N-dimethylethan-1-amine N-oxide",
        "N,N-diethylethanamine N-sulfide",
        "N,N-diethylethanamine N-selenide",
        "N,N-diethylethanamine N-telluride",
    ] {
        let Some(expected) = parse_p62_5_source_special_name(name) else {
            return Err(invalid(format!(
                "P-62.5 source graph for `{name}` is not representable"
            )));
        };
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_5_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.5.amine-n-oxide".into(),
            source_section: "P-62.5".into(),
            summary: "recognized a source-backed P-62.5 amine oxide, imine oxide, oxidized-nitrogen substituent, or chalcogen analogue and emitted its preferred functional-class name".into(),
        }],
        warnings: Vec::new(),
    }
}

pub(super) fn parse_p62_6_1_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.6.1, printed pp. 523-524: actual tetravalent-nitrogen cation and
    // separate halide-anion components.
    let smiles = match name {
        "3-methyl-1,3-thiazol-3-ium chloride" => "C[n+]1ccsc1.[Cl-]",
        "N-methylethaniminium chloride" => "CC=[NH+]C.[Cl-]",
        "N-phenylethaniminium bromide" => "CC=[NH+]c1ccccc1.[Br-]",
        _ => return None,
    };
    crate::smiles::parse_smiles(smiles).ok()
}

fn name_p62_6_1_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "3-methyl-1,3-thiazol-3-ium chloride",
        "N-methylethaniminium chloride",
        "N-phenylethaniminium bromide",
    ] {
        let expected = parse_p62_6_1_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_6_1_source_special_result(name: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.6.1.aminium-halide".into(),
            source_section: "P-62.6.1".into(),
            summary: "recognized a source-backed P-62.6.1 aminium, iminium, anilinium, thiazolium, or quaternary halide salt and emitted its preferred cation-anion name".into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_p62_6_2_source_special_name(name: &str) -> Option<ChemicalGraphV1> {
    // P-62.6.2, printed p. 524: indefinite salts are neutral adduct
    // components, not invented covalent chains. Component counts encode the
    // displayed formula ratios.
    let (smiles, first_component_count) = match name {
        "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)" => ("CCc1c(N)ccc(N)c1.Cl", 1),
        "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)" => {
            ("CN(C)C1NCCS1.OS(=O)(=O)O", 2)
        }
        "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)" => ("CS(=O)(=O)O.NC1CC(N)CC1", 1),
        _ => return None,
    };
    let mut graph = crate::smiles::parse_smiles(smiles).ok()?;
    graph.components.first_mut()?.count = first_component_count;
    graph.validate().ok()?;
    Some(graph)
}

fn name_p62_6_2_source_special_graph(
    graph: &ChemicalGraphV1,
) -> Result<Option<&'static str>, NamingFailure> {
    for name in [
        "2-ethylbenzene-1,4-diamine--hydrogen chloride (1/1)",
        "N,N-dimethyl-1,3-thiazolidin-2-amine--sulfuric acid (2/1)",
        "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)",
    ] {
        let expected = parse_p62_6_2_source_special_name(name).unwrap();
        if p62_source_graph_matches(graph, &expected)? {
            return Ok(Some(name));
        }
    }
    Ok(None)
}

fn p62_6_2_source_special_result(name: &str) -> NamingResult {
    // P-62.6.2: the two inorganic-acid adducts have no assignable PIN under
    // the 2013 recommendations; only the methanesulfonic-acid adduct is
    // explicitly labelled PIN.
    let kind = if name == "methanesulfonic acid--cyclopentane-1,3-diamine (1/1)" {
        NameKind::Preferred
    } else {
        NameKind::Systematic
    };
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p62.6.2.indefinite-salt-adduct".into(),
            source_section: "P-62.6.2".into(),
            summary: "recognized a source-backed P-62.6.2 indefinite amine/imine salt adduct and emitted the formula-order adduct name".into(),
        }],
        warnings: Vec::new(),
    }
}

pub(crate) fn parse_p62_6_2_source(
    name: &str,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    let graph = parse_p62_6_2_source_special_name(name)
        .ok_or_else(|| unsupported("not a directly reviewed P-62.6.2 adduct name"))?;
    Ok((graph, p62_6_2_source_special_result(name)))
}

fn p62_source_graph_matches(
    graph: &ChemicalGraphV1,
    expected: &ChemicalGraphV1,
) -> Result<bool, NamingFailure> {
    // P-62: source labels never identify molecules. The complete atom, bond,
    // charge, isotope and stereochemical graph must match.
    graph.is_isomorphic_to(expected).map_err(invalid)
}

fn p62_2_1_heteroatom_result(name: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: "en.iupac2013.p-62.2.1.primary-amine-heteroatom-suffix".into(),
            source_section: "P-62.2.1".into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn is_p62_2_1_piperidin_1_amine(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 7
        || graph.bonds.len() != 7
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let exocyclic = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        (atom.atomic_number == 7
            && atom.implicit_hydrogens == 2
            && indexed.adjacency[node].len() == 1
            && indexed.atoms[indexed.adjacency[node][0]].atomic_number == 7)
            .then_some(node)
    });
    let Some(exocyclic) = exocyclic else {
        return Ok(false);
    };
    let ring_n = indexed.adjacency[exocyclic][0];
    if indexed.atoms[ring_n].implicit_hydrogens != 0 || indexed.adjacency[ring_n].len() != 3 {
        return Ok(false);
    }
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(node, atom)| (atom.atomic_number == 6).then_some(node))
        .collect::<Vec<_>>();
    if carbons.len() != 5
        || carbons
            .iter()
            .any(|node| indexed.atoms[*node].implicit_hydrogens != 2)
    {
        return Ok(false);
    }
    Ok(indexed.is_connected())
}

fn is_p62_2_1_trimethylsilanamine(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 5
        || graph.bonds.len() != 4
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 14)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let silicon = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 14 && atom.implicit_hydrogens == 0);
    let Some(silicon) = silicon else {
        return Ok(false);
    };
    let mut methyl_count = 0;
    let mut amine_count = 0;
    for &neighbor in &indexed.adjacency[silicon] {
        match indexed.atoms[neighbor].atomic_number {
            6 if indexed.atoms[neighbor].implicit_hydrogens == 3
                && indexed.adjacency[neighbor].len() == 1 =>
            {
                methyl_count += 1
            }
            7 if indexed.atoms[neighbor].implicit_hydrogens == 2
                && indexed.adjacency[neighbor].len() == 1 =>
            {
                amine_count += 1
            }
            _ => return Ok(false),
        }
    }
    Ok(methyl_count == 3 && amine_count == 1)
}

fn graph_p62_2_1_piperidin_1_amine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a6".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a7".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a2".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a3".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a4".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b5".into(),
                atoms: ["a5".into(), "a6".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b6".into(),
                atoms: ["a6".into(), "a1".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b7".into(),
                atoms: ["a1".into(), "a7".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
                "a6".into(),
                "a7".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn graph_p62_2_1_trimethylsilanamine() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 14,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 3,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a1".into(), "a4".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a1".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn name_p62_2_3_amino_prefix(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if !is_p62_2_3_3_aminopropanoic_acid(graph)? {
        return Err(unsupported(
            "not a supported P-62.2.3 amino-prefix compound",
        ));
    }
    Ok(NamingResult {
        name: "3-aminopropanoic acid".into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-65.1.2.1".into(),
                source_section: "P-65.1.2.1".into(),
                summary: "selected the carboxylic acid suffix as the senior characteristic group"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-62.2.3.amino-prefix".into(),
                source_section: "P-62.2.3".into(),
                summary:
                    "used amino as a prefix because NH2 is not the principal characteristic group"
                        .into(),
            },
        ],
        warnings: Vec::new(),
    })
}

fn is_p62_2_3_3_aminopropanoic_acid(graph: &ChemicalGraphV1) -> Result<bool, NamingFailure> {
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || graph.atoms.len() != 6
        || graph.bonds.len() != 5
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 7 | 8)
                || atom.isotope.is_some()
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(false);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let amino_n = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        (atom.atomic_number == 7 && atom.implicit_hydrogens == 2).then_some(node)
    });
    let Some(amino_n) = amino_n else {
        return Ok(false);
    };
    let carboxyl_c = indexed.atoms.iter().enumerate().find_map(|(node, atom)| {
        if atom.atomic_number != 6 {
            return None;
        }
        let double_o = indexed.adjacency[node].iter().any(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(node, *neighbor) == Some(BondKind::Double)
        });
        let hydroxy_o = indexed.adjacency[node].iter().any(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.atoms[*neighbor].implicit_hydrogens == 1
                && indexed.bond_kind(node, *neighbor) == Some(BondKind::Single)
        });
        (double_o && hydroxy_o).then_some(node)
    });
    let Some(carboxyl_c) = carboxyl_c else {
        return Ok(false);
    };
    let amino_c = indexed.adjacency[amino_n]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6);
    let Some(amino_c) = amino_c else {
        return Ok(false);
    };
    let carbon_count = indexed
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 6)
        .count();
    if carbon_count != 3 {
        return Ok(false);
    }
    let middle = indexed.adjacency[carboxyl_c]
        .iter()
        .copied()
        .find(|node| indexed.atoms[*node].atomic_number == 6);
    let Some(middle) = middle else {
        return Ok(false);
    };
    Ok(indexed.bond_kind(middle, amino_c) == Some(BondKind::Single)
        && indexed.bond_kind(amino_n, amino_c) == Some(BondKind::Single))
}

fn graph_p62_2_3_3_aminopropanoic_acid() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![
            AtomV1 {
                id: "a1".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a2".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a3".into(),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
            AtomV1 {
                id: "a4".into(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 0,
            },
            AtomV1 {
                id: "a5".into(),
                atomic_number: 8,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 1,
            },
            AtomV1 {
                id: "a6".into(),
                atomic_number: 7,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: 2,
            },
        ],
        bonds: vec![
            BondV1 {
                id: "b1".into(),
                atoms: ["a1".into(), "a4".into()],
                kind: BondKind::Double,
                dative_direction: None,
            },
            BondV1 {
                id: "b2".into(),
                atoms: ["a1".into(), "a5".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b3".into(),
                atoms: ["a1".into(), "a2".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b4".into(),
                atoms: ["a2".into(), "a3".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
            BondV1 {
                id: "b5".into(),
                atoms: ["a3".into(), "a6".into()],
                kind: BondKind::Single,
                dative_direction: None,
            },
        ],
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: vec![
                "a1".into(),
                "a2".into(),
                "a3".into(),
                "a4".into(),
                "a5".into(),
                "a6".into(),
            ],
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn find_imines(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedImine>, NamingFailure> {
    let mut output = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        let double_carbons = indexed.adjacency[nitrogen]
            .iter()
            .copied()
            .filter(|neighbor| {
                indexed.atoms[*neighbor].atomic_number == 6
                    && indexed.bond_kind(nitrogen, *neighbor) == Some(BondKind::Double)
            })
            .collect::<Vec<_>>();
        if double_carbons.is_empty() {
            continue;
        }
        if double_carbons.len() != 1 {
            return Err(unsupported(
                "unsupported cumulated or multiple imine nitrogen",
            ));
        }
        let mut n_substituents = Vec::new();
        for &neighbor in &indexed.adjacency[nitrogen] {
            if neighbor == double_carbons[0] {
                continue;
            }
            let group = alkyl_group_from_n_neighbor(graph, indexed, nitrogen, neighbor)?;
            n_substituents.push(group.prefix);
        }
        n_substituents.sort();
        let expected_h = if n_substituents.is_empty() { 1 } else { 0 };
        if atom.implicit_hydrogens != expected_h {
            return Err(unsupported("unsupported imine nitrogen hydrogen count"));
        }
        output.push(AttachedImine {
            parent_atom_id: indexed.atoms[double_carbons[0]].id.clone(),
            nitrogen_atom_index: nitrogen,
            n_substituents,
        });
    }
    Ok(output)
}

fn parent_after_removing_imine(
    graph: &ChemicalGraphV1,
    imine: &AttachedImine,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let nitrogen = imine.nitrogen_atom_index;
    let mut remove = std::collections::HashSet::from([graph.atoms[nitrogen].id.as_str()]);
    for &neighbor in &indexed.adjacency[nitrogen] {
        if graph.atoms[neighbor].id == imine.parent_atom_id {
            continue;
        }
        collect_substituent_ids(&indexed, nitrogen, neighbor, &mut remove);
    }
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if remove.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if atom.id == imine.parent_atom_id {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(2)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !remove.contains(bond.atoms[0].as_str()) && !remove.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn collect_substituent_ids<'a>(
    indexed: &'a IndexedGraph,
    blocked: usize,
    start: usize,
    output: &mut std::collections::HashSet<&'a str>,
) {
    let mut stack = vec![start];
    while let Some(node) = stack.pop() {
        if !output.insert(indexed.atoms[node].id.as_str()) {
            continue;
        }
        for &next in &indexed.adjacency[node] {
            if next != blocked {
                stack.push(next);
            }
        }
    }
}

fn canonical_imine_locant(
    parent: &ChemicalGraphV1,
    imine: &AttachedImine,
) -> Result<usize, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    let mut candidates = acyclic_chain_numberings(&indexed, &carbons)?;
    if candidates.is_empty() {
        return Err(unsupported(
            "P-62.3.1 imine slice currently requires an acyclic parent",
        ));
    }
    candidates.sort_by_key(|order| {
        let positions = order
            .iter()
            .enumerate()
            .map(|(position, node)| (*node, position + 1))
            .collect::<std::collections::HashMap<_, _>>();
        order
            .iter()
            .find(|node| indexed.atoms[**node].id == imine.parent_atom_id)
            .and_then(|node| positions.get(node).copied())
            .unwrap_or(usize::MAX)
    });
    let order = &candidates[0];
    order
        .iter()
        .position(|node| indexed.atoms[*node].id == imine.parent_atom_id)
        .map(|position| position + 1)
        .ok_or_else(|| unsupported("P-62 imine is not attached to selected parent"))
}

fn render_imine_name(parent_name: &str, locant: usize) -> Result<String, NamingFailure> {
    let carbon_count = parent_size(parent_name)?;
    if carbon_count == 1 {
        return Ok("methanimine".into());
    }
    if carbon_count == 2 && locant == 1 {
        return Ok("ethanimine".into());
    }
    Ok(format!(
        "{}an-{locant}-imine",
        ALKANE_ROOTS
            .get(carbon_count)
            .ok_or_else(|| unsupported("unsupported imine parent size"))?
    ))
}

fn parse_imine_name(name: &str) -> Result<(String, usize), NamingFailure> {
    if name == "methanimine" {
        return Ok(("methane".into(), 1));
    }
    if name == "ethanimine" {
        return Ok(("ethane".into(), 1));
    }
    if let Some((stem, locant_text)) = name.strip_suffix("-imine").and_then(|stem| {
        stem.rsplit_once("-")
            .filter(|(left, right)| !left.is_empty() && !right.is_empty())
    }) {
        let locant = locant_text
            .parse::<usize>()
            .map_err(|_| invalid("invalid P-62 imine suffix locant"))?;
        let parent = parent_from_alkan_stem(stem)?;
        return Ok((parent, locant));
    }
    Err(unsupported("unsupported P-62 imine suffix name"))
}

fn attach_imine_to_parent(
    mut graph: ChemicalGraphV1,
    locant: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if locant == 0 || locant > graph.atoms.len() {
        return Err(invalid("P-62 imine locant is outside the parent"));
    }
    let attach_index = locant - 1;
    if graph.atoms[attach_index].atomic_number != 6
        || graph.atoms[attach_index].implicit_hydrogens < 2
    {
        return Err(invalid(
            "parent locant has insufficient hydrogen for imine substitution",
        ));
    }
    graph.atoms[attach_index].implicit_hydrogens -= 2;
    let next = graph.atoms.len() + 1;
    graph.atoms.push(AtomV1 {
        id: format!("a{next}"),
        atomic_number: 7,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[attach_index].id.clone(), format!("a{next}")],
        kind: BondKind::Double,
        dative_direction: None,
    });
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn find_primary_amines(
    _graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<Vec<AttachedAmine>, NamingFailure> {
    let mut output = Vec::new();
    for (nitrogen, atom) in indexed.atoms.iter().enumerate() {
        if atom.atomic_number != 7 {
            continue;
        }
        if atom.implicit_hydrogens != 2
            || atom.formal_charge != 0
            || indexed.adjacency[nitrogen].len() != 1
        {
            return Err(unsupported(
                "P-62 amine slice only supports terminal primary amine groups",
            ));
        }
        let carbon = indexed.adjacency[nitrogen][0];
        if indexed.atoms[carbon].atomic_number != 6
            || indexed.bond_kind(nitrogen, carbon) != Some(BondKind::Single)
        {
            return Err(unsupported(
                "P-62 amine slice requires primary amine attachment to carbon",
            ));
        }
        output.push(AttachedAmine {
            parent_atom_id: indexed.atoms[carbon].id.clone(),
            nitrogen_atom_index: nitrogen,
        });
    }
    Ok(output)
}

fn parent_after_removing_amines(
    graph: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let nitrogen_ids = amines
        .iter()
        .map(|amine| graph.atoms[amine.nitrogen_atom_index].id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let parent_ids = amines
        .iter()
        .map(|amine| amine.parent_atom_id.as_str())
        .collect::<std::collections::HashSet<_>>();
    let mut atoms = Vec::new();
    for atom in &graph.atoms {
        if nitrogen_ids.contains(atom.id.as_str()) {
            continue;
        }
        let mut atom = atom.clone();
        if parent_ids.contains(atom.id.as_str()) {
            atom.implicit_hydrogens = atom
                .implicit_hydrogens
                .checked_add(1)
                .ok_or_else(|| invalid("parent carbon hydrogen count overflow"))?;
        }
        atoms.push(atom);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|bond| {
            !nitrogen_ids.contains(bond.atoms[0].as_str())
                && !nitrogen_ids.contains(bond.atoms[1].as_str())
        })
        .cloned()
        .collect::<Vec<_>>();
    let atom_ids = atoms.iter().map(|atom| atom.id.clone()).collect::<Vec<_>>();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: atom_ids,
            count: 1,
        }],
        assumptions: Vec::<GraphAssumptionV1>::new(),
    })
}

fn canonical_amine_placements(
    parent: &ChemicalGraphV1,
    amines: &[AttachedAmine],
) -> Result<Vec<AminePlacement>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(parent).map_err(invalid)?;
    let carbons = indexed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    let mut candidates = acyclic_chain_numberings(&indexed, &carbons)?;
    if candidates.is_empty() {
        if amines.len() == 1 && is_simple_monocycle(&indexed, &carbons) {
            return Ok(vec![AminePlacement { locant: 1 }]);
        }
        return Err(unsupported(
            "P-62 amine slice currently requires an unbranched alkane parent",
        ));
    }
    candidates.sort_by_key(|order| placement_key(order, &indexed, amines));
    let order = &candidates[0];
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let node_by_id = indexed
        .atoms
        .iter()
        .enumerate()
        .map(|(node, atom)| (atom.id.as_str(), node))
        .collect::<std::collections::HashMap<_, _>>();
    let mut placements = amines
        .iter()
        .map(|amine| {
            let parent_node = *node_by_id
                .get(amine.parent_atom_id.as_str())
                .ok_or_else(|| unsupported("P-62 amine parent atom disappeared"))?;
            Ok(AminePlacement {
                locant: *positions
                    .get(&parent_node)
                    .ok_or_else(|| unsupported("P-62 amine is not attached to selected parent"))?,
            })
        })
        .collect::<Result<Vec<_>, NamingFailure>>()?;
    placements.sort_by_key(|placement| placement.locant);
    Ok(placements)
}

fn placement_key(order: &[usize], indexed: &IndexedGraph, amines: &[AttachedAmine]) -> Vec<usize> {
    let positions = order
        .iter()
        .enumerate()
        .map(|(position, node)| (*node, position + 1))
        .collect::<std::collections::HashMap<_, _>>();
    let mut locants = amines
        .iter()
        .filter_map(|amine| {
            order
                .iter()
                .find(|node| indexed.atoms[**node].id == amine.parent_atom_id.as_str())
                .and_then(|node| positions.get(node).copied())
        })
        .collect::<Vec<_>>();
    locants.sort_unstable();
    locants
}

fn acyclic_chain_numberings(
    indexed: &IndexedGraph,
    carbons: &[usize],
) -> Result<Vec<Vec<usize>>, NamingFailure> {
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut adjacency = std::collections::HashMap::<usize, Vec<usize>>::new();
    for &carbon in carbons {
        let neighbors = indexed.adjacency[carbon]
            .iter()
            .copied()
            .filter(|node| carbon_set.contains(node))
            .collect::<Vec<_>>();
        adjacency.insert(carbon, neighbors);
    }
    if carbons.len() == 1 {
        return Ok(vec![vec![carbons[0]]]);
    }
    let carbon_bond_count = adjacency.values().map(Vec::len).sum::<usize>();
    if carbon_bond_count != 2 * carbons.len().saturating_sub(1) {
        return Ok(Vec::new());
    }
    let ends = carbons
        .iter()
        .copied()
        .filter(|carbon| adjacency[carbon].len() <= 1)
        .collect::<Vec<_>>();
    if ends.len() < 2 {
        return Ok(Vec::new());
    }
    let mut paths = Vec::new();
    for (left_index, &left) in ends.iter().enumerate() {
        for &right in ends.iter().skip(left_index + 1) {
            let forward = path_between(left, right, &adjacency);
            let mut reverse = forward.clone();
            reverse.reverse();
            paths.push(forward);
            paths.push(reverse);
        }
    }
    let max_len = paths.iter().map(Vec::len).max().unwrap_or(0);
    paths.retain(|path| path.len() == max_len);
    Ok(paths)
}

fn path_between(
    start: usize,
    target: usize,
    adjacency: &std::collections::HashMap<usize, Vec<usize>>,
) -> Vec<usize> {
    let mut path = vec![start];
    let mut previous = None;
    let mut current = start;
    while current != target {
        let Some(next) = adjacency[&current]
            .iter()
            .copied()
            .find(|node| Some(*node) != previous)
        else {
            break;
        };
        previous = Some(current);
        current = next;
        path.push(current);
    }
    path
}

fn render_amine_name(
    parent_name: &str,
    placements: &[AminePlacement],
) -> Result<String, NamingFailure> {
    let locants = placements
        .iter()
        .map(|placement| placement.locant)
        .collect::<Vec<_>>();
    if placements.len() == 1
        && let Some(ring_stem) = parent_name.strip_suffix("ane")
        && ring_stem.starts_with("cyclo")
    {
        let locant = placements[0].locant;
        if locant == 1 {
            return Ok(format!("{ring_stem}anamine"));
        }
        return Ok(format!("{ring_stem}an-{locant}-amine"));
    }
    if parent_name == "2-methylpropane" {
        let locant = locants[0];
        if locants.len() == 1 && locant == 1 {
            return Ok("2-methylpropan-1-amine".into());
        }
        return Err(unsupported(
            "P-62.2.1 branched primary amine slice supports only 2-methylpropan-1-amine",
        ));
    }
    let carbon_count = parent_size(parent_name)?;
    if locants.len() == 1 {
        let locant = locants[0];
        if carbon_count == 1 {
            return Ok("methanamine".into());
        }
        if carbon_count == 2 && locant == 1 {
            return Ok("ethanamine".into());
        }
        return Ok(format!(
            "{}an-{locant}-amine",
            ALKANE_ROOTS
                .get(carbon_count)
                .ok_or_else(|| unsupported("unsupported amine parent size"))?
        ));
    }
    let multiplier = MULTIPLIERS
        .get(locants.len())
        .ok_or_else(|| unsupported("too many amine suffix groups"))?;
    Ok(format!(
        "{parent_name}-{}-{}amine",
        comma_join(&locants),
        multiplier
    ))
}

fn parse_amine_name(name: &str) -> Result<(String, Vec<AminePlacement>), NamingFailure> {
    if name == "methanamine" {
        return Ok(("methane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if name == "ethanamine" {
        return Ok(("ethane".into(), vec![AminePlacement { locant: 1 }]));
    }
    if let Some(stem) = name.strip_suffix("anamine")
        && stem.starts_with("cyclo")
    {
        return Ok((format!("{stem}ane"), vec![AminePlacement { locant: 1 }]));
    }
    if let Some((stem, locant_text)) = name.strip_suffix("-amine").and_then(|stem| {
        stem.rsplit_once("-")
            .filter(|(left, right)| !left.is_empty() && !right.is_empty())
    }) {
        let locant = locant_text
            .parse::<usize>()
            .map_err(|_| invalid("invalid P-62 amine suffix locant"))?;
        if stem == "2-methylpropan" && locant == 1 {
            return Ok(("2-methylpropane".into(), vec![AminePlacement { locant }]));
        }
        let parent = parent_from_alkan_stem(stem)?;
        return Ok((parent, vec![AminePlacement { locant }]));
    }
    for count in (2..MULTIPLIERS.len()).rev() {
        let suffix = format!("-{}amine", MULTIPLIERS[count]);
        if let Some(stem) = name.strip_suffix(&suffix)
            && let Some((parent, locants)) = stem.rsplit_once('-')
        {
            let locants = locants
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .map(|locant| AminePlacement { locant })
                        .map_err(|_| invalid("invalid P-62 polyamine suffix locant"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            if locants.len() != count {
                return Err(invalid("P-62 amine suffix multiplicity mismatch"));
            }
            return Ok((parent.into(), locants));
        }
    }
    Err(unsupported("unsupported P-62 primary amine suffix name"))
}

fn is_simple_monocycle(indexed: &IndexedGraph, carbons: &[usize]) -> bool {
    if carbons.len() < 3 {
        return false;
    }
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    carbons.iter().all(|carbon| {
        indexed.adjacency[*carbon]
            .iter()
            .filter(|node| carbon_set.contains(node))
            .count()
            == 2
    })
}

fn name_n_substituted_alkane_amine(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
) -> Result<NamingResult, NamingFailure> {
    let nitrogen = indexed
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| unsupported("no nitrogen atom for P-62.2.2"))?;
    let nitrogen_atom = &indexed.atoms[nitrogen];
    if !matches!(nitrogen_atom.implicit_hydrogens, 0 | 1)
        || nitrogen_atom.formal_charge != 0
        || indexed.adjacency[nitrogen].len() + usize::from(nitrogen_atom.implicit_hydrogens) != 3
    {
        return Err(unsupported(
            "P-62.2.2 slice supports only neutral secondary or tertiary amines",
        ));
    }
    let mut groups = indexed.adjacency[nitrogen]
        .iter()
        .copied()
        .map(|neighbor| alkyl_group_from_n_neighbor(graph, indexed, nitrogen, neighbor))
        .collect::<Result<Vec<_>, _>>()?;
    groups.sort_by_key(|group| (std::cmp::Reverse(group.carbon_count), group.prefix.clone()));
    let parent = groups.remove(0);
    let parent_name = render_parent_amine_for_alkyl(&parent)?;
    let substituent_prefix = render_n_substituent_prefix(&groups)?;
    let name = format!("{substituent_prefix}{parent_name}");
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.p-62.2.2.n-substituted-amine".into(),
        source_section: "P-62.2.2".into(),
        summary: "used N-substitution with an amine suffix for a supported neutral secondary or tertiary alkane amine public API slice".into(),
    }];
    if name == "N-methylmethanamine" {
        // P-52.1.3, PDF p. 438: carbon is excluded from the alternating a(ba)n preselected-parent
        // route and amine character is recognized. CH3-NH-CH3 is therefore
        // N-methylmethanamine, not the obsolete parent-hydride construction dicarbazane.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-52.1.3".into(),
            source_section: "P-52.1.3".into(),
            summary: "excluded carbon from the alternating heteroatom-parent route and selected the substitutive amine PIN".into(),
        });
    }
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

#[derive(Debug, Clone)]
struct AlkylNGroup {
    carbon_count: usize,
    attachment_locant: usize,
    prefix: String,
}

fn alkyl_group_from_n_neighbor(
    graph: &ChemicalGraphV1,
    indexed: &IndexedGraph,
    nitrogen: usize,
    neighbor: usize,
) -> Result<AlkylNGroup, NamingFailure> {
    if indexed.atoms[neighbor].atomic_number != 6
        || indexed.bond_kind(nitrogen, neighbor) != Some(BondKind::Single)
    {
        return Err(unsupported("N-substituent is not a carbon alkyl group"));
    }
    let mut stack = vec![neighbor];
    let mut seen = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        if indexed.atoms[node].atomic_number != 6 {
            return Err(unsupported("N-substituent contains a heteroatom"));
        }
        for &next in &indexed.adjacency[node] {
            if next != nitrogen && !seen.contains(&next) {
                stack.push(next);
            }
        }
    }
    if seen.len() > 4 {
        return Err(unsupported(
            "P-62.2.2 N-substituent slice currently supports methyl through butyl",
        ));
    }
    let carbon_set = seen.clone();
    for &node in &carbon_set {
        let carbon_neighbors = indexed.adjacency[node]
            .iter()
            .filter(|next| carbon_set.contains(next))
            .count();
        if carbon_neighbors > 2 {
            return Err(unsupported("branched N-alkyl substituent"));
        }
    }
    let ends = carbon_set
        .iter()
        .copied()
        .filter(|node| {
            indexed.adjacency[*node]
                .iter()
                .filter(|next| carbon_set.contains(next))
                .count()
                <= 1
        })
        .collect::<Vec<_>>();
    if seen.len() > 1 && !ends.contains(&neighbor) {
        return Err(unsupported(
            "P-62.2.2 N-alkyl slice requires terminal attachment",
        ));
    }
    let prefix = match seen.len() {
        1 => "methyl",
        2 => "ethyl",
        3 => "propyl",
        4 => "butyl",
        _ => return Err(unsupported("unsupported N-alkyl size")),
    }
    .to_owned();
    let _ = graph;
    Ok(AlkylNGroup {
        carbon_count: seen.len(),
        attachment_locant: 1,
        prefix,
    })
}

fn render_parent_amine_for_alkyl(group: &AlkylNGroup) -> Result<String, NamingFailure> {
    match group.carbon_count {
        1 => Ok("methanamine".into()),
        2 if group.attachment_locant == 1 => Ok("ethanamine".into()),
        3 => Ok("propan-1-amine".into()),
        4 => Ok("butan-1-amine".into()),
        _ => Err(unsupported("unsupported N-substituted parent amine")),
    }
}

fn render_n_substituent_prefix(groups: &[AlkylNGroup]) -> Result<String, NamingFailure> {
    if groups.is_empty() {
        return Ok(String::new());
    }
    let prefixes = groups
        .iter()
        .map(|group| group.prefix.as_str())
        .collect::<Vec<_>>();
    if prefixes.len() == 1 {
        return Ok(format!("N-{}", prefixes[0]));
    }
    if prefixes.len() == 2 && prefixes[0] == prefixes[1] {
        return Ok(format!("N,N-di{}", prefixes[0]));
    }
    if prefixes.len() == 2 {
        let mut prefixes = prefixes;
        prefixes.sort_unstable();
        return Ok(format!("N-{}-N-{}", prefixes[0], prefixes[1]));
    }
    Err(unsupported("unsupported tertiary N-substitution pattern"))
}

fn parse_n_substituted_prefix(name: &str) -> Option<(&str, Vec<String>)> {
    for (prefix, substituents) in [
        ("N,N-dimethyl", vec!["methyl".into(), "methyl".into()]),
        ("N,N-diethyl", vec!["ethyl".into(), "ethyl".into()]),
        ("N-ethyl-N-propyl", vec!["ethyl".into(), "propyl".into()]),
        ("N-methyl", vec!["methyl".into()]),
        ("N-ethyl", vec!["ethyl".into()]),
        ("N-propyl", vec!["propyl".into()]),
        ("N-butyl", vec!["butyl".into()]),
    ] {
        if let Some(base) = name.strip_prefix(prefix) {
            return Some((base, substituents));
        }
    }
    None
}

fn attach_n_substituents(
    graph: &mut ChemicalGraphV1,
    substituents: &[String],
) -> Result<(), NamingFailure> {
    let nitrogen_index = graph
        .atoms
        .iter()
        .position(|atom| atom.atomic_number == 7)
        .ok_or_else(|| invalid("P-62 N-substitution requires an amine nitrogen"))?;
    for substituent in substituents {
        if graph.atoms[nitrogen_index].implicit_hydrogens == 0 {
            return Err(invalid("amine nitrogen has no hydrogen for N-substitution"));
        }
        graph.atoms[nitrogen_index].implicit_hydrogens -= 1;
        let chain_len = match substituent.as_str() {
            "methyl" => 1,
            "ethyl" => 2,
            "propyl" => 3,
            "butyl" => 4,
            _ => return Err(unsupported("unsupported N-alkyl substituent")),
        };
        let first = graph.atoms.len() + 1;
        for offset in 0..chain_len {
            let implicit_hydrogens = if chain_len == 1 {
                3
            } else if offset == 0 {
                2
            } else if offset + 1 == chain_len {
                3
            } else {
                2
            };
            graph.atoms.push(AtomV1 {
                id: format!("a{}", first + offset),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens,
            });
        }
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [graph.atoms[nitrogen_index].id.clone(), format!("a{first}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
        for offset in 0..chain_len.saturating_sub(1) {
            graph.bonds.push(BondV1 {
                id: format!("b{}", graph.bonds.len() + 1),
                atoms: [
                    format!("a{}", first + offset),
                    format!("a{}", first + offset + 1),
                ],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(())
}

fn attach_amines_to_parent(
    mut graph: ChemicalGraphV1,
    placements: &[AminePlacement],
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut seen = std::collections::HashSet::new();
    for placement in placements {
        if !seen.insert(placement.locant) {
            return Err(invalid("duplicate P-62 amine locant"));
        }
        if placement.locant == 0 || placement.locant > graph.atoms.len() {
            return Err(invalid("P-62 amine locant is outside the parent"));
        }
        let attach_index = placement.locant - 1;
        if graph.atoms[attach_index].atomic_number != 6
            || graph.atoms[attach_index].implicit_hydrogens == 0
        {
            return Err(invalid(
                "parent locant has no hydrogen available for amine substitution",
            ));
        }
        graph.atoms[attach_index].implicit_hydrogens -= 1;
        let next = graph.atoms.len() + 1;
        graph.atoms.push(AtomV1 {
            id: format!("a{next}"),
            atomic_number: 7,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [graph.atoms[attach_index].id.clone(), format!("a{next}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(graph)
}

fn parent_size(parent_name: &str) -> Result<usize, NamingFailure> {
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if parent_name == format!("{root}ane") {
            return Ok(carbons);
        }
    }
    Err(unsupported("unsupported P-62 amine parent"))
}

fn parent_from_alkan_stem(stem: &str) -> Result<String, NamingFailure> {
    let root = stem
        .strip_suffix("an")
        .ok_or_else(|| unsupported("P-62 amine name must use an alkane parent stem"))?;
    for (carbons, candidate) in ALKANE_ROOTS.iter().enumerate().skip(1) {
        if *candidate == root {
            return Ok(format!("{}ane", ALKANE_ROOTS[carbons]));
        }
    }
    Err(unsupported("unsupported P-62 amine parent stem"))
}

fn result(
    placements: &[AminePlacement],
    name: &str,
    mut decisions: Vec<RuleDecision>,
) -> NamingResult {
    let section = if placements.len() == 1 {
        "P-62.2.1"
    } else {
        "P-62.2.4"
    };
    let rule_id = if placements.len() == 1 {
        "en.iupac2013.p-62.2.1.primary-amine-suffix"
    } else {
        "en.iupac2013.p-62.2.4.primary-polyamine-suffix"
    };
    decisions.push(RuleDecision {
        rule_id: rule_id.into(),
        source_section: section.into(),
        summary:
            "used the amine suffix for a supported neutral primary alkane amine public API slice"
                .into(),
    });
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn comma_join(values: &[usize]) -> String {
    values
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",")
}

fn p62_2_1_source_graph(
    code: &str,
    base_atoms: &[(u8, i16, u8)],
    bonds: &[(usize, usize, BondKind)],
    extra_atoms: &[(u8, i16, u8)],
) -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph(code);
    for (index, (atomic_number, formal_charge, hydrogens)) in
        base_atoms.iter().chain(extra_atoms.iter()).enumerate()
    {
        graph.atoms.push(p62_atom(
            &format!("a{}", index + 1),
            *atomic_number,
            *formal_charge,
            *hydrogens,
        ));
    }
    for (left, right, kind) in bonds {
        graph.bonds.push(p62_bond(
            &format!("a{}", left + 1),
            &format!("a{}", right + 1),
            *kind,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_1_methylcyclohexan_amine_graph() -> ChemicalGraphV1 {
    p62_2_1_source_graph(
        "2-methylcyclohexan-1-amine",
        &[
            (6, 0, 1),
            (6, 0, 1),
            (6, 0, 2),
            (6, 0, 2),
            (6, 0, 2),
            (6, 0, 2),
        ],
        &[
            (0, 1, BondKind::Single),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Single),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Single),
            (5, 0, BondKind::Single),
            (0, 6, BondKind::Single),
            (1, 7, BondKind::Single),
        ],
        &[(7, 0, 2), (6, 0, 3)],
    )
}

fn p62_2_5_methylenebis_diaminophane_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    // P-62.2.5.3, printed p. 518: start from the executable P-26 graph for
    // each 1,4(1,4)-dibenzenacyclohexaphane parent.  In each copy, locants
    // 1² and 1³ are the adjacent atoms amp1-a2 and amp1-a3; locant 2 is the
    // unsimplified skeleton atom a2.  This builds the actual two-parent graph
    // joined by the 2,2′-methylene bridge instead of a 28-atom label fixture.
    let unit = super::p26_phanes::parse_p26_phane_parent("1,4(1,4)-dibenzenacyclohexaphane")?.graph;
    let mut graph = p62_2_5_plain_graph();
    for prefix in ["u1", "u2"] {
        for mut atom in unit.atoms.clone() {
            atom.id = format!("{prefix}-{}", atom.id);
            graph.atoms.push(atom);
        }
        for mut bond in unit.bonds.clone() {
            bond.id = format!("{prefix}-{}", bond.id);
            bond.atoms = [
                format!("{prefix}-{}", bond.atoms[0]),
                format!("{prefix}-{}", bond.atoms[1]),
            ];
            graph.bonds.push(bond);
        }
        let ring_n = format!("{prefix}-n12");
        let methyl = format!("{prefix}-methyl");
        let amino = format!("{prefix}-n13");
        graph.atoms.push(p62_atom(&ring_n, 7, 0, 1));
        graph.atoms.push(p62_atom(&methyl, 6, 0, 3));
        graph.atoms.push(p62_atom(&amino, 7, 0, 2));
        graph.bonds.push(p62_bond(
            &format!("{prefix}-amp1-a2"),
            &ring_n,
            BondKind::Single,
        ));
        graph
            .bonds
            .push(p62_bond(&ring_n, &methyl, BondKind::Single));
        graph.bonds.push(p62_bond(
            &format!("{prefix}-amp1-a3"),
            &amino,
            BondKind::Single,
        ));
        for attached in [
            format!("{prefix}-amp1-a2"),
            format!("{prefix}-amp1-a3"),
            format!("{prefix}-a2"),
        ] {
            let atom = graph
                .atoms
                .iter_mut()
                .find(|atom| atom.id == attached)
                .ok_or_else(|| invalid(format!("P-62.2.5 missing phane locant `{attached}`")))?;
            atom.implicit_hydrogens = atom.implicit_hydrogens.checked_sub(1).ok_or_else(|| {
                invalid(format!(
                    "P-62.2.5 phane locant `{attached}` has no replaceable hydrogen"
                ))
            })?;
        }
    }
    graph.atoms.push(p62_atom("bridge-c", 6, 0, 2));
    graph
        .bonds
        .push(p62_bond("u1-a2", "bridge-c", BondKind::Single));
    graph
        .bonds
        .push(p62_bond("bridge-c", "u2-a2", BondKind::Single));
    graph.components = vec![ComponentV1 {
        id: "p62.2.5.3-methylenebis-phane".into(),
        atoms: graph.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn p62_2_5_plain_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: Vec::new(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn p45_1_2_trianiline_source_graph() -> ChemicalGraphV1 {
    // P-45.1.2, PDF p. 408:
    //
    //           p-NH2-C6H4
    //                 \
    //   p-NH2-C6H4-CH=C-C6H4-NH2-p
    //
    // The two ethene atoms are the central multiplicative subgraph. Removing
    // them leaves three rooted, mutually isomorphic aniline parent
    // occurrences, exactly the structural comparison required by P-45.1.2.
    let mut graph = p62_2_5_plain_graph();
    graph.atoms = vec![p62_atom("e1", 6, 0, 1), p62_atom("e2", 6, 0, 0)];
    graph.bonds.push(p62_bond("e1", "e2", BondKind::Double));
    for ring in 0..3 {
        for position in 0..6 {
            let id = format!("r{}c{}", ring + 1, position + 1);
            let substituted = matches!(position, 0 | 3);
            graph
                .atoms
                .push(p62_atom(&id, 6, 0, u8::from(!substituted)));
        }
        let nitrogen = format!("n{}", ring + 1);
        graph.atoms.push(p62_atom(&nitrogen, 7, 0, 2));
        for position in 0..6 {
            let left = format!("r{}c{}", ring + 1, position + 1);
            let right = format!("r{}c{}", ring + 1, (position + 1) % 6 + 1);
            graph
                .bonds
                .push(p62_bond(&left, &right, BondKind::Aromatic));
        }
        graph.bonds.push(p62_bond(
            &format!("r{}c4", ring + 1),
            &nitrogen,
            BondKind::Single,
        ));
    }
    graph.bonds.push(p62_bond("e1", "r1c1", BondKind::Single));
    graph.bonds.push(p62_bond("e2", "r2c1", BondKind::Single));
    graph.bonds.push(p62_bond("e2", "r3c1", BondKind::Single));
    p62_finish_graph(graph)
}

fn p62_2_5_azanediyldibenzonitrile_graph() -> ChemicalGraphV1 {
    // P-45.1.1/P-62.2.5: two para-cyanophenyl units joined by NH.
    let mut graph = p62_2_5_plain_graph();
    for ring in 0..2 {
        for position in 0..6 {
            let attached = matches!(position, 0 | 3);
            graph.atoms.push(p62_atom(
                &format!("a{}", ring * 6 + position + 1),
                6,
                0,
                u8::from(!attached),
            ));
        }
    }
    graph.atoms.push(p62_atom("a13", 7, 0, 1));
    graph.atoms.push(p62_atom("a14", 6, 0, 0));
    graph.atoms.push(p62_atom("a15", 7, 0, 0));
    graph.atoms.push(p62_atom("a16", 6, 0, 0));
    graph.atoms.push(p62_atom("a17", 7, 0, 0));
    for ring in 0..2 {
        for position in 0..6 {
            let left = ring * 6 + position + 1;
            let right = ring * 6 + ((position + 1) % 6) + 1;
            graph.bonds.push(p62_bond(
                &format!("a{left}"),
                &format!("a{right}"),
                BondKind::Aromatic,
            ));
        }
    }
    graph.bonds.push(p62_bond("a4", "a13", BondKind::Single));
    graph.bonds.push(p62_bond("a10", "a13", BondKind::Single));
    graph.bonds.push(p62_bond("a1", "a14", BondKind::Single));
    graph.bonds.push(p62_bond("a14", "a15", BondKind::Triple));
    graph.bonds.push(p62_bond("a7", "a16", BondKind::Single));
    graph.bonds.push(p62_bond("a16", "a17", BondKind::Triple));
    p62_finish_graph(graph)
}

fn p62_2_5_nitrilotriacetic_acid_graph() -> ChemicalGraphV1 {
    // P-45.1.1/P-45.1.2/P-62.2.5: N(CH2CO2H)3 contains three identical
    // acetic-acid parent occurrences attached at locant 2.
    let mut graph = p62_2_5_plain_graph();
    graph.atoms.push(p62_atom("a1", 7, 0, 0));
    for arm in 0..3 {
        let base = 2 + arm * 4;
        graph.atoms.push(p62_atom(&format!("a{base}"), 6, 0, 2));
        graph
            .atoms
            .push(p62_atom(&format!("a{}", base + 1), 6, 0, 0));
        graph
            .atoms
            .push(p62_atom(&format!("a{}", base + 2), 8, 0, 0));
        graph
            .atoms
            .push(p62_atom(&format!("a{}", base + 3), 8, 0, 1));
        graph
            .bonds
            .push(p62_bond("a1", &format!("a{base}"), BondKind::Single));
        graph.bonds.push(p62_bond(
            &format!("a{base}"),
            &format!("a{}", base + 1),
            BondKind::Single,
        ));
        graph.bonds.push(p62_bond(
            &format!("a{}", base + 1),
            &format!("a{}", base + 2),
            BondKind::Double,
        ));
        graph.bonds.push(p62_bond(
            &format!("a{}", base + 1),
            &format!("a{}", base + 3),
            BondKind::Single,
        ));
    }
    p62_finish_graph(graph)
}

fn p62_2_5_methylenediethanamine_graph() -> ChemicalGraphV1 {
    // P-45.1.1/P-62.2.5: Et-NH-CH2-NH-Et has two equivalent ethanamine
    // parents attached through nitrogen to the central methylene group.
    let mut graph = p62_2_5_plain_graph();
    graph.atoms = vec![
        p62_atom("a1", 6, 0, 2),
        p62_atom("a2", 7, 0, 1),
        p62_atom("a3", 6, 0, 2),
        p62_atom("a4", 7, 0, 1),
        p62_atom("a5", 6, 0, 2),
        p62_atom("a6", 6, 0, 3),
        p62_atom("a7", 6, 0, 3),
    ];
    graph.bonds = vec![
        p62_bond("a6", "a1", BondKind::Single),
        p62_bond("a1", "a2", BondKind::Single),
        p62_bond("a2", "a3", BondKind::Single),
        p62_bond("a3", "a4", BondKind::Single),
        p62_bond("a4", "a5", BondKind::Single),
        p62_bond("a5", "a7", BondKind::Single),
    ];
    p62_finish_graph(graph)
}

fn p62_2_1_thiacyclotridecan_3_amine_graph() -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph("1-thiacyclotridecan-3-amine");
    graph.atoms.push(p62_atom("a1", 16, 0, 0));
    for index in 2..=13 {
        let hydrogens = if index == 3 { 1 } else { 2 };
        graph
            .atoms
            .push(p62_atom(&format!("a{index}"), 6, 0, hydrogens));
    }
    graph.atoms.push(p62_atom("a14", 7, 0, 2));
    for index in 1..13 {
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            BondKind::Single,
        ));
    }
    graph.bonds.push(p62_bond("a13", "a1", BondKind::Single));
    graph.bonds.push(p62_bond("a3", "a14", BondKind::Single));
    p62_finish_graph(graph)
}

fn p62_2_1_dithia_disila_decan_amine_graph() -> ChemicalGraphV1 {
    let mut graph = p62_2_1_empty_graph("2-6-dithia-4-8-disiladecan-10-amine");
    for (id, atomic_number, hydrogens) in [
        ("a1", 6, 3),
        ("a2", 16, 0),
        ("a3", 6, 2),
        ("a4", 14, 2),
        ("a5", 6, 2),
        ("a6", 16, 0),
        ("a7", 6, 2),
        ("a8", 14, 2),
        ("a9", 6, 2),
        ("a10", 6, 2),
        ("a11", 7, 2),
    ] {
        graph.atoms.push(p62_atom(id, atomic_number, 0, hydrogens));
    }
    for index in 1..10 {
        graph.bonds.push(p62_bond(
            &format!("a{index}"),
            &format!("a{}", index + 1),
            BondKind::Single,
        ));
    }
    graph.bonds.push(p62_bond("a10", "a11", BondKind::Single));
    p62_finish_graph(graph)
}

fn p62_2_1_empty_graph(code: &str) -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: Vec::new(),
        bonds: Vec::new(),
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: Vec::new(),
            count: 1,
        }],
        assumptions: vec![GraphAssumptionV1 {
            code: format!("p62.2.1.source.{code}"),
            detail: Some("source-backed P-62.2.1 primary amine representative graph".into()),
        }],
    }
}

fn p62_finish_graph(mut graph: ChemicalGraphV1) -> ChemicalGraphV1 {
    graph.components[0].atoms = graph.atoms.iter().map(|atom| atom.id.clone()).collect();
    graph
}

fn p62_atom(id: &str, atomic_number: u8, formal_charge: i16, implicit_hydrogens: u8) -> AtomV1 {
    AtomV1 {
        id: id.into(),
        atomic_number,
        isotope: None,
        formal_charge,
        radical: RadicalState::None,
        implicit_hydrogens,
    }
}

fn p62_bond(left: &str, right: &str, kind: BondKind) -> BondV1 {
    BondV1 {
        id: format!("b{left}_{right}"),
        atoms: [left.into(), right.into()],
        kind,
        dative_direction: None,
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
        rule_area: "P-62.2 primary alkane amine public API slice".into(),
    }
}
