//! P-65.1.3 and P-65.1.7.2.2. Hydroxy termination and an open
//! carbon valence share one imidic suffix operation and physical N sites.
use super::functional_acyl::{FunctionalAcylKind as K, MappedFunctionalAcyl, plan_functional_acyl};
use super::p65_acyl_classes::{ParsedCarboacyl, parse_mapped_carboacyl};
use super::plan::{GroupRole, ParentFamily as F, decision};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult,
    NamingFailure as Error, NamingLanguage, NamingResult, RuleSetId,
};
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Operation {
    Acid,
    Acyl,
}
fn invalid(m: impl Into<String>) -> Error {
    Error::InvalidInput { message: m.into() }
}
fn unsupported(m: &str) -> Error {
    Error::Unsupported {
        feature: m.into(),
        rule_area: "P-65.1.3/P-65.1.7".into(),
    }
}

fn neighbors<'a>(g: &'a ChemicalGraphV1, id: &str) -> Vec<(&'a AtomV1, BondKind)> {
    g.bonds
        .iter()
        .filter(|b| b.atoms.iter().any(|x| x == id))
        .filter_map(|b| {
            let other = b.atoms.iter().find(|x| *x != id)?;
            Some((g.atoms.iter().find(|a| a.id == *other)?, b.kind))
        })
        .collect()
}
// Only a terminal N ligand may be removed from the private oxide view.
pub(super) fn terminal<'a>(g: &'a ChemicalGraphV1, n: &AtomV1) -> Option<(K, Option<&'a str>)> {
    if n.atomic_number != 7 {
        return None;
    }
    let edges = neighbors(g, &n.id);
    if edges
        .iter()
        .filter(|(a, b)| a.atomic_number == 6 && *b == BondKind::Double)
        .count()
        != 1
    {
        return None;
    }
    if edges.len() == 1 && n.implicit_hydrogens == 1 {
        return Some((K::Imino, None));
    }
    if edges.len() != 2 || n.implicit_hydrogens != 0 {
        return None;
    }
    let (a, _) = edges.into_iter().find(|(_, b)| *b == BondKind::Single)?;
    if neighbors(g, &a.id).len() != 1 {
        return None;
    }
    let k = match (a.atomic_number, a.implicit_hydrogens) {
        (7, 2) => K::Hydrazinylidene,
        (8, 1) => K::Hydroxyimino,
        _ => return None,
    };
    Some((k, Some(&a.id)))
}
pub(super) fn remove_terminal(g: &mut ChemicalGraphV1, id: &str) {
    g.atoms.retain(|a| a.id != id);
    g.bonds.retain(|b| !b.atoms.iter().any(|x| x == id));
    g.components[0].atoms.retain(|x| x != id);
}
fn attach(g: &mut ChemicalGraphV1, root: &str, z: u8) {
    let id = (0..)
        .map(|i| format!("imidic-child-{i}"))
        .find(|id| g.atoms.iter().all(|a| a.id != *id))
        .unwrap();
    let bond = (0..)
        .map(|i| format!("imidic-link-{i}"))
        .find(|id| g.bonds.iter().all(|b| b.id != *id))
        .unwrap();
    g.atoms.push(AtomV1 {
        id: id.clone(),
        atomic_number: z,
        implicit_hydrogens: if z == 8 { 1 } else { 2 },
        formal_charge: 0,
        isotope: None,
        radical: RadicalState::None,
    });
    g.bonds.push(BondV1 {
        id: bond,
        atoms: [root.into(), id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    g.components[0].atoms.push(id);
}

fn n_prefix(k: K, sites: &[usize], family: F) -> Result<String, Error> {
    if k != K::Hydroxyimino {
        return Ok(String::new());
    }
    match sites {
        [_] => Ok("N-hydroxy".into()),
        [1, 4] if family == F::BenzeneParent => Ok("N1,N′4-dihydroxy".into()), // V3 p.580
        [1, n] if family == F::SaturatedCarbonChain => Ok(format!("N1,N{n}-dihydroxy")),
        _ => Err(unsupported(
            "multiple N-hydroxy locants outside reviewed carrier patterns",
        )),
    }
}
pub(super) fn word(p: &MappedFunctionalAcyl, op: Operation) -> Result<String, Error> {
    let parent = &p.base.parent;
    let k = p.kinds[0];
    let external = p
        .sites
        .iter()
        .all(|(c, _)| !parent.numbering().iter().any(|a| a.atom == *c));
    let mut locants = parent
        .groups()
        .iter()
        .filter(|g| g.role == GroupRole::PrincipalAcid)
        .map(|g| {
            parent
                .numbering()
                .iter()
                .position(|a| a.atom == g.parent_atom)
                .map(|i| i + 1)
                .ok_or_else(|| invalid("missing imidic carrier"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    locants.sort_unstable();
    let np = n_prefix(k, &locants, parent.parent_family())?;
    if !np.is_empty() && !parent.substituents().is_empty() {
        return Err(unsupported("joint N-hydroxy and carbon prefix citation"));
    }
    let hyd = k == K::Hydrazinylidene;
    let ending = match (hyd, op) {
        (true, Operation::Acid) => "hydrazonic acid",
        (true, Operation::Acyl) => "hydrazonoyl",
        (false, Operation::Acid) => "imidic acid",
        (false, Operation::Acyl) => "imidoyl",
    };
    let base = if external {
        parent
            .external_acid_operation(&format!("{}{ending}", if hyd { "carbo" } else { "carbox" }))?
    } else {
        let root = parent.carbon_parent_hydride_word()?;
        match locants.len() {
            1 if hyd => format!("{root}{ending}"),
            1 => format!(
                "{}{ending}",
                root.strip_suffix('e')
                    .ok_or_else(|| unsupported("imidic parent ending"))?
            ),
            2 => format!("{root}di{ending}"),
            _ => return Err(unsupported("mixed imidic parent sites")),
        }
    };
    Ok(format!(
        "{np}{}{base}",
        parent.suffix_operation_prefixes(false)?
    ))
}

// Bare acid stems, never complete functional replacement molecules.
const STEMS: &[(&str, &str)] = &[
    ("form", "methanoyl"),
    ("acet", "ethanoyl"),
    ("propion", "propanoyl"),
    ("butyr", "butanoyl"),
    ("acryl", "prop-2-enoyl"),
    ("benz", "benzenecarbonyl"),
    ("oxal", "ethanedioyl"),
    ("malon", "propanedioyl"),
    ("succin", "butanedioyl"),
    ("glutar", "pentanedioyl"),
    ("phthal", "benzene-1,2-dicarbonyl"),
    ("isophthal", "benzene-1,3-dicarbonyl"),
    ("terephthal", "benzene-1,4-dicarbonyl"),
];

pub(super) fn parse(name: &str, op: Operation) -> Result<Option<(ParsedCarboacyl, K)>, Error> {
    let endings = match op {
        Operation::Acid => ["imidic acid", "hydrazonic acid", "hydroximic acid"],
        Operation::Acyl => ["imidoyl", "hydrazonoyl", "hydroximoyl"],
    };
    let Some((mut stem, mut kind)) = endings
        .into_iter()
        .zip([K::Imino, K::Hydrazinylidene, K::Hydroxyimino])
        .find_map(|(suffix, k)| name.strip_suffix(suffix).map(|s| (s, k)))
    else {
        return Ok(None);
    };
    let mut general = kind == K::Hydroxyimino;
    let mut written = "";
    if kind == K::Imino && stem.starts_with('N') {
        if let Some(tail) = stem.strip_prefix("N-hydroxy") {
            written = "N-hydroxy";
            stem = tail;
        } else if let Some((head, tail)) = stem.split_once("-dihydroxy") {
            written = &stem[..head.len() + "-dihydroxy".len()];
            stem = tail;
        } else {
            return Ok(None);
        }
        kind = K::Hydroxyimino;
    }
    let basis = if name.ends_with(endings[0]) {
        stem
    } else {
        stem.strip_suffix('o').unwrap_or(stem)
    };
    let oxide = if let Some((_, w)) = STEMS
        .iter()
        .find(|(base, _)| *base == basis && (name.ends_with(endings[0]) || stem.ends_with('o')))
    {
        general = true;
        (*w).to_owned()
    } else if let Some(head) = stem.strip_suffix(if name.ends_with(endings[0]) {
        "carbox"
    } else {
        "carbo"
    }) {
        format!("{head}carbonyl")
    } else if let Some(head) = stem.strip_suffix("edi") {
        format!("{head}edioyl")
    } else if kind == K::Hydrazinylidene {
        let Some(head) = stem.strip_suffix('e') else {
            return Ok(None);
        };
        format!("{head}oyl")
    } else if general {
        let Some(head) = stem.strip_suffix('o') else {
            return Ok(None);
        };
        format!("{head}oyl")
    } else {
        format!("{stem}oyl")
    };
    // Functional replacement requires a real carbon-acid stem. In
    // particular a terminal part of a noncarbon suffix is not a parent.
    if oxide == "carbonyl" || oxide == "oyl" || oxide == "carbamoyl" {
        return Ok(None);
    }
    let Some(mut p) = parse_mapped_carboacyl(&oxide)? else {
        return Ok(None);
    };
    use super::organic_parser::{OrganicPrefixAst as B, OrganicPrincipalAst as A};
    let ast = &p.acid_ast;
    if ast
        .prefixes
        .iter()
        .any(|a| !matches!(a, B::Halogen { .. } | B::CarbonChild { .. }))
    {
        return Ok(None);
    }
    if !written.is_empty() {
        let sites = match &ast.principal {
            A::Polyacid { locants, .. } => locants.clone(),
            _ => vec![1],
        };
        if written != n_prefix(kind, &sites, ast.family)? {
            return Err(invalid("N-hydroxy positions disagree with imidic sites"));
        }
        if !ast.prefixes.is_empty() {
            return Err(unsupported("joint N-hydroxy and carbon prefix citation"));
        }
        p.compound = true;
    }
    // P-65.1.3.1.1/.2.1 and P-65.1.7.2.2: only the systematic
    // oxide equivalents of retained PIN parents introduce an incidental
    // General flag. Other retained roots and nonpreferred child methods
    // must not be promoted by replacing oxygen.
    let systematic_reference = matches!(
        oxide.as_str(),
        "methanoyl" | "ethanoyl" | "ethanedioyl" | "benzenecarbonyl"
    );
    p.general = general || (p.general && !systematic_reference);
    if kind == K::Hydroxyimino && general && !ast.prefixes.is_empty() {
        return Err(unsupported("substituted former hydroximic suffix"));
    }
    // The private acid has no substitutable N. Locant omission on that
    // reference cannot choose C over an actual imidic/hydrazonic N.
    if !ast.prefixes.is_empty() && !name.as_bytes()[0].is_ascii_digit() && ast.carbons <= 2 {
        p.qualified = false;
    }
    for (_, id) in &p.sites {
        install_ligand(&mut p.fragment, id, kind)?;
    }
    p.fragment.validate().map_err(invalid)?;
    Ok(Some((p, kind)))
}

pub(crate) fn name_acid(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, Error> {
    if !g.bonds.iter().any(|b| b.kind == BondKind::Double)
        || g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || !g.atoms.iter().any(|a| a.atomic_number == 7)
        || g.atoms.iter().any(|a| {
            a.formal_charge != 0
                || a.isotope.is_some()
                || a.radical != RadicalState::None
                || !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 17 | 35 | 53)
        })
        || !g.free_valence_topology().map_err(invalid)?.sites.is_empty()
    {
        return Ok(None);
    }
    let mut sites = Vec::new();
    let mut covered = std::collections::BTreeSet::new();
    let mut leaving = Vec::new();
    for n in g.atoms.iter().filter(|a| a.atomic_number == 7) {
        let Some((_, child)) = terminal(g, n) else {
            continue;
        };
        let Some((c, _)) = neighbors(g, &n.id)
            .into_iter()
            .find(|(_, b)| *b == BondKind::Double)
        else {
            continue;
        };
        let edges = neighbors(g, &c.id);
        let oh = edges
            .iter()
            .filter(|(a, b)| {
                a.atomic_number == 8
                    && a.implicit_hydrogens == 1
                    && *b == BondKind::Single
                    && neighbors(g, &a.id).len() == 1
            })
            .collect::<Vec<_>>();
        let [hydroxy] = oh.as_slice() else { continue };
        if !((c.implicit_hydrogens == 1 && edges.len() == 2)
            || (c.implicit_hydrogens == 0
                && edges.len() == 3
                && edges
                    .iter()
                    .any(|(a, b)| a.atomic_number == 6 && *b == BondKind::Single)))
        {
            continue;
        }
        covered.insert(n.id.as_str());
        covered.insert(hydroxy.0.id.as_str());
        if let Some(id) = child {
            covered.insert(id);
        }
        leaving.push(&hydroxy.0.id);
        sites.push(FreeValenceSiteV1 {
            atom: c.id.clone(),
            order: FreeValenceOrderV1::Single,
        });
    }
    if sites.is_empty() {
        return Ok(None);
    }
    if g.atoms
        .iter()
        .any(|a| matches!(a.atomic_number, 7 | 8) && !covered.contains(a.id.as_str()))
    {
        return if sites.len() == 1 {
            subordinate(g, &sites[0].atom)
        } else {
            Ok(None)
        };
    }
    let mut fragment = g.clone();
    for id in leaving {
        remove_terminal(&mut fragment, id);
    }
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 { sites })
        .map_err(invalid)?;
    let Some(p) = plan_functional_acyl(&fragment)? else {
        return Ok(None);
    };
    if p.mixed() {
        return Err(unsupported("mixed imidic suffix kinds"));
    }
    if kind == NameKind::Retained {
        return Err(unsupported(
            "retained parent does not imply retained imidic acid",
        ));
    }
    if let Some(issue) = p.preferred_issue() {
        return Err(issue);
    }
    let section = match p.kinds[0] {
        K::Imino => "P-65.1.3.1",
        K::Hydrazinylidene => "P-65.1.3.2",
        K::Hydroxyimino => "P-65.1.3.3",
        _ => return Ok(None),
    };
    let name = word(&p, Operation::Acid)?;
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![decision(
            section,
            "retained each actual imidic carbon, its OH and double-bond nitrogen ligand on the selected systematic parent",
        )],
        warnings: vec![],
    }))
}
pub(crate) fn parse_acid(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, Error> {
    let (g, qualified, general) = if let Some(a) = parse_subordinate(&input.name)? {
        a
    } else if let Some((p, _)) = parse(&input.name, Operation::Acid)? {
        let mut g = p.fragment;
        g.set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
            .map_err(invalid)?;
        for (c, _) in p.sites {
            attach(&mut g, &c, 8);
        }
        (g, p.qualified, p.general)
    } else {
        return Ok(None);
    };
    if context == Context::Substituent {
        return Err(unsupported("closed imidic acid requires molecular context"));
    }
    g.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&g)?;
    use super::general::NameDesignation as D;
    let selected = name_acid(&g, NameKind::Preferred)
        .and_then(|p| p.ok_or_else(|| unsupported("imidic parent selection unavailable")));
    let designation = if !qualified {
        None
    } else if general {
        Some(D::GeneralSystematic)
    } else if selected.is_ok() {
        Some(D::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-65.1.3",
    );
    proof.supplied.qualification_issue = selected.as_ref().err().cloned();
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = selected.map_or_else(
        |err| {
            (
                input.name.clone(),
                NameKind::Systematic,
                vec![],
                vec![format!("{err:?}")],
            )
        },
        |n| (n.name, n.kind, n.decisions, n.warnings),
    );
    Ok(Some(NameParseResult {
        graph: g,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}

fn install_ligand(g: &mut ChemicalGraphV1, id: &str, kind: K) -> Result<(), Error> {
    let n = g
        .atoms
        .iter_mut()
        .find(|a| a.id == id)
        .ok_or_else(|| invalid("missing oxide site"))?;
    n.atomic_number = 7;
    n.implicit_hydrogens = u8::from(kind == K::Imino);
    if kind != K::Imino {
        attach(g, id, if kind == K::Hydroxyimino { 8 } else { 7 });
    }
    Ok(())
}

// P-65.1.3.1.2/.2.2/.3.2. A carboxylic acid outranks the imidic
// site. On an unbranched chain the latter C is incorporated. On a ring
// the intact C(OH)=N unit is outside the selected suffix parent.
fn compound(k: K) -> &'static str {
    match k {
        K::Imino => "C-hydroxycarbonimidoyl",
        K::Hydrazinylidene => "C-hydroxycarbonohydrazonoyl",
        K::Hydroxyimino => "C,N-dihydroxycarbonimidoyl",
        _ => unreachable!(),
    }
}
fn subordinate(g: &ChemicalGraphV1, site: &str) -> Result<Option<NamingResult>, Error> {
    use crate::chemistry::{FunctionalOccurrence as Fact, functional_occurrences};
    let facts = functional_occurrences(g).map_err(invalid)?;
    let acids = facts
        .iter()
        .filter_map(|f| match f {
            Fact::Carboxyl { carbon, .. } => Some(carbon.clone()),
            _ => None,
        })
        .collect::<Vec<_>>();
    let [acid] = acids.as_slice() else {
        return Ok(None);
    };
    let Some((nitrogen, _)) = neighbors(g, site)
        .into_iter()
        .find(|(_, b)| *b == BondKind::Double)
    else {
        return Ok(None);
    };
    let Some((k, child)) = terminal(g, nitrogen) else {
        return Ok(None);
    };
    let carbons = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 6)
        .map(|a| a.id.clone())
        .collect::<std::collections::BTreeSet<_>>();
    if g.atoms.len() != carbons.len() + 4 + usize::from(child.is_some())
        || g.atoms
            .iter()
            .any(|a| !matches!(a.atomic_number, 6 | 7 | 8))
    {
        return Ok(None);
    }
    let n = carbons.len();
    let name = if let Some(path) = super::plan::chain(g, &carbons) {
        if n < 4
            || ![site, acid.as_str()]
                .iter()
                .all(|id| path[0] == *id || path[n - 1] == *id)
        {
            return Ok(None);
        }
        let root = super::plan::carbon_root(n)?;
        let parts = match k {
            K::Imino => format!("{n}-hydroxy-{n}-imino"),
            K::Hydrazinylidene => format!("{n}-hydrazinylidene-{n}-hydroxy"),
            K::Hydroxyimino => format!("{n}-hydroxy-{n}-(hydroxyimino)"),
            _ => unreachable!(),
        };
        format!("{parts}{root}anoic acid")
    } else {
        let mut view = g.clone();
        if let Some(id) = child {
            remove_terminal(&mut view, id);
        }
        let atom = view.atoms.iter_mut().find(|a| a.id == nitrogen.id).unwrap();
        atom.atomic_number = 8;
        atom.implicit_hydrogens = 0;
        let Some(plan) =
            super::plan::plan_acyl_reference(&view, &[acid.clone()].into_iter().collect())?
                .and_then(|p| p.structure)
        else {
            return Ok(None);
        };
        if !matches!(
            plan.parent_family(),
            F::BenzoicParent | F::SaturatedCarbonRing
        ) || plan.numbering().len() + 2 != n
        {
            return Ok(None);
        }
        let [group] = plan.substituents() else {
            return Ok(None);
        };
        if group.attachment_atom != site {
            return Ok(None);
        }
        let index = plan
            .numbering()
            .iter()
            .position(|a| a.atom == group.parent_atom)
            .ok_or_else(|| invalid("missing imidic prefix anchor"))?
            + 1;
        let parent = if plan.parent_family() == F::BenzoicParent {
            "benzoic acid".to_owned()
        } else {
            plan.external_acid_operation("carboxylic acid")?
        };
        format!("{index}-({}){parent}", compound(k))
    };
    let (section, clause) = match k {
        K::Imino => ("P-65.1.3.1", "P-65.1.3.1.2"),
        K::Hydrazinylidene => ("P-65.1.3.2", "P-65.1.3.2.2"),
        K::Hydroxyimino => ("P-65.1.3.3", "P-65.1.3.3.2"),
        _ => unreachable!(),
    };
    let mut trace = decision(
        section,
        "kept the actual carboxylic acid senior and located the subordinate imidic carbon on or outside the parent",
    );
    trace.source_section = clause.into();
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![trace],
        warnings: vec![],
    }))
}

fn parse_subordinate(name: &str) -> Result<Option<(ChemicalGraphV1, bool, bool)>, Error> {
    use super::organic_parser::{
        OrganicPrefixAst as B, OrganicPrincipalAst as A, interpret_suffix_parent_ast,
        parse_multiplicative_parent_ast,
    };
    if !name.ends_with("ic acid")
        || !name.contains("imino") && !name.contains("imidoyl") && !name.contains("hydraz")
    {
        return Ok(None);
    }
    let Some((first, tail)) = name.split_once('-') else {
        return Ok(None);
    };
    let Ok(site) = first.parse::<usize>() else {
        return Ok(None);
    };
    if site == 0 || first != site.to_string() {
        return Ok(None);
    }
    let mut token = None;
    for kind in [K::Imino, K::Hydrazinylidene, K::Hydroxyimino] {
        if let Some(parent) = tail.strip_prefix(&format!("({})", compound(kind))) {
            token = Some((kind, parent, true));
            break;
        }
        let (a, b) = match kind {
            K::Imino => ("hydroxy", "imino"),
            K::Hydrazinylidene => ("hydrazinylidene", "hydroxy"),
            K::Hydroxyimino => ("hydroxy", "(hydroxyimino)"),
            _ => unreachable!(),
        };
        if let Some(parent) = tail.strip_prefix(&format!("{a}-{site}-{b}")) {
            token = Some((kind, parent, false));
            break;
        }
    }
    let Some((kind, parent, external)) = token else {
        return Ok(None);
    };
    // The detached imidic group already occupies a carbon position.
    // Count that junction when qualifying the written suffix locant.
    let Some(mut ast) = parse_multiplicative_parent_ast(parent)? else {
        return Ok(None);
    };
    if !ast.prefixes.is_empty()
        || site > ast.carbons
        || !matches!(&ast.principal, A::Acid | A::Polyacid { external: true, .. })
    {
        return Ok(None);
    }
    let chain = ast.family == F::SaturatedCarbonChain;
    let mut qualified = !ast.general_form && !ast.unqualified_syntax;
    if chain {
        if site != ast.carbons || site < if external { 3 } else { 4 } {
            return Ok(None);
        }
    } else if external && matches!(ast.family, F::BenzoicParent | F::SaturatedCarbonRing) {
        if ast.family == F::SaturatedCarbonRing
            && !matches!(&ast.principal,A::Polyacid{locants,..} if locants.as_slice()==[1])
        {
            return Ok(None);
        }
        qualified &= site <= ast.carbons / 2 + 1;
    } else {
        return Ok(None);
    }
    if external {
        ast.prefixes.push(B::Carboxy { locant: site });
    } else {
        ast.prefixes
            .extend([B::Hydroxy { locant: site }, B::Oxo { locant: site }]);
    }
    let (mut g, group) = interpret_suffix_parent_ast(&ast)?;
    let acid = match group {
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Acid { carbon, .. }) => carbon,
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Polyacid { sites })
            if sites.len() == 1 =>
        {
            sites[0].0.clone()
        }
        _ => return Ok(None),
    };
    let mut oxides = g
        .bonds
        .iter()
        .filter(|b| b.kind == BondKind::Double && !b.atoms.contains(&acid))
        .filter_map(|b| {
            b.atoms
                .iter()
                .find(|id| g.atoms.iter().any(|a| &a.id == *id && a.atomic_number == 8))
        });
    let id = oxides
        .next()
        .ok_or_else(|| invalid("missing subordinate double bond"))?
        .clone();
    if oxides.next().is_some() {
        return Err(invalid("ambiguous imidic binding"));
    }
    install_ligand(&mut g, &id, kind)?;
    Ok(Some((g, qualified, chain && external)))
}
