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
    Ester,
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
use super::acid_replacement::{attach, remove_terminal};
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
        (true, Operation::Ester) => "hydrazonate",
        (false, Operation::Ester) => "imidate",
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
        Operation::Ester => ["imidate", "hydrazonate", "hydroximate"],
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

// P-65.1.5.1. A C-bound ChH and N-bound ChH are distinct slots.
// Reuse the imidic operation on a private oxide projection only after
// every nonoxygen chalcogen has been assigned to the same acid site.
const REPLACEMENTS:[(u8,&str);3]=[(16,"thio"),(34,"seleno"),(52,"telluro")];
fn replaced_acid(g:&ChemicalGraphV1,kind:NameKind)->Result<Option<NamingResult>,Error>{
    let mut reference=g.clone();
    let mut carbon=None;
    let mut n_site=None;
    let mut c_site=None;
    for atom in g.atoms.iter().filter(|a|matches!(a.atomic_number,16|34|52)){
        let edges=neighbors(g,&atom.id);
        let [(anchor,BondKind::Single)]=edges.as_slice() else{return Ok(None);};
        if atom.implicit_hydrogens!=1{return Ok(None);}
        let c=match anchor.atomic_number {
            6 if c_site.is_none()=>{c_site=Some(atom.atomic_number);*anchor},
            7 if n_site.is_none()&&anchor.implicit_hydrogens==0=>{
                n_site=Some(atom.atomic_number);
                let Some((c,_))=neighbors(g,&anchor.id).into_iter().find(|(a,k)|a.atomic_number==6&&*k==BondKind::Double) else{return Ok(None);};
                c
            }
            _=>return Ok(None),
        };
        if carbon.replace(&c.id).is_some_and(|prior|prior!=&c.id){return Ok(None);}
        reference.atoms.iter_mut().find(|a|a.id==atom.id).unwrap().atomic_number=8;
    }
    let Some(c)=carbon else{return Ok(None);};
    if !neighbors(&reference,c).iter().any(|(n,k)|*k==BondKind::Double&&terminal(&reference,n).is_some())
        || !neighbors(&reference,c).iter().any(|(o,k)|*k==BondKind::Single&&o.atomic_number==8&&o.implicit_hydrogens==1)
        ||reference.atoms.iter().filter(|a|a.atomic_number==7&&terminal(&reference,a).is_some()).count()!=1 {return Ok(None);}
    let Some(mut result)=name_acid(&reference,kind)? else{return Ok(None);};
    if let Some(z)=n_site {
        let Some(body)=result.name.strip_prefix("N-hydroxy") else{return Ok(None);};
        result.name=format!("N-{}{body}",super::plan::chalcogen_hydride(z));
    }
    if let Some(z)=c_site {
        let Some(head)=result.name.strip_suffix("ic acid").filter(|s|s.ends_with("imid")||s.ends_with("hydrazon")) else{return Ok(None);};
        let modifier=REPLACEMENTS.iter().find(|x|x.0==z).unwrap().1;
        result.name=format!("{head}o{modifier}ic acid");
    }
    result.decisions=vec![crate::RuleDecision{rule_id:"en.iupac2013.p65.1.5.combined-functional-replacement".into(),
        source_section:"P-65.1.5.1/P-65.1.3".into(),summary:"distinguished a carbon-bound chalcogen acid ending from the actual N-bound chalcogen substituent".into()}];
    Ok(Some(result))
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
                || !matches!(a.atomic_number, 6 | 7 | 8 | 9 | 16 | 17 | 34 | 35 | 52 | 53)
        })
        || !g.free_valence_topology().map_err(invalid)?.sites.is_empty()
    {
        return Ok(None);
    }
    if g.atoms.iter().any(|a|matches!(a.atomic_number,16|34|52)){return replaced_acid(g,kind);}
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
fn replaced_source(name:&str)->Result<Option<super::acid_replacement::Source>,Error>{
    let mut normalized=name.to_owned();
    let mut carbon=8;
    let mut nitrogen=8;
    for (z,modifier) in REPLACEMENTS {
        if let Some(head)=name.strip_suffix(&format!("o{modifier}ic acid"))
            .filter(|s|s.ends_with("imid")||s.ends_with("hydrazon")) {
            normalized=format!("{head}ic acid");carbon=z;
        }
    }
    for (z,_) in REPLACEMENTS {
        if let Some(body)=normalized.strip_prefix(&format!("N-{}",super::plan::chalcogen_hydride(z))) {
            normalized=format!("N-hydroxy{body}");nitrogen=z;
        }
    }
    if carbon==8&&nitrogen==8{return Ok(None);}
    let Some((p,k))=parse(&normalized,Operation::Acid)? else{return Ok(None);};
    let [(c,n)]=p.sites.as_slice() else{return Ok(None);};
    let mut g=p.fragment;
    g.set_free_valence_topology(FreeValenceTopologyV1{sites:vec![]}).map_err(invalid)?;
    if nitrogen!=8 {
        if k!=K::Hydroxyimino{return Ok(None);}
        let Some((o,_))=neighbors(&g,n).into_iter().find(|(a,b)|a.atomic_number==8&&*b==BondKind::Single) else{return Ok(None);};
        let id=o.id.clone();
        g.atoms.iter_mut().find(|a|a.id==id).unwrap().atomic_number=nitrogen;
    }
    let id=attach(&mut g,c,8);
    g.atoms.iter_mut().find(|a|a.id==id).unwrap().atomic_number=carbon;
    Ok(Some(super::acid_replacement::Source{graph:g,qualified:p.qualified,general:p.general}))
}

pub(crate) fn parse_acid(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, Error> {
    if let Some(source)=replaced_source(&input.name)? {
        return super::acid_replacement::finish(input,context,evidence,source,"P-65.1.5.1",name_acid);
    }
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
    super::acid_replacement::finish(
        input,
        context,
        evidence,
        super::acid_replacement::Source {
            graph: g,
            qualified,
            general,
        },
        "P-65.1.3",
        name_acid,
    )
}

pub(super) fn install_ligand(g: &mut ChemicalGraphV1, id: &str, kind: K) -> Result<(), Error> {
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
    let mut view = g.clone();
    if let Some(id) = child {
        remove_terminal(&mut view, id);
    }
    let atom = view.atoms.iter_mut().find(|a| a.id == nitrogen.id).unwrap();
    atom.atomic_number = 8;
    atom.implicit_hydrogens = 0;
    let Some(position) = super::acid_replacement::position(&view, acid, site)? else {
        return Ok(None);
    };
    let name = match position {
        super::acid_replacement::Position::Chain(n) => {
            let parts = match k {
                K::Imino => format!("{n}-hydroxy-{n}-imino"),
                K::Hydrazinylidene => format!("{n}-hydrazinylidene-{n}-hydroxy"),
                K::Hydroxyimino => format!("{n}-hydroxy-{n}-(hydroxyimino)"),
                _ => unreachable!(),
            };
            format!("{parts}{}anoic acid", super::plan::carbon_root(n)?)
        }
        super::acid_replacement::Position::Ring(index, parent) => {
            format!("{index}-({}){parent}", compound(k))
        }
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
    use super::acid_replacement::{Binding, PrefixSite, interpret};
    let Some(PrefixSite {
        graph: mut g,
        oxo: id,
        qualified,
        chain,
    }) = interpret(
        parent,
        site,
        if external {
            Binding::External
        } else {
            Binding::Incorporated
        },
    )?
    else {
        return Ok(None);
    };
    install_ligand(&mut g, &id, kind)?;
    Ok(Some((g, qualified, chain && external)))
}
