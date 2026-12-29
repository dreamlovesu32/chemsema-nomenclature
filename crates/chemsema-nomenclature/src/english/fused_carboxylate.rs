//! P-25.3.3.1.1/P-65.6.3.2.3: ester suffix and sulfur ester
//! prefixes on the numbered naphthalene periphery.
use super::super::{naphthalene::numberings, organic_parser as parser, plan, rooted_residue};
use super::{
    ester_assembly::{EsterComponents, attach_fragments},
    *,
};

const RULE: &str = "P-65.6.3.2.3";
#[derive(Clone, Copy)]
enum SulfurPrefix {
    PhenoxyThio,
    PhenylsulfanylDioxo,
}
impl SulfurPrefix {
    fn word(self) -> &'static str {
        match self {
            Self::PhenoxyThio => "(phenoxysulfinothioyl)",
            Self::PhenylsulfanylDioxo => "[(phenylsulfanyl)sulfonyl]",
        }
    }
    // P-65.6.3.2.3, p.615: distinguish Ar-S(=S)-O-Ph from
    // Ar-S(=O)2-S-Ph. These are local operations, not parent identities.
    fn elements(self) -> (u8, u8, usize) {
        match self {
            Self::PhenoxyThio => (8, 16, 1),
            Self::PhenylsulfanylDioxo => (16, 8, 2),
        }
    }
}
const PREFIXES: [SulfurPrefix; 2] = [SulfurPrefix::PhenoxyThio, SulfurPrefix::PhenylsulfanylDioxo];

struct Assignment {
    organyl: SubstituentAttachment,
    suffix: usize,
    prefix: usize,
    sulfur: SulfurPrefix,
}
impl Assignment {
    fn render(&self) -> Result<NamingResult, NamingFailure> {
        let unit = plan::residue_branch_word(&self.organyl)?;
        let mut n = result(
            format!(
                "{unit} {}-{}naphthalene-{}-carboxylate",
                self.prefix,
                self.sulfur.word(),
                self.suffix
            ),
            NameKind::Preferred,
            RULE,
        );
        n.decisions.push(trace("P-25.3.3.1.1/P-14.4","numbered the eight nonfusion positions, minimizing the carboxylate locant before the sulfur prefix"));
        Ok(n)
    }
}
fn locate(paths: &[Vec<String>], carbon: &str, sulfur: &str) -> Option<(usize, usize)> {
    paths
        .iter()
        .filter_map(|p| {
            Some((
                1 + p.iter().position(|a| a == carbon)?,
                1 + p.iter().position(|a| a == sulfur)?,
            ))
        })
        .min()
}
fn assign(g: &ChemicalGraphV1) -> Result<Option<Assignment>, NamingFailure> {
    if !g.atoms.iter().any(|a| a.atomic_number == 16) || !closed(g) {
        return Ok(None);
    }
    let facts = crate::chemistry::functional_occurrences(g).map_err(|m| invalid(&m))?;
    let Some(parts) = EsterComponents::monoester(g, &facts)? else {
        return Ok(None);
    };
    let site = &parts.sites[0];
    if parts.components.len() != 2 || site.acid_component == site.alcohol_component {
        return Ok(None);
    }
    let mut alcohol = parts.components[site.alcohol_component].clone();
    alcohol.remove(&site.oxygen);
    let Some(organyl) = rooted_residue::carbon_child(g, &site.oxygen, &site.organyl, &alcohol, 0)?
    else {
        return Ok(None);
    };
    // P-29.3.2: only terminal unbranched alkyl words in this grammar.
    if !matches!(&organyl.structure,SubstituentStructure::Hydrocarbyl {atoms,branches,parent_multiple_bonds,order:FreeValenceOrderV1::Single}
        if branches.is_empty()&&parent_multiple_bonds.is_empty()&&atoms.len()==alcohol.len()&&(atoms.first()==Some(&site.organyl)||atoms.last()==Some(&site.organyl)))
    {
        return Ok(None);
    }
    let linked = |id: &str, z, k| {
        adjacent(g, id)
            .into_iter()
            .filter(|(a, b)| a.atomic_number == z && *b == k)
            .map(|(a, _)| a.id.clone())
            .collect::<Vec<_>>()
    };
    let c = linked(&site.carbon, 6, BondKind::Single);
    let [acid] = c.as_slice() else {
        return Ok(None);
    };
    let mut ring = parts.components[site.acid_component].clone();
    ring.remove(&site.carbon);
    ring.remove(&site.oxo);
    let centers = g
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 16 && adjacent(g, &a.id).len() >= 3)
        .collect::<Vec<_>>();
    let [center] = centers.as_slice() else {
        return Ok(None);
    };
    let s = &center.id;
    let parent = linked(s, 6, BondKind::Single);
    let [port] = parent.as_slice() else {
        return Ok(None);
    };
    let group = rooted_residue::component(g, s, port, &ring);
    ring.retain(|id| !group.contains(id));
    let Some((suffix, prefix)) = locate(&numberings(g, &ring), acid, port) else {
        return Ok(None);
    };
    if suffix == prefix || center.implicit_hydrogens != 0 {
        return Ok(None);
    }
    for sulfur in PREFIXES {
        let (bridge, terminal, count) = sulfur.elements();
        let bridges = linked(s, bridge, BondKind::Single);
        let [b] = bridges.as_slice() else {
            continue;
        };
        let ends = linked(s, terminal, BondKind::Double);
        if ends.len() != count
            || adjacent(g, s).len() != 2 + count
            || adjacent(g, b).len() != 2
            || ends.iter().any(|id| adjacent(g, id).len() != 1)
            || g.atoms
                .iter()
                .any(|a| (&a.id == b || ends.contains(&a.id)) && a.implicit_hydrogens != 0)
        {
            continue;
        }
        let roots = linked(b, 6, BondKind::Single);
        let [root] = roots.as_slice() else {
            continue;
        };
        let phenyl = rooted_residue::component(g, root, b, &group);
        if phenyl.len() != 6 || group.len() != 8 + count || !phenyl.is_disjoint(&ring) {
            continue;
        }
        let Some(child) = rooted_residue::carbon_child(g, b, root, &phenyl, 0)? else {
            continue;
        };
        if !matches!(
            child.structure,
            SubstituentStructure::Phenyl { .. }
                | SubstituentStructure::CarbonRing { aromatic: true, .. }
        ) {
            continue;
        }
        return Ok(Some(Assignment {
            organyl,
            suffix,
            prefix,
            sulfur,
        }));
    }
    Ok(None)
}
pub(crate) fn name(g: &ChemicalGraphV1) -> Result<Option<NamingResult>, NamingFailure> {
    assign(g)?.map(|p| p.render()).transpose()
}
// P-65.6.3.2.3: extend a typed residue at its open valence.
fn add(g: &mut ChemicalGraphV1, at: &str, z: u8, kind: BondKind) -> String {
    let id = format!("external-{}", g.atoms.len());
    g.atoms.push(AtomV1 {
        id: id.clone(),
        ..atom(0, z, 0)
    });
    g.bonds.push(BondV1 {
        id: format!("link-{id}"),
        atoms: [at.to_owned(), id.clone()],
        kind,
        dative_direction: None,
    });
    g.components[0].atoms.push(id.clone());
    id
}
pub(super) fn read(name: &str) -> Result<Option<OwnerSource>, NamingFailure> {
    let Some((unit, body)) = name.split_once(' ') else {
        return Ok(None);
    };
    let Some((left, right)) = body.split_once("naphthalene-") else {
        return Ok(None);
    };
    let Some(a) = right.strip_suffix("-carboxylate") else {
        return Ok(None);
    };
    let Some((b, word)) = left.split_once('-') else {
        return Ok(None);
    };
    let Some(sulfur) = PREFIXES.into_iter().find(|p| p.word() == word) else {
        return Ok(None);
    };
    let Some(child) = parser::parse_carbon_residue_word(unit)? else {
        return Ok(None);
    };
    if !matches!(&child.unit,parser::MononuclearSubstituentAst::Hydrocarbyl {attachment_locant:1,prefixes,parent_multiple_bonds,order:FreeValenceOrderV1::Single,..}
        if prefixes.is_empty()&&parent_multiple_bonds.is_empty())
    {
        return Ok(None);
    }
    let locant = |s: &str| {
        s.parse::<usize>()
            .ok()
            .filter(|n| (1..=8).contains(n))
            .ok_or_else(|| invalid("naphthalene attachment outside positions 1 to 8"))
    };
    let (acid, sub) = (locant(a)?, locant(b)?);
    if acid == sub {
        return Err(invalid("overlapping naphthalene ports"));
    }
    let mut base = super::super::p25_fused_parents::p25_component_graph("naphthalene")
        .map_err(|m| invalid(&m))?;
    // P-25.1.1/P-25.3.3: the retained naphthalene hydride is
    // fully aromatic. Standardize only this isolated source template,
    // before attaching any exocyclic bonds.
    for bond in &mut base.bonds {
        bond.kind = BondKind::Aromatic;
    }
    let paths = numberings(&base, &base.atoms.iter().map(|a| a.id.clone()).collect());
    let path = paths
        .first()
        .ok_or_else(|| invalid("naphthalene periphery unavailable"))?;
    let (c, s) = (&path[acid - 1], &path[sub - 1]);
    let qualified = child.syntax_qualified
        && ordinary_locant_spelling(a, acid)
        && ordinary_locant_spelling(b, sub)
        && locate(&paths, c, s) == Some((acid, sub));
    let (mut ester, r) = parser::carbon_child_ast_graph(&child.unit)?;
    let oxygen = add(&mut ester, &r, 8, BondKind::Single);
    let carbon = add(&mut ester, &oxygen, 6, BondKind::Single);
    add(&mut ester, &carbon, 8, BondKind::Double);
    let (mut prefix, p) =
        parser::carbon_child_ast_graph(&parser::MononuclearSubstituentAst::Phenyl)?;
    let (bridge, terminal, count) = sulfur.elements();
    let carrier = add(&mut prefix, &p, bridge, BondKind::Single);
    let center = add(&mut prefix, &carrier, 16, BondKind::Single);
    for _ in 0..count {
        add(&mut prefix, &center, terminal, BondKind::Double);
    }
    let graph = attach_fragments(
        &base,
        &[c, s],
        &[(ester, carbon), (prefix, center)],
        &[0, 1],
    )?;
    let selected =
        self::name(&graph)?.ok_or_else(|| failure("external ester assignment unresolved"));
    let designation = qualified.then_some(if child.general_form {
        D::GeneralSystematic
    } else {
        D::Preferred
    });
    Ok(Some(OwnerSource {
        family: EsterOwnerFamily::FusedCarboxylate,
        graph,
        construction: None,
        designation,
        selected,
        section: RULE,
    }))
}
