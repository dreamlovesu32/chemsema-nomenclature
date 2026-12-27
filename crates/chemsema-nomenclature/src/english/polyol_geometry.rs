//! P-92.2.1, P-92.4.1, P-93.4.2.1.1. Geometry of an internal
//! CH=CH in a mapped monoenoic acid arm. Both carbon ligands outrank H.
use super::*;

#[derive(Clone, Copy, Debug)]
pub(super) struct Descriptor {
    pub loc: usize,
    pub relation: DoubleBondRelationV1,
}
impl Descriptor {
    pub fn word(self, anion: &str) -> String {
        let letter = match self.relation {
            DoubleBondRelationV1::Together => 'Z',
            DoubleBondRelationV1::Opposite => 'E',
        };
        format!("({}{letter})-{anion}", self.loc)
    }
}

pub(super) fn split(word: &str) -> Result<Option<(Descriptor, &str)>, NamingFailure> {
    let Some((head, tail)) = word.strip_prefix('(').and_then(|s| s.split_once(")-")) else {
        return Ok(None);
    };
    let (digits, relation) = if let Some(d) = head.strip_suffix('Z') {
        (d, DoubleBondRelationV1::Together)
    } else if let Some(d) = head.strip_suffix('E') {
        (d, DoubleBondRelationV1::Opposite)
    } else {
        return Ok(None);
    };
    if !digits.bytes().all(|b| b.is_ascii_digit()) {
        return Ok(None);
    }
    let loc = digits
        .parse()
        .map_err(|_| invalid("invalid double bond stereolocant"))?;
    if !ordinary_locant_spelling(digits, loc) {
        return Err(invalid("invalid stereo locant spelling"));
    }
    Ok(Some((Descriptor { loc, relation }, tail)))
}

// Require both vinylic carbons to have exactly one hydrogen and one
// exterior carbon. The two flanking atoms are the high-priority references.
fn check(
    graph: &ChemicalGraphV1,
    ids: &[String],
    loc: usize,
) -> Result<(String, [String; 2]), NamingFailure> {
    if loc < 2 || loc >= ids.len().saturating_sub(1) {
        return Err(invalid("stereo locant outside internal acid double bond"));
    }
    let run = &ids[loc - 2..=loc + 1];
    for (i, id) in run.iter().enumerate() {
        if !graph.atoms.iter().any(|a| {
            a.id == *id && a.atomic_number == 6 && (i == 0 || i == 3 || a.implicit_hydrogens == 1)
        }) {
            return Err(pending(
                "double bond needs a full ligand ranking outside CH=CH",
            ));
        }
    }
    let mut center = None;
    for (i, pair) in run.windows(2).enumerate() {
        let expected = if i == 1 {
            BondKind::Double
        } else {
            BondKind::Single
        };
        let b = graph
            .bonds
            .iter()
            .find(|b| {
                b.kind == expected && b.atoms.contains(&pair[0]) && b.atoms.contains(&pair[1])
            })
            .ok_or_else(|| invalid("stereo descriptor does not bind its written double bond"))?;
        if i == 1 {
            center = Some(b);
        }
    }
    let b = center.ok_or_else(|| invalid("missing alkene bond"))?;
    let mut refs = [run[0].clone(), run[3].clone()];
    if b.atoms[0] != run[1] {
        refs.reverse();
    }
    Ok((b.id.clone(), refs))
}

pub(super) fn insert(
    g: &mut ChemicalGraphV1,
    carbons: usize,
    d: Descriptor,
) -> Result<(), NamingFailure> {
    let ids = g
        .atoms
        .iter()
        .take(carbons)
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    let (bond, [left_reference, right_reference]) = check(g, &ids, d.loc)?;
    g.stereo.push(StereoElementV1::DoubleBond {
        id: "acid-geometry".into(),
        bond,
        left_reference,
        right_reference,
        relation: d.relation,
    });
    g.validate().map_err(|m| invalid(&m))
}

pub(super) fn plan(g: &ChemicalGraphV1) -> Result<Option<AlcoholPolyesterPlan>, NamingFailure> {
    let [StereoElementV1::DoubleBond {
        bond,
        left_reference,
        right_reference,
        relation,
        ..
    }] = g.stereo.as_slice()
    else {
        return Ok(None);
    };
    let mut skeleton = g.clone();
    skeleton.stereo.clear();
    let Some(mut p) = plan_alcohol_polyester(&skeleton)? else {
        return Ok(None);
    };
    let db = g
        .bonds
        .iter()
        .find(|b| &b.id == bond)
        .ok_or_else(|| invalid("missing alkene"))?;
    let Some(arm) = p.arms.iter().find(|a| {
        db.atoms
            .iter()
            .all(|id| a.acyl.fragment().atoms.iter().any(|a| &a.id == id))
    }) else {
        return Err(pending("double bond outside mapped acid arms"));
    };
    let acid = arm.acyl.acid_reference_parent();
    let same = p
        .arms
        .iter()
        .filter(|a| a.acyl.carbon() != arm.acyl.carbon());
    for other in same {
        if same_rooted_component(
            arm.acyl.fragment(),
            arm.acyl.carbon(),
            other.acyl.fragment(),
            other.acyl.carbon(),
        )? {
            return Err(pending(
                "identical acid constitutions require joint stereochemical allocation",
            ));
        }
    }
    if acid.parent_family() != ParentFamily::UnsaturatedCarbonChain
        || arm
            .acyl
            .fragment()
            .bonds
            .iter()
            .any(|b| b.kind == BondKind::Triple)
        || !acid.suffix_operation_prefix_records().is_empty()
        || arm
            .acyl
            .fragment()
            .bonds
            .iter()
            .filter(|b| {
                b.kind == BondKind::Double
                    && b.atoms
                        .iter()
                        .all(|id| acid.numbering().iter().any(|n| &n.atom == id))
            })
            .count()
            != 1
    {
        return Err(pending(
            "acid geometry requires one unsubstituted chain alkene",
        ));
    }
    let ids = acid
        .numbering()
        .iter()
        .map(|n| n.atom.clone())
        .collect::<Vec<_>>();
    let loc = ids
        .windows(2)
        .position(|w| db.atoms.contains(&w[0]) && db.atoms.contains(&w[1]))
        .ok_or_else(|| pending("alkene outside numbered acid chain"))?
        + 1;
    let (_, refs) = check(g, &ids, loc)?;
    if !refs.contains(left_reference)
        || !refs.contains(right_reference)
        || left_reference == right_reference
    {
        return Err(pending(
            "alkene references require separate priority comparison",
        ));
    }
    p.geometry = Some((
        arm.acyl.carbon().to_owned(),
        Descriptor {
            loc,
            relation: *relation,
        },
    ));
    p.graph = g.clone();
    Ok(Some(p))
}
