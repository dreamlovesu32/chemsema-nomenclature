//! Open O and NH prefixes. P-65.1.7.2.4, P-65.6.3.2.3 and P-66.1.1.4.3.
use super::{
    amine_parser::AmineNSubstituentAst,
    carbon_radical::LEGACY_WARNING,
    functional_acyl,
    general::NameDesignation as D,
    plan::{self, SubstituentAttachment, SubstituentStructure, amido_prefix, ester_prefix},
};
use crate::{graph::*, *};
fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.1.7/P-65.6.3.2.3/P-66.1.1.4.3".into(),
    }
}
pub(crate) fn name(
    g: &ChemicalGraphV1,
    kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    let free = g.free_valence_topology().map_err(invalid)?;
    let [site] = free.sites.as_slice() else {
        return Ok(None);
    };
    if site.order != FreeValenceOrderV1::Single
        || g.components.len() != 1
        || g.components[0].count != 1
        || !g.stereo.is_empty()
        || g.atoms.iter().any(|a| {
            a.isotope.is_some()
                || a.formal_charge != 0
                || a.radical != RadicalState::None
                    && (a.id != site.atom || a.radical != RadicalState::Doublet)
        })
    {
        return Ok(None);
    }
    let port = g.atoms.iter().find(|a| a.id == site.atom).unwrap();
    let z = port.atomic_number;
    if !matches!((z, port.implicit_hydrogens), (8, 0) | (7, 1)) {
        return Ok(None);
    }
    let mut bonds = g.bonds.iter().filter(|b| b.atoms.contains(&port.id));
    let Some(link) = bonds.next() else {
        return Ok(None);
    };
    if bonds.next().is_some() || link.kind != BondKind::Single {
        return Ok(None);
    }
    let carbon = link.atoms.iter().find(|id| **id != port.id).unwrap();
    if !g
        .atoms
        .iter()
        .any(|a| &a.id == carbon && a.atomic_number == 6)
        || !g.bonds.iter().any(|b| {
            b.kind == BondKind::Double
                && b.atoms.contains(carbon)
                && b.atoms
                    .iter()
                    .any(|id| g.atoms.iter().any(|a| a.id == *id && a.atomic_number == 8))
        })
    {
        return Ok(None);
    }
    let ids = g
        .atoms
        .iter()
        .filter(|a| a.id != port.id)
        .map(|a| a.id.clone())
        .collect();
    let Some(acyl) = functional_acyl::plan_acyl_substituent(g, carbon, &ids)? else {
        return Ok(None);
    };
    if kind == NameKind::Retained {
        return Err(unsupported(
            "an acyl root does not establish retained status of a linked prefix",
        ));
    }
    let rule = if acyl.is_oxalo() {
        "P-65.1.7.2.4"
    } else if z == 7 {
        "P-66.1.1.4.3"
    } else if acyl.fragment().atoms.len() == 2 {
        "P-65.1.8.3"
    } else {
        "P-65.6.3.2.3"
    };
    let child = SubstituentAttachment {
        parent_atom: port.id.clone(),
        attachment_atom: carbon.clone(),
        structure: SubstituentStructure::Acyl {
            plan: Box::new(acyl),
        },
    };
    let name = if z == 8 {
        plan::chalcogen_residue::render(z, &child)?
    } else {
        amido_prefix::word(&[child])?.ok_or_else(|| unsupported("missing amido parent"))?
    };
    let mut d = plan::decision(
        match rule {
            "P-65.1.7.2.4" => "P-65.1.7.2",
            "P-65.1.8.3" => "P-65.1.8",
            _ => rule,
        },
        "retained the open heteroatom and selected the mapped acyl on the opposite side of its single bond",
    );
    d.source_section = rule.into();
    let warnings = if port.radical == RadicalState::Doublet {
        vec![LEGACY_WARNING.into()]
    } else {
        vec![]
    };
    Ok(Some(NamingResult {
        name,
        kind: NameKind::Preferred,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![d],
        warnings,
    }))
}
struct CarrierSource {
    graph: ChemicalGraphV1,
    carbon: String,
    element: u8,
    qualified: bool,
    general: bool,
}
fn read(word: &str) -> Result<Option<CarrierSource>, NamingFailure> {
    if !word.ends_with("oxy") && !word.ends_with("amido") && !word.ends_with("amino") {
        return Ok(None);
    }
    // The outer marks belong to the containing parent. Supply a virtual
    // frame only for reading the complete attachment as one unit.
    let (open, close) = plan::derived_residue_marks(word);
    let framed = format!("{open}{word}{close}");
    if word.ends_with("oxy") {
        let Some(p) = ester_prefix::parse_token(&framed, true)? else {
            return Ok(None);
        };
        let ester_prefix::SourceUnit::Acyloxy(a) = p.unit else {
            return Ok(None);
        };
        if p.count != 1 || !p.tail.is_empty() {
            return Ok(None);
        }
        if let Some(e) = a.source_issue {
            return Err(e);
        }
        let r = a.reference;
        return Ok(Some(CarrierSource {
            graph: r.fragment,
            carbon: r.sites[0].0.clone(),
            element: 8,
            qualified: p.qualified,
            general: p.general,
        }));
    }
    let parsed = if word.ends_with("amido") {
        // A substituted amido parent is framed only inside a larger
        // name. Its internal locants remain part of this standalone unit.
        match amido_prefix::parse_token(word, false)? {
            Some(p) if p.syntax_qualified && p.tail.is_empty() => Some(p),
            other => amido_prefix::parse_token(&framed, false)?.or(other),
        }
    } else if word.ends_with("amino") {
        super::amine_parser::amino_prefix_token(&framed, false)?
    } else {
        return Ok(None);
    };
    let Some(p) = parsed else { return Ok(None) };
    if p.count != 1 || !p.tail.is_empty() {
        return Ok(None);
    }
    let [AmineNSubstituentAst::Acyl { acid }] = p.children.as_slice() else {
        return Ok(None);
    };
    let (graph, carbon) = amido_prefix::acyl_graph(acid)?;
    Ok(Some(CarrierSource {
        graph,
        carbon,
        element: 7,
        qualified: p.syntax_qualified,
        general: p.general_form,
    }))
}
pub(crate) fn parse(
    input: &NameInput,
    context: NameInterpretationContext,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    if input.name.contains(char::is_whitespace) {
        return Ok(None);
    }
    let Some(CarrierSource {
        mut graph,
        carbon,
        element,
        qualified,
        general,
    }) = read(&input.name)?
    else {
        return Ok(None);
    };
    if context == NameInterpretationContext::Molecular {
        return Err(unsupported(
            "an open ester or amide prefix is not a molecular radical",
        ));
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
        .map_err(invalid)?;
    let atom = super::acid_replacement::attach(&mut graph, &carbon, element);
    let a = graph.atoms.iter_mut().find(|a| a.id == atom).unwrap();
    a.implicit_hydrogens -= 1;
    if context == NameInterpretationContext::Legacy {
        a.radical = RadicalState::Doublet;
    }
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    let selected = name(&graph, NameKind::Preferred)
        .and_then(|v| v.ok_or_else(|| unsupported("unresolved acyl carrier")));
    let designation = if !qualified {
        None
    } else if general {
        Some(D::GeneralSystematic)
    } else if selected.as_ref().is_ok_and(|n| n.name == input.name) {
        Some(D::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-65.1.7/P-65.6.3.2.3/P-66.1.1.4.3",
    );
    proof.supplied.qualification_issue = selected.as_ref().err().cloned();
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, warnings) = selected.map_or_else(
        |e| {
            (
                input.name.clone(),
                NameKind::Systematic,
                vec![],
                vec![format!("{e:?}")],
            )
        },
        |n| (n.name, n.kind, n.decisions, n.warnings),
    );
    Ok(Some(NameParseResult {
        graph,
        canonical_name,
        kind,
        decisions,
        warnings,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
    }))
}
