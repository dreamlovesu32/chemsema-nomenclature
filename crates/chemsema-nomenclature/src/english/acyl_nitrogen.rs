//! P-72.2.2.2.4/P-75.3.2: an actual N anion operation with a mapped acyl child.
use super::p65_acyl_classes::{MappedMonoacyl, parse_mapped_monoacyl, plan_mapped_monoacyl};
use crate::graph::*;
use crate::{
    NameInput, NameInterpretationContext as Context, NameKind, NameParseResult, NamingFailure,
    NamingLanguage, NamingResult, RuleSetId,
};

#[derive(Debug, Clone)]
pub struct AcylNitrogenPlan {
    graph: ChemicalGraphV1,
    nitrogen: String,
    acyl: MappedMonoacyl,
    radical: bool,
}
impl AcylNitrogenPlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn nitrogen(&self) -> &str {
        &self.nitrogen
    }
    pub fn nitrogen_sites(&self) -> &[String] {
        std::slice::from_ref(&self.nitrogen)
    }
    pub fn acyl_fragment(&self) -> &ChemicalGraphV1 {
        &self.acyl.fragment
    }
    pub fn acyl_carbon(&self) -> &str {
        &self.acyl.carbon
    }
    pub fn acyl_oxygen(&self) -> &str {
        &self.acyl.oxo
    }
    /// Private reference contains a synthetic OH; original child IDs stay mapped.
    pub fn acid_reference(&self) -> &super::plan::MappedNamePlan {
        &self.acyl.parent
    }
    pub fn radical_sites(&self) -> &[String] {
        if self.radical {
            std::slice::from_ref(&self.nitrogen)
        } else {
            &[]
        }
    }
    // P-103.1.1/.2.5: common short-chain amino-acyl retained profiles
    // also apply. Full preferred competition with that vocabulary is open;
    // preserve the verified P65 general construction without a silent PIN.
    pub fn pin_is_resolved(&self) -> bool {
        self.acyl.pin_is_resolved()
    }
    // P-72.2.2.2.4: amide anions use azanide, not an invented amidide.
    // P-75.3.2/P-71.2.1.2: radical subtraction adds yl to the ionic parent.
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if kind == NameKind::Retained {
            return Err(unsupported("no retained whole acyl/N-ion name established"));
        }
        if kind == NameKind::Preferred && !self.pin_is_resolved() {
            return Err(NamingFailure::Unresolved {message:"preferred common amino-acyl retained/systematic profile comparison remains unimplemented; complete general construction is available".into(),rule_area:"P-65.1.7/P-103.2.5 acyl profiles".into(),causes:vec![]});
        }
        let mut child = self.acyl.word()?;
        if self.acyl.is_compound() {
            // P-16.5.1.1/.4: enclose the actual compound child, not
            // a separate substituent on N. Nesting concerns final text only.
            let enclosure = if child.contains('[') {
                super::orthography::Enclosure::Curly
            } else if child.contains('(') {
                super::orthography::Enclosure::Square
            } else {
                super::orthography::Enclosure::Round
            };
            child = super::orthography::enclose(&child, enclosure).map_err(invalid)?;
        }
        let mut decisions = vec![
            super::plan::decision(
                "P-65.1.7.1",
                "used the actual mapped carbonyl attachment and private acid parent to construct the acyl child",
            ),
            super::plan::decision(
                if self.acyl.parent.parent_family() == super::plan::ParentFamily::BenzoicParent
                    || self.acyl.parent.numbering().len() <= 2
                {
                    "P-65.1.7.2"
                } else {
                    "P-65.1.7.4"
                },
                "selected the source-defined acyl stem of this actual mapped carboxylic parent",
            ),
            super::plan::decision(
                "P-72.2.2.2.4",
                "used an anionic N hydride parent for the actual amide charge site, retaining acyl connectivity",
            ),
        ];
        if self.radical {
            decisions.push(super::plan::decision("P-75.3.2","formed a radical ion on the actual N characteristic-group center using its anionic hydride parent"));
            decisions.push(super::plan::decision("P-71.2.1","subtracted a hydrogen atom at the mapped anionic N, independently of the acyl child"));
        }
        if self.acyl.is_compound() {
            decisions.push(super::plan::decision(
                "P-16.5.1",
                "enclosed the complete substituted acyl child on the mononuclear N parent",
            ));
        }
        Ok(NamingResult {
            name: format!(
                "{child}{}",
                if self.radical { "azanidyl" } else { "azanide" }
            ),
            kind: if self.pin_is_resolved() {
                NameKind::Preferred
            } else {
                NameKind::Systematic
            },
            language: NamingLanguage::English,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}

// P-72.2.2.2.4/P-75.3.2: ownership comes from the real N charge/spin/H
// and its carbonyl attachment, not an entire molecule or an input name.
pub fn plan_acyl_nitrogen(
    graph: &ChemicalGraphV1,
) -> Result<Option<AcylNitrogenPlan>, NamingFailure> {
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(graph)?;
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|a| a.isotope.is_some())
        || !graph
            .free_valence_topology()
            .map_err(invalid)?
            .sites
            .is_empty()
    {
        return Ok(None);
    }
    let charged = graph
        .atoms
        .iter()
        .filter(|a| a.formal_charge != 0)
        .collect::<Vec<_>>();
    let [nitrogen] = charged.as_slice() else {
        return Ok(None);
    };
    if nitrogen.atomic_number != 7 || nitrogen.formal_charge != -1 {
        return Ok(None);
    }
    let radical = match (&nitrogen.radical, nitrogen.implicit_hydrogens) {
        (RadicalState::None, 1) => false,
        (RadicalState::Doublet, 0) => true,
        _ => return Ok(None),
    };
    if graph
        .atoms
        .iter()
        .any(|a| a.id != nitrogen.id && a.radical != RadicalState::None)
    {
        return Ok(None);
    }
    let bonds = graph
        .bonds
        .iter()
        .filter(|b| b.atoms.contains(&nitrogen.id))
        .collect::<Vec<_>>();
    let [bond] = bonds.as_slice() else {
        return Ok(None);
    };
    if bond.kind != BondKind::Single {
        return Ok(None);
    }
    let carbon = bond.atoms.iter().find(|id| *id != &nitrogen.id).unwrap();
    let mut fragment = graph.clone();
    fragment.atoms.retain(|a| a.id != nitrogen.id);
    fragment.bonds.retain(|b| !b.atoms.contains(&nitrogen.id));
    fragment.components[0].atoms.retain(|a| a != &nitrogen.id);
    fragment
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: carbon.clone(),
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    let Some(acyl) = plan_mapped_monoacyl(&fragment)? else {
        return Ok(None);
    };
    Ok(Some(AcylNitrogenPlan {
        graph: graph.clone(),
        nitrogen: nitrogen.id.clone(),
        acyl,
        radical,
    }))
}

/// P-72.2.2.2.4/P-75.3.2: grammar operations, not atom-storage flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AcylNitrogenOperation {
    Anion,
    RadicalAnion,
}
impl AcylNitrogenOperation {
    pub fn is_radical(self) -> bool {
        self == Self::RadicalAnion
    }
}
/// Source acyl grammar and its N operation remain separate from optional PIN
/// selection. The acid AST is a formal construction reference, never the ion.
#[derive(Debug, Clone)]
pub struct AcylNitrogenAst {
    pub acid: super::organic_parser::OrganicNameAst,
    pub operation: AcylNitrogenOperation,
    pub syntax_qualified: bool,
    pub general_form: bool,
    pub general_use_proven: bool,
    pub preferred_profile_pending: bool,
}
/// Original actual atoms assigned by interpretation, before any component join.
#[derive(Debug, Clone)]
pub struct AcylNitrogenBindings {
    pub nitrogen: String,
    pub carbonyl_carbon: String,
    pub carbonyl_oxygen: String,
}
impl AcylNitrogenBindings {
    pub(crate) fn prefix_atoms(&mut self, prefix: &str) {
        for id in [
            &mut self.nitrogen,
            &mut self.carbonyl_carbon,
            &mut self.carbonyl_oxygen,
        ] {
            *id = format!("{prefix}{id}");
        }
    }
}
pub(crate) struct ParsedAcylNitrogen {
    pub graph: ChemicalGraphV1,
    pub ast: AcylNitrogenAst,
    pub bindings: AcylNitrogenBindings,
}
// P-65.1.7/P-72/P-75: a direct child AST and N operation construct
// real connectivity independently of the structure-to-name generator.
pub(crate) fn parse_direct(name: &str) -> Result<Option<ParsedAcylNitrogen>, NamingFailure> {
    // P-77: spaced complete-component constructions belong to the ionic
    // grammar, not a single acyl child on N.
    if name.chars().any(char::is_whitespace) {
        return Ok(None);
    }
    let Some((raw, radical)) = name
        .strip_suffix("azanidyl")
        .map(|s| (s, true))
        .or_else(|| name.strip_suffix("azanide").map(|s| (s, false)))
    else {
        return Ok(None);
    };
    let mut word = raw;
    let mut frame = None;
    for (open, close) in [('(', ')'), ('[', ']'), ('{', '}')] {
        if let Some(inner) = raw.strip_prefix(open).and_then(|s| s.strip_suffix(close)) {
            word = inner;
            frame = Some(open);
            break;
        }
    }
    // P-65.1.7/P-72.2.2.2.4: suffix azanide alone does not establish
    // an acyl group. Bare/alkyl N ions belong to other actual families.
    let acyl_word = word.ends_with("oyl")
        || word.ends_with("carbonyl")
        || ["formyl", "acetyl", "benzoyl", "propionyl", "butyryl"]
            .iter()
            .any(|end| word.ends_with(end))
        || super::functional::p65_1_7_acyl_group_rule(word).is_ok();
    if !acyl_word {
        return Ok(None);
    }
    super::orthography::validate_balanced_enclosures(word).map_err(invalid)?;
    // P-16.3.3/P-72.2.2.2.4: multiplication of a simple acyl
    // substituent belongs on this one N, not on complete ion instances.
    // Do not misclassify difluoroacetyl: its remaining child is substituted.
    for (split, _) in word.char_indices().skip(1) {
        if super::fundamentals::parse_basic_numerical_term(&word[..split]).is_ok_and(|n| n >= 2) {
            if let Ok(Some(child)) = parse_mapped_monoacyl(&word[split..]) {
                if !child.compound {
                    return Err(unsupported(
                        "multiple acyl attachments on one N need their own mapped N-substituent AST; not multiple anion components",
                    ));
                }
            }
        }
    }
    let Some(parsed) = parse_mapped_monoacyl(word)? else {
        return Err(unsupported(
            "acyl child is outside the shared mapped acid grammar",
        ));
    };
    let expected = if parsed.compound {
        Some(if word.contains('[') {
            '{'
        } else if word.contains('(') {
            '['
        } else {
            '('
        })
    } else {
        None
    };
    let qualified = parsed.qualified && frame == expected;
    let mut graph = parsed.fragment;
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 { sites: vec![] })
        .map_err(invalid)?;
    let fresh = |base: &str, ids: Vec<&str>| {
        (0..)
            .map(|i| format!("{base}{i}"))
            .find(|id| !ids.contains(&id.as_str()))
            .unwrap()
    };
    let nitrogen = fresh(
        "acyl-n-",
        graph.atoms.iter().map(|a| a.id.as_str()).collect(),
    );
    let bond = fresh(
        "acyl-n-bond-",
        graph.bonds.iter().map(|b| b.id.as_str()).collect(),
    );
    graph.atoms.push(AtomV1 {
        id: nitrogen.clone(),
        atomic_number: 7,
        isotope: None,
        formal_charge: -1,
        implicit_hydrogens: if radical { 0 } else { 1 },
        radical: if radical {
            RadicalState::Doublet
        } else {
            RadicalState::None
        },
    });
    graph.bonds.push(BondV1 {
        id: bond,
        atoms: [parsed.carbon.clone(), nitrogen.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms.push(nitrogen.clone());
    graph.validate().map_err(invalid)?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    // P-103.2.5 and P-65.1.7.5: preserve General permission for
    // reviewed ordinary monoacyl construction, but do not manufacture a
    // preferred designation for unresolved retained/mixed-acyl profiles.
    let mixed = parsed
        .acid_ast
        .prefixes
        .iter()
        .any(|p| matches!(p, super::organic_parser::OrganicPrefixAst::Carboxy { .. }));
    let common_amino = parsed.acid_ast.family == super::plan::ParentFamily::SaturatedCarbonChain
        && parsed.acid_ast.carbons <= 3
        && parsed.acid_ast.prefixes.iter().any(|p| {
            matches!(
                p,
                super::organic_parser::OrganicPrefixAst::Amino { .. }
                    | super::organic_parser::OrganicPrefixAst::SubstitutedAmino { .. }
            )
        });
    Ok(Some(ParsedAcylNitrogen {
        graph,
        ast: AcylNitrogenAst {
            acid: parsed.acid_ast,
            operation: if radical {
                AcylNitrogenOperation::RadicalAnion
            } else {
                AcylNitrogenOperation::Anion
            },
            syntax_qualified: qualified,
            general_form: parsed.general,
            general_use_proven: !mixed,
            preferred_profile_pending: mixed || common_amino,
        },
        bindings: AcylNitrogenBindings {
            nitrogen,
            carbonyl_carbon: parsed.carbon,
            carbonyl_oxygen: parsed.oxo,
        },
    }))
}

pub(crate) fn parse_public(
    input: &NameInput,
    context: Context,
    evidence: &mut Option<crate::name_analysis::NameEvidence>,
) -> Result<Option<NameParseResult>, NamingFailure> {
    let Some(parsed) = parse_direct(&input.name)? else {
        return Ok(None);
    };
    if context == Context::Substituent
        || (parsed.ast.operation.is_radical() && context == Context::Unspecified)
    {
        return Err(unsupported(
            "this acyl/N ion is a molecular species; radical input needs explicit Molecular context",
        ));
    }
    // P-12.4: a failed/unimplemented preferred analysis cannot erase
    // an independently interpreted actual child and N site.
    let (selected, pin_resolved) = match plan_acyl_nitrogen(&parsed.graph) {
        Ok(Some(plan)) => {
            let resolved = plan.pin_is_resolved();
            (
                // P-12.4/P-103.2.5: only the explicitly unresolved
                // amino-acyl profile selects the verified General method.
                // Never erase an unrelated preferred-analysis error.
                plan.render(if resolved {
                    NameKind::Preferred
                } else {
                    NameKind::Systematic
                }),
                resolved,
            )
        }
        Ok(None) => (
            Err(unsupported(
                "preferred mapped acyl-parent selection is not implemented for this interpreted structure",
            )),
            false,
        ),
        Err(error) => (Err(error), false),
    };
    let designation = if !parsed.ast.syntax_qualified {
        None
    } else if parsed.ast.general_form || (!pin_resolved && selected.is_ok()) {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else if pin_resolved && selected.is_ok() {
        Some(super::general::NameDesignation::Preferred)
    } else {
        None
    };
    let mut proof = crate::name_analysis::NameEvidence::from_selection(
        &input.name,
        designation,
        Some(false),
        &selected,
        "P-65.1.7/P-72.2.2.2.4/P-75.3.2",
    );
    if parsed.ast.syntax_qualified && parsed.ast.general_use_proven {
        proof.supplied.general_use = Some(true);
        if parsed.ast.preferred_profile_pending && !parsed.ast.general_form {
            proof.supplied.designation = None;
            proof.supplied.qualification_issue=Some(NamingFailure::Unresolved {
                message:"supplied acyl/N construction has established General use but preferred profile is unresolved".into(),
                rule_area:"P-65.1.7/P-103.2.5 source qualification".into(),causes:vec![]});
        }
    }
    // P-12.1/.4: actual selected General use survives unknown PIN status.
    if selected.is_ok() && !pin_resolved {
        proof.canonical.general_use=Some(true);
        proof.canonical.qualification_issue=Some(NamingFailure::Unresolved {
            message:"selected acyl/N General construction has unresolved preferred profile".into(),
            rule_area:"P-65.1.7/P-103.2.5 source qualification".into(),causes:vec![]});
    }
    proof.supplied.check(input.kind)?;
    *evidence = Some(proof);
    let (canonical_name, kind, decisions, mut warnings) = match selected {
        Ok(named) => (named.name, named.kind, named.decisions, named.warnings),
        Err(error) => (
            input.name.clone(),
            NameKind::Systematic,
            vec![super::plan::decision(
                if parsed.ast.operation.is_radical() {
                    "P-75.3.2"
                } else {
                    "P-72.2.2.2.4"
                },
                "directly interpreted the actual acyl attachment and N electronic state without selected PIN",
            )],
            vec![format!(
                "Canonical analysis unavailable: {error:?}; structure retained without a PIN claim"
            )],
        ),
    };
    if context == Context::Legacy && parsed.ast.operation.is_radical() {
        warnings.push("Legacy radical-ion interpretation selects a molecular role; explicit Molecular context is recommended".into());
    }
    Ok(Some(NameParseResult {
        graph: parsed.graph,
        canonical_name,
        kind,
        language: NamingLanguage::English,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings,
    }))
}
fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-65.1.7/P-72.2.2.2.4/P-75.3.2 mapped acyl N ions".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn neighboring_nitrogen_families_are_not_owned_by_an_acyl_suffix() {
        for name in [
            "azanide",
            "methylazanide",
            "methylazanidyl",
            "sodium acetylazanide",
        ] {
            assert!(parse_direct(name).unwrap().is_none(), "{name}");
        }
    }
}
