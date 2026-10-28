//! P-72/P-77 ionic components composed with the shared mapped organic kernel.
use super::plan::{MappedNamePlan, plan_organic_graph_for_ionic_site};
use crate::graph::{AtomV1, BondKind, BondV1, ChemicalGraphV1, ComponentV1, RadicalState};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

// P-65.6.2.1/P-77: lexical ionic parent vocabulary, never complete salt answers.
const CATIONS: &[(u8, i16, &str)] = &[
    (3, 1, "lithium"),
    (11, 1, "sodium"),
    (19, 1, "potassium"),
    (37, 1, "rubidium"),
    (55, 1, "caesium"),
    (12, 2, "magnesium"),
    (20, 2, "calcium"),
    (32, 4, "germanium"),
    (51, 3, "antimony"),
    (7, 1, "ammonium"),
];
// P-72/P-73: preserve the represented ionic site and its chemical role.
#[derive(Debug, Clone)]
enum IonicPrincipal {
    // P-65.1.5/P-72: original localized roles beside the private oxide parent.
    ChalcogenAcidAnion {site:super::chalcogen_acid::ChalcogenAcidAnionSite},
    OxygenAnion {
        oxygen: String,
        alcohol: bool,
    },
    PolyamineCation { nitrogens: Vec<String> },
    AmineCation {
        nitrogen: String,
        n_substituents: Vec<super::plan::SubstituentAttachment>,
        selection_steps:Vec<crate::rules::DecisionStep>,
    },
}
// P-77.1.1: atomic counterion vocabulary, independent of any organic molecule.
const HALIDE_ANIONS: &[(u8, &str)] = &[
    (9, "fluoride"),
    (17, "chloride"),
    (35, "bromide"),
    (53, "iodide"),
];
// P-77.1.1/P-67: real counteranion roles, separate from organic cation choice.
#[derive(Debug, Clone)]
pub enum InorganicCounteranion {
    Halide {
        atom: String,
        atomic_number: u8,
    },
    Sulfate {
        sulfur: String,
        oxo: Vec<String>,
        anionic: Vec<String>,
        hydroxy: Option<String>,
    },
}
impl InorganicCounteranion {
    pub fn word(&self) -> &'static str {
        match self {
            Self::Halide { atomic_number, .. } => {
                HALIDE_ANIONS
                    .iter()
                    .find(|&&(z, _)| z == *atomic_number)
                    .unwrap()
                    .1
            }
            Self::Sulfate {
                hydroxy: Some(_), ..
            } => "hydrogen sulfate",
            Self::Sulfate { hydroxy: None, .. } => "sulfate",
        }
    }
}

// P-72/P-77: each original component retains an independent mapped operation.
#[derive(Debug, Clone)]
struct OrganicIonicComponentPlan {
    precursor: MappedNamePlan,
    principal: IonicPrincipal,
}
impl OrganicIonicComponentPlan {
    fn is_acid(&self) -> bool {
        matches!(
            self.principal,
            IonicPrincipal::OxygenAnion { alcohol: false, .. }|IonicPrincipal::ChalcogenAcidAnion {..}
        )
    }
    // P-12.3/P-72.2.2.2/P-65.6.2.1: standalone retention belongs to
    // this actual component, not to a complete binary salt containing it.
    fn retained_standalone_result(&self) -> Result<Option<NamingResult>, NamingFailure> {
        let IonicPrincipal::OxygenAnion { oxygen, alcohol } = &self.principal else {
            return Ok(None);
        };
        let numbering = self.precursor.numbering();
        let retained_preferred = if *alcohol {
            self.precursor.retained_alkoxide_root(oxygen).is_some()
        } else {
            matches!(
                self.precursor.parent_family(),
                super::plan::ParentFamily::BenzoicParent
            ) || (1..=2).contains(&numbering.len())
        };
        if retained_preferred {
            let mut result = self.render(NameKind::Preferred)?;
            result.decisions.push(trace(
                "P-12.3",
                "kept the retained preferred identity of the standalone organic ion",
            ));
            return Ok(Some(result));
        }
        if *alcohol
            && numbering.len() == 3
            && self.precursor.substituents().is_empty()
            && self.precursor.groups().len() == 1
            && self.precursor.groups()[0].parent_atom == numbering[1].atom
        {
            // P-72.2.2.2.2: actual unsubstituted propan-2-O(-1), no
            // substitution of the general retained isopropoxide parent.
            let mut result = self.render(NameKind::Preferred)?;
            result.name = "isopropoxide".into();
            result.kind = NameKind::Retained;
            result.decisions.push(trace(
                "P-12.3",
                "selected the general retained standalone ion without claiming PIN status",
            ));
            return Ok(Some(result));
        }
        if !*alcohol && self.precursor.hydrogen_diacid_anion(true)?.is_some() {
            return self.render(NameKind::Retained).map(Some);
        }
        Ok(None)
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if let IonicPrincipal::ChalcogenAcidAnion {site}=&self.principal {
            return site.render(&self.precursor,kind);
        }
        // P-12.3/P-63.8: retained anion identity does not make the entire
        // binary salt a retained name; general alcohol suffix remains separate.
        if kind == NameKind::Retained && !self.is_acid() {
            return Err(unsupported("retained whole-salt name not established"));
        }
        if let IonicPrincipal::AmineCation {
            nitrogen,
            n_substituents,
            selection_steps,
        } = &self.principal
        {
            let mut result = self
                .precursor
                .render_aminium_with_substituents(nitrogen, n_substituents)?;
            result.decisions.extend(super::amine_plan::selection_decisions(selection_steps));
            if !n_substituents.is_empty() {
                result.decisions.push(trace("P-62.2.2.2", "selected the actual neutral amine parent by ring/chain rules; complete mapped N-child units join carbon prefixes before final realization"));
                result.decisions.push(trace(
                    "P-16.6.2",
                    "used typed N locants for the original N-child attachment bonds",
                ));
            }
            result.decisions.push(trace(
                "P-73.1.2.1",
                "formed aminium at the actual tetravalent cationic nitrogen on its mapped carbon parent",
            ));
            if self
                .precursor
                .groups()
                .iter()
                .any(|g| g.role == super::plan::GroupRole::AminoPrefix)
            {
                result.decisions.push(trace(
                    "P-77.1.2",
                    "kept unprotonated amino occurrences as prefixes in a partial polyamine salt",
                ));
            }
            return Ok(result);
        }
        if let IonicPrincipal::PolyamineCation { nitrogens }=&self.principal {
            let mut result=self.precursor.render_polyaminium(nitrogens)?;
            if self.precursor.groups().iter().any(|g|g.role==super::plan::GroupRole::AminoPrefix) {
                result.decisions.push(trace("P-77.1.2","kept remaining neutral amino groups as prefixes beside the actual cationic suffix set"));
            }
            return Ok(result);
        }
        let IonicPrincipal::OxygenAnion { oxygen, alcohol } = &self.principal else {
            unreachable!()
        };
        // P-63.8.1/.3/P-12.4: the current aromatic partial-polyol join
        // has no proved retained-versus-suffix parent choice. General source
        // construction survives; the neutral phenol word is not PIN evidence.
        let aromatic_polyol=*alcohol && self.precursor.parent_family()==super::plan::ParentFamily::PhenolParent
            && self.precursor.groups().iter().any(|g|g.role==super::plan::GroupRole::HydroxyPrefix);
        if aromatic_polyol && kind==NameKind::Preferred {
            return Err(NamingFailure::Unresolved {message:"preferred retained/suffix parent selection for this partial aromatic polyol salt remains unimplemented; General graph construction is preserved".into(),rule_area:"P-63.8.1/P-63.8.3".into(),causes:vec![]});
        }
        let hydrogen_word = if matches!(kind, NameKind::Systematic | NameKind::Retained) {
            self.precursor
                .hydrogen_diacid_anion(kind == NameKind::Retained)?
        } else {
            None
        };
        if kind == NameKind::Retained && hydrogen_word.is_none() {
            return Err(unsupported(
                "no reviewed retained general functionalized acid basis for this salt",
            ));
        }
        let hydrogen_method = hydrogen_word.is_some();
        let (word, mut decisions) = if let Some(word) = hydrogen_word {
            (word, self.precursor.render_oxygen_anion(oxygen, false)?.1)
        } else {
            self.precursor
                .render_oxygen_anion(oxygen, kind == NameKind::Systematic)?
        };
        // P-12.1: a system-constructed PIN does not become a general-only
        // name just because the request asked for systematic construction.
        let output_kind = if kind == NameKind::Systematic
            && !aromatic_polyol
            && self.precursor.render_oxygen_anion(oxygen, false)?.0 == word
        {
            NameKind::Preferred
        } else {
            kind
        };
        if *alcohol {
            decisions.push(trace("P-63.8.1","used the retained or systematic oxygen-anion suffix within its substitution boundary"));
            if self
                .precursor
                .groups()
                .iter()
                .any(|g| g.role == super::plan::GroupRole::HydroxyPrefix)
            {
                decisions.push(trace(
                    "P-63.8.3",
                    "gave the actual anionic oxygen suffix priority over remaining hydroxy groups",
                ));
                decisions.push(trace(
                    "P-77.2.2",
                    "named a partial polyol salt substitutively from its represented anion",
                ));
            }
        } else {
            if self
                .precursor
                .groups()
                .iter()
                .any(|g| g.role == super::plan::GroupRole::CarboxyPrefix)
            {
                decisions.push(trace("P-65.6.2.3.1",if hydrogen_method {"selected the general hydrogen-diacid method on an unmodified symmetric actual structure"} else {"kept actual free carboxy groups as mapped prefixes at the represented acid-anion suffix site"}));
                decisions.push(trace(
                    "P-77.3.2",
                    if hydrogen_method {"kept general hydrogen-salt wording distinct from the preferred known-site substitutive method"} else {"used substitutive naming for a known-site partial organic polyacid salt"},
                ));
            }
            decisions.push(trace(
                "P-65.6.1",
                "derived the anion suffix from the actual mapped acid parent",
            ));
        }
        decisions.push(trace(
            if *alcohol {
                "P-72.2.2.2.2"
            } else {
                "P-72.2.2.2.1.1"
            },
            "formed the anion from its actual deprotonated oxygen site and mapped parent",
        ));
        Ok(NamingResult {
            name: word,
            language: NamingLanguage::English,
            kind: output_kind,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: vec![],
        })
    }
}

#[derive(Debug, Clone)]
enum IonicComponentKind {
    AtomicCation { word: &'static str },
    Organic(OrganicIonicComponentPlan),
    Carbon(super::carbon_ion::CarbonIonPlan),
    CarbonRadicalIon(super::carbon_radical_ion::CarbonRadicalIonPlan),
    // P-72.2.2.2.4/P-75.3.2: original N electronic state and real acyl child.
    AcylNitrogen(super::acyl_nitrogen::AcylNitrogenPlan),
    InorganicAnion(InorganicCounteranion),
}
/// One actual original stored component, including its own parent/role maps.
/// Multiplicity is never expanded by deleting the original component identity.
#[derive(Debug, Clone)]
pub struct IonicComponentPlan {
    graph: ChemicalGraphV1,
    atoms: Vec<String>,
    count: u32,
    charge: i16,
    kind: IonicComponentKind,
}
impl IonicComponentPlan {
    pub fn atoms(&self) -> &[String] {
        &self.atoms
    }
    pub fn count(&self) -> u32 {
        self.count
    }
    pub fn charge(&self) -> i16 {
        self.charge
    }
    pub fn organic_plan(&self) -> Option<&MappedNamePlan> {
        match &self.kind {
            IonicComponentKind::Organic(p) => Some(&p.precursor),
            IonicComponentKind::AcylNitrogen(p) => Some(p.acid_reference()),
            IonicComponentKind::Carbon(p) => Some(p.parent()),
            IonicComponentKind::CarbonRadicalIon(p) => Some(p.ionic_parent().parent()),
            _ => None,
        }
    }
    /// P-72/P-73: actual original charged atom; the precursor has only a
    /// private formal H/charge reference and is not the authoritative ion.
    pub fn ionic_site(&self) -> Option<&str> {
        match &self.kind {
            IonicComponentKind::Organic(OrganicIonicComponentPlan {principal:IonicPrincipal::ChalcogenAcidAnion {site},..})=>Some(&site.single_chalcogen),
            IonicComponentKind::AcylNitrogen(p) => Some(p.nitrogen()),
            IonicComponentKind::Carbon(p) if p.sites().len() == 1 => Some(&p.sites()[0].atom),
            IonicComponentKind::CarbonRadicalIon(p) if p.ionic_parent().sites().len() == 1 => {
                Some(&p.ionic_parent().sites()[0].atom)
            }
            IonicComponentKind::Organic(OrganicIonicComponentPlan {
                principal: IonicPrincipal::OxygenAnion { oxygen, .. },
                ..
            }) => Some(oxygen),
            IonicComponentKind::Organic(OrganicIonicComponentPlan {
                principal: IonicPrincipal::AmineCation { nitrogen, .. },
                ..
            }) => Some(nitrogen),
            _ => None,
        }
    }
    /// P-72/P-73/P-74: all represented C charge sites, including net-zero species.
    pub fn carbon_ion_sites(&self) -> &[super::carbon_ion::CarbonIonSite] {
        match &self.kind {
            IonicComponentKind::Carbon(p) => p.sites(),
            IonicComponentKind::CarbonRadicalIon(p) => p.ionic_parent().sites(),
            _ => &[],
        }
    }
    /// P-75.2: actual molecular radical sites, independent of charge sites.
    pub fn radical_sites(&self) -> &[String] {
        match &self.kind {
            IonicComponentKind::CarbonRadicalIon(p) => p.radical_sites(),
            IonicComponentKind::AcylNitrogen(p) => p.radical_sites(),
            _ => &[],
        }
    }
    /// P-62.2.2: every original cation instance keeps its own N-C child maps.
    pub fn nitrogen_substituents(&self) -> &[super::plan::SubstituentAttachment] {
        match &self.kind {
            IonicComponentKind::Organic(OrganicIonicComponentPlan {
                principal: IonicPrincipal::AmineCation { n_substituents, .. },
                ..
            }) => n_substituents,
            _ => &[],
        }
    }
    /// P-65.1.5/P-72: original localized site, separate from the private oxide.
    pub fn chalcogen_acid_site(&self)->Option<&super::chalcogen_acid::ChalcogenAcidAnionSite> {
        match &self.kind {
            IonicComponentKind::Organic(OrganicIonicComponentPlan {principal:IonicPrincipal::ChalcogenAcidAnion {site},..})=>Some(site),
            _=>None,
        }
    }
    // P-72/P-73: expose every original N charge site; the legacy scalar
    // ionic_site view intentionally does not choose one from a polycation.
    pub fn nitrogen_ion_sites(&self) -> &[String] {
        match &self.kind {
            IonicComponentKind::AcylNitrogen(p) => p.nitrogen_sites(),
            IonicComponentKind::Organic(p) => match &p.principal {
                IonicPrincipal::AmineCation { nitrogen, .. } => std::slice::from_ref(nitrogen),
                IonicPrincipal::PolyamineCation { nitrogens } => nitrogens,
                _ => &[],
            },
            _ => &[],
        }
    }

    pub fn acyl_nitrogen(&self) -> Option<&super::acyl_nitrogen::AcylNitrogenPlan> {
        match &self.kind {IonicComponentKind::AcylNitrogen(p)=>Some(p),_=>None}
    }
    pub fn is_aminium(&self) -> bool {
        matches!(&self.kind,IonicComponentKind::Organic(p) if matches!(&p.principal,
            IonicPrincipal::AmineCation{..}|IonicPrincipal::PolyamineCation{..}))
    }
    // P-22.1.2/P-62/P-63/P-65/P-77: compare the actual complete ionic
    // species after the same validated benzene perception used by its parent.
    // Only a private comparison copy changes; H, charge, substitution and
    // all original instance mappings remain authoritative in self.graph.
    fn species_comparison_graph(&self) -> ChemicalGraphV1 {
        use super::plan::ParentFamily;
        let mut graph = self.graph.clone();
        let Some(parent) = self.organic_plan() else {
            return graph;
        };
        if !matches!(
            parent.parent_family(),
            ParentFamily::BenzeneParent
                | ParentFamily::AnilineParent
                | ParentFamily::PhenolParent
                | ParentFamily::BenzoicParent
        ) {
            return graph;
        }
        let atoms = parent
            .numbering()
            .iter()
            .map(|n| n.atom.clone())
            .collect::<std::collections::BTreeSet<_>>();
        let Some(start) = atoms.first() else {
            return graph;
        };
        // P-22.1.2: do not aromaticize any arbitrary six-atom selection.
        // The shared perception validates closure and alternating/all-aromatic
        // connectivity; the mapped family has already validated carbon/H.
        if super::plan::benzene_cycle(&graph, &atoms, start).is_none() {
            return graph;
        }
        for bond in &mut graph.bonds {
            if bond.atoms.iter().all(|id| atoms.contains(id)) {
                bond.kind = BondKind::Aromatic;
            }
        }
        graph
    }
    fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        match &self.kind {
            IonicComponentKind::Organic(p) => p.render(kind),
            IonicComponentKind::Carbon(p) => p.render(kind),
            IonicComponentKind::CarbonRadicalIon(p) => p.render(kind),
            IonicComponentKind::AcylNitrogen(p) => p.render(kind),
            IonicComponentKind::AtomicCation { word } => Ok(component_result(word, vec![])),
            IonicComponentKind::InorganicAnion(p) => Ok(component_result(p.word(), vec![])),
        }
    }
    // P-16.3/P-16.5: outer multiplicity is a property of the complete
    // chemical component; do not parse final punctuation to select chemistry.
    fn multiply(&self, word: &str, count: usize) -> Result<(String, &'static str), NamingFailure> {
        if count == 1 {
            return Ok((word.into(), ""));
        }
        use super::orthography::{
            MultiplicativeStyle, MultipliedComponent as M, multiplicative_style,
            multiply_component, requires_parentheses,
        };
        match &self.kind {
            // P-16/P-73: multi-component multiplication of these carbon
            // ions needs its own lexical collision profile, not an N rule.
            IonicComponentKind::AcylNitrogen(_) => {
                Ok((multiply_enclosed_component(word,count)?,"P-16.3.5"))
            }
            IonicComponentKind::Carbon(_) | IonicComponentKind::CarbonRadicalIon(_) => {
                Err(unsupported("multiplied carbon-ion component profile"))
            }
            IonicComponentKind::Organic(_) if self.charge > 0 => {
                Ok((multiply_enclosed_component(word, count)?, "P-16.3.5"))
            }
            IonicComponentKind::Organic(p) => {
                let class = if !p.precursor.substituents().is_empty() {
                    M::SubstitutedParentCompound
                } else if word.starts_with("dec") {
                    M::SimpleBeginningWithDec
                } else if super::alkane::MULTIPLIERS
                    .iter()
                    .filter(|p| !p.is_empty())
                    .any(|p| word.starts_with(p))
                {
                    M::SimpleBeginningWithMultiplicativePrefix
                } else if word.chars().any(|c| c.is_ascii_digit()) {
                    M::FunctionalizedParentWithLocants
                } else if word
                    .chars()
                    .any(|c| matches!(c, '(' | ')' | '[' | ']' | '{' | '}'))
                {
                    M::SimpleContainingBrackets
                } else {
                    M::RetainedOrSystematicComponent
                };
                let section = match multiplicative_style(class) {
                    MultiplicativeStyle::Complex => "P-16.3.5",
                    _ if requires_parentheses(class) => "P-16.3.4",
                    _ => "P-16.3.3",
                };
                Ok((
                    multiply_component(count, word, class).map_err(|m| invalid(&m))?,
                    section,
                ))
            }
            IonicComponentKind::AtomicCation { .. } => Ok((
                multiply_component(count, word, M::RetainedOrSystematicComponent)
                    .map_err(|m| invalid(&m))?,
                "P-16.3.3",
            )),
            IonicComponentKind::InorganicAnion(_) => {
                Ok((multiply_enclosed_component(word, count)?, "P-16.3.6"))
            }
        }
    }
}
fn component_result(word: &str, decisions: Vec<RuleDecision>) -> NamingResult {
    NamingResult {
        name: word.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: vec![],
    }
}
fn multiply_enclosed_component(word: &str, count: usize) -> Result<String, NamingFailure> {
    // P-16.3.5/P-16.5: keep all internal N-locants and enclosing domains.
    use super::orthography::{Enclosure, enclose};
    let prefix = super::fundamentals::complex_numerical_term(count).map_err(|m| invalid(&m))?;
    let enclosure = if word.contains('[') {
        Enclosure::Curly
    } else if word.contains('(') {
        Enclosure::Square
    } else {
        Enclosure::Round
    };
    Ok(format!(
        "{prefix}{}",
        enclose(word, enclosure).map_err(|m| invalid(&m))?
    ))
}
#[derive(Debug, Clone)]
struct IonicSpecies {
    members: Vec<usize>,
    count: usize,
}
#[derive(Debug, Clone)]
pub struct IonicNamePlan {
    graph: ChemicalGraphV1,
    components: Vec<IonicComponentPlan>,
    species: Vec<IonicSpecies>,
    cation_components: Vec<(Vec<String>, u32)>,
    anion_components: Vec<(Vec<String>, u32)>,
}
impl IonicNamePlan {
    pub fn graph(&self) -> &ChemicalGraphV1 {
        &self.graph
    }
    pub fn components(&self) -> &[IonicComponentPlan] {
        &self.components
    }
    pub fn cation_atoms(&self) -> &[String] {
        self.cation_components
            .first()
            .map(|(atoms, _)| atoms.as_slice())
            .unwrap_or(&[])
    }
    pub fn cation_components(&self) -> &[(Vec<String>, u32)] {
        &self.cation_components
    }
    pub fn anion_components(&self) -> &[(Vec<String>, u32)] {
        &self.anion_components
    }
    pub fn counteranion(&self) -> Option<&InorganicCounteranion> {
        self.components.iter().find_map(|p| match &p.kind {
            IonicComponentKind::InorganicAnion(a) => Some(a),
            _ => None,
        })
    }
    // Compatibility view: prefer the organic cation, otherwise the single
    // organic anion species. All actual maps are available via components().
    fn primary_organic(&self) -> Option<&OrganicIonicComponentPlan> {
        self.components
            .iter()
            .filter(|p| p.charge > 0)
            .chain(self.components.iter().filter(|p| p.charge < 0))
            .find_map(|p| match &p.kind {
                IonicComponentKind::Organic(x) => Some(x),
                _ => None,
            })
    }
    pub fn parent_numbering(&self) -> &[super::plan::AtomLocant] {
        self.primary_organic()
            .map(|p| p.precursor.numbering())
            .or_else(|| {
                self.components
                    .iter()
                    .find_map(|c| c.organic_plan())
                    .map(|p| p.numbering())
            })
            .unwrap_or(&[])
    }
    pub fn nitrogen_substituents(&self) -> &[super::plan::SubstituentAttachment] {
        match self.primary_organic().map(|p| &p.principal) {
            Some(IonicPrincipal::AmineCation { n_substituents, .. }) => n_substituents,
            _ => &[],
        }
    }
    pub fn functional_roles(&self) -> &[super::plan::GroupAssignment] {
        self.primary_organic()
            .map(|p| p.precursor.groups())
            .unwrap_or(&[])
    }
    pub(crate) fn is_acid(&self) -> bool {
        self.components
            .iter()
            .any(|p| matches!(&p.kind, IonicComponentKind::Organic(x) if x.is_acid()))
    }
    pub(crate) fn is_aminium(&self) -> bool {
        self.components.iter().any(IonicComponentPlan::is_aminium)
    }
    pub(crate) fn is_alcohol(&self) -> bool {
        self.components.iter().any(|p| {
            matches!(
                &p.kind,
                IonicComponentKind::Organic(OrganicIonicComponentPlan {
                    principal: IonicPrincipal::OxygenAnion { alcohol: true, .. },
                    ..
                })
            )
        })
    }
    /// P-12.4/P-77: explicit represented formula factor; never normalize
    /// the graph or its component instances while computing this information.
    pub fn represented_formula_factor(&self) -> usize {
        self.species.iter().fold(0usize, |mut a, s| {
            let mut b = s.count;
            while b != 0 {
                (a, b) = (b, a % b);
            }
            a
        })
    }

    /// P-77: applicable salt family. Source writing and repeated-formula
    /// PIN eligibility are checked separately; this is not a complete PIN proof.
    pub fn salt_pin_basis(&self) -> Option<&'static str> {
        if self.species.len() == 1 && self.species[0].count == 1 {
            // P-72/P-75: standalone ions use their own rules, not P-77.
            None
        } else if self.is_aminium() {
            Some("P-77.1.1")
        } else if self.is_acid() {
            Some("P-77.3.1")
        } else if self.is_alcohol() {
            Some("P-77.2.1")
        } else {
            None
        }
    }
    pub fn render(&self, kind: NameKind) -> Result<NamingResult, NamingFailure> {
        if self.represented_formula_factor()>1 && kind!=NameKind::Systematic {
            // P-12.4/P-77: repeated formula-unit PIN/retained selection is
            // not established by component words; do not silently reduce it.
            return Err(NamingFailure::Unresolved{message:"PIN/retained qualification for explicitly repeated formula units remains unimplemented; counts are preserved".into(),rule_area:"P-12.4/P-77 represented formula identity".into(),causes:vec![]});
        }
        if self.species.len() == 1 && self.species[0].count == 1 {
            let component = &self.components[self.species[0].members[0]];
            if kind == NameKind::Retained {
                if let IonicComponentKind::Organic(p) = &component.kind
                    && let Some(result) = p.retained_standalone_result()?
                {
                    return Ok(result);
                }
                return Err(unsupported(
                    "no reviewed retained standalone ion name in this component domain",
                ));
            }
            return component.render(kind);
        }
        if kind == NameKind::Retained && !self.is_acid() {
            return Err(unsupported("retained whole-salt name not established"));
        }
        // P-12.1/P-77: the reviewed binary rules have actual chemical
        // applicability domains. A carbon ion plus any counterion is not
        // automatically a salt of an organic base, alcohol or organic acid.
        if self.salt_pin_basis().is_none() {
            return Err(unsupported(
                "whole-salt naming qualification unresolved: component names alone do not establish an applicable binary naming rule",
            ));
        }
        let mut positive = self
            .species
            .iter()
            .filter(|s| self.components[s.members[0]].charge > 0)
            .collect::<Vec<_>>();
        let negative = self
            .species
            .iter()
            .filter(|s| self.components[s.members[0]].charge < 0)
            .collect::<Vec<_>>();
        // P-65.6.2.1: currently distinct simple atomic cations. Their names
        // have no locant/substituent domains; this is a citation rule, never
        // a parent-selection or arbitrary candidate-ranking fallback.
        if positive.len() > 1 {
            positive.sort_by_key(|s| match &self.components[s.members[0]].kind {
                IonicComponentKind::AtomicCation { word } => *word,
                _ => unreachable!(),
            });
        }
        let mut result = component_result("", vec![]);
        let mut words = Vec::new();
        for species in positive.iter().chain(negative.iter()) {
            let component = &self.components[species.members[0]];
            // Retained request belongs to the acid basis; a positive
            // organic component must still be selected by its real PIN rules.
            let request = match &component.kind {
                // P-75.2/P-12.4: a proved general component can be used
                // for an explicit general request; it cannot prove PIN.
                IonicComponentKind::CarbonRadicalIon(p)
                    if kind == NameKind::Systematic && !p.pin_is_resolved() =>
                {
                    NameKind::Systematic
                }
                _ if component.charge > 0 => NameKind::Preferred,
                _ => kind,
            };
            let named = component.render(request)?;
            if kind == NameKind::Preferred && named.kind != NameKind::Preferred {
                return Err(unsupported(
                    "a component lacks the requested PIN qualification",
                ));
            }
            if named.kind != NameKind::Preferred {
                result.kind = named.kind;
            }
            let (word, multiplicity_section) = component.multiply(&named.name, species.count)?;
            words.push(word);
            result.decisions.extend(named.decisions);
            result.warnings.extend(named.warnings);
            if species.count > 1 {
                result.decisions.push(trace(multiplicity_section, "realized the complete component multiplicity from original attributed-isomorphic components without reducing the formula unit"));
            }
        }
        result.name = words.join(" ");
        if self.represented_formula_factor()>1 {
            // P-16.3/P-77: explicit component multiplication is a General
            // representation here, not a proof of repeated-unit PIN status.
            result.kind=NameKind::Systematic;
            result.decisions.push(trace("P-16.3.5","preserved explicit complete-component coefficients without dividing the represented formula unit; General output only"));
        }
        if !positive.is_empty() && !negative.is_empty() {
            if self.is_aminium() {
                result.decisions.push(trace(
                    "P-62.6.1",
                    "used actual substitutive organic cation and separately named anion components",
                ));
                result.decisions.push(trace("P-77.1.1", "composed independently mapped organic cation and anion plans with exact charge-balanced counts"));
            }
            if self.is_acid() {
                result.decisions.push(trace("P-65.6.2.1", "cited the actual cation species alphabetically before the acid-derived anion with its represented multiplicity"));
                result.decisions.push(trace(
                    "P-77.3.1",
                    "composed the acid-derived anion with actual cation components",
                ));
            }
            if self.is_alcohol() {
                result.decisions.push(trace(
                    "P-77.2.1",
                    "composed the hydroxy-derived anion with actual cation components",
                ));
            }
        }
        Ok(result)
    }
}

fn trace(section: &str, summary: &str) -> RuleDecision {
    // Existing P72/P77 leaf identifiers are preserved by the rule registry.
    let registered = match section {
        "P-62.2.2.2" => "P-62.2.2",
        "P-72.2.2.2.1.1" => "P-72.2.2.2.1",
        "P-65.6.2.1" | "P-65.6.2.3.1" => "P-65.6.2",
        _ => section,
    };
    let rule = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|r| r.source_section == registered)
        .expect("reviewed ionic rule registered");
    RuleDecision {
        rule_id: rule.rule_id.into(),
        source_section: section.into(),
        summary: summary.into(),
    }
}
fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-72/P-77 mapped ionic components".into(),
    }
}
fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}
fn component_graph(graph: &ChemicalGraphV1, c: &ComponentV1) -> ChemicalGraphV1 {
    let mut x = graph.clone();
    x.atoms.retain(|a| c.atoms.contains(&a.id));
    x.bonds
        .retain(|b| c.atoms.contains(&b.atoms[0]) && c.atoms.contains(&b.atoms[1]));
    x.components = vec![ComponentV1 {
        id: c.id.clone(),
        atoms: c.atoms.clone(),
        count: 1,
    }];
    x
}
// P-65.6.2.1/P-77: compose complete actual ionic components.
pub fn plan_ionic_graph(graph: &ChemicalGraphV1) -> Result<Option<IonicNamePlan>, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    crate::engine::validate_public_graph_semantics(graph)?;
    // P-12.4: descriptor/general mixed-ion domains outside the mapped
    // component families remain explicit pending implementations.
    if graph.atoms.len() > 512
        || graph.components.is_empty()
        || !graph.stereo.is_empty()
        || graph.atoms.iter().any(|a| a.isotope.is_some())
        || !graph
            .free_valence_topology()
            .map_err(|message| NamingFailure::InvalidInput { message })?
            .sites
            .is_empty()
    {
        return Ok(None);
    }
    let mut components = Vec::new();
    for c in &graph.components {
        let sub = component_graph(graph, c);
        let charge: i32 = sub.atoms.iter().map(|a| i32::from(a.formal_charge)).sum();
        // P-75.2: radicals are owned by the actual site operation. Never
        // let an unrecognized spin-bearing component fall through a
        // closed-shell atomic, aminium, oxygen or counteranion recognizer.
        let kind = if sub.atoms.iter().any(|a| a.radical != RadicalState::None) {
            if let Some(p)=super::acyl_nitrogen::plan_acyl_nitrogen(&sub)? {
                IonicComponentKind::AcylNitrogen(p)
            } else if let Some(p)=super::carbon_radical_ion::plan_carbon_radical_ion(&sub)? {
                IonicComponentKind::CarbonRadicalIon(p)
            } else {return Ok(None);}
        } else if let [atom] = sub.atoms.as_slice()
            && sub.bonds.is_empty()
            && let Some(&(_, _, word)) = CATIONS
                .iter()
                .find(|&&(z, q, _)| atom.atomic_number == z && i32::from(q) == charge)
            && atom.implicit_hydrogens == if atom.atomic_number == 7 { 4 } else { 0 }
        {
            IonicComponentKind::AtomicCation { word }
        } else if let Some(p) = super::carbon_ion::plan_carbon_ion(&sub)? {
            IonicComponentKind::Carbon(p)
        } else if charge > 0 {
            let Some(p) = (if charge==1 {plan_single_aminium_component(&sub)?} else {plan_primary_polyaminium_component(&sub)?}) else {
                return Ok(None);
            };
            IonicComponentKind::Organic(p)
        } else if charge < 0 {
            if let Some(p)=super::acyl_nitrogen::plan_acyl_nitrogen(&sub)? {
                IonicComponentKind::AcylNitrogen(p)
            } else if let Some(p) = recognize_counteranion(&sub) {
                IonicComponentKind::InorganicAnion(p)
            } else {
                let p=if let Some((precursor,site))=super::chalcogen_acid::plan_chalcogen_acid_anion(&sub)? {
                    Some(OrganicIonicComponentPlan {precursor,principal:IonicPrincipal::ChalcogenAcidAnion {site}})
                } else {plan_single_oxygen_component(&sub)?};
                let Some(p) = p else {
                    return Ok(None);
                };
                IonicComponentKind::Organic(p)
            }
        } else {
            return Ok(None);
        };
        components.push(IonicComponentPlan {
            graph: sub,
            atoms: c.atoms.clone(),
            count: c.count,
            charge: charge as i16,
            kind,
        });
    }
    // P-77: the product domain here requires at least one real organic
    // component. Pure inorganic species have separate preselected-name rules.
    if !components.iter().any(|c| {
        matches!(
            c.kind,
            IonicComponentKind::Organic(_)
                | IonicComponentKind::Carbon(_)
                | IonicComponentKind::CarbonRadicalIon(_)
                | IonicComponentKind::AcylNitrogen(_)
        )
    }) {
        return Ok(None);
    }
    // P-74: a net-zero zwitterion is a real complete parent. It must not
    // disappear when rendering only positive/negative components of a salt.
    if components.iter().any(|c| c.charge == 0)
        && (components.len() != 1 || components[0].count != 1)
    {
        return Ok(None);
    }
    // P-22.1.2/P-77: cache the validated comparison profile per stored
    // component; do not repeat perception for every pair or compare names.
    let comparison_graphs = components.iter()
        .map(IonicComponentPlan::species_comparison_graph).collect::<Vec<_>>();
    let mut species = Vec::<IonicSpecies>::new();
    for (i, component) in components.iter().enumerate() {
        let mut same = None;
        for (j, group) in species.iter().enumerate() {
            if comparison_graphs[i]
                .is_isomorphic_to(&comparison_graphs[group.members[0]])
                .map_err(|m| invalid(&m))?
            {
                same = Some(j);
                break;
            }
        }
        if let Some(j) = same {
            species[j].members.push(i);
            species[j].count += component.count as usize;
        } else {
            species.push(IonicSpecies {
                members: vec![i],
                count: component.count as usize,
            });
        }
    }
    let standalone = species.len() == 1 && species[0].count == 1;
    if !standalone {
        let positive = species
            .iter()
            .filter(|s| components[s.members[0]].charge > 0)
            .collect::<Vec<_>>();
        let negative = species
            .iter()
            .filter(|s| components[s.members[0]].charge < 0)
            .collect::<Vec<_>>();
        if positive.is_empty() || negative.len() != 1 {
            return Ok(None);
        }
        // P-65.6.2.1/P-16.3: atomic cation species carry their actual
        // coefficients independently. Complex mixed organic-cation citation
        // profiles still need rules; never use storage order for those.
        if positive.len() > 1
            && positive.iter().any(|s| {
                !matches!(
                    components[s.members[0]].kind,
                    IonicComponentKind::AtomicCation { .. }
                )
            })
        {
            return Ok(None);
        }
        let total_charge: i64 = species
            .iter()
            .map(|s| i64::from(components[s.members[0]].charge) * s.count as i64)
            .sum();
        if total_charge != 0 {
            return Ok(None);
        }
        // P-12.4: preserve every represented coefficient. Nonprimitive
        // units remain plans; PIN qualification is a separate unresolved choice.
        if species.iter().any(|s|s.count>9999){return Ok(None);}

    }
    let cation_components = components
        .iter()
        .filter(|p| p.charge > 0)
        .map(|p| (p.atoms.clone(), p.count))
        .collect();
    let anion_components = components
        .iter()
        .filter(|p| p.charge < 0)
        .map(|p| (p.atoms.clone(), p.count))
        .collect();
    Ok(Some(IonicNamePlan {
        graph: graph.clone(),
        components,
        species,
        cation_components,
        anion_components,
    }))
}

// P-72.2.2.2.1/.2: actual organic terminal O(-1), with no countercation
// assumptions. Restoration is confined to its private mapped reference.
fn plan_single_oxygen_component(
    graph: &ChemicalGraphV1,
) -> Result<Option<OrganicIonicComponentPlan>, NamingFailure> {
    let negatives = graph
        .atoms
        .iter()
        .filter(|a| a.formal_charge != 0)
        .collect::<Vec<_>>();
    let [site] = negatives.as_slice() else {
        return Ok(None);
    };
    if site.atomic_number != 8 || site.formal_charge != -1 || site.implicit_hydrogens != 0 {
        return Ok(None);
    }
    let ns = graph
        .bonds
        .iter()
        .filter(|b| b.atoms.contains(&site.id))
        .collect::<Vec<_>>();
    if ns.len() != 1 || ns[0].kind != BondKind::Single {
        return Ok(None);
    }
    let carbon = ns[0].atoms.iter().find(|id| *id != &site.id).unwrap();
    if graph
        .atoms
        .iter()
        .find(|a| &a.id == carbon)
        .unwrap()
        .atomic_number
        != 6
    {
        return Ok(None);
    }
    // P-72.2: formal hydron restoration exists only in a precursor reference.
    // The original charged graph and component/atom mapping remain untouched.
    let mut neutral = graph.clone();
    let oxygen = site.id.clone();
    let reference = neutral.atoms.iter_mut().find(|a| a.id == oxygen).unwrap();
    reference.formal_charge = 0;
    reference.implicit_hydrogens = 1;
    let Some(plan) = plan_organic_graph_for_ionic_site(&neutral, Some(&oxygen))? else {
        return Ok(None);
    };
    let precursor = plan.structure.unwrap();
    let alcohol = precursor
        .groups()
        .iter()
        .any(|g| g.role == super::plan::GroupRole::PrincipalAlcohol);
    match precursor.render_oxygen_anion(&oxygen, false) {
        Ok(_) => (),
        Err(NamingFailure::Unsupported { .. }) => return Ok(None),
        Err(error) => return Err(error),
    }
    Ok(Some(OrganicIonicComponentPlan {
        precursor,
        principal: IonicPrincipal::OxygenAnion { oxygen, alcohol },
    }))
}

// P-77.1.1/P-67: a small real ionic-parent vocabulary. Sulfate is recognized
// from its actual S/O adjacency, terminal bond roles, charge and hydrogen.
// Other valence/resonance representations are not silently normalized here.
fn recognize_counteranion(graph: &ChemicalGraphV1) -> Option<InorganicCounteranion> {
    if let [a] = graph.atoms.as_slice()
        && graph.bonds.is_empty()
        && a.formal_charge == -1
        && a.implicit_hydrogens == 0
        && HALIDE_ANIONS.iter().any(|&(z, _)| a.atomic_number == z)
    {
        return Some(InorganicCounteranion::Halide {
            atom: a.id.clone(),
            atomic_number: a.atomic_number,
        });
    }
    if graph.atoms.len() != 5 || graph.bonds.len() != 4 {
        return None;
    }
    let sulfur = graph
        .atoms
        .iter()
        .find(|a| a.atomic_number == 16 && a.formal_charge == 0 && a.implicit_hydrogens == 0)?;
    let mut oxo = Vec::new();
    let mut anionic = Vec::new();
    let mut hydroxy = None;
    for a in graph.atoms.iter().filter(|a| a.id != sulfur.id) {
        if a.atomic_number != 8 {
            return None;
        }
        let bonds = graph
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&a.id))
            .collect::<Vec<_>>();
        let [bond] = bonds.as_slice() else {
            return None;
        };
        if !bond.atoms.contains(&sulfur.id) {
            return None;
        }
        match (bond.kind, a.formal_charge, a.implicit_hydrogens) {
            (BondKind::Double, 0, 0) => oxo.push(a.id.clone()),
            (BondKind::Single, -1, 0) => anionic.push(a.id.clone()),
            (BondKind::Single, 0, 1) if hydroxy.is_none() => hydroxy = Some(a.id.clone()),
            _ => return None,
        }
    }
    if oxo.len() != 2 || anionic.len() != if hydroxy.is_some() { 1 } else { 2 } {
        return None;
    }
    Some(InorganicCounteranion::Sulfate {
        sulfur: sulfur.id.clone(),
        oxo,
        anionic,
        hydroxy,
    })
}

// P-62.6.1/P-73.1.2.1: the same actual N-residue factory serves neutral amines.
fn plan_single_aminium_component(
    graph: &ChemicalGraphV1,
) -> Result<Option<OrganicIonicComponentPlan>, NamingFailure> {
    let Some(plan) = super::amine_plan::plan_amine_site(graph, 1)? else {
        return Ok(None);
    };
    let (precursor, nitrogen, n_substituents,selection_steps) = plan.into_parts();
    Ok(Some(OrganicIonicComponentPlan {
        precursor,
        principal: IonicPrincipal::AmineCation {
            nitrogen,
            n_substituents,
            selection_steps,
        },
    }))
}
// P-73.1.2.1/P-62.2.4: all charged primary amine N atoms participate
// in one existing carbon-parent candidate. This is not one independent name
// per N. Nonprimary/heterocyclic domains are not flattened into NH3 groups.
fn plan_primary_polyaminium_component(
    graph: &ChemicalGraphV1,
) -> Result<Option<OrganicIonicComponentPlan>, NamingFailure> {
    let nitrogens = graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7 && a.formal_charge == 1)
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    if nitrogens.len() < 2
        || graph.atoms.iter().any(|a| {
            !matches!(a.atomic_number, 6 | 7 | 9 | 17 | 35 | 53)
                || (a.formal_charge != 0 && !nitrogens.contains(&a.id))
        })
    {
        return Ok(None);
    }
    for a in graph.atoms.iter().filter(|a| a.atomic_number == 7) {
        let bonds = graph
            .bonds
            .iter()
            .filter(|b| b.atoms.contains(&a.id))
            .collect::<Vec<_>>();
        if bonds.len() != 1
            || a.implicit_hydrogens != if a.formal_charge == 1 { 3 } else { 2 }
            || bonds[0].kind != BondKind::Single
            || !bonds[0].atoms.iter().any(|id| {
                id != &a.id
                    && graph
                        .atoms
                        .iter()
                        .any(|c| &c.id == id && c.atomic_number == 6)
            })
        {
            return Ok(None);
        }
    }
    let mut reference = graph.clone();
    // P-73.1.2.1: remove only the represented hydron at each primary N
    // in this private classification reference; the original ion stays intact.
    for a in reference
        .atoms
        .iter_mut()
        .filter(|a| nitrogens.contains(&a.id))
    {
        a.formal_charge = 0;
        a.implicit_hydrogens -= 1;
    }
    let Some(plan) = super::plan::plan_organic_graph_for_aminium_sites(&reference, &nitrogens)?
    else {
        return Ok(None);
    };
    let precursor = plan.structure.ok_or_else(|| NamingFailure::Internal {
        message: "owned polyaminium parent omitted mapped structure".into(),
    })?;
    precursor.render_polyaminium(&nitrogens)?;
    Ok(Some(OrganicIonicComponentPlan {
        precursor,
        principal: IonicPrincipal::PolyamineCation { nitrogens },
    }))
}

// Compatibility type path; the shared grammar owns neutral and ionic N children.
pub use super::amine_parser::AmineNSubstituentAst;
#[derive(Debug, Clone)]
pub enum OrganicIonicSiteAst {
    Oxygen(String),
    ChalcogenAcid(super::chalcogen_acid::ChalcogenAcidAnionSite),
    Nitrogen(String),
    // P-77.1.2/.3: a real multiply protonated base retains every site.
    Nitrogens(Vec<String>),
}
#[derive(Debug, Clone)]
pub enum InorganicAnionAst {
    Halide(u8),
    Sulfate { hydrogen: bool },
}
#[derive(Debug, Clone)]
pub enum IonicComponentAst {
    AcylNitrogen {
        ast: super::acyl_nitrogen::AcylNitrogenAst,
        bindings: super::acyl_nitrogen::AcylNitrogenBindings,
        atoms: Vec<String>,
        count: u32,
    },
    CarbonRadicalIon {
        precursor: super::organic_parser::OrganicNameAst,
        /// P-12.4: supplied component grammar, not whole-salt qualification.
        general_form: bool,
        sites: Vec<super::carbon_ion::CarbonIonSite>,
        radicals: Vec<String>,
        atoms: Vec<String>,
        count: u32,
    },
    Carbon {
        precursor: super::organic_parser::OrganicNameAst,
        /// P-12.4: supplied component grammar, not whole-salt qualification.
        general_form: bool,
        sites: Vec<super::carbon_ion::CarbonIonSite>,
        atoms: Vec<String>,
        count: u32,
    },
    AtomicCation {
        atom: String,
        atomic_number: u8,
        charge: i16,
        count: u32,
    },
    Organic {
        precursor: super::organic_parser::OrganicNameAst,
        site: OrganicIonicSiteAst,
        /// P-12.3: property of this supplied component word, not its salt.
        supplied_designation: Option<super::general::NameDesignation>,
        nitrogen_substituents: Vec<AmineNSubstituentAst>,
        atoms: Vec<String>,
        count: u32,
    },
    InorganicAnion {
        parent: InorganicAnionAst,
        atoms: Vec<String>,
        count: u32,
    },
}
impl IonicComponentAst {
    // P-12.4/P-16/P-77: every component must retain source qualification;
    // a different allowed-general component cannot erase an invalid token.
    fn syntax_qualified(&self) -> bool {
        match self {
            Self::AcylNitrogen {ast,..} => ast.syntax_qualified,
            Self::Organic { precursor, .. }
            | Self::Carbon { precursor, .. }
            | Self::CarbonRadicalIon { precursor, .. } => !precursor.unqualified_syntax,
            Self::AtomicCation { .. } | Self::InorganicAnion { .. } => true,
        }
    }
    fn prefix_atoms(&mut self, prefix: &str) {
        match self {
            Self::AcylNitrogen {bindings,atoms,..} => {
                bindings.prefix_atoms(prefix);
                for id in atoms {*id=format!("{prefix}{id}");}
            }
            Self::CarbonRadicalIon {
                sites,
                radicals,
                atoms,
                ..
            } => {
                // P-75.2/P-77: merging preserves both independent roles,
                // including a radical and a charge on the very same atom.
                for site in sites {
                    site.atom = format!("{prefix}{}", site.atom);
                }
                for id in radicals.iter_mut().chain(atoms.iter_mut()) {
                    *id = format!("{prefix}{id}");
                }
            }
            Self::Carbon { sites, atoms, .. } => {
                for site in sites {
                    site.atom = format!("{prefix}{}", site.atom);
                }
                for id in atoms {
                    *id = format!("{prefix}{id}");
                }
            }
            Self::AtomicCation { atom, .. } => *atom = format!("{prefix}{atom}"),
            Self::Organic { site, atoms, .. } => {
                match site {
                    OrganicIonicSiteAst::ChalcogenAcid(site)=>site.prefix_atoms(prefix),
                    OrganicIonicSiteAst::Oxygen(id) | OrganicIonicSiteAst::Nitrogen(id) => {
                        *id = format!("{prefix}{id}")
                    }
                    OrganicIonicSiteAst::Nitrogens(ids) => {
                        for id in ids { *id=format!("{prefix}{id}"); }
                    }
                }
                for id in atoms {
                    *id = format!("{prefix}{id}");
                }
            }
            Self::InorganicAnion { atoms, .. } => {
                for id in atoms {
                    *id = format!("{prefix}{id}");
                }
            }
        }
    }
}
// P-77.1.2/.3: source acid addition is not a selected cation name.
#[derive(Debug, Clone)]
pub struct HydrohalideAdductAst {
    pub halide_atomic_number: u8,
    pub equivalents: usize,
    pub protonated_nitrogens: Vec<String>,
    pub source_qualified: bool,
}
#[derive(Debug, Clone)]
pub struct ParsedIonicName {
    pub graph: ChemicalGraphV1,
    pub input_name: String,
    /// P-16/P-65/P-77: outer writing is separate from every component word.
    pub whole_syntax_qualified: bool,
    pub hydrohalide_adduct: Option<HydrohalideAdductAst>,
    pub component_asts: Vec<IonicComponentAst>,
    /// Compatibility view; all organic sides are retained in component_asts.
    pub precursor_ast: super::organic_parser::OrganicNameAst,
    pub general_form: bool,
    pub retained_general_anion: bool,
    pub systematic_alcohol: bool,
    pub nitrogen_substituents: Vec<AmineNSubstituentAst>,
    pub hydrogen_acid_form: bool,
    pub retained_acid_basis: bool,
}
/// P-12.1/.4: parsed chemistry, input form and selected name are separate.
#[derive(Debug, Clone)]
pub struct IonicNameAnalysis {
    pub parsed: ParsedIonicName,
    pub supplied_designation: Option<super::general::NameDesignation>,
    pub supplied_general_use: Option<bool>,
    pub qualification_issue: Option<NamingFailure>,
    pub preferred: Result<NamingResult, NamingFailure>,
}
// P-16.3/P-65.6.2.1/P-77: supported complete-component General
// constructions can retain explicit repeated counts without a PIN decision.
// Source order and component writing are checked independently below.
fn counted_source_form_supported(parsed:&ParsedIonicName)->bool {
    if matches!(parsed.component_asts.as_slice(),[
        IonicComponentAst::Organic{site:OrganicIonicSiteAst::Nitrogen(_)|OrganicIonicSiteAst::Nitrogens(_),..},
        IonicComponentAst::InorganicAnion{..}|IonicComponentAst::Organic{site:OrganicIonicSiteAst::Oxygen(_)|OrganicIonicSiteAst::ChalcogenAcid(_),..}|IonicComponentAst::AcylNitrogen{..}]){return true;}
    let mut oxygen_components=0;let mut atomic_cations=0;
    for ast in &parsed.component_asts {
        match ast {IonicComponentAst::Organic{site:OrganicIonicSiteAst::Oxygen(_)|OrganicIonicSiteAst::ChalcogenAcid(_),..}=>oxygen_components+=1,
            IonicComponentAst::AtomicCation{..}=>atomic_cations+=1,_=>return false}
    }
    oxygen_components==1 && atomic_cations>0
}
pub fn analyze_ionic_name(name: &str) -> Result<Option<IonicNameAnalysis>, NamingFailure> {
    let Some(parsed) = parse_ionic_name(name)? else {
        return Ok(None);
    };
    let standalone = parsed.graph.components.len() == 1 && parsed.graph.components[0].count == 1;
    let mut whole_form_qualification = standalone || parsed.hydrohalide_adduct.as_ref().is_some_and(|a|a.source_qualified);
    let mut repeated_binary_general=false;
    let preferred = match plan_ionic_graph(&parsed.graph) {
        Ok(Some(plan)) => {
            whole_form_qualification |= plan.salt_pin_basis().is_some();
            repeated_binary_general=plan.represented_formula_factor()>1 && counted_source_form_supported(&parsed);
            plan.render(NameKind::Preferred)
        }
        Ok(None) => Err(unsupported(
            "selected ionic analysis unavailable within the current domain/resources",
        )),
        Err(error) => Err(error),
    };
    // P-12.3/P-77: component retention transfers to the complete name only
    // for one actual, unmultiplied standalone ion. A retained component
    // inside a binary salt does not make that complete salt retained.
    let component_designation = if standalone {
        parsed.component_asts.iter().find_map(|ast| match ast {
            IonicComponentAst::Organic {
                supplied_designation,
                ..
            } => *supplied_designation,
            _ => None,
        })
    } else {
        None
    };
    use super::general::NameDesignation;
    // P-12/P-77: component spelling properties stay in component ASTs.
    // Without an applicable outer rule they establish neither PIN nor a
    // general/retained designation of the complete multiword compound.
    let has_acyl_n=parsed.component_asts.iter().any(|a|matches!(a,IonicComponentAst::AcylNitrogen{..}));
    let proven_acyl_n_general=has_acyl_n&&whole_form_qualification&&parsed.whole_syntax_qualified
        &&super::orthography::validate_complete_name_orthography(name).is_ok()
        &&parsed.component_asts.iter().all(|a|a.syntax_qualified()
            &&!matches!(a,IonicComponentAst::AcylNitrogen{ast,..} if !ast.general_use_proven))
        &&parsed.hydrohalide_adduct.as_ref().is_none_or(|a|a.source_qualified);
    let supplied_designation = if !whole_form_qualification
        || !parsed.whole_syntax_qualified
        || super::orthography::validate_complete_name_orthography(name).is_err()
        || parsed.hydrohalide_adduct.as_ref().is_some_and(|a|!a.source_qualified)
        || !parsed
            .component_asts
            .iter()
            .all(IonicComponentAst::syntax_qualified)
    {
        None
    } else if parsed.hydrohalide_adduct.is_some() || repeated_binary_general {
        // P-77.1.2/.3: hydrohalide adduct spelling remains General even
        // when its independently selected binary name is available as PIN.
        Some(NameDesignation::GeneralSystematic)
    } else if preferred
        .as_ref()
        .is_ok_and(|n| n.kind == NameKind::Preferred && n.name == name)
    {
        // A complete source-selected systematic spelling can itself be PIN.
        Some(
            if component_designation == Some(NameDesignation::RetainedPreferred) {
                NameDesignation::RetainedPreferred
            } else {
                NameDesignation::Preferred
            },
        )
    } else if component_designation == Some(NameDesignation::RetainedGeneral)
        || parsed.retained_acid_basis
    {
        Some(super::general::NameDesignation::RetainedGeneral)
    } else if parsed.general_form || parsed.retained_general_anion || proven_acyl_n_general {
        Some(super::general::NameDesignation::GeneralSystematic)
    } else {
        None
    };
    // P-12.1/.4/P-77.1.1: permission for this complete General
    // construction does not prove or disprove its unresolved PIN status.
    let supplied_general_use=if supplied_designation.is_some()||proven_acyl_n_general{Some(true)}else{None};
    let qualification_issue=if supplied_general_use==Some(true)&&(supplied_designation.is_none()||proven_acyl_n_general&&preferred.is_err()) {
        Some(preferred.as_ref().err().cloned().unwrap_or_else(||NamingFailure::Unresolved {
            message:"complete General ionic construction has no proved preferred designation for this spelling".into(),
            rule_area:"P-12.1/P-77 source qualification".into(),causes:vec![]}))
    } else {None};
    Ok(Some(IonicNameAnalysis {
        parsed,
        supplied_designation,
        supplied_general_use,
        qualification_issue,
        preferred,
    }))
}
// P-72.2.2/P-77: the inverse interprets ionic component grammar directly.
// It does not enumerate target molecules or ask the renderer to admit a name.
// This is grammar provenance, not a second name-designation vocabulary.
// Public input status still uses general::NameDesignation.
enum AnionWordForm {
    Acid,
    RetainedAlcoholPreferred,
    RetainedAlcoholGeneral,
    SystematicAlcohol,
    HydrogenDiacid { retained: bool },
}
struct ParsedAnionWord {
    precursor: super::organic_parser::ParsedOrganicName,
    form: AnionWordForm,
}
fn parse_ionic_anion_word(word: &str) -> Result<Option<ParsedAnionWord>, NamingFailure> {
    if let Some(body) = word.strip_prefix("hydrogen ") {
        let retained = match body {
            "malonate" => Some(3),
            "succinate" => Some(4),
            "glutarate" => Some(5),
            "adipate" => Some(6),
            _ => None,
        };
        let total = retained.or_else(|| {
            (3..=20).find(|&n| body == format!("{}anedioate", super::alkane::ALKANE_ROOTS[n]))
        });
        let Some(total) = total else { return Ok(None) };
        // P-65.6.2.3.1: the unmodified terminal acid ends are exchanged by
        // symmetry. No distinct proton-location structure is invented.
        let ast = super::organic_parser::OrganicNameAst {
            carbonyl_spelling:None,
            source_method:super::organic_parser::OrganicSourceMethod::Substitutive,
            family: super::plan::ParentFamily::SaturatedCarbonChain,
            carbons: total - 1,
            parent_multiple_bonds: vec![],
            principal: super::organic_parser::OrganicPrincipalAst::Acid,
            prefixes: vec![super::organic_parser::OrganicPrefixAst::Carboxy { locant: total - 1 }],
            general_form: false,
            unqualified_syntax: false,
            nitrogen_children: vec![],
        };
        let precursor = super::organic_parser::interpret_mapped_organic_ast_for_ionic_anion(ast)?;
        return Ok(Some(ParsedAnionWord {
            precursor,
            form: AnionWordForm::HydrogenDiacid {
                retained: retained.is_some(),
            },
        }));
    }
    let mut precursor = None;
    let mut form = AnionWordForm::Acid;
    for (root, alcohol, substitutable,retained_preferred) in [
        ("tert-butoxide", "2-methylpropan-2-ol", false,true),
        ("isopropoxide", "propan-2-ol", false,false),
        ("phenoxide", "phenol", true,true),
        ("methoxide", "methan-1-ol", true,true),
        ("ethoxide", "ethan-1-ol", true,true),
        ("propoxide", "propan-1-ol", true,true),
        ("butoxide", "butan-1-ol", true,true),
    ] {
        if let Some(prefix) = word.strip_suffix(root) {
            // P-63.8.1: isopropoxide cannot itself be substituted.
            if !substitutable && !prefix.is_empty() {
                return Ok(None);
            }
            form = if retained_preferred {
                AnionWordForm::RetainedAlcoholPreferred
            } else {
                AnionWordForm::RetainedAlcoholGeneral
            };
            precursor = super::organic_parser::parse_organic_name_for_ionic_anion(&format!(
                "{prefix}{alcohol}"
            ))?;
            break;
        }
    }
    if precursor.is_none() {
        if let Some(stem) = word.strip_suffix("olate") {
            precursor =
                super::organic_parser::parse_organic_name_for_ionic_anion(&format!("{stem}ol"))?;
            form = AnionWordForm::SystematicAlcohol;
        } else if let Some(stem) = word.strip_suffix("ate") {
            precursor = super::organic_parser::parse_organic_name_for_ionic_anion(&format!(
                "{stem}ic acid"
            ))?;
        }
    }
    Ok(precursor.map(|precursor| ParsedAnionWord { precursor, form }))
}

// P-72.2.2.2.1/.2: directly interpret one organic anion word and its
// actual suffix atom. No cation or renderer is needed for this operation.
fn parse_organic_anion_component(
    word: &str,
    count: usize,
) -> Result<Option<ParsedIonicName>, NamingFailure> {
    if let Some(parsed)=parse_acyl_n_component(word,count)? {return Ok(Some(parsed));}
    // P-65.1.5/P-72: construct the typed chalcogen suffix directly. An
    // unavailable preferred parent must not erase this structural result.
    if let Some((parsed,site))=super::chalcogen_acid::parse_chalcogen_acid_anion(word)? {
        let precursor_ast=parsed.ast;
        let general_form=precursor_ast.general_form;
        let mut graph=parsed.graph;graph.components[0].count=count as u32;
        return Ok(Some(ParsedIonicName {
            whole_syntax_qualified:true,hydrohalide_adduct:None,
            component_asts:vec![IonicComponentAst::Organic {precursor:precursor_ast.clone(),site:OrganicIonicSiteAst::ChalcogenAcid(site),supplied_designation:None,nitrogen_substituents:vec![],atoms:graph.components[0].atoms.clone(),count:count as u32}],
            graph,input_name:word.into(),precursor_ast,general_form,
            retained_general_anion:false,systematic_alcohol:false,nitrogen_substituents:vec![],hydrogen_acid_form:false,retained_acid_basis:false,
        }));
    }
    let Some(ParsedAnionWord {
        precursor: parsed,
        form,
    }) = parse_ionic_anion_word(word)?
    else {
        return parse_carbon_component(word, count).map(|p| {
            p.filter(|p| {
                p.graph
                    .atoms
                    .iter()
                    .map(|a| i32::from(a.formal_charge))
                    .sum::<i32>()
                    < 0
            })
        });
    };
    let systematic_alcohol = matches!(form, AnionWordForm::SystematicAlcohol);
    let retained_general_anion = matches!(form, AnionWordForm::RetainedAlcoholGeneral);
    let hydrogen_acid_form = matches!(form, AnionWordForm::HydrogenDiacid { .. });
    let retained_acid_basis = matches!(form, AnionWordForm::HydrogenDiacid { retained: true });
    // P-72/P-65.6.2.3.1: use the group mapped by the AST interpreter,
    // never the first of multiple chemically different neutral carboxyl groups.
    let site = match &parsed.principal_group {
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Alcohol { oxygen, .. }) => {
            oxygen.clone()
        }
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Acid { hydroxy, .. }) => {
            hydroxy.clone()
        }
        _ => return Ok(None),
    };
    let precursor_ast = parsed.ast.clone();
    // P-72.2.2.2/P-65.6.2.1/P-12.3: interpret lexical provenance
    // independently of preferred spelling verification of the whole input.
    let supplied_designation = match form {
        AnionWordForm::RetainedAlcoholPreferred => {
            Some(super::general::NameDesignation::RetainedPreferred)
        }
        AnionWordForm::RetainedAlcoholGeneral
        | AnionWordForm::HydrogenDiacid { retained: true } => {
            Some(super::general::NameDesignation::RetainedGeneral)
        }
        AnionWordForm::Acid
            if !precursor_ast.general_form
                && (precursor_ast.family == super::plan::ParentFamily::BenzoicParent
                    || (precursor_ast.family
                        == super::plan::ParentFamily::SaturatedCarbonChain
                        && precursor_ast.carbons <= 2)) =>
        {
            Some(super::general::NameDesignation::RetainedPreferred)
        }
        _ => None,
    };
    let general_form = precursor_ast.general_form
        || (systematic_alcohol && !retained_general_anion)
        || hydrogen_acid_form;
    let mut anion = parsed.graph;
    let a = anion.atoms.iter_mut().find(|a| a.id == site).unwrap();
    a.formal_charge = -1;
    a.implicit_hydrogens = 0;
    let mut graph = anion;
    graph.components[0].count = count as u32;
    crate::engine::validate_public_graph_semantics(&graph)?;
    Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
        hydrohalide_adduct: None,
        component_asts: vec![IonicComponentAst::Organic {
            precursor: precursor_ast.clone(),
            site: OrganicIonicSiteAst::Oxygen(site),
            supplied_designation,
            nitrogen_substituents: vec![],
            atoms: graph.components[0].atoms.clone(),
            count: count as u32,
        }],
        graph,
        input_name: word.into(),
        precursor_ast,
        general_form,
        retained_general_anion,
        systematic_alcohol,
        nitrogen_substituents: vec![],
        hydrogen_acid_form,
        retained_acid_basis,
    }))
}

// P-16.2.5/P-16.5: split a component boundary only outside enclosures.
// This does not normalize punctuation, stereochemical symbols or chemistry.
fn split_ionic_word(name: &str) -> Result<Option<(&str, &str)>, NamingFailure> {
    let mut stack = Vec::new();
    for (i, ch) in name.char_indices() {
        match ch {
            '(' | '[' | '{' => {
                if stack.len() >= 64 {
                    return Err(unsupported("ionic component nesting resource limit"));
                }
                stack.push(ch);
            }
            ')' | ']' | '}' => {
                let expected = match ch {
                    ')' => '(',
                    ']' => '[',
                    _ => '{',
                };
                if stack.pop() != Some(expected) {
                    return Err(invalid("unbalanced ionic component enclosures"));
                }
            }
            ' ' if stack.is_empty() => return Ok(Some((&name[..i], name[i + 1..].trim_start()))),
            _ => (),
        }
    }
    if !stack.is_empty() {
        return Err(invalid("unbalanced ionic component enclosures"));
    }
    Ok(None)
}
fn empty_ionic_graph() -> ChemicalGraphV1 {
    ChemicalGraphV1 {
        schema: crate::graph::CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms: vec![],
        bonds: vec![],
        components: vec![],
        stereo: vec![],
        assumptions: vec![],
    }
}
// P-77: merging never removes ions or changes their attributes. Atom/edge/
// component names are local parser identifiers and get a collision-free prefix.
fn append_ionic_graph(
    base: &mut ChemicalGraphV1,
    mut extra: ChemicalGraphV1,
    asts: &mut [IonicComponentAst],
    prefix: &str,
) -> Result<(), NamingFailure> {
    if !extra.stereo.is_empty()
        || !extra
            .free_valence_topology()
            .map_err(|m| invalid(&m))?
            .sites
            .is_empty()
    {
        return Err(unsupported(
            "descriptor/free-valence remapping in ionic component assembly",
        ));
    }
    for a in &mut extra.atoms {
        a.id = format!("{prefix}{}", a.id);
    }
    for b in &mut extra.bonds {
        b.id = format!("{prefix}{}", b.id);
        for id in &mut b.atoms {
            *id = format!("{prefix}{id}");
        }
    }
    for c in &mut extra.components {
        c.id = format!("{prefix}{}", c.id);
        for id in &mut c.atoms {
            *id = format!("{prefix}{id}");
        }
    }
    for ast in asts {
        ast.prefix_atoms(prefix);
    }
    base.atoms.extend(extra.atoms);
    base.bonds.extend(extra.bonds);
    base.components.extend(extra.components);
    base.assumptions.extend(extra.assumptions);
    Ok(())
}
fn append_parsed_ionic_component(
    base: &mut ParsedIonicName,
    mut extra: ParsedIonicName,
) -> Result<(), NamingFailure> {
    append_ionic_graph(
        &mut base.graph,
        extra.graph,
        &mut extra.component_asts,
        "anion/",
    )?;
    base.component_asts.extend(extra.component_asts);
    base.whole_syntax_qualified &= extra.whole_syntax_qualified;
    base.general_form |= extra.general_form;
    base.retained_general_anion |= extra.retained_general_anion;
    base.systematic_alcohol |= extra.systematic_alcohol;
    base.hydrogen_acid_form |= extra.hydrogen_acid_form;
    base.retained_acid_basis |= extra.retained_acid_basis;
    Ok(())
}
// P-16.3: lexical count of simple atomic cations, not a complete salt table.
fn parse_atomic_cation_word(word: &str) -> Option<(u8, i16, u32)> {
    if let Some(&(z, q, _)) = CATIONS.iter().find(|&&(_, _, w)| w == word) {
        return Some((z, q, 1));
    }
    // P-14.2.1/P-16.3.3: the numerical grammar precedes a known simple
    // cation word. No complete salt or molecule is enumerated to admit it.
    for &(z, q, base) in CATIONS {
        if let Some(prefix) = word.strip_suffix(base)
            && let Ok(n) = super::fundamentals::parse_basic_numerical_term(prefix)
            && (2..=9999).contains(&n)
        {
            return Some((z, q, n as u32));
        }
    }
    None
}
// P-73.1.2.1/P-16.3/.5: an outer organic-cation multiplier is separate
// from its internal N-substituent count. Its graph is built without an anion.
fn parse_organic_cation_component(
    word: &str,
) -> Result<Option<(ParsedIonicName, bool)>, NamingFailure> {
    if word.chars().any(char::is_whitespace) {
        return Ok(None);
    }
    let mut body = word;
    let mut count = 1;
    let mut explicit = false;
    let mut outer_qualified = true;
    if let Some((open, _)) = word
        .char_indices()
        .find(|(_, c)| matches!(c, '(' | '[' | '{'))
    {
        if let Ok(n) = super::fundamentals::parse_complex_numerical_term(&word[..open]) {
            if let Some(inner) = [('(', ')'), ('[', ']'), ('{', '}')]
                .iter()
                .find_map(|&(a, b)| word[open..].strip_prefix(a).and_then(|s| s.strip_suffix(b)))
            {
                super::orthography::validate_balanced_enclosures(inner).map_err(|m| invalid(&m))?;
                let expected = if inner.contains('[') {
                    '{'
                } else if inner.contains('(') {
                    '['
                } else {
                    '('
                };
                outer_qualified = word[open..].starts_with(expected);
                body = inner;
                count = n;
                explicit = true;
            }
        }
    }
    // P-73/P-74: recognized aminium grammar owns its structure; do not
    // eagerly invoke an unrelated carbon-ion parser after it succeeded.
    let parsed = if let Some(p) = parse_aminium_cation_word(body)? {
        Some(p)
    } else {
        parse_carbon_component(body, 1)?.filter(|p| {
            p.graph
                .atoms
                .iter()
                .map(|a| i32::from(a.formal_charge))
                .sum::<i32>()
                > 0
        })
    };
    let Some(mut parsed) = parsed else {
        return Ok(None);
    };
    parsed.graph.components[0].count = count as u32;
    if let IonicComponentAst::Organic { count: n, .. } = &mut parsed.component_asts[0] {
        *n = count as u32;
    }
    if let IonicComponentAst::Carbon { count: n, .. }
    | IonicComponentAst::CarbonRadicalIon { count: n, .. } = &mut parsed.component_asts[0]
    {
        *n = count as u32;
    }
    // P-16.5: an outer count enclosure cannot invalidate or qualify
    // the inner component word; preserve the two source layers separately.
    parsed.whole_syntax_qualified &= outer_qualified;
    parsed.input_name = word.into();
    Ok(Some((parsed, explicit)))
}

// P-65.1.7/P-72.2.2.2.4/P-75.3.2: adapt the same direct acyl/N
// AST and actual N/C/O bindings to complete-component interpretation.
fn parse_acyl_n_component(word:&str,count:usize)->Result<Option<ParsedIonicName>,NamingFailure> {
    let Some(parsed)=super::acyl_nitrogen::parse_direct(word)? else {return Ok(None);};
    let precursor_ast=parsed.ast.acid.clone();
    let general_form=parsed.ast.general_form;
    let mut graph=parsed.graph;
    graph.components[0].count=count as u32;
    let atoms=graph.components[0].atoms.clone();
    Ok(Some(ParsedIonicName {input_name:word.into(),whole_syntax_qualified:true,
        hydrohalide_adduct:None,component_asts:vec![IonicComponentAst::AcylNitrogen {
            ast:parsed.ast,bindings:parsed.bindings,atoms,count:count as u32}],
        graph,precursor_ast,general_form,retained_general_anion:false,systematic_alcohol:false,
        nitrogen_substituents:vec![],hydrogen_acid_form:false,retained_acid_basis:false}))
}
// P-16.3.5/.6/P-16.5: parse the complete outer count before comparing
// charges. Basic diacetyl is not two acetylazanide anions.
fn parse_counted_acyl_n_component(word:&str)->Result<Option<(ParsedIonicName,bool)>,NamingFailure> {
    let mut body=word;let mut count=1usize;let mut explicit=false;let mut frame_ok=true;
    if let Some(open)=word.find(['(','[','{']) {
        if let Ok(n)=super::fundamentals::parse_complex_numerical_term(&word[..open]) {
            if n>=2 {
                if let Some(inner)=[('(',')'),('[',']'),('{','}')].into_iter().find_map(|(a,b)|
                    word[open..].strip_prefix(a).and_then(|s|s.strip_suffix(b))) {
                    super::orthography::validate_balanced_enclosures(inner).map_err(|m|invalid(&m))?;
                    let expected=if inner.contains('[') {'{'} else if inner.contains('(') {'['} else {'('};
                    frame_ok=word[open..].starts_with(expected);body=inner;count=n;explicit=true;
                }
            }
        }
    }
    let Some(mut parsed)=parse_acyl_n_component(body,count)? else {return Ok(None);};
    parsed.whole_syntax_qualified &= frame_ok;
    parsed.input_name=word.into();
    Ok(Some((parsed,explicit)))
}

// P-16.3.4: preserve the existing lexical boundary warning for bare
// numerical roots; cation charge must not silently choose a segmentation.
fn parse_multiplied_organic_anion(
    body: &str,
    count: usize,
    positive_coefficient_explicit: bool,
) -> Result<Option<ParsedIonicName>, NamingFailure> {
    if let Some((parsed,negative_explicit))=parse_counted_acyl_n_component(body)? {
        let charge:i64=parsed.graph.atoms.iter().map(|a|i64::from(a.formal_charge)).sum();
        let represented=-charge*parsed.graph.components[0].count as i64;
        if represented!=count as i64 {
            if positive_coefficient_explicit && negative_explicit {
                return Err(invalid("explicit complete-component coefficients do not balance actual acyl/N charge"));
            }
            return Err(unsupported("omitted acyl/N salt coefficient profile is unresolved; counts are not inferred from counterion charge"));
        }
        return Ok(Some(parsed));
    }
    // P-72/P-77: a single carbon parent can carry several actual negative
    // sites. Its net charge is not its component multiplicity.
    if let Some(parsed) = parse_carbon_component(body, 1)? {
        let charge = parsed
            .graph
            .atoms
            .iter()
            .map(|a| i32::from(a.formal_charge))
            .sum::<i32>();
        if charge < 0 && (-charge) as usize == count {
            return Ok(Some(parsed));
        }
        return Err(unsupported(
            "general carbon-anion stoichiometric grammar beyond one represented component",
        ));
    }
    let mut word = body;
    let mut outer_enclosed = false;
    if count > 1 {
        let basic = super::fundamentals::basic_numerical_term(count)
            .map_err(|_| unsupported("anion multiplicity resource range"))?;
        let complex = super::fundamentals::complex_numerical_term(count)
            .map_err(|_| unsupported("anion multiplicity resource range"))?;
        if let Some(w) = body
            .strip_prefix(&complex)
            .and_then(|w| w.strip_prefix('('))
            .and_then(|w| w.strip_suffix(')'))
        {
            word = w;
            outer_enclosed = true;
        } else if let Some(w) = body.strip_prefix(&basic) {
            if let Some(inner) = w.strip_prefix('(').and_then(|w| w.strip_suffix(')')) {
                word = inner;
                outer_enclosed = true;
            } else {
                word = w;
            }
        } else {
            return Ok(None);
        }
        if !outer_enclosed {
            match parse_ionic_anion_word(body) {
                Ok(Some(_)) => return Err(NamingFailure::Ambiguous { message: "unframed outer multiplier overlaps a complete anion parent/substitution word".into() }),
                Err(NamingFailure::InvalidInput { .. }) => (), Err(other) => return Err(other), Ok(None) => (),
            }
        }
    }
    parse_organic_anion_component(word, count)
}
// P-77.1.2/.3/P-62: acid addition to a source-interpreted neutral
// amine base. Graph automorphism, never source ID/order or pKa guesses,
// decides whether unlocanted protonation specifies one actual structure.
fn parse_hydrohalide_adduct(name: &str) -> Result<Option<ParsedIonicName>, NamingFailure> {
    let Some((base, word)) = split_ionic_word(name)? else {
        return Ok(None);
    };
    let Some((z, term)) = [
        (9, "hydrofluoride"),
        (17, "hydrochloride"),
        (35, "hydrobromide"),
        (53, "hydroiodide"),
    ]
    .into_iter()
    .find_map(|(z, end)| word.strip_suffix(end).map(|term| (z, term))) else {
        return Ok(None);
    };
    let explicit = !term.is_empty();
    let equivalents = if !explicit {
        1
    } else {
        (1..=42)
            .find(|&n| super::fundamentals::basic_numerical_term(n).ok().as_deref() == Some(term))
            .ok_or_else(|| unsupported("unrecognized hydrohalide acid-equivalent prefix"))?
    };
    let Some(parsed) = super::organic_parser::parse_organic_name(base)? else {
        // P-77.1.3: recognized hydrohalide syntax owns its unsupported base;
        // do not fall through to legacy whole-compound answers.
        return Err(unsupported(
            "hydrohalide neutral base outside the direct organic AST grammar",
        ));
    };
    use super::organic_parser::{OrganicPrefixAst, OrganicPrincipalAst};
    if !matches!(
        parsed.ast.principal,
        OrganicPrincipalAst::Amine { .. } | OrganicPrincipalAst::Polyamine { .. }
    ) || parsed.ast.prefixes.iter().any(|p| {
        !matches!(
            p,
            OrganicPrefixAst::Halogen { .. }
                | OrganicPrefixAst::Amino { .. }
                | OrganicPrefixAst::SubstitutedAmino { .. }
        )
    }) || parsed
        .graph
        .atoms
        .iter()
        .any(|a| a.formal_charge != 0 || !matches!(a.atomic_number, 6 | 7 | 9 | 17 | 35 | 53))
    {
        return Err(unsupported(
            "hydrohalide protonation of other basic-center/senior-group domains",
        ));
    }
    // P-62/P-73.1.2.1: supported neutral amine N has three single
    // valences; the source operation adds one hydron, preserving all C arms.
    let sites = parsed
        .graph
        .atoms
        .iter()
        .filter(|a| a.atomic_number == 7)
        .filter(|a| {
            let bonds = parsed
                .graph
                .bonds
                .iter()
                .filter(|b| b.atoms.contains(&a.id))
                .collect::<Vec<_>>();
            bonds.iter().all(|b| {
                b.kind == BondKind::Single
                    && b.atoms.iter().filter(|id| *id != &a.id).all(|id| {
                        parsed
                            .graph
                            .atoms
                            .iter()
                            .find(|x| &x.id == id)
                            .is_some_and(|x| x.atomic_number == 6)
                    })
            }) && bonds.len() + usize::from(a.implicit_hydrogens) == 3
        })
        .map(|a| a.id.clone())
        .collect::<Vec<_>>();
    if sites.len() < equivalents {
        return Err(unsupported(
            "acid equivalents exceed the represented one-proton-per-neutral-amine-N domain",
        ));
    }
    // P-12.4: this is an implementation budget, not chemical invalidity.
    const STATE_LIMIT: usize = 256;
    let mut choice = (0..equivalents).collect::<Vec<_>>();
    let mut states = 0;
    let mut representative: Option<(ChemicalGraphV1, Vec<String>)> = None;
    loop {
        states += 1;
        if states > STATE_LIMIT {
            return Err(NamingFailure::ResourceLimit {
                resource: "hydrohalide protonation alternatives".into(),
                limit: STATE_LIMIT,
                actual: states,
                rule_area: "P-12.4/P-77.1.2/.3 implementation budget".into(),
            });
        }
        let mut graph = parsed.graph.clone();
        let ids = choice.iter().map(|&i| sites[i].clone()).collect::<Vec<_>>();
        // P-73.1.2.1/P-77.1.2: one actual H and positive charge per site.
        for id in &ids {
            let a = graph.atoms.iter_mut().find(|a| &a.id == id).unwrap();
            a.formal_charge = 1;
            a.implicit_hydrogens += 1;
        }
        crate::engine::validate_public_graph_semantics(&graph)?;
        if let Some((first, _)) = &representative {
            if !first.is_isomorphic_to(&graph).map_err(|m| invalid(&m))? {
                return Err(NamingFailure::Ambiguous{message:"hydrohalide acid equivalents leave chemically inequivalent amine protonation sites unspecified".into()});
            }
        } else {
            representative = Some((graph, ids));
        }
        let Some(i) = (0..choice.len())
            .rev()
            .find(|&i| choice[i] < sites.len() - choice.len() + i)
        else {
            break;
        };
        choice[i] += 1;
        for j in i + 1..choice.len() {
            choice[j] = choice[j - 1] + 1;
        }
    }
    let (mut graph, ids) =
        representative.ok_or_else(|| invalid("hydrohalide lacks an actual protonation state"))?;
    let organic_atoms = graph.atoms.iter().map(|a| a.id.clone()).collect::<Vec<_>>();
    let anion = "hydrohalide-anion".to_string();
    graph.atoms.push(AtomV1 {
        id: anion.clone(),
        atomic_number: z,
        isotope: None,
        formal_charge: -1,
        implicit_hydrogens: 0,
        radical: RadicalState::None,
    });
    graph.components.push(ComponentV1 {
        id: "hydrohalide-counterion".into(),
        atoms: vec![anion.clone()],
        count: equivalents as u32,
    });
    crate::engine::validate_public_graph_semantics(&graph)?;
    let site = if ids.len() == 1 {
        OrganicIonicSiteAst::Nitrogen(ids[0].clone())
    } else {
        OrganicIonicSiteAst::Nitrogens(ids.clone())
    };
    // P-77.1.2/.3: unproved default stoichiometry for multiple basic
    // sites stays unqualified; binary output cannot override that source fact.
    let qualified = !parsed.ast.unqualified_syntax && (explicit || sites.len() == 1);
    let nitrogen_substituents = parsed.ast.nitrogen_children.clone();
    Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
        graph,
        input_name: name.into(),
        hydrohalide_adduct: Some(HydrohalideAdductAst {
            halide_atomic_number: z,
            equivalents,
            protonated_nitrogens: ids,
            source_qualified: qualified,
        }),
        component_asts: vec![
            IonicComponentAst::Organic {
                precursor: parsed.ast.clone(),
                site,
                supplied_designation: qualified
                    .then_some(super::general::NameDesignation::GeneralSystematic),
                nitrogen_substituents: nitrogen_substituents.clone(),
                atoms: organic_atoms,
                count: 1,
            },
            IonicComponentAst::InorganicAnion {
                parent: InorganicAnionAst::Halide(z),
                atoms: vec![anion],
                count: equivalents as u32,
            },
        ],
        precursor_ast: parsed.ast,
        general_form: true,
        retained_general_anion: false,
        systematic_alcohol: false,
        nitrogen_substituents,
        hydrogen_acid_form: false,
        retained_acid_basis: false,
    }))
}

// P-16.3.6/P-77.1.1: explicit complete-anion multiplication is not
// a clustered anion. Parse the existing numerical grammar without a new cap.
fn inorganic_counteranion_word(body: &str) -> Option<(InorganicAnionAst, u32, &str)> {
    fn parent(word: &str) -> Option<InorganicAnionAst> {
        match word {
            "sulfate" => Some(InorganicAnionAst::Sulfate { hydrogen: false }),
            "hydrogen sulfate" => Some(InorganicAnionAst::Sulfate { hydrogen: true }),
            _ => HALIDE_ANIONS
                .iter()
                .find(|&&(_, name)| name == word)
                .map(|&(z, _)| InorganicAnionAst::Halide(z)),
        }
    }
    if let Some(p) = parent(body) {
        return Some((p, 1, body));
    }
    let (term, rest) = body.split_once('(')?;
    let n = super::fundamentals::parse_complex_numerical_term(term).ok()?;
    let word = rest.strip_suffix(')')?;
    Some((parent(word)?, n as u32, word))
}

// P-72/P-77: public parsing composes independently interpreted components.
// Selected naming analysis is a later, fallible operation, never admission.
pub fn parse_ionic_name(name: &str) -> Result<Option<ParsedIonicName>, NamingFailure> {
    if let Some(parsed)=parse_hydrohalide_adduct(name)? {return Ok(Some(parsed));}
    let boundary = split_ionic_word(name)?;
    if let Some((head, mut body)) = boundary {
        if parse_atomic_cation_word(head).is_some() {
            let mut atomic = empty_ionic_graph();
            let mut asts = Vec::new();
            let mut q = 0usize;
            let mut previous_cation:Option<&str>=None;
            let mut citation_qualified=true;
            let mut coefficients_explicit=true;
            let mut rest = name;
            loop {
                let Some((word, tail)) = split_ionic_word(rest)? else {
                    break;
                };
                let Some((z, charge, count)) = parse_atomic_cation_word(word) else {
                    break;
                };
                // P-65.6.2.1: cite distinct atomic cation names alphabetically;
                // a General anion or repeated formula does not erase this order.
                let citation=CATIONS.iter().find(|&&(element,formal,_)|element==z&&formal==charge).unwrap().2;
                citation_qualified &= previous_cation.is_none_or(|word|word<citation);
                previous_cation=Some(citation);
                coefficients_explicit &= count>1;
                let id = format!("atomic-cation-{}", asts.len());
                atomic.atoms.push(AtomV1 {
                    id: id.clone(),
                    atomic_number: z,
                    isotope: None,
                    formal_charge: charge,
                    radical: RadicalState::None,
                    implicit_hydrogens: if z == 7 { 4 } else { 0 },
                });
                atomic.components.push(ComponentV1 {
                    id: format!("atomic-component-{}", asts.len()),
                    atoms: vec![id.clone()],
                    count,
                });
                asts.push(IonicComponentAst::AtomicCation {
                    atom: id,
                    atomic_number: z,
                    charge,
                    count,
                });
                q += charge as usize * count as usize;
                rest = tail;
            }
            body = rest;
            let Some(mut parsed) = parse_multiplied_organic_anion(body, q, coefficients_explicit)? else {
                return Ok(None);
            };
            append_ionic_graph(&mut parsed.graph, atomic, &mut asts, "cation/")?;
            parsed.component_asts.extend(asts);
            parsed.whole_syntax_qualified &= citation_qualified;
            parsed.input_name = name.into();
            crate::engine::validate_public_graph_semantics(&parsed.graph)?;
            return Ok(Some(parsed));
        }
        if let Some((mut parsed, explicit)) = parse_organic_cation_component(head)? {
            // P-73/P-77: a carbon parent can have several real cationic
            // centers. Component count and charge per component are distinct.
            let q = parsed
                .graph
                .atoms
                .iter()
                .map(|a| i32::from(a.formal_charge))
                .sum::<i32>() as usize
                * parsed.graph.components[0].count as usize;
            let inorganic = inorganic_counteranion_word(body);
            if let Some((parent,anion_count,anion_word)) = inorganic {
                let required = if matches!(parent, InorganicAnionAst::Sulfate { hydrogen: false }) {
                    2
                } else {
                    1
                } * anion_count as usize;
                if q != required {
                    if !explicit {
                        return Err(unsupported(
                            "general organic-ion salt grammar with omitted component multiplicity",
                        ));
                    }
                    return Err(invalid(
                        "organic-cation multiplicity does not balance the represented counteranion",
                    ));
                }
                let mut graph = empty_ionic_graph();
                append_counteranion(&mut graph, anion_word)?;
                graph.components[0].count=anion_count;
                let mut asts = vec![IonicComponentAst::InorganicAnion {
                    parent,
                    atoms: graph.components[0].atoms.clone(),
                    count: anion_count,
                }];
                append_ionic_graph(&mut parsed.graph, graph, &mut asts, "anion/")?;
                parsed.component_asts.extend(asts);
            } else {
                let Some(anion) = parse_multiplied_organic_anion(body, q, explicit)? else {
                    return Ok(None);
                };
                append_parsed_ionic_component(&mut parsed, anion)?;
            }
            parsed.input_name = name.into();
            crate::engine::validate_public_graph_semantics(&parsed.graph)?;
            return Ok(Some(parsed));
        }
    } else if let Some((parsed, _)) = parse_organic_cation_component(name)? {
        if parsed.graph.components[0].count != 1 {
            return Err(unsupported(
                "multiplied standalone cation formula-unit grammar",
            ));
        }
        return Ok(Some(parsed));
    }
    // P-72: standalone organic anions have their own rules. Do not mistake
    // a neutral functional-class ester (two words) for this single ion word.
    if !name.contains(' ') || name.starts_with("hydrogen ") {
        if let Some(parsed) = parse_carbon_component(name, 1)? {
            return Ok(Some(parsed));
        }
        return parse_organic_anion_component(name, 1);
    }
    Ok(None)
}

// P-72/P-73/P-74/P-12.4: adapt the shared parent AST and all charged
// site bindings to the component contract, without canonical admission.
fn parse_carbon_component(
    word: &str,
    count: usize,
) -> Result<Option<ParsedIonicName>, NamingFailure> {
    // P-75.2/P-77: a salt component is a complete molecular ion, not a
    // free substituent. Direct site grammar precedes optional PIN analysis.
    if let Some(parsed) = super::carbon_radical_ion::parse_carbon_radical_ion_structure(
        word,
        crate::NameInterpretationContext::Molecular,
    )? {
        let mut graph = parsed.graph;
        graph.components[0].count = count as u32;
        return Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
            hydrohalide_adduct: None,
            component_asts: vec![IonicComponentAst::CarbonRadicalIon {
                precursor: parsed.ionic_ast.precursor.clone(),
                general_form: parsed.ionic_ast.general_form,
                sites: parsed.ionic_ast.sites,
                radicals: parsed.radical_sites,
                atoms: graph.components[0].atoms.clone(),
                count: count as u32,
            }],
            graph,
            input_name: word.into(),
            precursor_ast: parsed.ionic_ast.precursor,
            general_form: parsed.ionic_ast.general_form,
            retained_general_anion: false,
            systematic_alcohol: false,
            nitrogen_substituents: vec![],
            hydrogen_acid_form: false,
            retained_acid_basis: false,
        }));
    }
    let Some(parsed) = super::carbon_ion::parse_carbon_ion(word)? else {
        return Ok(None);
    };
    let mut graph = parsed.graph;
    graph.components[0].count = count as u32;
    Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
        hydrohalide_adduct: None,
        component_asts: vec![IonicComponentAst::Carbon {
            precursor: parsed.precursor.clone(),
            general_form: parsed.general_form,
            sites: parsed.sites,
            atoms: graph.components[0].atoms.clone(),
            count: count as u32,
        }],
        graph,
        input_name: word.into(),
        precursor_ast: parsed.precursor,
        general_form: parsed.general_form,
        retained_general_anion: false,
        systematic_alcohol: false,
        nitrogen_substituents: vec![],
        hydrogen_acid_form: false,
        retained_acid_basis: false,
    }))
}

// P-77.1.1: independently interpret the lexical counteranion into actual
// atoms/bonds/H/charge. No whole organic salt graph is a parser template.
fn append_counteranion(graph: &mut ChemicalGraphV1, word: &str) -> Result<(), NamingFailure> {
    let mut ids = Vec::new();
    if let Some(&(z, _)) = HALIDE_ANIONS.iter().find(|&&(_, w)| w == word) {
        let id = "inorganic-halide".to_owned();
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: z,
            isotope: None,
            formal_charge: -1,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        ids.push(id);
    } else if matches!(word, "sulfate" | "hydrogen sulfate") {
        let sulfur = "inorganic-sulfur".to_owned();
        graph.atoms.push(AtomV1 {
            id: sulfur.clone(),
            atomic_number: 16,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        ids.push(sulfur.clone());
        for n in 0..4 {
            let id = format!("inorganic-oxygen-{n}");
            let hydroxy = n == 3 && word == "hydrogen sulfate";
            graph.atoms.push(AtomV1 {
                id: id.clone(),
                atomic_number: 8,
                isotope: None,
                formal_charge: if n < 2 || hydroxy { 0 } else { -1 },
                radical: RadicalState::None,
                implicit_hydrogens: u8::from(hydroxy),
            });
            graph.bonds.push(BondV1 {
                id: format!("inorganic-sulfur-bond-{n}"),
                atoms: [sulfur.clone(), id.clone()],
                kind: if n < 2 {
                    BondKind::Double
                } else {
                    BondKind::Single
                },
                dative_direction: None,
            });
            ids.push(id);
        }
    } else {
        return Err(unsupported("inorganic counteranion grammar"));
    }
    graph.components.push(ComponentV1 {
        id: "inorganic-counteranion".into(),
        atoms: ids,
        count: 1,
    });
    Ok(())
}

// P-73.1.2.1/P-62.6.1: the organic word is interpreted independently of
// counterion choice, multiplicity and selected naming analysis.
// P-73.1.2.1/P-16.3.5: cationic characteristic suffix count is
// distinct from an outer component multiplier. Basic source variants remain
// chemically interpretable but cannot borrow PIN/general qualification.
fn parse_polyaminium_word(name: &str) -> Result<Option<ParsedIonicName>, NamingFailure> {
    let (stem, framed) = if let Some(s) = name.strip_suffix("(aminium)") {
        (s, true)
    } else if let Some(s) = name.strip_suffix("aminium") {
        (s, false)
    } else {
        return Ok(None);
    };
    let Some((before, term)) = stem.rsplit_once('-') else {
        return Ok(None);
    };
    let complex = super::fundamentals::parse_complex_numerical_term(term).ok();
    let Some(count) = complex
        .or_else(|| super::fundamentals::parse_basic_numerical_term(term).ok())
        .or_else(|| super::fundamentals::parse_basic_numerical_term(&format!("{term}a")).ok())
        .filter(|n| *n >= 2)
    else {
        return Ok(None);
    };
    let basic = super::fundamentals::basic_numerical_term(count).map_err(|m| unsupported(&m))?;
    let neutral = format!("{before}-{}amine", basic.trim_end_matches('a'));
    let Some(mut ast) = super::organic_parser::parse_organic_ast_for_aminium(&neutral)? else {
        return Ok(None);
    };
    if !ast.nitrogen_children.is_empty() {
        return Err(unsupported(
            "multi-N substituted cation source requires typed N-site identities",
        ));
    }
    ast.unqualified_syntax |= !framed || complex.is_none();
    let parsed = super::organic_parser::interpret_mapped_organic_ast(ast)?;
    let Some(super::organic_parser::OrganicPrincipalGroupAtoms::Polyamine { sites }) =
        &parsed.principal_group
    else {
        return Ok(None);
    };
    if sites.len() != count {
        return Err(invalid(
            "polyaminium suffix count differs from actual N sites",
        ));
    }
    let nitrogens = sites.iter().map(|(_, n)| n.clone()).collect::<Vec<_>>();
    let mut graph = parsed.graph;
    // P-73.1.2.1: each typed suffix denotes a hydron on that actual N.
    for a in graph.atoms.iter_mut().filter(|a| nitrogens.contains(&a.id)) {
        a.formal_charge = 1;
        a.implicit_hydrogens += 1;
    }
    crate::engine::validate_public_graph_semantics(&graph)?;
    let precursor_ast = parsed.ast;
    let general_form = precursor_ast.general_form;
    Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
        graph: graph.clone(),
        input_name: name.into(),
        hydrohalide_adduct: None,
        component_asts: vec![IonicComponentAst::Organic {
            precursor: precursor_ast.clone(),
            site: OrganicIonicSiteAst::Nitrogens(nitrogens),
            supplied_designation: None,
            nitrogen_substituents: vec![],
            atoms: graph.components[0].atoms.clone(),
            count: 1,
        }],
        precursor_ast,
        general_form,
        retained_general_anion: false,
        systematic_alcohol: false,
        nitrogen_substituents: vec![],
        hydrogen_acid_form: false,
        retained_acid_basis: false,
    }))
}

fn parse_aminium_cation_word(name: &str) -> Result<Option<ParsedIonicName>, NamingFailure> {
    if let Some(parsed)=parse_polyaminium_word(name)? {return Ok(Some(parsed));}
    // P-62/P-73: parse the full neutral-parent syntax to an AST first;
    // remove its typed N children before constructing a private NH2 reference,
    // so quaternary names never pass through an impossible neutral N graph.
    let neutral = [
        ("anilinium", "aniline"),
        ("benzenaminium", "benzenamine"),
        ("aminium", "amine"),
    ]
    .into_iter()
    .find_map(|(ending, replacement)| {
        name.strip_suffix(ending)
            .map(|prefix| format!("{prefix}{replacement}"))
    });
    let ast = if let Some(neutral) = neutral {
        super::organic_parser::parse_organic_ast_for_aminium(&neutral)?
    } else {
        super::amine_parser::general_amine_ast(name, 1)?
    };
    let Some(mut ast) = ast else { return Ok(None) };
    let nitrogen_substituents = std::mem::take(&mut ast.nitrogen_children);
    let parsed = super::organic_parser::interpret_mapped_organic_ast(ast)?;
    let super::organic_parser::OrganicPrincipalAst::Amine { locant } = parsed.ast.principal else {
        return Ok(None);
    };
    let _ = locant;
    let nitrogen = match &parsed.principal_group {
        Some(super::organic_parser::OrganicPrincipalGroupAtoms::Amine { nitrogen, .. }) => {
            nitrogen.clone()
        }
        _ => return Err(invalid("aminium AST lacks its mapped amino group")),
    };
    let precursor_ast = parsed.ast;
    let general_form = precursor_ast.general_form;
    let mut graph = parsed.graph;
    // P-62.2.2/P-73.1.2.1: shared actual child construction, with cationic valence4.
    super::amine_plan::append_n_children(&mut graph, &nitrogen, &nitrogen_substituents, 1)?;
    crate::engine::validate_public_graph_semantics(&graph)?;
    Ok(Some(ParsedIonicName {
        whole_syntax_qualified: true,
        hydrohalide_adduct: None,
        component_asts: vec![IonicComponentAst::Organic {
            precursor: precursor_ast.clone(),
            site: OrganicIonicSiteAst::Nitrogen(nitrogen),
            supplied_designation: (general_form && !precursor_ast.unqualified_syntax)
                .then_some(super::general::NameDesignation::GeneralSystematic),
            nitrogen_substituents: nitrogen_substituents.clone(),
            atoms: graph.components[0].atoms.clone(),
            count: 1,
        }],
        graph,
        input_name: name.into(),
        precursor_ast,
        general_form,
        retained_general_anion: false,
        systematic_alcohol: false,
        nitrogen_substituents,
        hydrogen_acid_form: false,
        retained_acid_basis: false,
    }))
}
