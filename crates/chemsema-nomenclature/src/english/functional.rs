use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OxygenFunctionClass {
    Alcohol,
    Ether,
    Ketone,
    Aldehyde,
    CarboxylicAcid,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6421RetainedKetoneStatus {
    PreferredPin,
    GeneralOnly,
    ObsoleteRejected,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6421RetainedKetoneName {
    pub retained_name: &'static str,
    pub status: P6421RetainedKetoneStatus,
    pub preferred_name: &'static str,
    pub substitution_boundary: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P64221AcyclicKetoneMethod {
    PreferredSubstitutive,
    GeneralFunctionalClass,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P64221AcyclicKetoneName {
    pub input_name: String,
    pub method: P64221AcyclicKetoneMethod,
    pub preferred_name: String,
    pub functional_class_name: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6451CarbonylPrefixKind {
    Oxo,
    Acyl,
    Carbonyl,
    Formyl,
    GeneralOnlyAcetonyl,
    NotRecommended,
}

pub fn p64_5_1_carbonyl_prefix_kind(prefix: &str) -> Result<P6451CarbonylPrefixKind, String> {
    match prefix {
        "oxo" => Ok(P6451CarbonylPrefixKind::Oxo),
        "acetyl" | "propanoyl" | "benzoyl" => Ok(P6451CarbonylPrefixKind::Acyl),
        "carbonyl" => Ok(P6451CarbonylPrefixKind::Carbonyl),
        "formyl" => Ok(P6451CarbonylPrefixKind::Formyl),
        "acetonyl" => Ok(P6451CarbonylPrefixKind::GeneralOnlyAcetonyl),
        "acetonylidene" | "acetonylidyne" => Ok(P6451CarbonylPrefixKind::NotRecommended),
        _ => Err(format!(
            "P-64.5.1 does not define `{prefix}` as a ketone carbonyl prefix in the supported table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P6471CarbonylAnalogueSeniority {
    Oxo,
    Thioxo,
    Selenoxo,
    Telluroxo,
    HydroxyOrChalcogenAnalogue,
    AmineOrImine,
}

pub fn p64_7_1_carbonyl_seniority_key(
    group: &str,
) -> Result<P6471CarbonylAnalogueSeniority, String> {
    match group {
        "oxo" | "ketone" => Ok(P6471CarbonylAnalogueSeniority::Oxo),
        "thioxo" | "thioketone" => Ok(P6471CarbonylAnalogueSeniority::Thioxo),
        "selenoxo" | "selenoketone" => Ok(P6471CarbonylAnalogueSeniority::Selenoxo),
        "telluroxo" | "telluroketone" => Ok(P6471CarbonylAnalogueSeniority::Telluroxo),
        "hydroxy" | "sulfanyl" | "selanyl" | "tellanyl" => {
            Ok(P6471CarbonylAnalogueSeniority::HydroxyOrChalcogenAnalogue)
        }
        "amino" | "imino" => Ok(P6471CarbonylAnalogueSeniority::AmineOrImine),
        _ => Err(format!(
            "P-64.7.1 does not define a carbonyl seniority key for `{group}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6511RetainedAcidStatus {
    PreferredPin,
    GeneralSubstitutionAllowed,
    GeneralFunctionalizationOnly,
    NaturalProductGeneralOnly,
    ObsoleteRejected,
}

pub fn p65_1_1_retained_carboxylic_acid_status(
    name: &str,
) -> Result<P6511RetainedAcidStatus, String> {
    match name {
        "formic acid" | "oxalic acid" | "acetic acid" | "benzoic acid" | "oxamic acid" => {
            Ok(P6511RetainedAcidStatus::PreferredPin)
        }
        "2-furoic acid" | "3-furoic acid" | "isophthalic acid" | "phthalic acid"
        | "terephthalic acid" => Ok(P6511RetainedAcidStatus::GeneralSubstitutionAllowed),
        "acrylic acid"
        | "adipic acid"
        | "butyric acid"
        | "cinnamic acid"
        | "fumaric acid"
        | "glutaric acid"
        | "malonic acid"
        | "methacrylic acid"
        | "isonicotinic acid"
        | "maleic acid"
        | "1-naphthoic acid"
        | "2-naphthoic acid"
        | "nicotinic acid"
        | "oleic acid"
        | "palmitic acid"
        | "propionic acid"
        | "stearic acid"
        | "succinic acid"
        | "peracetic acid"
        | "perbenzoic acid"
        | "performic acid"
        | "ethylenediaminetetraacetic acid" => {
            Ok(P6511RetainedAcidStatus::GeneralFunctionalizationOnly)
        }
        "citric acid" | "glyceric acid" | "lactic acid" | "pyruvic acid" | "tartaric acid" => {
            Ok(P6511RetainedAcidStatus::NaturalProductGeneralOnly)
        }
        "propiolic acid" | "isobutyric acid" | "acetoacetic acid" | "anthranilic acid"
        | "benzilic acid" | "glycolic acid" | "glyoxylic acid" => {
            Ok(P6511RetainedAcidStatus::ObsoleteRejected)
        }
        _ => Err(format!(
            "P-65.1.1 does not retain carboxylic acid name `{name}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P65121CarboxylicAcidSuffixKind {
    OicAcid,
    CarboxylicAcid,
    CarboxyPrefix,
    RetainedPinException,
}

pub fn p65_1_2_1_carboxylic_acid_suffix_kind(
    name: &str,
) -> Result<P65121CarboxylicAcidSuffixKind, String> {
    match p65_1_1_retained_carboxylic_acid_status(name) {
        Ok(P6511RetainedAcidStatus::PreferredPin) => {
            return Ok(P65121CarboxylicAcidSuffixKind::RetainedPinException);
        }
        Ok(_) | Err(_) => {}
    }
    if name.ends_with("oic acid") {
        Ok(P65121CarboxylicAcidSuffixKind::OicAcid)
    } else if name.ends_with("carboxylic acid") {
        Ok(P65121CarboxylicAcidSuffixKind::CarboxylicAcid)
    } else if name.contains("carboxy") {
        Ok(P65121CarboxylicAcidSuffixKind::CarboxyPrefix)
    } else {
        Err(format!(
            "P-65.1.2.1 does not classify `{name}` as a systematic carboxylic acid form"
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum P65124SubstitutedAcidPrefixClass {
    Amino,
    Bromo,
    Chloro,
    Fluoro,
    Hydroxy,
    Imino,
    Nitro,
    Oxo,
}

pub fn p65_1_2_4_substituted_acid_prefix_class(
    prefix: &str,
) -> Result<P65124SubstitutedAcidPrefixClass, String> {
    match prefix {
        "amino" => Ok(P65124SubstitutedAcidPrefixClass::Amino),
        "bromo" => Ok(P65124SubstitutedAcidPrefixClass::Bromo),
        "chloro" => Ok(P65124SubstitutedAcidPrefixClass::Chloro),
        "fluoro" => Ok(P65124SubstitutedAcidPrefixClass::Fluoro),
        "hydroxy" => Ok(P65124SubstitutedAcidPrefixClass::Hydroxy),
        "imino" => Ok(P65124SubstitutedAcidPrefixClass::Imino),
        "nitro" => Ok(P65124SubstitutedAcidPrefixClass::Nitro),
        "oxo" => Ok(P65124SubstitutedAcidPrefixClass::Oxo),
        "methylthio" | "anthranilic" | "acetoacetic" | "butyric" => Err(format!(
            "P-65.1.2.4 requires systematic detachable prefixes, not `{prefix}`"
        )),
        _ => Err(format!(
            "P-65.1.2.4 does not classify substituted-acid prefix `{prefix}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6661AldehydeNameMethod {
    AlSuffix,
    CarbaldehydeSuffix,
    RetainedPin,
    RetainedGeneralOnly,
    OxoPrefix,
    FormylPrefix,
}

pub fn p66_6_1_aldehyde_name_method(name: &str) -> Result<P6661AldehydeNameMethod, String> {
    match name {
        "formaldehyde" | "acetaldehyde" | "benzaldehyde" => {
            Ok(P6661AldehydeNameMethod::RetainedPin)
        }
        "furaldehyde" | "phthalaldehyde" | "isophthalaldehyde" | "terephthalaldehyde"
        | "propionaldehyde" | "succinaldehyde" => Ok(P6661AldehydeNameMethod::RetainedGeneralOnly),
        _ if name.ends_with("carbaldehyde") => Ok(P6661AldehydeNameMethod::CarbaldehydeSuffix),
        _ if name.ends_with("al") || name.ends_with("dial") => {
            Ok(P6661AldehydeNameMethod::AlSuffix)
        }
        _ if name.contains("oxo") => Ok(P6661AldehydeNameMethod::OxoPrefix),
        _ if name.contains("formyl") => Ok(P6661AldehydeNameMethod::FormylPrefix),
        _ => Err(format!(
            "P-66.6.1 does not classify aldehyde name `{name}` in the supported method table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6664PolyfunctionalAldehydePrefixClass {
    Oxo,
    Hydroxy,
    Amino,
    Imino,
    Formyl,
}

pub fn p66_6_4_polyfunctional_aldehyde_prefix_class(
    prefix: &str,
) -> Result<P6664PolyfunctionalAldehydePrefixClass, String> {
    match prefix {
        "oxo" => Ok(P6664PolyfunctionalAldehydePrefixClass::Oxo),
        "hydroxy" => Ok(P6664PolyfunctionalAldehydePrefixClass::Hydroxy),
        "amino" => Ok(P6664PolyfunctionalAldehydePrefixClass::Amino),
        "imino" => Ok(P6664PolyfunctionalAldehydePrefixClass::Imino),
        "formyl" => Ok(P6664PolyfunctionalAldehydePrefixClass::Formyl),
        "salicylaldehyde" | "furfural" | "butyraldehyde" => Err(format!(
            "P-66.6.4 requires systematic aldehyde prefixes, not `{prefix}`"
        )),
        _ => Err(format!(
            "P-66.6.4 does not classify aldehyde-prefix token `{prefix}`"
        )),
    }
}

pub fn p64_2_1_retained_ketone_name_status(
    retained_name: &str,
) -> Result<P6421RetainedKetoneName, String> {
    match retained_name {
        "chalcone" => Ok(P6421RetainedKetoneName {
            retained_name: "chalcone",
            status: P6421RetainedKetoneStatus::PreferredPin,
            preferred_name: "chalcone",
            substitution_boundary: "PIN only for the trans/(E) chalcone skeleton with substitution limited to ring characteristic groups lower than ketone",
        }),
        "acetone" => Ok(P6421RetainedKetoneName {
            retained_name: "acetone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "propan-2-one",
            substitution_boundary: "general nomenclature retained name; substitutive name is the PIN",
        }),
        "ketene" => Ok(P6421RetainedKetoneName {
            retained_name: "ketene",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "ethenone",
            substitution_boundary: "general nomenclature retained name; substitution restricted to the P-15.1.8.2 prefix boundary",
        }),
        "acetophenone" => Ok(P6421RetainedKetoneName {
            retained_name: "acetophenone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "1-phenylethan-1-one",
            substitution_boundary: "general nomenclature retained name with no substitution allowed",
        }),
        "benzophenone" => Ok(P6421RetainedKetoneName {
            retained_name: "benzophenone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "diphenylmethanone",
            substitution_boundary: "general nomenclature retained name with no substitution allowed",
        }),
        "1,4-benzoquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "1,4-benzoquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "cyclohexa-2,5-diene-1,4-dione",
            substitution_boundary: "general nomenclature retained name on the corresponding quinone structure",
        }),
        "naphthoquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "naphthoquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "locanted fused-ring dione name",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        "anthraquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "anthraquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "locanted fused-ring dione name",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        "acenaphthoquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "acenaphthoquinone",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "isoquinolone" => Ok(P6421RetainedKetoneName {
            retained_name: "isoquinolone",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "quinolone" => Ok(P6421RetainedKetoneName {
            retained_name: "quinolone",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "pyrrolidone" => Ok(P6421RetainedKetoneName {
            retained_name: "pyrrolidone",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "benzil" => Ok(P6421RetainedKetoneName {
            retained_name: "benzil",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "biacetyl" => Ok(P6421RetainedKetoneName {
            retained_name: "biacetyl",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        "propiophenone" => Ok(P6421RetainedKetoneName {
            retained_name: "propiophenone",
            status: P6421RetainedKetoneStatus::ObsoleteRejected,
            preferred_name: "systematic ketone name required",
            substitution_boundary: "formerly used trivial ketone name is not accepted even in general nomenclature",
        }),
        _ => Err(format!(
            "P-64.2.1 does not retain ketone name `{retained_name}`"
        )),
    }
}

pub fn p64_2_2_1_acyclic_ketone_name_method(name: &str) -> Result<P64221AcyclicKetoneName, String> {
    if name.trim() != name || name.is_empty() {
        return Err("P-64.2.2.1 acyclic ketone name is empty or has surrounding whitespace".into());
    }
    if let Ok(parsed) = parse_oxygen_name(name)
        && parsed.class == OxygenFunctionClass::Ketone
        && parsed
            .locants
            .iter()
            .all(|locant| *locant > 1 && *locant < parsed.carbon_count)
    {
        return Ok(P64221AcyclicKetoneName {
            input_name: name.into(),
            method: P64221AcyclicKetoneMethod::PreferredSubstitutive,
            preferred_name: parsed.canonical_name,
            functional_class_name: None,
        });
    }

    let Some(groups) = name.strip_suffix(" ketone") else {
        return Err("P-64.2.2.1 functional-class ketone name must end in ` ketone`".into());
    };
    let parts = groups.split_whitespace().collect::<Vec<_>>();
    if parts.len() != 2 {
        return Err("P-64.2.2.1 current functional-class parser expects two group names".into());
    }
    let left = simple_alkyl_group_carbons(parts[0])
        .ok_or_else(|| format!("unsupported P-64.2.2.1 ketone group `{}`", parts[0]))?;
    let right = simple_alkyl_group_carbons(parts[1])
        .ok_or_else(|| format!("unsupported P-64.2.2.1 ketone group `{}`", parts[1]))?;
    let canonical_groups = {
        let mut sorted = [parts[0], parts[1]];
        sorted.sort();
        format!("{} {} ketone", sorted[0], sorted[1])
    };
    if canonical_groups != name {
        return Err(
            "P-64.2.2.1 functional-class ketone groups must be cited alphanumerically".into(),
        );
    }
    let total = left + right + 1;
    if total >= ALKANE_ROOTS.len() {
        return Err("P-64.2.2.1 current functional-class parser exceeds C20 root table".into());
    }
    let locant = left.min(right) + 1;
    Ok(P64221AcyclicKetoneName {
        input_name: name.into(),
        method: P64221AcyclicKetoneMethod::GeneralFunctionalClass,
        preferred_name: format!("{}an-{locant}-one", ALKANE_ROOTS[total]),
        functional_class_name: Some(canonical_groups),
    })
}

fn simple_alkyl_group_carbons(group: &str) -> Option<usize> {
    ALKANE_ROOTS
        .iter()
        .enumerate()
        .skip(1)
        .find_map(|(carbons, root)| (group == format!("{root}yl")).then_some(carbons))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnglishOxygenNameParseResult {
    pub class: OxygenFunctionClass,
    pub carbon_count: usize,
    pub locants: Vec<usize>,
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Debug, Clone)]
struct FunctionalParent {
    path: Vec<usize>,
    observations: Vec<(OxygenFunctionClass, usize)>,
    double_locants: Vec<usize>,
    triple_locants: Vec<usize>,
    alkyl_prefix: String,
}

pub fn name_organic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    if graph.atoms.iter().all(|atom| atom.atomic_number == 6) {
        return super::cyclic::name_hydrocarbon(graph);
    }
    if graph
        .atoms
        .iter()
        .all(|atom| matches!(atom.atomic_number, 6 | 9 | 17 | 35 | 53))
    {
        return super::halogen::name_halogen_compound(graph);
    }
    name_oxygen_compound(graph)
}

pub fn name_oxygen_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1 || graph.components[0].count != 1 || !graph.stereo.is_empty() {
        return Err(unsupported(
            "multiple components or stereochemistry",
            "P-6 current oxygen slice",
        ));
    }
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 8)
            || atom.isotope.is_some()
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside neutral C/O scope",
            "P-6 current oxygen slice",
        ));
    }

    if let Some(result) = name_aromatic_benzene_polyol(graph)? {
        return Ok(result);
    }

    if let Some(result) = name_p63_1_hydroxy_special(graph)? {
        return Ok(result);
    }

    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = by_id[bond.atoms[0].as_str()];
        let right = by_id[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }
    validate_valence(graph, &adjacency)?;

    if let Some(result) = name_simple_monoester(graph, &adjacency)? {
        return Ok(result);
    }

    if let Ok(result) = name_simple_ether(graph, &adjacency) {
        return Ok(result);
    }

    let carbons: Vec<usize> = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect();
    if carbons.is_empty() || carbons.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            "zero or more than twenty carbons",
            "P-14 numerical terms",
        ));
    }
    let mut observed_atoms = Vec::<(OxygenFunctionClass, usize)>::new();
    let mut consumed_oxygen = std::collections::HashSet::new();
    for &carbon in &carbons {
        let double_o: Vec<usize> = adjacency[carbon]
            .iter()
            .filter_map(|(node, kind)| {
                (graph.atoms[*node].atomic_number == 8 && *kind == BondKind::Double)
                    .then_some(*node)
            })
            .collect();
        let hydroxy_o: Vec<usize> = adjacency[carbon]
            .iter()
            .filter_map(|(node, kind)| {
                (graph.atoms[*node].atomic_number == 8
                    && *kind == BondKind::Single
                    && graph.atoms[*node].implicit_hydrogens == 1)
                    .then_some(*node)
            })
            .collect();
        if double_o.len() > 1 || hydroxy_o.len() > 1 {
            return Err(unsupported(
                "unsupported oxygen attachment pattern",
                "P-63 to P-66",
            ));
        }
        if let Some(&oxo) = double_o.first() {
            consumed_oxygen.insert(oxo);
            if let Some(&hydroxy) = hydroxy_o.first() {
                consumed_oxygen.insert(hydroxy);
                observed_atoms.push((OxygenFunctionClass::CarboxylicAcid, carbon));
            } else if graph.atoms[carbon].implicit_hydrogens > 0 {
                observed_atoms.push((OxygenFunctionClass::Aldehyde, carbon));
            } else {
                observed_atoms.push((OxygenFunctionClass::Ketone, carbon));
            }
        } else if let Some(&hydroxy) = hydroxy_o.first() {
            consumed_oxygen.insert(hydroxy);
            observed_atoms.push((OxygenFunctionClass::Alcohol, carbon));
        }
    }
    let oxygen_count = graph
        .atoms
        .iter()
        .filter(|atom| atom.atomic_number == 8)
        .count();
    if consumed_oxygen.len() != oxygen_count || observed_atoms.is_empty() {
        return Err(unsupported(
            "ether, peroxide, or unrecognized oxygen pattern",
            "P-63 to P-66",
        ));
    }
    let principal = observed_atoms
        .iter()
        .map(|(class, _)| *class)
        .min_by_key(|class| seniority(*class))
        .unwrap();
    let selected =
        select_functional_parent(graph, &carbons, &adjacency, &observed_atoms, principal)?;
    let mut principal_locants: Vec<usize> = selected
        .observations
        .iter()
        .filter_map(|(class, locant)| (*class == principal).then_some(*locant))
        .collect();
    principal_locants.sort_unstable();
    validate_class_positions(principal, selected.path.len(), &principal_locants)?;
    let mut result = if selected
        .observations
        .iter()
        .all(|(class, _)| *class == principal)
    {
        render_functional_result(
            principal,
            selected.path.len(),
            &principal_locants,
            &selected.double_locants,
            &selected.triple_locants,
        )?
    } else {
        render_mixed_result(
            principal,
            selected.path.len(),
            &selected.observations,
            &selected.double_locants,
            &selected.triple_locants,
        )?
    };
    if !selected.alkyl_prefix.is_empty() {
        result.name = merge_detachable_prefixes(&selected.alkyl_prefix, &result.name);
        result.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.functional.parent-and-alkyl-prefixes".into(),
            source_section: "P-44, P-45".into(),
            summary: "selected the functional parent before rendering remaining simple alkyl branches as prefixes".into(),
        });
    }
    Ok(result)
}

fn merge_detachable_prefixes(alkyl_prefix: &str, base_name: &str) -> String {
    let (mut prefixes, parent) = split_supported_leading_prefixes(base_name);
    prefixes.push(alkyl_prefix.to_string());
    prefixes.sort_by(|left, right| {
        detachable_prefix_key(left)
            .cmp(&detachable_prefix_key(right))
            .then_with(|| left.cmp(right))
    });
    format!("{}{}", prefixes.join("-"), parent)
}

fn split_supported_leading_prefixes(name: &str) -> (Vec<String>, &str) {
    let mut prefixes = Vec::new();
    let mut rest = name;
    loop {
        let Some((locant, after_locant)) = rest.split_once('-') else {
            break;
        };
        if locant
            .split(',')
            .any(|part| part.is_empty() || part.parse::<usize>().is_err())
        {
            break;
        }
        let Some((word, tail)) = [
            "tetrahydroxy",
            "trihydroxy",
            "dihydroxy",
            "hydroxy",
            "tetraoxo",
            "trioxo",
            "dioxo",
            "oxo",
        ]
        .into_iter()
        .find_map(|word| after_locant.strip_prefix(word).map(|tail| (word, tail))) else {
            break;
        };
        prefixes.push(format!("{locant}-{word}"));
        rest = tail.strip_prefix('-').unwrap_or(tail);
    }
    (prefixes, rest)
}

fn detachable_prefix_key(prefix: &str) -> String {
    let core = prefix
        .split_once('-')
        .map(|(_, word)| word)
        .unwrap_or(prefix)
        .to_ascii_lowercase();
    for multiplier in [
        "bis", "tris", "tetrakis", "di", "tri", "tetra", "penta", "hexa",
    ] {
        if let Some(base) = core.strip_prefix(multiplier) {
            return base.to_string();
        }
    }
    core
}

fn suffix_multiplier(multiplier: &str) -> &str {
    multiplier.strip_suffix('a').unwrap_or(multiplier)
}

fn name_aromatic_benzene_polyol(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    let by_id = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let mut adjacency = vec![Vec::<(usize, BondKind)>::new(); graph.atoms.len()];
    for bond in &graph.bonds {
        let left = by_id[bond.atoms[0].as_str()];
        let right = by_id[bond.atoms[1].as_str()];
        adjacency[left].push((right, bond.kind));
        adjacency[right].push((left, bond.kind));
    }

    let carbons = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if carbons.len() != 6 {
        return Ok(None);
    }
    let carbon_set = carbons
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut hydroxy_carbons = Vec::new();
    for &carbon in &carbons {
        let carbon_neighbors = adjacency[carbon]
            .iter()
            .filter_map(|(neighbor, kind)| {
                (carbon_set.contains(neighbor) && *kind == BondKind::Aromatic).then_some(*neighbor)
            })
            .collect::<Vec<_>>();
        if carbon_neighbors.len() != 2 {
            return Ok(None);
        }
        for &(neighbor, kind) in &adjacency[carbon] {
            if carbon_set.contains(&neighbor) {
                continue;
            }
            let oxygen = &graph.atoms[neighbor];
            if oxygen.atomic_number != 8
                || kind != BondKind::Single
                || oxygen.implicit_hydrogens != 1
                || adjacency[neighbor].len() != 1
            {
                return Ok(None);
            }
            hydroxy_carbons.push(carbon);
        }
    }
    if hydroxy_carbons.is_empty() || hydroxy_carbons.len() + carbons.len() != graph.atoms.len() {
        return Ok(None);
    }

    let mut candidates = Vec::new();
    for order in benzene_ring_numberings(&carbons) {
        let positions = order
            .iter()
            .enumerate()
            .map(|(index, node)| (*node, index + 1))
            .collect::<std::collections::HashMap<_, _>>();
        let mut locants = hydroxy_carbons
            .iter()
            .map(|carbon| *positions.get(carbon).unwrap())
            .collect::<Vec<_>>();
        locants.sort_unstable();
        candidates.push(locants);
    }
    candidates.sort();
    let locants = &candidates[0];
    let (name, kind) = match locants.as_slice() {
        [1] => ("phenol".into(), NameKind::Retained),
        _ => {
            let multiplier = MULTIPLIERS
                .get(locants.len())
                .ok_or_else(|| unsupported("hydroxy multiplicity outside P-16.3", "P-16.3"))?;
            let suffix_multiplier = suffix_multiplier(multiplier);
            (
                format!(
                    "benzene-{}-{}ol",
                    locants
                        .iter()
                        .map(usize::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    suffix_multiplier
                ),
                NameKind::Preferred,
            )
        }
    };
    Ok(Some(NamingResult {
        name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-22.benzene-aromatic-parent".into(),
                source_section: "P-22".into(),
                summary: "recognized the six-carbon aromatic ring as a benzene parent".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-63.1.aromatic-polyol".into(),
                source_section: "P-63.1".into(),
                summary: "used hydroxy suffix nomenclature for supported phenol and benzene polyol graphs"
                    .into(),
            },
        ],
        warnings: vec![
            "This route currently covers only one benzene ring bearing hydroxy substituents and no other substituents.".into(),
        ],
    }))
}

fn benzene_ring_numberings(carbons: &[usize]) -> Vec<Vec<usize>> {
    let mut output = Vec::new();
    for start in 0..carbons.len() {
        for reverse in [false, true] {
            output.push(
                (0..carbons.len())
                    .map(|offset| {
                        let index = if reverse {
                            (start + carbons.len() - offset) % carbons.len()
                        } else {
                            (start + offset) % carbons.len()
                        };
                        carbons[index]
                    })
                    .collect(),
            );
        }
    }
    output
}

fn name_simple_monoester(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Result<Option<NamingResult>, NamingFailure> {
    let mut ester_centers = Vec::new();
    for (carbon, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let oxo = adjacency[carbon]
            .iter()
            .filter_map(|(neighbor, kind)| {
                (graph.atoms[*neighbor].atomic_number == 8 && *kind == BondKind::Double)
                    .then_some(*neighbor)
            })
            .collect::<Vec<_>>();
        let ester_oxygen = adjacency[carbon]
            .iter()
            .filter_map(|(neighbor, kind)| {
                if graph.atoms[*neighbor].atomic_number != 8
                    || *kind != BondKind::Single
                    || graph.atoms[*neighbor].implicit_hydrogens != 0
                {
                    return None;
                }
                let alkyl = adjacency[*neighbor]
                    .iter()
                    .filter_map(|(other, other_kind)| {
                        (*other != carbon
                            && graph.atoms[*other].atomic_number == 6
                            && *other_kind == BondKind::Single)
                            .then_some(*other)
                    })
                    .collect::<Vec<_>>();
                if alkyl.len() == 1 {
                    Some((*neighbor, alkyl[0]))
                } else {
                    None
                }
            })
            .collect::<Vec<_>>();
        if oxo.len() == 1 && ester_oxygen.len() == 1 {
            ester_centers.push((carbon, oxo[0], ester_oxygen[0].0, ester_oxygen[0].1));
        }
    }
    if ester_centers.is_empty() {
        return Ok(None);
    }
    if ester_centers.len() != 1 {
        return Err(unsupported(
            "polyester or anhydride pattern outside the current monoester slice",
            "P-65.6.3.3.2 to P-65.6.3.3.5",
        ));
    }

    let (carbonyl_carbon, _oxo, ester_oxygen, alkyl_first) = ester_centers[0];
    if reaches_without_node(adjacency, alkyl_first, carbonyl_carbon, ester_oxygen) {
        return Err(unsupported(
            "cyclic ester outside the current monoester slice",
            "P-65.6.3.5",
        ));
    }
    let alkyl_name = simple_saturated_alkyl_name(graph, adjacency, ester_oxygen, alkyl_first)?;
    let acid_graph = acid_graph_for_ester(graph, adjacency, carbonyl_carbon, ester_oxygen)?;
    let acid = name_oxygen_compound(&acid_graph)?;
    let carboxylate = carboxylate_name_from_acid(&acid.name)?;
    let mut decisions = acid.decisions;
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-65.6.3.1".into(),
        source_section: "P-65.6.3.1".into(),
        summary: "recognized the carboxylic ester functional derivative pattern R-C(=O)-O-R′"
            .into(),
    });
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-65.6.3.3.1".into(),
        source_section: "P-65.6.3.3.1".into(),
        summary: "formed a supported monoester name from a simple alcohol-derived alkyl component and a carboxylate component".into(),
    });
    decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-65.6.3.3.6".into(),
        source_section: "P-65.6.3.3.6".into(),
        summary: "kept the ester in the acid-derivative route instead of treating the O-alkyl group as an ether prefix for a preferred name".into(),
    });
    Ok(Some(NamingResult {
        name: format!("{alkyl_name} {carboxylate}"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }))
}

fn reaches_without_node(
    adjacency: &[Vec<(usize, BondKind)>],
    start: usize,
    target: usize,
    blocked: usize,
) -> bool {
    let mut stack = vec![start];
    let mut seen = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if node == target {
            return true;
        }
        if !seen.insert(node) {
            continue;
        }
        for &(next, _) in &adjacency[node] {
            if next != blocked && !seen.contains(&next) {
                stack.push(next);
            }
        }
    }
    false
}

fn simple_saturated_alkyl_name(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
    oxygen: usize,
    first: usize,
) -> Result<String, NamingFailure> {
    let mut stack = vec![first];
    let mut seen = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        if graph.atoms[node].atomic_number != 6 {
            return Err(unsupported(
                "ester alcohol component contains a noncarbon atom",
                "P-65.6.3.3.1",
            ));
        }
        for &(next, kind) in &adjacency[node] {
            if next == oxygen {
                continue;
            }
            if kind != BondKind::Single || graph.atoms[next].atomic_number != 6 {
                return Err(unsupported(
                    "ester alcohol component outside the saturated alkyl slice",
                    "P-65.6.3.3.1",
                ));
            }
            if !seen.contains(&next) {
                stack.push(next);
            }
        }
    }
    if seen.len() >= ALKANE_ROOTS.len() {
        return Err(unsupported(
            "ester alcohol component exceeds the alkyl stem table",
            "P-14 numerical terms, P-65.6.3.3.1",
        ));
    }
    let internal_degrees = seen
        .iter()
        .map(|node| {
            adjacency[*node]
                .iter()
                .filter(|(other, kind)| seen.contains(other) && *kind == BondKind::Single)
                .count()
        })
        .collect::<Vec<_>>();
    if internal_degrees.iter().any(|degree| *degree > 2)
        || (seen.len() > 1
            && adjacency[first]
                .iter()
                .filter(|(other, kind)| seen.contains(other) && *kind == BondKind::Single)
                .count()
                != 1)
    {
        return Err(unsupported(
            "branched or nonterminal ester alcohol component",
            "P-65.6.3.3.1, P-46",
        ));
    }
    Ok(format!("{}yl", ALKANE_ROOTS[seen.len()]))
}

fn acid_graph_for_ester(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
    carbonyl_carbon: usize,
    ester_oxygen: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let mut stack = vec![carbonyl_carbon];
    let mut acid_nodes = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if !acid_nodes.insert(node) {
            continue;
        }
        for &(next, _) in &adjacency[node] {
            if next == ester_oxygen {
                continue;
            }
            if !acid_nodes.contains(&next) {
                stack.push(next);
            }
        }
    }
    if acid_nodes.contains(&ester_oxygen) {
        return Err(unsupported(
            "cyclic ester outside the current monoester slice",
            "P-65.6.3.5",
        ));
    }

    let mut atoms = Vec::new();
    let mut id_map = std::collections::HashMap::new();
    let mut ordered = acid_nodes.iter().copied().collect::<Vec<_>>();
    ordered.sort_unstable();
    for original in ordered {
        let mut atom = graph.atoms[original].clone();
        let new_id = format!("a{}", atoms.len() + 1);
        id_map.insert(original, new_id.clone());
        atom.id = new_id;
        atoms.push(atom);
    }
    let hydroxy_id = format!("a{}", atoms.len() + 1);
    atoms.push(AtomV1 {
        id: hydroxy_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });

    let mut bonds = Vec::new();
    for bond in &graph.bonds {
        let left = graph
            .atoms
            .iter()
            .position(|atom| atom.id == bond.atoms[0])
            .unwrap();
        let right = graph
            .atoms
            .iter()
            .position(|atom| atom.id == bond.atoms[1])
            .unwrap();
        if acid_nodes.contains(&left) && acid_nodes.contains(&right) {
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [id_map[&left].clone(), id_map[&right].clone()],
                kind: bond.kind,
                dative_direction: bond.dative_direction.clone(),
            });
        }
    }
    bonds.push(BondV1 {
        id: format!("b{}", bonds.len() + 1),
        atoms: [id_map[&carbonyl_carbon].clone(), hydroxy_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    Ok(ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    })
}

fn carboxylate_name_from_acid(acid_name: &str) -> Result<String, NamingFailure> {
    let name = match acid_name {
        "formic acid" => "formate".into(),
        "acetic acid" => "acetate".into(),
        "oxalic acid" => "oxalate".into(),
        _ if acid_name.ends_with("oic acid") => {
            format!("{}oate", acid_name.trim_end_matches("oic acid"))
        }
        _ if acid_name.ends_with("dioic acid") => {
            format!("{}dioate", acid_name.trim_end_matches("dioic acid"))
        }
        _ => {
            return Err(unsupported(
                "carboxylic acid name cannot be converted to the current carboxylate slice",
                "P-65.6.3.3.1",
            ));
        }
    };
    Ok(name)
}

pub fn parse_oxygen_name(name: &str) -> Result<EnglishOxygenNameParseResult, NamingFailure> {
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "oxygen-functional name has surrounding whitespace or is empty",
        ));
    }
    if let Some(parsed) = parse_p63_1_hydroxy_special_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_one_prefix_mixed_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_simple_alkyl_prefixed_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_linear_unsaturated_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_simple_ether_name(name)? {
        return Ok(parsed);
    }
    for carbons in 1..ALKANE_ROOTS.len() {
        for class in [
            OxygenFunctionClass::Alcohol,
            OxygenFunctionClass::Ketone,
            OxygenFunctionClass::Aldehyde,
            OxygenFunctionClass::CarboxylicAcid,
        ] {
            for locants in candidate_locants(class, carbons) {
                let graph = graph_for(class, carbons, &locants);
                if let Ok(result) = name_oxygen_compound(&graph)
                    && result.name == name
                {
                    return Ok(EnglishOxygenNameParseResult {
                        class,
                        carbon_count: carbons,
                        locants,
                        graph,
                        canonical_name: result.name,
                        decisions: result.decisions,
                    });
                }
            }
        }
    }
    Err(NamingFailure::Unsupported {
        feature:
            "name outside the current branched/one-unsaturation mono/di oxygen-functional grammar"
                .into(),
        rule_area: "P-63.1.2, P-64.2.2, P-65.1, P-66.6".into(),
    })
}

fn name_p63_1_hydroxy_special(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    for (name, graph_fn, kind, retained) in [
        (
            "phenol",
            graph_p63_1_phenol as fn() -> ChemicalGraphV1,
            NameKind::Retained,
            true,
        ),
        (
            "ethenol",
            graph_p63_1_ethenol as fn() -> ChemicalGraphV1,
            NameKind::Preferred,
            false,
        ),
        (
            "ethynol",
            graph_p63_1_ethynol as fn() -> ChemicalGraphV1,
            NameKind::Preferred,
            false,
        ),
    ] {
        let candidate = graph_fn();
        if candidate
            .is_isomorphic_to(graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(Some(NamingResult {
                name: name.into(),
                language: NamingLanguage::English,
                kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: p63_1_hydroxy_special_decisions(retained),
                warnings: Vec::new(),
            }));
        }
    }
    Ok(None)
}

fn parse_p63_1_hydroxy_special_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    let (graph, retained) = match name {
        "phenol" => (graph_p63_1_phenol(), true),
        "ethenol" => (graph_p63_1_ethenol(), false),
        "ethynol" => (graph_p63_1_ethynol(), false),
        _ => return Ok(None),
    };
    let named = name_oxygen_compound(&graph)?;
    if named.name != name {
        return Err(invalid("P-63.1 hydroxy special name is not canonical"));
    }
    Ok(Some(EnglishOxygenNameParseResult {
        class: OxygenFunctionClass::Alcohol,
        carbon_count: graph
            .atoms
            .iter()
            .filter(|atom| atom.atomic_number == 6)
            .count(),
        locants: vec![1],
        graph,
        canonical_name: name.into(),
        decisions: p63_1_hydroxy_special_decisions(retained),
    }))
}

fn p63_1_hydroxy_special_decisions(retained: bool) -> Vec<RuleDecision> {
    let mut decisions = vec![
        RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the hydroxy-compound and chalcogen analogue nomenclature family"
                .into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-63.1.2".into(),
            source_section: "P-63.1.2".into(),
            summary: "formed an alcohol, phenol, enol, or ynol name with the hydroxy group as the principal characteristic group".into(),
        },
    ];
    if retained {
        decisions.insert(
            1,
            RuleDecision {
                rule_id: "en.iupac2013.p-63.1.1".into(),
                source_section: "P-63.1.1".into(),
                summary: "selected phenol as the retained preferred hydroxy parent name".into(),
            },
        );
    }
    decisions
}

fn graph_p63_1_phenol() -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut component_atoms = Vec::new();
    for index in 1..=6 {
        let id = format!("c{index}");
        atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if index == 1 { 0 } else { 1 },
        });
        component_atoms.push(id);
    }
    for index in 1..=6 {
        bonds.push(BondV1 {
            id: format!("b_ring_{index}"),
            atoms: [
                format!("c{index}"),
                format!("c{}", if index == 6 { 1 } else { index + 1 }),
            ],
            kind: if index % 2 == 1 {
                BondKind::Double
            } else {
                BondKind::Single
            },
            dative_direction: None,
        });
    }
    atoms.push(AtomV1 {
        id: "o1".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    component_atoms.push("o1".into());
    bonds.push(BondV1 {
        id: "b_c1_o1".into(),
        atoms: ["c1".into(), "o1".into()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        components: vec![ComponentV1 {
            id: "component1".into(),
            atoms: component_atoms,
            count: 1,
        }],
        stereo: Vec::new(),
        assumptions: Vec::new(),
    }
}

fn graph_p63_1_ethenol() -> ChemicalGraphV1 {
    graph_for_unsaturated(OxygenFunctionClass::Alcohol, 2, &[1], 1, BondKind::Double)
        .expect("ethenol graph is valid")
}

fn graph_p63_1_ethynol() -> ChemicalGraphV1 {
    graph_for_unsaturated(OxygenFunctionClass::Alcohol, 2, &[1], 1, BondKind::Triple)
        .expect("ethynol graph is valid")
}

fn parse_simple_alkyl_prefixed_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    if !name.as_bytes().first().is_some_and(u8::is_ascii_digit) {
        return Ok(None);
    }
    let Some((locant_text, remainder)) = name.split_once('-') else {
        return Ok(None);
    };
    let Some(locants) = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .ok()
    else {
        return Ok(None);
    };
    let multiplier = MULTIPLIERS.get(locants.len()).copied().unwrap_or("~");
    for branch_carbons in (1..ALKANE_ROOTS.len()).rev() {
        let group = format!("{multiplier}{}yl", ALKANE_ROOTS[branch_carbons]);
        let Some(base_name) = remainder.strip_prefix(&group) else {
            continue;
        };
        let base_name = base_name.strip_prefix('-').unwrap_or(base_name);
        let Ok(base) = parse_oxygen_name(base_name) else {
            continue;
        };
        if locants
            .iter()
            .any(|locant| *locant == 0 || *locant > base.carbon_count)
        {
            continue;
        }
        let mut graph = base.graph;
        for locant in &locants {
            attach_linear_alkyl(&mut graph, *locant, branch_carbons)?;
        }
        let named = name_oxygen_compound(&graph)?;
        if named.name != name {
            return Err(invalid("alkyl-prefixed functional name is not canonical"));
        }
        return Ok(Some(EnglishOxygenNameParseResult {
            class: base.class,
            carbon_count: graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            locants: base.locants,
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        }));
    }
    Ok(None)
}

fn parse_linear_unsaturated_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    for (carbons, root) in ALKANE_ROOTS.iter().enumerate().skip(2) {
        let Some(body) = name.strip_prefix(&format!("{root}-")) else {
            continue;
        };
        let Some((class, locants, bond_locant, kind)) =
            parse_unsaturated_functional_body(body, carbons)
        else {
            continue;
        };
        let Some(graph) = graph_for_unsaturated(class, carbons, &locants, bond_locant, kind) else {
            continue;
        };
        let named = name_oxygen_compound(&graph)?;
        if named.name != name {
            return Err(invalid("unsaturated functional name is not canonical"));
        }
        return Ok(Some(EnglishOxygenNameParseResult {
            class,
            carbon_count: carbons,
            locants,
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        }));
    }
    Ok(None)
}

fn parse_unsaturated_functional_body(
    body: &str,
    carbons: usize,
) -> Option<(OxygenFunctionClass, Vec<usize>, usize, BondKind)> {
    for (ending, class, count) in [
        ("-ol", OxygenFunctionClass::Alcohol, 1usize),
        ("-diol", OxygenFunctionClass::Alcohol, 2),
        ("-one", OxygenFunctionClass::Ketone, 1),
        ("-dione", OxygenFunctionClass::Ketone, 2),
    ] {
        let Some(before) = body.strip_suffix(ending) else {
            continue;
        };
        let (unsaturation, locant_text) = before.rsplit_once('-')?;
        let locants = parse_usize_list(locant_text)?;
        if locants.len() != count {
            return None;
        }
        let (bond_locant, kind, long) = parse_one_unsaturation(unsaturation)?;
        if (count == 1 && long) || (count > 1 && !long) {
            return None;
        }
        return Some((class, locants, bond_locant, kind));
    }
    for (ending, class, count) in [
        ("-enal", OxygenFunctionClass::Aldehyde, 1usize),
        ("-ynal", OxygenFunctionClass::Aldehyde, 1),
        ("-enedial", OxygenFunctionClass::Aldehyde, 2),
        ("-ynedial", OxygenFunctionClass::Aldehyde, 2),
        ("-enoic acid", OxygenFunctionClass::CarboxylicAcid, 1),
        ("-ynoic acid", OxygenFunctionClass::CarboxylicAcid, 1),
        ("-enedioic acid", OxygenFunctionClass::CarboxylicAcid, 2),
        ("-ynedioic acid", OxygenFunctionClass::CarboxylicAcid, 2),
    ] {
        let Some(bond_text) = body.strip_suffix(ending) else {
            continue;
        };
        let bond_locant = bond_text.parse().ok()?;
        let kind = if ending.contains("yn") {
            BondKind::Triple
        } else {
            BondKind::Double
        };
        let locants = if count == 1 {
            vec![1]
        } else {
            vec![1, carbons]
        };
        return Some((class, locants, bond_locant, kind));
    }
    None
}

fn parse_one_unsaturation(text: &str) -> Option<(usize, BondKind, bool)> {
    for (ending, kind, long) in [
        ("-ene", BondKind::Double, true),
        ("-yne", BondKind::Triple, true),
        ("-en", BondKind::Double, false),
        ("-yn", BondKind::Triple, false),
    ] {
        if let Some(locant) = text.strip_suffix(ending) {
            return Some((locant.parse().ok()?, kind, long));
        }
    }
    None
}

fn parse_usize_list(text: &str) -> Option<Vec<usize>> {
    text.split(',').map(|part| part.parse().ok()).collect()
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct SimpleEtherGroup {
    carbon_count: usize,
    prefix: &'static str,
    members: std::collections::HashSet<usize>,
}

fn name_simple_ether(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Result<NamingResult, NamingFailure> {
    let oxygen = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 8).then_some(index))
        .collect::<Vec<_>>();
    if oxygen.len() != 1 {
        return Err(unsupported(
            "P-63.2.4 simple ether slice requires exactly one oxygen atom",
            "P-63.2.4",
        ));
    }
    let oxygen = oxygen[0];
    if graph.atoms[oxygen].implicit_hydrogens != 0 || adjacency[oxygen].len() != 2 {
        return Err(unsupported(
            "P-63.2.4 simple ether slice requires an oxygen bonded to two carbon groups",
            "P-63.2.4",
        ));
    }
    let mut groups = adjacency[oxygen]
        .iter()
        .map(|(neighbor, kind)| {
            if *kind != BondKind::Single || graph.atoms[*neighbor].atomic_number != 6 {
                return Err(unsupported(
                    "P-63.2.4 simple ether slice requires single C-O bonds",
                    "P-63.2.4",
                ));
            }
            simple_ether_group(graph, adjacency, oxygen, *neighbor)
        })
        .collect::<Result<Vec<_>, _>>()?;
    if groups[0]
        .members
        .iter()
        .any(|node| groups[1].members.contains(node))
    {
        return Err(unsupported(
            "cyclic ether outside the acyclic simple ether slice",
            "P-63.2.4, P-63.5",
        ));
    }
    groups.sort_by_key(|group| (std::cmp::Reverse(group.carbon_count), group.prefix));
    let parent = groups.remove(0);
    let substituent = groups.remove(0);
    let name = format!(
        "{}{}",
        substituent.prefix,
        simple_ether_parent_name(parent.carbon_count)?
    );
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-63.2.1".into(),
                source_section: "P-63.2.1".into(),
                summary: "recognized a neutral simple ether with one oxygen bonded to two carbon groups".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-63.2.2".into(),
                source_section: "P-63.2.2".into(),
                summary: "used an alkoxy substituent-group prefix with one free valence for attachment to the parent hydride".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-63.2.4".into(),
                source_section: "P-63.2.4".into(),
                summary: "formed a systematic alkoxyalkane name in the supported simple ether public API slice".into(),
            },
        ],
        warnings: vec![
            "This is a narrow public API subdomain for P-63.2.4 and is not whole-leaf completion."
                .into(),
        ],
    })
}

fn simple_ether_group(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
    oxygen: usize,
    first: usize,
) -> Result<SimpleEtherGroup, NamingFailure> {
    let mut stack = vec![first];
    let mut seen = std::collections::HashSet::new();
    while let Some(node) = stack.pop() {
        if !seen.insert(node) {
            continue;
        }
        if graph.atoms[node].atomic_number != 6 {
            return Err(unsupported(
                "P-63.2.4 simple ether slice supports only carbon groups",
                "P-63.2.4",
            ));
        }
        for &(next, kind) in &adjacency[node] {
            if next == oxygen {
                continue;
            }
            if kind != BondKind::Single {
                return Err(unsupported(
                    "P-63.2.4 simple ether slice supports saturated alkyl groups only",
                    "P-63.2.4",
                ));
            }
            if graph.atoms[next].atomic_number != 6 {
                return Err(unsupported(
                    "P-63.2.4 simple ether slice does not include additional heteroatoms",
                    "P-63.2.4",
                ));
            }
            if !seen.contains(&next) {
                stack.push(next);
            }
        }
    }
    if seen.len() > 2 {
        return Err(unsupported(
            "P-63.2.4 simple ether slice currently supports methyl and ethyl groups",
            "P-63.2.4",
        ));
    }
    let carbon_neighbors = |node: usize| {
        adjacency[node]
            .iter()
            .filter(|(next, _)| seen.contains(next))
            .count()
    };
    if seen.iter().any(|node| carbon_neighbors(*node) > 2) {
        return Err(unsupported(
            "P-63.2.4 simple ether slice does not support branched ether groups",
            "P-63.2.4",
        ));
    }
    if seen.len() > 1 && carbon_neighbors(first) != 1 {
        return Err(unsupported(
            "P-63.2.4 simple ether slice requires terminal alkyl attachment",
            "P-63.2.4",
        ));
    }
    let prefix = match seen.len() {
        1 => "methoxy",
        2 => "ethoxy",
        _ => {
            return Err(unsupported(
                "unsupported simple ether alkyl group size",
                "P-63.2.4",
            ));
        }
    };
    Ok(SimpleEtherGroup {
        carbon_count: seen.len(),
        prefix,
        members: seen,
    })
}

fn simple_ether_parent_name(carbon_count: usize) -> Result<&'static str, NamingFailure> {
    match carbon_count {
        1 => Ok("methane"),
        2 => Ok("ethane"),
        _ => Err(unsupported(
            "unsupported simple ether parent size",
            "P-63.2.4",
        )),
    }
}

fn parse_simple_ether_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    for (prefix, prefix_carbons) in [("methoxy", 1usize), ("ethoxy", 2)] {
        let Some(parent_name) = name.strip_prefix(prefix) else {
            continue;
        };
        let parent_carbons = match parent_name {
            "methane" => 1,
            "ethane" => 2,
            _ => continue,
        };
        let graph = graph_for_simple_ether(prefix_carbons, parent_carbons);
        let named = name_oxygen_compound(&graph)?;
        if named.name != name {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "simple ether name is not canonical in the supported slice; canonical form is {}",
                    named.name
                ),
            });
        }
        return Ok(Some(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::Ether,
            carbon_count: prefix_carbons + parent_carbons,
            locants: Vec::new(),
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        }));
    }
    Ok(None)
}

fn graph_for_simple_ether(left_carbons: usize, right_carbons: usize) -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let oxygen_id = "a1".to_owned();
    atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let mut next_id = 2usize;
    for side in [left_carbons, right_carbons] {
        let first = next_id;
        for offset in 0..side {
            atoms.push(AtomV1 {
                id: format!("a{}", next_id + offset),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: if side == 1 {
                    3
                } else if offset == 0 {
                    2
                } else {
                    3
                },
            });
        }
        bonds.push(BondV1 {
            id: format!("b{}", bonds.len() + 1),
            atoms: [oxygen_id.clone(), format!("a{first}")],
            kind: BondKind::Single,
            dative_direction: None,
        });
        for offset in 0..side.saturating_sub(1) {
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [
                    format!("a{}", first + offset),
                    format!("a{}", first + offset + 1),
                ],
                kind: BondKind::Single,
                dative_direction: None,
            });
        }
        next_id += side;
    }
    let component_atoms = atoms.iter().map(|atom| atom.id.clone()).collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: component_atoms,
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn attach_linear_alkyl(
    graph: &mut ChemicalGraphV1,
    locant: usize,
    carbons: usize,
) -> Result<(), NamingFailure> {
    let parent = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .nth(locant - 1)
        .ok_or_else(|| invalid("alkyl locant is outside the functional parent"))?;
    if graph.atoms[parent].implicit_hydrogens == 0 {
        return Err(invalid("alkyl prefix exceeds parent carbon valence"));
    }
    graph.atoms[parent].implicit_hydrogens -= 1;
    let first = graph.atoms.len();
    for offset in 0..carbons {
        let id = format!("a{}", graph.atoms.len() + 1);
        graph.atoms.push(AtomV1 {
            id: id.clone(),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: if carbons == 1 {
                4
            } else if offset + 1 == carbons {
                3
            } else {
                2
            },
        });
        graph.components[0].atoms.push(id);
    }
    graph.atoms[first].implicit_hydrogens -= 1;
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [
            graph.atoms[parent].id.clone(),
            graph.atoms[first].id.clone(),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    for offset in 1..carbons {
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [
                graph.atoms[first + offset - 1].id.clone(),
                graph.atoms[first + offset].id.clone(),
            ],
            kind: BondKind::Single,
            dative_direction: None,
        });
    }
    Ok(())
}

fn parse_one_prefix_mixed_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    let Some((locant_text, remainder)) = name.split_once('-') else {
        return Ok(None);
    };
    let Ok(locant) = locant_text.parse::<usize>() else {
        return Ok(None);
    };
    let (prefix_class, base_name) = if let Some(base) = remainder.strip_prefix("hydroxy") {
        (OxygenFunctionClass::Alcohol, base)
    } else if let Some(base) = remainder.strip_prefix("oxo") {
        (OxygenFunctionClass::Aldehyde, base)
    } else {
        return Ok(None);
    };
    let Ok(base) = parse_oxygen_name(base_name) else {
        return Ok(None);
    };
    if locant == 0 || locant > base.carbon_count {
        return Err(invalid("functional prefix locant is outside the parent"));
    }
    let mut graph = base.graph;
    attach_prefix_group(&mut graph, locant, prefix_class)?;
    let named = name_oxygen_compound(&graph)?;
    if named.name != name {
        return Err(invalid(
            "mixed functional name is not in canonical preferred form",
        ));
    }
    Ok(Some(EnglishOxygenNameParseResult {
        class: base.class,
        carbon_count: base.carbon_count,
        locants: base.locants,
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
    }))
}

fn attach_prefix_group(
    graph: &mut ChemicalGraphV1,
    locant: usize,
    class: OxygenFunctionClass,
) -> Result<(), NamingFailure> {
    let carbon_indices: Vec<usize> = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect();
    let carbon = carbon_indices[locant - 1];
    let required_h = if class == OxygenFunctionClass::Alcohol {
        1
    } else {
        2
    };
    if graph.atoms[carbon].implicit_hydrogens < required_h {
        return Err(invalid("functional prefix exceeds carbon valence"));
    }
    graph.atoms[carbon].implicit_hydrogens -= required_h;
    let oxygen_id = format!("a{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: u8::from(class == OxygenFunctionClass::Alcohol),
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[carbon].id.clone(), oxygen_id.clone()],
        kind: if class == OxygenFunctionClass::Alcohol {
            BondKind::Single
        } else {
            BondKind::Double
        },
        dative_direction: None,
    });
    graph.components[0].atoms.push(oxygen_id);
    Ok(())
}

fn select_functional_parent(
    graph: &ChemicalGraphV1,
    carbons: &[usize],
    adjacency: &[Vec<(usize, BondKind)>],
    observed: &[(OxygenFunctionClass, usize)],
    principal: OxygenFunctionClass,
) -> Result<FunctionalParent, NamingFailure> {
    let carbon_set: std::collections::HashSet<usize> = carbons.iter().copied().collect();
    let carbon_edges = graph
        .bonds
        .iter()
        .filter(|bond| {
            let left = graph
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[0])
                .unwrap();
            let right = graph
                .atoms
                .iter()
                .position(|atom| atom.id == bond.atoms[1])
                .unwrap();
            carbon_set.contains(&left) && carbon_set.contains(&right)
        })
        .count();
    if carbon_edges + 1 != carbons.len() {
        return Err(unsupported(
            "cyclic or disconnected carbon skeleton in the functional slice",
            "P-44 parent selection",
        ));
    }
    let leaves: Vec<usize> = if carbons.len() == 1 {
        vec![carbons[0]]
    } else {
        carbons
            .iter()
            .copied()
            .filter(|node| {
                adjacency[*node]
                    .iter()
                    .filter(|(neighbor, _)| carbon_set.contains(neighbor))
                    .count()
                    == 1
            })
            .collect()
    };
    let mut paths = Vec::new();
    if carbons.len() == 1 {
        paths.push(vec![carbons[0]]);
    } else {
        for left in 0..leaves.len() {
            for right in (left + 1)..leaves.len() {
                let mut path = Vec::new();
                if find_carbon_path(
                    leaves[left],
                    leaves[right],
                    None,
                    &carbon_set,
                    adjacency,
                    &mut path,
                ) {
                    paths.push(path);
                }
            }
        }
    }
    let principal_atoms: std::collections::HashSet<usize> = observed
        .iter()
        .filter_map(|(class, atom)| (*class == principal).then_some(*atom))
        .collect();
    let max_principal = paths
        .iter()
        .map(|path| {
            path.iter()
                .filter(|atom| principal_atoms.contains(atom))
                .count()
        })
        .max()
        .unwrap_or(0);
    paths.retain(|path| {
        path.iter()
            .filter(|atom| principal_atoms.contains(atom))
            .count()
            == max_principal
    });
    let max_length = paths.iter().map(Vec::len).max().unwrap_or(0);
    paths.retain(|path| path.len() == max_length);
    let observed_atoms: std::collections::HashSet<usize> =
        observed.iter().map(|(_, atom)| *atom).collect();
    let max_observed = paths
        .iter()
        .map(|path| {
            path.iter()
                .filter(|atom| observed_atoms.contains(atom))
                .count()
        })
        .max()
        .unwrap_or(0);
    paths.retain(|path| {
        path.iter()
            .filter(|atom| observed_atoms.contains(atom))
            .count()
            == max_observed
    });
    let multiple_count = |path: &[usize]| {
        path.windows(2)
            .filter(|edge| {
                adjacency[edge[0]].iter().any(|(node, kind)| {
                    *node == edge[1] && matches!(kind, BondKind::Double | BondKind::Triple)
                })
            })
            .count()
    };
    let max_multiple = paths
        .iter()
        .map(|path| multiple_count(path))
        .max()
        .unwrap_or(0);
    paths.retain(|path| multiple_count(path) == max_multiple);
    let double_count = |path: &[usize]| {
        path.windows(2)
            .filter(|edge| {
                adjacency[edge[0]]
                    .iter()
                    .any(|(node, kind)| *node == edge[1] && *kind == BondKind::Double)
            })
            .count()
    };
    let max_double = paths
        .iter()
        .map(|path| double_count(path))
        .max()
        .unwrap_or(0);
    paths.retain(|path| double_count(path) == max_double);

    let mut candidates = Vec::new();
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            candidates.push(build_functional_parent(
                oriented,
                adjacency,
                observed,
                &carbon_set,
            )?);
        }
    }
    candidates.sort_by_key(functional_parent_key);
    candidates
        .into_iter()
        .next()
        .ok_or_else(|| NamingFailure::Ambiguous {
            message: "no functional parent candidate survived".into(),
        })
}

fn find_carbon_path(
    current: usize,
    target: usize,
    previous: Option<usize>,
    carbon_set: &std::collections::HashSet<usize>,
    adjacency: &[Vec<(usize, BondKind)>],
    output: &mut Vec<usize>,
) -> bool {
    output.push(current);
    if current == target {
        return true;
    }
    for &(neighbor, _) in &adjacency[current] {
        if carbon_set.contains(&neighbor)
            && Some(neighbor) != previous
            && find_carbon_path(
                neighbor,
                target,
                Some(current),
                carbon_set,
                adjacency,
                output,
            )
        {
            return true;
        }
    }
    output.pop();
    false
}

fn build_functional_parent(
    path: Vec<usize>,
    adjacency: &[Vec<(usize, BondKind)>],
    observed: &[(OxygenFunctionClass, usize)],
    carbon_set: &std::collections::HashSet<usize>,
) -> Result<FunctionalParent, NamingFailure> {
    let parent: std::collections::HashSet<usize> = path.iter().copied().collect();
    let mut observations = Vec::new();
    for &(class, atom) in observed {
        if let Some(position) = path.iter().position(|node| *node == atom) {
            observations.push((class, position + 1));
        } else if class
            == observed
                .iter()
                .map(|(item, _)| *item)
                .min_by_key(|item| seniority(*item))
                .unwrap()
        {
            return Err(unsupported(
                "principal characteristic group outside selected parent",
                "P-44 parent selection",
            ));
        }
    }
    let mut double_locants = Vec::new();
    let mut triple_locants = Vec::new();
    for (index, edge) in path.windows(2).enumerate() {
        let kind = adjacency[edge[0]]
            .iter()
            .find_map(|(node, kind)| (*node == edge[1]).then_some(*kind))
            .unwrap();
        match kind {
            BondKind::Single => {}
            BondKind::Double => double_locants.push(index + 1),
            BondKind::Triple => triple_locants.push(index + 1),
            _ => {
                return Err(unsupported(
                    "unsupported parent bond kind",
                    "P-31 functional parent unsaturation",
                ));
            }
        }
    }
    if double_locants.len() + triple_locants.len() > 1 {
        return Err(unsupported(
            "more than one carbon multiple bond in the current functional slice",
            "P-31 functional parent unsaturation",
        ));
    }
    let alkyl_prefix = render_simple_alkyl_branches(&path, &parent, carbon_set, adjacency)?;
    Ok(FunctionalParent {
        path,
        observations,
        double_locants,
        triple_locants,
        alkyl_prefix,
    })
}

fn functional_parent_key(
    parent: &FunctionalParent,
) -> (Vec<usize>, Vec<usize>, Vec<usize>, Vec<usize>, String) {
    let principal = parent
        .observations
        .iter()
        .map(|(class, _)| *class)
        .min_by_key(|class| seniority(*class))
        .unwrap();
    let mut suffix: Vec<usize> = parent
        .observations
        .iter()
        .filter_map(|(class, locant)| (*class == principal).then_some(*locant))
        .collect();
    suffix.sort_unstable();
    let mut multiple = parent.double_locants.clone();
    multiple.extend(&parent.triple_locants);
    multiple.sort_unstable();
    let mut subordinate: Vec<usize> = parent
        .observations
        .iter()
        .filter_map(|(class, locant)| (*class != principal).then_some(*locant))
        .collect();
    subordinate.sort_unstable();
    let branch_locants = extract_leading_locants(&parent.alkyl_prefix);
    (
        suffix,
        multiple,
        subordinate,
        branch_locants,
        parent.alkyl_prefix.clone(),
    )
}

fn extract_leading_locants(prefix: &str) -> Vec<usize> {
    prefix
        .split('-')
        .step_by(2)
        .flat_map(|part| part.split(','))
        .filter_map(|part| part.parse().ok())
        .collect()
}

fn render_simple_alkyl_branches(
    path: &[usize],
    parent: &std::collections::HashSet<usize>,
    carbon_set: &std::collections::HashSet<usize>,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Result<String, NamingFailure> {
    let mut groups = std::collections::BTreeMap::<String, Vec<usize>>::new();
    for (position, &node) in path.iter().enumerate() {
        for &(neighbor, kind) in &adjacency[node] {
            if !carbon_set.contains(&neighbor) || parent.contains(&neighbor) {
                continue;
            }
            if kind != BondKind::Single {
                return Err(unsupported("unsaturated alkyl branch", "P-32/P-46"));
            }
            let mut component = Vec::new();
            collect_branch(
                neighbor,
                node,
                parent,
                carbon_set,
                adjacency,
                &mut component,
            );
            let component_set: std::collections::HashSet<usize> =
                component.iter().copied().collect();
            if component.len() >= ALKANE_ROOTS.len()
                || component.iter().any(|branch| {
                    adjacency[*branch]
                        .iter()
                        .filter(|(other, bond)| {
                            component_set.contains(other) && *bond == BondKind::Single
                        })
                        .count()
                        > 2
                })
                || adjacency[neighbor]
                    .iter()
                    .filter(|(other, _)| component_set.contains(other))
                    .count()
                    > 1
            {
                return Err(unsupported("complex alkyl branch", "P-46"));
            }
            groups
                .entry(format!("{}yl", ALKANE_ROOTS[component.len()]))
                .or_default()
                .push(position + 1);
        }
    }
    let mut rendered = Vec::new();
    for (name, mut locants) in groups {
        locants.sort_unstable();
        let joined = locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        rendered.push(format!("{joined}-{}{name}", MULTIPLIERS[locants.len()]));
    }
    Ok(rendered.join("-"))
}

fn collect_branch(
    node: usize,
    previous: usize,
    parent: &std::collections::HashSet<usize>,
    carbon_set: &std::collections::HashSet<usize>,
    adjacency: &[Vec<(usize, BondKind)>],
    output: &mut Vec<usize>,
) {
    output.push(node);
    for &(neighbor, _) in &adjacency[node] {
        if neighbor != previous && carbon_set.contains(&neighbor) && !parent.contains(&neighbor) {
            collect_branch(neighbor, node, parent, carbon_set, adjacency, output);
        }
    }
}

fn validate_valence(
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Result<(), NamingFailure> {
    for (index, atom) in graph.atoms.iter().enumerate() {
        let bond_valence: usize = adjacency[index]
            .iter()
            .map(|(_, kind)| match kind {
                BondKind::Single => Ok(1),
                BondKind::Double => Ok(2),
                BondKind::Triple => Ok(3),
                BondKind::Aromatic => Err(unsupported(
                    "aromatic oxygen-functional graph outside current aliphatic P-63 to P-66 slice",
                    "P-22/P-63 aromatic functional compounds",
                )),
                _ => Err(unsupported(
                    "dative or higher-order oxygen-functional bond outside current slice",
                    "P-63 to P-66",
                )),
            })
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .sum();
        let expected = if atom.atomic_number == 6 { 4 } else { 2 };
        if bond_valence + usize::from(atom.implicit_hydrogens) != expected {
            return Err(invalid(
                "atom valence is inconsistent with implicit hydrogens",
            ));
        }
    }
    Ok(())
}

fn validate_class_positions(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
) -> Result<(), NamingFailure> {
    if locants.is_empty() {
        return Err(unsupported(
            "no characteristic group locants",
            "current P-6 slice",
        ));
    }
    if class == OxygenFunctionClass::Alcohol {
        if locants.len() >= MULTIPLIERS.len() {
            return Err(unsupported(
                "hydroxy multiplicity outside P-16.3 multiplier table",
                "P-16.3, P-63.7",
            ));
        }
    } else if locants.len() > 2 {
        return Err(unsupported(
            "more than two identical characteristic groups",
            "current P-6 slice",
        ));
    }
    if matches!(
        class,
        OxygenFunctionClass::Aldehyde | OxygenFunctionClass::CarboxylicAcid
    ) && locants
        .iter()
        .any(|locant| !matches!(*locant, 1) && *locant != n)
    {
        return Err(invalid(
            "aldehyde and carboxylic-acid carbons must terminate this parent chain",
        ));
    }
    if class == OxygenFunctionClass::Ketone
        && locants.iter().any(|locant| *locant == 1 || *locant == n)
    {
        return Err(invalid(
            "ketone carbonyl cannot be terminal in this grammar",
        ));
    }
    Ok(())
}

fn render_result(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
) -> Result<NamingResult, NamingFailure> {
    let root = ALKANE_ROOTS[n];
    let retained = match (class, n, locants.len()) {
        (OxygenFunctionClass::Aldehyde, 1, 1) => Some("formaldehyde"),
        (OxygenFunctionClass::Aldehyde, 2, 1) => Some("acetaldehyde"),
        (OxygenFunctionClass::CarboxylicAcid, 1, 1) => Some("formic acid"),
        (OxygenFunctionClass::CarboxylicAcid, 2, 1) => Some("acetic acid"),
        (OxygenFunctionClass::CarboxylicAcid, 2, 2) => Some("oxalic acid"),
        _ => None,
    };
    let name = if let Some(name) = retained {
        name.to_owned()
    } else {
        let joined = locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        match (class, locants.len()) {
            (OxygenFunctionClass::Alcohol, 1) if n <= 2 => format!("{root}anol"),
            (OxygenFunctionClass::Alcohol, 1) => format!("{root}an-{joined}-ol"),
            (OxygenFunctionClass::Alcohol, count) => {
                format!(
                    "{root}ane-{joined}-{}ol",
                    suffix_multiplier(MULTIPLIERS[count])
                )
            }
            (OxygenFunctionClass::Ketone, 1) => format!("{root}an-{joined}-one"),
            (OxygenFunctionClass::Ketone, count) => {
                format!("{root}ane-{joined}-{}one", MULTIPLIERS[count])
            }
            (OxygenFunctionClass::Aldehyde, 1) => format!("{root}anal"),
            (OxygenFunctionClass::Aldehyde, count) => format!("{root}ane{}al", MULTIPLIERS[count]),
            (OxygenFunctionClass::CarboxylicAcid, 1) => format!("{root}anoic acid"),
            (OxygenFunctionClass::CarboxylicAcid, count) => {
                format!("{root}ane{}oic acid", MULTIPLIERS[count])
            }
            (OxygenFunctionClass::Ether, _) => {
                return Err(unsupported(
                    "ether names use the dedicated P-63.2.4 renderer",
                    "P-63.2.4",
                ));
            }
        }
    };
    let section = match class {
        OxygenFunctionClass::Alcohol => "P-63.1.2",
        OxygenFunctionClass::Ether => "P-63.2.4",
        OxygenFunctionClass::Ketone => "P-64.2.2.1",
        OxygenFunctionClass::CarboxylicAcid => "P-65.1.2.1",
        OxygenFunctionClass::Aldehyde => "P-66.6.1",
    };
    let mut decisions = vec![RuleDecision {
        rule_id: "en.iupac2013.parent.unbranched-functional-chain".into(),
        source_section: "P-44".into(),
        summary:
            "selected and numbered the unbranched carbon parent for lowest characteristic-group locants"
                .into(),
    }];
    match class {
        OxygenFunctionClass::Alcohol => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the alcohol and related hydroxy-compound nomenclature family".into(),
        }),
        OxygenFunctionClass::Ether => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.2.4".into(),
            source_section: "P-63.2.4".into(),
            summary: "entered the systematic ether nomenclature family".into(),
        }),
        OxygenFunctionClass::Ketone => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-64.0".into(),
            source_section: "P-64.0".into(),
            summary: "entered the ketone and related carbonyl-compound nomenclature family".into(),
        }),
        OxygenFunctionClass::CarboxylicAcid => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-65.0".into(),
            source_section: "P-65.0".into(),
            summary: "entered the carboxylic-acid nomenclature family".into(),
        }),
        OxygenFunctionClass::Aldehyde => decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-66.0".into(),
            source_section: "P-66.0".into(),
            summary: "entered the nitrogen-family and aldehyde-related P-66 nomenclature area"
                .into(),
        }),
    }
    if class == OxygenFunctionClass::Aldehyde {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-66.6.0".into(),
            source_section: "P-66.6.0".into(),
            summary: "entered the aldehyde name-formation subfamily".into(),
        });
    }
    if class == OxygenFunctionClass::Ketone {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-64.1.1".into(),
            source_section: "P-64.1.1".into(),
            summary:
                "recognized a nonterminal carbonyl carbon attached to two carbon residues as a ketone center"
                    .into(),
        });
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-64.2.2.3".into(),
            source_section: "P-64.2.2.3".into(),
            summary:
                "numbered the acyclic ketone parent so the carbonyl suffix receives the lowest available locant"
                    .into(),
        });
    }
    if class == OxygenFunctionClass::Alcohol && locants.len() > 1 {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.7".into(),
            source_section: "P-63.7".into(),
            summary: "rendered multiple hydroxy suffix positions as a polyfunctional alcohol name"
                .into(),
        });
    }
    if class == OxygenFunctionClass::CarboxylicAcid {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-65.1.7.1".into(),
            source_section: "P-65.1.7.1".into(),
            summary:
                "applied the supported carboxylic-acid retained/systematic name-formation rule"
                    .into(),
        });
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-65.1.2.3".into(),
            source_section: "P-65.1.2.3".into(),
            summary: "numbered the carboxylic acid parent so principal acid groups receive senior locants".into(),
        });
        if retained.is_some() {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-65.1.1".into(),
                source_section: "P-65.1.1".into(),
                summary:
                    "selected a retained carboxylic acid name in the supported preferred-name slice"
                        .into(),
            });
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-65.1.7.2".into(),
                source_section: "P-65.1.7.2".into(),
                summary:
                    "treated the supported retained carboxylic acid name as a preferred IUPAC name"
                        .into(),
            });
        }
        if n == 1 && retained.is_some() {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-65.1.8".into(),
                source_section: "P-65.1.8".into(),
                summary: "recognized formic acid as the retained name for the one-carbon acid"
                    .into(),
            });
        }
        if locants.len() > 1 {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-65.1.2.4".into(),
                source_section: "P-65.1.2.4".into(),
                summary: "rendered multiple carboxylic acid groups as a polyfunctional acid name"
                    .into(),
            });
        }
        if retained.is_none() {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-65.1.7.4".into(),
                source_section: "P-65.1.7.4".into(),
                summary: "formed a systematically named carboxylic acid in the supported slice"
                    .into(),
            });
        }
    }
    if class == OxygenFunctionClass::Aldehyde && locants.len() > 1 {
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-66.6.4".into(),
            source_section: "P-66.6.4".into(),
            summary: "rendered multiple aldehyde groups as a polyfunctional aldehyde name".into(),
        });
    }
    decisions.push(RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: "classified the oxygen motif and applied its suffix or preferred retained name"
            .into(),
    });
    Ok(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: if retained.is_some() {
            NameKind::Retained
        } else {
            NameKind::Preferred
        },
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn render_functional_result(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
    double_locants: &[usize],
    triple_locants: &[usize],
) -> Result<NamingResult, NamingFailure> {
    if double_locants.is_empty() && triple_locants.is_empty() {
        return render_result(class, n, locants);
    }
    if double_locants.len() + triple_locants.len() != 1 {
        return Err(unsupported(
            "multiple parent-chain unsaturations",
            "current P-31/P-63 to P-66 slice",
        ));
    }
    if class == OxygenFunctionClass::Alcohol && locants.len() > 2 {
        return Err(unsupported(
            "unsaturated polyols with more than two hydroxy suffixes",
            "P-31/P-63.7 combined domain",
        ));
    }
    let mut result = render_result(class, n, locants)?;
    result.kind = NameKind::Preferred;
    let root = ALKANE_ROOTS[n];
    let (bond_locant, short, long) = if let Some(locant) = double_locants.first() {
        (*locant, "en", "ene")
    } else {
        (triple_locants[0], "yn", "yne")
    };
    let suffix_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    result.name = match (class, locants.len()) {
        (OxygenFunctionClass::Alcohol, 1) => {
            format!("{root}-{bond_locant}-{short}-{suffix_locants}-ol")
        }
        (OxygenFunctionClass::Alcohol, count) => format!(
            "{root}-{bond_locant}-{long}-{suffix_locants}-{}ol",
            suffix_multiplier(MULTIPLIERS[count])
        ),
        (OxygenFunctionClass::Ketone, 1) => {
            format!("{root}-{bond_locant}-{short}-{suffix_locants}-one")
        }
        (OxygenFunctionClass::Ketone, count) => format!(
            "{root}-{bond_locant}-{long}-{suffix_locants}-{}one",
            MULTIPLIERS[count]
        ),
        (OxygenFunctionClass::Aldehyde, 1) => format!("{root}-{bond_locant}-{short}al"),
        (OxygenFunctionClass::Aldehyde, count) => {
            format!("{root}-{bond_locant}-{long}{}al", MULTIPLIERS[count])
        }
        (OxygenFunctionClass::CarboxylicAcid, 1) => {
            format!("{root}-{bond_locant}-{short}oic acid")
        }
        (OxygenFunctionClass::CarboxylicAcid, count) => {
            format!("{root}-{bond_locant}-{long}{}oic acid", MULTIPLIERS[count])
        }
        (OxygenFunctionClass::Ether, _) => {
            return Err(unsupported(
                "ether names use the dedicated P-63.2.4 renderer",
                "P-63.2.4",
            ));
        }
    };
    result.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.functional.unsaturated-parent".into(),
        source_section: "P-31, P-63.1.2, P-64.2.2, P-65.1, P-66.6".into(),
        summary: "combined the parent-chain multiple-bond infix with the principal characteristic-group suffix".into(),
    });
    Ok(result)
}

fn render_mixed_result(
    principal: OxygenFunctionClass,
    n: usize,
    observations: &[(OxygenFunctionClass, usize)],
    double_locants: &[usize],
    triple_locants: &[usize],
) -> Result<NamingResult, NamingFailure> {
    let mut principal_locants: Vec<usize> = observations
        .iter()
        .filter_map(|(class, locant)| (*class == principal).then_some(*locant))
        .collect();
    principal_locants.sort_unstable();
    if principal_locants.len() != 1 {
        return Err(unsupported(
            "mixed slice with multiple principal groups",
            "P-41/P-44 seniority",
        ));
    }
    let mut result = render_functional_result(
        principal,
        n,
        &principal_locants,
        double_locants,
        triple_locants,
    )?;
    let prefixes = observations
        .iter()
        .filter(|(class, _)| *class != principal)
        .map(|(class, locant)| {
            let word = if *class == OxygenFunctionClass::Alcohol {
                "hydroxy"
            } else {
                "oxo"
            };
            (word, *locant)
        })
        .collect::<Vec<_>>();
    if prefixes.is_empty() {
        return Err(unsupported(
            "no subordinate functional prefix",
            "current P-41/P-44 slice",
        ));
    }
    let mut grouped = std::collections::BTreeMap::<&str, Vec<usize>>::new();
    for (word, locant) in &prefixes {
        grouped.entry(*word).or_default().push(*locant);
    }
    let mut rendered_prefixes = Vec::new();
    for (word, mut locants) in grouped {
        locants.sort_unstable();
        let locants = locants
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let multiplier = MULTIPLIERS
            .get(locants.split(',').count())
            .copied()
            .ok_or_else(|| unsupported("too many repeated subordinate prefixes", "P-16.3"))?;
        rendered_prefixes.push(format!("{locants}-{multiplier}{word}"));
    }
    rendered_prefixes.sort_by(|left, right| {
        detachable_prefix_key(left)
            .cmp(&detachable_prefix_key(right))
            .then_with(|| left.cmp(right))
    });
    let prefix_text = rendered_prefixes.join("-");
    result.name = format!("{prefix_text}{}", result.name);
    result.kind = NameKind::Preferred;
    result.decisions.push(RuleDecision {
        rule_id: "en.iupac2013.p-64.7.1".into(),
        source_section: "P-64.7.1".into(),
        summary: "selected the senior characteristic group as suffix and expressed a lower-seniority carbonyl group as a prefix".into(),
    });
    if prefixes.iter().any(|(word, _)| *word == "hydroxy") {
        result.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.0".into(),
            source_section: "P-63.0".into(),
            summary: "entered the hydroxy-compound and chalcogen analogue nomenclature family"
                .into(),
        });
        result.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-63.1.4".into(),
            source_section: "P-63.1.4".into(),
            summary: "rendered a subordinate hydroxy group with prefix nomenclature".into(),
        });
    }
    if prefixes.iter().any(|(word, _)| *word == "oxo") {
        result.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p-64.5.1".into(),
            source_section: "P-64.5.1".into(),
            summary: "rendered a subordinate ketone carbonyl with oxo prefix nomenclature".into(),
        });
    }
    Ok(result)
}

fn seniority(class: OxygenFunctionClass) -> usize {
    match class {
        OxygenFunctionClass::CarboxylicAcid => 0,
        OxygenFunctionClass::Aldehyde => 1,
        OxygenFunctionClass::Ketone => 2,
        OxygenFunctionClass::Alcohol => 3,
        OxygenFunctionClass::Ether => 4,
    }
}

fn candidate_locants(class: OxygenFunctionClass, n: usize) -> Vec<Vec<usize>> {
    let positions: Vec<usize> = match class {
        OxygenFunctionClass::Ketone if n > 2 => (2..n).collect(),
        OxygenFunctionClass::Aldehyde | OxygenFunctionClass::CarboxylicAcid => {
            if n == 1 {
                vec![1]
            } else {
                vec![1, n]
            }
        }
        OxygenFunctionClass::Alcohol => (1..=n).collect(),
        _ => Vec::new(),
    };
    let mut output: Vec<Vec<usize>> = positions.iter().map(|value| vec![*value]).collect();
    for left in 0..positions.len() {
        for right in (left + 1)..positions.len() {
            output.push(vec![positions[left], positions[right]]);
        }
    }
    if class == OxygenFunctionClass::Alcohol && n <= 6 {
        for count in 3..=n {
            push_locant_combinations(&positions, count, 0, &mut Vec::new(), &mut output);
        }
    }
    output
}

fn push_locant_combinations(
    positions: &[usize],
    count: usize,
    start: usize,
    current: &mut Vec<usize>,
    output: &mut Vec<Vec<usize>>,
) {
    if current.len() == count {
        output.push(current.clone());
        return;
    }
    for index in start..positions.len() {
        current.push(positions[index]);
        push_locant_combinations(positions, count, index + 1, current, output);
        current.pop();
    }
}

fn graph_for(class: OxygenFunctionClass, n: usize, locants: &[usize]) -> ChemicalGraphV1 {
    let mut atomic_numbers = vec![6; n];
    let mut hydrogens = vec![0u8; n];
    let mut edges: Vec<(usize, usize, BondKind)> = (0..n.saturating_sub(1))
        .map(|index| (index, index + 1, BondKind::Single))
        .collect();
    for &locant in locants {
        let carbon = locant - 1;
        match class {
            OxygenFunctionClass::Alcohol => {
                let oxygen = atomic_numbers.len();
                atomic_numbers.push(8);
                hydrogens.push(1);
                edges.push((carbon, oxygen, BondKind::Single));
            }
            OxygenFunctionClass::Ketone | OxygenFunctionClass::Aldehyde => {
                let oxygen = atomic_numbers.len();
                atomic_numbers.push(8);
                hydrogens.push(0);
                edges.push((carbon, oxygen, BondKind::Double));
            }
            OxygenFunctionClass::CarboxylicAcid => {
                let oxo = atomic_numbers.len();
                atomic_numbers.push(8);
                hydrogens.push(0);
                let hydroxy = atomic_numbers.len();
                atomic_numbers.push(8);
                hydrogens.push(1);
                edges.push((carbon, oxo, BondKind::Double));
                edges.push((carbon, hydroxy, BondKind::Single));
            }
            OxygenFunctionClass::Ether => {}
        }
    }
    let mut valence = vec![0usize; atomic_numbers.len()];
    for &(left, right, kind) in &edges {
        let order = if kind == BondKind::Double { 2 } else { 1 };
        valence[left] += order;
        valence[right] += order;
    }
    for index in 0..n {
        hydrogens[index] = (4 - valence[index]) as u8;
    }
    let atoms = atomic_numbers
        .iter()
        .enumerate()
        .map(|(index, element)| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number: *element,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: hydrogens[index],
        })
        .collect();
    let bonds = edges
        .iter()
        .enumerate()
        .map(|(index, (left, right, kind))| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
            kind: *kind,
            dative_direction: None,
        })
        .collect();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=atomic_numbers.len())
                .map(|i| format!("a{i}"))
                .collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

fn graph_for_unsaturated(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
    bond_locant: usize,
    kind: BondKind,
) -> Option<ChemicalGraphV1> {
    let mut graph = graph_for(class, n, locants);
    let delta = match kind {
        BondKind::Double => 1,
        BondKind::Triple => 2,
        _ => return None,
    };
    let left = bond_locant - 1;
    let right = bond_locant;
    if graph.atoms[left].implicit_hydrogens < delta || graph.atoms[right].implicit_hydrogens < delta
    {
        return None;
    }
    graph.atoms[left].implicit_hydrogens -= delta;
    graph.atoms[right].implicit_hydrogens -= delta;
    let left_id = graph.atoms[left].id.clone();
    let right_id = graph.atoms[right].id.clone();
    let bond = graph.bonds.iter_mut().find(|bond| {
        (bond.atoms[0] == left_id && bond.atoms[1] == right_id)
            || (bond.atoms[0] == right_id && bond.atoms[1] == left_id)
    })?;
    bond.kind = kind;
    graph.validate().ok()?;
    Some(graph)
}

fn unsupported(feature: &str, rule_area: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: rule_area.into(),
    }
}

fn invalid(message: &str) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generated_preferred_names_parse_back_to_isomorphic_graphs() {
        let mut probes = 0usize;
        for carbons in 1..=10 {
            for class in [
                OxygenFunctionClass::Alcohol,
                OxygenFunctionClass::Ketone,
                OxygenFunctionClass::Aldehyde,
                OxygenFunctionClass::CarboxylicAcid,
            ] {
                for locants in candidate_locants(class, carbons) {
                    let graph = graph_for(class, carbons, &locants);
                    let Ok(named) = name_oxygen_compound(&graph) else {
                        continue;
                    };
                    probes += 1;
                    let parsed = parse_oxygen_name(&named.name).unwrap();
                    assert!(
                        graph.is_isomorphic_to(&parsed.graph).unwrap(),
                        "{}",
                        named.name
                    );
                }
            }
        }
        assert_eq!(probes, 460);
    }

    #[test]
    fn generated_single_unsaturation_names_roundtrip() {
        let mut probes = 0usize;
        for carbons in 2..=8 {
            for class in [
                OxygenFunctionClass::Alcohol,
                OxygenFunctionClass::Ketone,
                OxygenFunctionClass::Aldehyde,
                OxygenFunctionClass::CarboxylicAcid,
            ] {
                for locants in candidate_locants(class, carbons) {
                    for bond_locant in 1..carbons {
                        for kind in [BondKind::Double, BondKind::Triple] {
                            let Some(graph) =
                                graph_for_unsaturated(class, carbons, &locants, bond_locant, kind)
                            else {
                                continue;
                            };
                            let Ok(named) = name_oxygen_compound(&graph) else {
                                continue;
                            };
                            let parsed = parse_oxygen_name(&named.name).unwrap();
                            assert!(
                                graph.is_isomorphic_to(&parsed.graph).unwrap(),
                                "{}",
                                named.name
                            );
                            probes += 1;
                        }
                    }
                }
            }
        }
        assert!(probes >= 500, "only {probes} unsaturated probes ran");
        eprintln!("unsaturated functional probes: {probes}");
    }

    #[test]
    fn generated_methyl_branched_names_roundtrip() {
        let mut probes = 0usize;
        for carbons in 2..=8 {
            for class in [
                OxygenFunctionClass::Alcohol,
                OxygenFunctionClass::Ketone,
                OxygenFunctionClass::Aldehyde,
                OxygenFunctionClass::CarboxylicAcid,
            ] {
                for locants in candidate_locants(class, carbons) {
                    for branch_locant in 1..=carbons {
                        let mut graph = graph_for(class, carbons, &locants);
                        if attach_linear_alkyl(&mut graph, branch_locant, 1).is_err() {
                            continue;
                        }
                        let Ok(named) = name_oxygen_compound(&graph) else {
                            continue;
                        };
                        if !named.name.contains("methyl") {
                            continue;
                        }
                        let parsed = parse_oxygen_name(&named.name).unwrap();
                        assert!(
                            graph.is_isomorphic_to(&parsed.graph).unwrap(),
                            "{}",
                            named.name
                        );
                        probes += 1;
                    }
                }
            }
        }
        assert!(probes >= 100, "only {probes} branched probes ran");
        eprintln!("methyl-branched functional probes: {probes}");
    }

    #[test]
    fn branched_subordinate_prefixes_are_hyphen_separated() {
        // Blue Book 2013 V3 P-14.3.1 and P-15.1.7 define locant/prefix assembly with
        // hyphenated locants; P-44/P-45 select the parent and P-64.5.1 renders a subordinate
        // carbonyl as the oxo prefix when the carboxylic acid is the senior suffix group.
        let graph = crate::smiles::parse_smiles("CCC(C)C(=O)C(=O)O").unwrap();
        let named = name_oxygen_compound(&graph).unwrap();
        assert_eq!(named.name, "3-methyl-2-oxopentanoic acid");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-64.5.1")
        );
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-44, P-45")
        );

        let roundtrip = parse_oxygen_name(&named.name).unwrap();
        assert!(graph.is_isomorphic_to(&roundtrip.graph).unwrap());
    }

    #[test]
    fn final_simple_alkyl_prefix_attaches_directly_to_parent() {
        // Blue Book 2013 V3 P-15.1.7 examples use locant-prefix-parent assembly such as
        // methylpentane without an extra hyphen before the parent; P-44/P-45 applies the same
        // detachable alkyl-prefix assembly after functional parent selection.
        let acid = crate::smiles::parse_smiles("CC(C)C(=O)O").unwrap();
        assert_eq!(
            name_oxygen_compound(&acid).unwrap().name,
            "2-methylpropanoic acid"
        );

        let aldehyde = crate::smiles::parse_smiles("CC(C)CCC=O").unwrap();
        assert_eq!(
            name_oxygen_compound(&aldehyde).unwrap().name,
            "4-methylpentanal"
        );
    }

    #[test]
    fn parent_selection_keeps_subordinate_functional_prefixes() {
        // Blue Book 2013 V3 P-44/P-45 parent selection keeps the selected senior suffix parent
        // while subordinate hydroxy and oxo groups are retained as prefixes under P-63.1.4 and
        // P-64.5.1/P-64.7.1 instead of being silently converted to alkyl-only branches.
        let hydroxy_acid = crate::smiles::parse_smiles("CC(CO)C(=O)O").unwrap();
        let named = name_oxygen_compound(&hydroxy_acid).unwrap();
        assert_eq!(named.name, "3-hydroxy-2-methylpropanoic acid");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-63.1.4")
        );

        let hydroxy_oxo_acid = crate::smiles::parse_smiles("CC(C)(CO)C(=O)C(=O)O").unwrap();
        let named = name_oxygen_compound(&hydroxy_oxo_acid).unwrap();
        assert_eq!(named.name, "4-hydroxy-3,3-dimethyl-2-oxobutanoic acid");
        assert!(
            named
                .decisions
                .iter()
                .any(|decision| decision.source_section == "P-64.5.1")
        );

        let acetohydroxy_acid = crate::smiles::parse_smiles("CCC(O)(C(C)=O)C(=O)O").unwrap();
        let named = name_oxygen_compound(&acetohydroxy_acid).unwrap();
        assert_eq!(named.name, "2-ethyl-2-hydroxy-3-oxobutanoic acid");
    }

    #[test]
    fn repeated_subordinate_hydroxy_prefixes_use_multipliers() {
        // Blue Book 2013 V3 P-14/P-16 locant and multiplicative-prefix writing applies to
        // repeated P-63.1.4 hydroxy prefixes when a senior acid suffix controls the parent.
        let dihydroxy = crate::smiles::parse_smiles("CCC(C)(O)C(O)C(=O)O").unwrap();
        assert_eq!(
            name_oxygen_compound(&dihydroxy).unwrap().name,
            "2,3-dihydroxy-3-methylpentanoic acid"
        );

        let trihydroxy_oxo = crate::smiles::parse_smiles("O=C(O)C(=O)CC(O)C(O)CO").unwrap();
        assert_eq!(
            name_oxygen_compound(&trihydroxy_oxo).unwrap().name,
            "4,5,6-trihydroxy-2-oxohexanoic acid"
        );

        let tetrahydroxy_oxo = crate::smiles::parse_smiles("O=C(O)C(=O)C(O)C(O)C(O)CO").unwrap();
        assert_eq!(
            name_oxygen_compound(&tetrahydroxy_oxo).unwrap().name,
            "3,4,5,6-tetrahydroxy-2-oxohexanoic acid"
        );
    }

    #[test]
    fn p63_7_polyol_suffix_multipliers_elide_terminal_a_before_ol() {
        // Blue Book 2013 V3 P-63.7 polyfunctional alcohol examples and the P-104.1 cyclitol
        // definition use suffix forms such as pentol/hexol rather than pentaol/hexaol.
        let pentol = crate::smiles::parse_smiles("OCC(O)C(O)C(O)CO").unwrap();
        assert_eq!(
            name_oxygen_compound(&pentol).unwrap().name,
            "pentane-1,2,3,4,5-pentol"
        );

        let hexol = crate::smiles::parse_smiles("OCC(O)C(O)C(O)C(O)CO").unwrap();
        assert_eq!(
            name_oxygen_compound(&hexol).unwrap().name,
            "hexane-1,2,3,4,5,6-hexol"
        );
    }
}
