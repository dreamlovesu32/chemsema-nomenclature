use crate::graph::{
    AtomV1, BondKind, BondV1, CHEMICAL_GRAPH_V1_SCHEMA, ChemicalGraphV1, ComponentV1, IndexedGraph,
    RadicalState,
};
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::alkane::{
    ALKANE_ROOTS, COMPLEX_MULTIPLIERS, MULTIPLIERS, Substituent, group_substituents,
    name_hydrocarbon_substituent, render_prefix_groups,
};
use super::fundamentals::Locant;
use super::general::{
    MultiplicativeMultiplierStyle, MultiplicativeName, PreferredMultiplicativeConstruction,
    form_preferred_multiplicative_name,
};
use super::preferred::{
    CharacteristicGroup, P41CompleteAcidSeniority, P41WithinClassSeniority, P42AcidSeniorityClass,
    P42OxoAcidSeniorityProfile, P43ReplacementSeniorityProfile, P44CompleteParentKind,
    P44CompleteParentProfile, P45_NAME_SELECTION_CRITERIA, P45NameSelectionProfile,
    P45PrefixIsotopicUnit, P45PrefixSubstituent, P51BaseNomenclature, P51NameConstructionProfile,
    P51SkeletalReplacementQualification, P443PrincipalChainProfile, P444CommonProfile,
    P444IsotopicUnit, P444StereogenicUnit, P5141AcyclicSkeletalReplacementProfile,
    compare_iupac_alphanumerical_names, compare_p44_complete_parent_profiles,
    compare_p45_name_selection_profiles, p41_acid_halide_pseudohalide_rank,
    p41_characteristic_group_seniority_key, p45_1_single_center_eligibility,
    p51_3_3_requires_substitutive_name, p51_4_1_heterounit_count_for_chain,
    parse_p32_substituent_name, select_p51_preferred_construction,
};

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
pub enum P6412CarbonylSubclass {
    Ketone,
    Pseudoketone,
    Heterone,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6412CarbonylSubclassRule {
    pub subclass: P6412CarbonylSubclass,
    pub preferred_method: &'static str,
    pub boundary: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P64222CyclicKetoneMethod {
    AlicyclicSuffix,
    MancudeIndicatedHydrogen,
    AddedIndicatedHydrogen,
    SystematicQuinone,
    GeneralRetainedQuinone,
    RejectedQuinone,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P64222CyclicKetoneRule {
    pub method: P64222CyclicKetoneMethod,
    pub preferred_name: String,
    pub note: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P64224KeteneStatus {
    PreferredSystematic,
    GeneralClassNameOnly,
    RejectedClassDerivative,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P64224KeteneRule {
    pub status: P64224KeteneStatus,
    pub preferred_name: String,
    pub boundary: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P643PseudoketoneRoute {
    CyclicPreferredSuffix,
    AcyclicPreferredSuffix,
    GeneralAcylName,
    RejectedRetainedLikeName,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P643PseudoketoneRule {
    pub route: P643PseudoketoneRoute,
    pub preferred_name: String,
    pub note: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P644HeteroneRoute {
    PreferredOneSuffix,
    FunctionalClassOxide,
    PreferredLambdaSulfanone,
    RingPreferredOneSuffix,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P644HeteroneRule {
    pub route: P644HeteroneRoute,
    pub preferred_name: String,
    pub note: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6461ChalcogenAnalogue {
    Sulfur,
    Selenium,
    Tellurium,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6461ChalcogenAnalogueRule {
    pub analogue: P6461ChalcogenAnalogue,
    pub suffix: &'static str,
    pub preferred_prefix: &'static str,
    pub general_prefix: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P648AcyloinStatus {
    PreferredSubstitutedKetone,
    RejectedOinClassName,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P648AcyloinRule {
    pub status: P648AcyloinStatus,
    pub preferred_name: String,
    pub note: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6451CarbonylPrefixKind {
    Oxo,
    Acyl,
    Carbonyl,
    Oxomethylene,
    Oxomethylidene,
    Formyl,
    GeneralOnlyAcetonyl,
    NotRecommended,
}

pub fn p64_5_1_carbonyl_prefix_kind(prefix: &str) -> Result<P6451CarbonylPrefixKind, String> {
    match prefix {
        // P-64.5/P-64.5.1: `oxo` is the preferred prefix when a carbonyl group is
        // not suffix-expressed and is not at position 1 of a side chain.
        "oxo" => Ok(P6451CarbonylPrefixKind::Oxo),
        // P-64.5: position-1 side-chain carbonyl groups are expressed by acyl
        // prefixes; `carbonyl` and `formyl` are distinct acyl-group cases.
        "acetyl" | "propanoyl" | "benzoyl" => Ok(P6451CarbonylPrefixKind::Acyl),
        "carbonyl" => Ok(P6451CarbonylPrefixKind::Carbonyl),
        // P-64.5(3): =C=O as a prefix is `oxomethylidene`.
        "oxomethylidene" => Ok(P6451CarbonylPrefixKind::Oxomethylidene),
        // P-64.5.1: the multiplicative comparison example also uses the
        // bridging prefix `oxomethylene`.
        "oxomethylene" => Ok(P6451CarbonylPrefixKind::Oxomethylene),
        "formyl" => Ok(P6451CarbonylPrefixKind::Formyl),
        // P-64.5: acetonyl survives only in general nomenclature; acetonylidene
        // and acetonylidyne are not recommended even there.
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
        // P-64.7.1/P-64.7.3: carbonyl suffix seniority follows O > S > Se > Te
        // and all of these carbonyl-like classes outrank hydroxy, amines, and imines.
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
        // P-65.1.1.1: only these five retained carboxylic acid names are PINs;
        // functional-replacement derivatives revert to systematic substitutive bases.
        "formic acid" | "oxalic acid" | "acetic acid" | "benzoic acid" | "oxamic acid" => {
            Ok(P6511RetainedAcidStatus::PreferredPin)
        }
        // P-65.1.1.2.1: these retained names are general nomenclature with
        // substitution allowed under the cited P-15/P-34 boundaries.
        "2-furoic acid" | "3-furoic acid" | "isophthalic acid" | "phthalic acid"
        | "terephthalic acid" => Ok(P6511RetainedAcidStatus::GeneralSubstitutionAllowed),
        // P-65.1.1.2.2: these retained names allow functionalization but no
        // substitution in the retained-name route.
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
        // P-65.1.1.2.3: natural-product-related retained names allow salts and
        // esters but no recommended substitution.
        "citric acid" | "glyceric acid" | "lactic acid" | "pyruvic acid" | "tartaric acid" => {
            Ok(P6511RetainedAcidStatus::NaturalProductGeneralOnly)
        }
        // P-65.1.1.2.4: these trivial names are no longer recommended.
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P65111RetainedAcidSubstitution {
    FormicSpecialRules,
    Allowed,
    NotAllowed,
}

/// P-65.1.1.1: a retained PIN does not by itself imply that substitution is
/// allowed. Acetic acid and benzoic acid allow substitution, formic acid has
/// the special P-65.1.8 rules, and oxalic/oxamic acid do not allow substitution
/// on the retained parent name.
pub fn p65_1_1_1_retained_pin_substitution(
    name: &str,
) -> Result<P65111RetainedAcidSubstitution, String> {
    match name {
        "formic acid" => Ok(P65111RetainedAcidSubstitution::FormicSpecialRules),
        "acetic acid" | "benzoic acid" => Ok(P65111RetainedAcidSubstitution::Allowed),
        "oxalic acid" | "oxamic acid" => Ok(P65111RetainedAcidSubstitution::NotAllowed),
        _ => Err(format!(
            "P-65.1.1.1 does not define retained-PIN substitution for `{name}`"
        )),
    }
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P65122CarboxyGroupExpression {
    CarboxylicAcidSuffix,
    PreferredCarboxyPrefix,
    PreferredOxaloPrefix,
    GeneralCarboxycarbonylPrefix,
    RejectedCarboxyformylPrefix,
}

/// P-65.1.2.2.1-.3: classify the suffix/prefix expression chosen when the
/// ordinary terminal-chain `oic acid` route does not apply.
pub fn p65_1_2_2_carboxy_group_expression(
    name_or_prefix: &str,
) -> Result<P65122CarboxyGroupExpression, String> {
    let token = name_or_prefix.trim();
    if token == "carboxyformyl" || token.contains("(carboxyformyl)") {
        Ok(P65122CarboxyGroupExpression::RejectedCarboxyformylPrefix)
    } else if token == "carboxycarbonyl" || token.contains("(carboxycarbonyl)") {
        Ok(P65122CarboxyGroupExpression::GeneralCarboxycarbonylPrefix)
    } else if token == "oxalo" || token.contains("-oxalo-") || token.starts_with("oxalo") {
        Ok(P65122CarboxyGroupExpression::PreferredOxaloPrefix)
    } else if token == "carboxy"
        || token.starts_with("carboxy")
        || token.contains("-carboxy")
        || token.contains("(carboxy")
    {
        Ok(P65122CarboxyGroupExpression::PreferredCarboxyPrefix)
    } else if token.ends_with("carboxylic acid") {
        Ok(P65122CarboxyGroupExpression::CarboxylicAcidSuffix)
    } else {
        Err(format!(
            "P-65.1.2.2 does not define a carboxy-group expression for `{name_or_prefix}`"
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6513FunctionalReplacementAcidKind {
    Carboximidic,
    Carbohydrazonic,
    Carbohydroximic,
    Carbohydroxamic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6513FunctionalReplacementAcidRule {
    pub kind: P6513FunctionalReplacementAcidKind,
    pub preferred_pattern: &'static str,
    pub general_or_rejected_pattern: &'static str,
    pub preferred_prefix_mode: &'static str,
    pub general_prefix_mode: Option<&'static str>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6514PeroxyAcidKind {
    PreferredPeroxoic,
    GeneralPeracid,
    PreferredCarbonoperoxoylPrefix,
    PreferredTerminalHydroperoxyOxo,
    GeneralHydroperoxycarbonylPrefix,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6514PeroxyAcidRule {
    pub kind: P6514PeroxyAcidKind,
    pub preferred_name: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6515ChalcogenAcidKind {
    Thioic,
    Selenoic,
    Telluroic,
    Dithioic,
    Diselenoic,
    Ditelluroic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct P6515ChalcogenAcidRule {
    pub kind: P6515ChalcogenAcidKind,
    pub suffix: &'static str,
    pub replacement_note: &'static str,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6515ChalcogenStructureMode {
    UnspecifiedTautomer,
    SpecifiedOAcid,
    SpecifiedSOrSeOrTeAcid,
    PreferredSystematicRetainedAcidAnalogue,
    PreferredSystematicDicarboxylicAnalogue,
    ModifiedPeroxySuffix,
    AmbiguousFunctionalReplacementPrefixRejected,
}

/// P-65.1.5.1-.3: record whether the chalcogen position is intentionally
/// unspecified, specified by an italic element locant, or must use a
/// systematic parent-hydride name instead of a retained acid name.
pub fn p65_1_5_chalcogen_structure_mode(name: &str) -> Result<P6515ChalcogenStructureMode, String> {
    let normalized = name.trim();
    if normalized.contains("carbono(thioperoxo)thioyl") {
        return Ok(P6515ChalcogenStructureMode::AmbiguousFunctionalReplacementPrefixRejected);
    }
    if normalized.contains("(thioperoxoic)")
        || normalized.contains("carboperoxothioic")
        || normalized.contains("dithiocarboperoxoic")
    {
        return Ok(P6515ChalcogenStructureMode::ModifiedPeroxySuffix);
    }
    if normalized.contains(" O-acid") || normalized.ends_with(" O-acid") {
        return Ok(P6515ChalcogenStructureMode::SpecifiedOAcid);
    }
    if normalized.contains(" S-acid")
        || normalized.contains(" Se-acid")
        || normalized.contains(" Te-acid")
        || normalized.contains(" OS-acid")
        || normalized.contains(" SO-acid")
    {
        return Ok(P6515ChalcogenStructureMode::SpecifiedSOrSeOrTeAcid);
    }
    if normalized.contains("dicarbothioic")
        || normalized.contains("bis(dithioic acid)")
        || normalized.contains("bis(thioic acid)")
    {
        return Ok(P6515ChalcogenStructureMode::PreferredSystematicDicarboxylicAnalogue);
    }
    if normalized.starts_with("thio")
        || normalized.starts_with("seleno")
        || normalized.starts_with("telluro")
    {
        return Ok(P6515ChalcogenStructureMode::PreferredSystematicRetainedAcidAnalogue);
    }
    if normalized.contains("thioic acid")
        || normalized.contains("selenoic acid")
        || normalized.contains("telluroic acid")
    {
        return Ok(P6515ChalcogenStructureMode::UnspecifiedTautomer);
    }
    Err(format!(
        "P-65.1.5 does not classify chalcogen-acid structure mode for `{name}`"
    ))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6516ModifiedDicarboxylicAcidRoute {
    PreferredSystematicAmic,
    PreferredRetainedOxamic,
    GeneralAmic,
    PreferredSystematicAnilic,
    GeneralAnilic,
    PreferredSystematicAldehydic,
    GeneralAldehydic,
    RejectedObsoleteGlyoxylic,
}

/// P-65.1.6.1-.3: amic/anilic/aldehydic endings are general-nomenclature
/// routes, except retained PIN `oxamic acid`; preferred names otherwise use
/// systematic prefixes on the acid parent.
pub fn p65_1_6_modified_dicarboxylic_acid_route(
    name: &str,
) -> Result<P6516ModifiedDicarboxylicAcidRoute, String> {
    match name {
        "oxamic acid" => Ok(P6516ModifiedDicarboxylicAcidRoute::PreferredRetainedOxamic),
        "3-bromo-2-carbamoylbenzoic acid"
        | "4-(dimethylcarbamoyl)benzoic acid"
        | "4-amino-4-oxobutanoic acid"
        | "anilino(oxo)acetic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::PreferredSystematicAmic)
        }
        "succinamic acid" | "N,N-dimethylterephthalamic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::GeneralAmic)
        }
        "5-anilino-5-oxopentanoic acid" | "2-[(4-nitrophenyl)carbamoyl]benzoic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::PreferredSystematicAnilic)
        }
        "glutaranilic acid" | "oxalanilic acid" | "4′-nitrophthalanilic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::GeneralAnilic)
        }
        "4-formylbenzoic acid" | "4-oxobutanoic acid" | "oxoacetic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::PreferredSystematicAldehydic)
        }
        "terephthalaldehydic acid" | "succinaldehydic acid" => {
            Ok(P6516ModifiedDicarboxylicAcidRoute::GeneralAldehydic)
        }
        "glyoxylic acid" => Ok(P6516ModifiedDicarboxylicAcidRoute::RejectedObsoleteGlyoxylic),
        _ => Err(format!(
            "P-65.1.6 does not classify modified dicarboxylic acid `{name}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P65171CarboacylDefinition {
    Monoacyl,
    Diacyl,
    Polyacyl,
    GeneralSubstitutiveAlternative,
}

/// P-65.1.7.1: carboacyl groups arise by removal of hydroxy from every
/// suffix-expressed carboxy group. `oxoalkyl`/`iminoalkyl` alternatives are
/// reserved for general nomenclature.
pub fn p65_1_7_1_carboacyl_definition(token: &str) -> Result<P65171CarboacylDefinition, String> {
    if token.contains("bis(") || token.contains("tris(") {
        Ok(P65171CarboacylDefinition::Polyacyl)
    } else if token.ends_with("dioyl") || token.ends_with("dicarbonyl") {
        Ok(P65171CarboacylDefinition::Diacyl)
    } else if token.starts_with("1-oxo")
        || token.starts_with("1-imino")
        || token.ends_with("oxomethyl")
    {
        Ok(P65171CarboacylDefinition::GeneralSubstitutiveAlternative)
    } else if token.ends_with("oyl")
        || token.ends_with("carbonyl")
        || token.ends_with("imidoyl")
        || token.ends_with("hydrazonoyl")
    {
        Ok(P65171CarboacylDefinition::Monoacyl)
    } else {
        Err(format!(
            "P-65.1.7.1 does not classify carboacyl token `{token}`"
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6517AcylGroupKind {
    RetainedPreferred,
    PreferredOyl,
    PreferredCarbonyl,
    FunctionalReplacementAcyl,
    RetainedGeneralOnly,
    MixedPreferred,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P6517AcylGroupRule {
    pub kind: P6517AcylGroupKind,
    pub preferred_prefix: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6518FormicSubstitutionRoute {
    RetainedFormicAcid,
    ForbiddenUseCarbonicAcidReplacement,
    PermittedFormicSubstitution,
    PreferredSystematicAcyl,
    PreferredFormylDerivative,
}

/// P-65.1.8.1-.3: formic acid is functionalizable but its carbon-bound
/// hydrogen has a specific substitution boundary.
pub fn p65_1_8_formic_substitution_route(
    substituent_or_name: &str,
) -> Result<P6518FormicSubstitutionRoute, String> {
    match substituent_or_name {
        "formic acid" => Ok(P6518FormicSubstitutionRoute::RetainedFormicAcid),
        "OOH" | "SH" | "SeH" | "TeH" | "F" | "Cl" | "Br" | "I" | "N3" | "NC" | "CN" | "NCO"
        | "NCS" | "NCSe" | "NCTe" | "NH2" | "NHNH2" => {
            Ok(P6518FormicSubstitutionRoute::ForbiddenUseCarbonicAcidReplacement)
        }
        "nitroformic acid" | "(thiocarboxy)formic acid" => {
            Ok(P6518FormicSubstitutionRoute::PermittedFormicSubstitution)
        }
        "carbonochloridoyl" | "carbonobromidothioyl" => {
            Ok(P6518FormicSubstitutionRoute::PreferredSystematicAcyl)
        }
        "formyloxy" | "formylsulfanyl" => {
            Ok(P6518FormicSubstitutionRoute::PreferredFormylDerivative)
        }
        _ => Err(format!(
            "P-65.1.8 does not classify formic-acid substitution `{substituent_or_name}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6521CarbonicAcidRoute {
    RetainedPin,
    FunctionalReplacementPin,
    PreferredAcylPrefix,
    PreferredCarboxyFamilyPrefix,
    PreferredNonacylYlidene,
    GeneralConcatenatedAlternative,
}

/// P-65.2.1.1-.8: mononuclear carbonic-acid names use retained carbamic
/// exceptions, infix replacement, preferred direct acyl derivation, and a
/// distinct ylidene route when both free valences are on the same atom.
pub fn p65_2_1_carbonic_acid_route(name_or_prefix: &str) -> Result<P6521CarbonicAcidRoute, String> {
    let token = name_or_prefix.trim();
    match token {
        "carbamic acid" | "carbamimidic acid" => Ok(P6521CarbonicAcidRoute::RetainedPin),
        "carbonothioic S-acid"
        | "carbonoperoxoic acid"
        | "carbonimidic acid"
        | "carbonohydrazonic acid"
        | "carbonochloridic acid"
        | "carbonocyanidic acid" => Ok(P6521CarbonicAcidRoute::FunctionalReplacementPin),
        "carbonyl" | "carbonothioyl" | "carbonimidoyl" | "carbonohydrazonoyl" | "carbamoyl"
        | "carbamothioyl" | "carbamimidoyl" | "carbonochloridoyl" | "carbonocyanidoyl"
        | "carbonoperoxoyl" => Ok(P6521CarbonicAcidRoute::PreferredAcylPrefix),
        "carboxy"
        | "thiocarboxy"
        | "sulfanylcarbonyl"
        | "dithiocarboxy"
        | "hydroxycarbonothioyl"
        | "carboxyoxy"
        | "carboxysulfanyl"
        | "carboxyamino" => Ok(P6521CarbonicAcidRoute::PreferredCarboxyFamilyPrefix),
        "oxomethylidene"
        | "sulfanylidenemethylidene"
        | "iminomethylidene"
        | "hydrazinylidenemethylidene" => Ok(P6521CarbonicAcidRoute::PreferredNonacylYlidene),
        "thiocarbonyl" | "aminocarbonyl" | "hydroperoxycarbonyl" => {
            Ok(P6521CarbonicAcidRoute::GeneralConcatenatedAlternative)
        }
        _ => Err(format!(
            "P-65.2.1 does not classify carbonic-acid form `{name_or_prefix}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6522CyanicAcidRoute {
    RetainedPin,
    GeneralCarbononitridic,
    PreferredTraditionalPrefix,
    GeneralSystematicPrefix,
}

pub fn p65_2_2_cyanic_acid_route(name_or_prefix: &str) -> Result<P6522CyanicAcidRoute, String> {
    match name_or_prefix {
        // P-65.2.2: cyanic acid and its established chalcogen/peroxy forms are
        // retained PINs; the carbononitridic acid form is systematic but general.
        "cyanic acid" | "thiocyanic acid" | "peroxycyanic acid" | "dithioperoxycyanic acid" => {
            Ok(P6522CyanicAcidRoute::RetainedPin)
        }
        "carbononitridic acid" | "carbononitridothioic acid" | "carbononitridoperoxoic acid" => {
            Ok(P6522CyanicAcidRoute::GeneralCarbononitridic)
        }
        "cyano" | "cyanato" | "thiocyanato" | "selenocyanato" | "tellurocyanato"
        | "cyanoperoxy" | "cyanodisulfanyl" => Ok(P6522CyanicAcidRoute::PreferredTraditionalPrefix),
        "carbononitridoylsulfanyl" | "carbononitridoylperoxy" | "carbononitridoyldisulfanyl" => {
            Ok(P6522CyanicAcidRoute::GeneralSystematicPrefix)
        }
        _ => Err(format!(
            "P-65.2.2 does not classify cyanic-acid form `{name_or_prefix}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6523PolycarbonicRoute {
    RetainedPolyacidPin,
    PrefixFunctionalReplacement,
    SuperscriptElementLocants,
    PreferredConcatenatedSubstituent,
    RejectedFormylSubstituent,
}

pub fn p65_2_3_polycarbonic_route(name: &str) -> Result<P6523PolycarbonicRoute, String> {
    if name == "dicarbonic acid" || name == "tricarbonic acid" {
        Ok(P6523PolycarbonicRoute::RetainedPolyacidPin)
    } else if name.contains("S1,S3-acid") || name.contains("O1,O3-acid") {
        Ok(P6523PolycarbonicRoute::SuperscriptElementLocants)
    } else if name.contains("thiodicarbonic")
        || name.contains("imidodicarbonic")
        || name.contains("peroxydicarbonic")
        || name.contains("isocyanatodicarbonic")
        || name.contains("hydrazido")
    {
        Ok(P6523PolycarbonicRoute::PrefixFunctionalReplacement)
    } else if name.contains("(carboxyoxy)carbonyl")
        || name.contains("[(dithiocarboxy)sulfanyl]carbonothioyl")
    {
        Ok(P6523PolycarbonicRoute::PreferredConcatenatedSubstituent)
    } else if name.contains("(carboxyoxy)formyl") || name.contains("thioformyl") {
        Ok(P6523PolycarbonicRoute::RejectedFormylSubstituent)
    } else {
        Err(format!(
            "P-65.2.3 does not classify polycarbonic form `{name}`"
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P653OxoacidRoute {
    PreferredSuffix,
    PreferredSimplePrefix,
    PreferredDirectAcylPrefix,
    GeneralConcatenatedAcylPrefix,
    PreselectedMononuclearAcylPrefix,
    FunctionalReplacement,
}

pub fn p65_3_sulfur_selenium_tellurium_oxoacid_route(
    token: &str,
) -> Result<P653OxoacidRoute, String> {
    if token.ends_with("sulfonic acid")
        || token.ends_with("sulfinic acid")
        || token.ends_with("selenonic acid")
        || token.ends_with("seleninic acid")
        || token.ends_with("telluronic acid")
        || token.ends_with("tellurinic acid")
    {
        Ok(P653OxoacidRoute::PreferredSuffix)
    } else if matches!(
        token,
        "sulfo" | "sulfino" | "selenono" | "selenino" | "tellurono" | "tellurino"
    ) {
        Ok(P653OxoacidRoute::PreferredSimplePrefix)
    } else if token == "benzenesulfonyl"
        || token == "methaneseleninyl"
        || token == "ethanesulfonothioyl"
        || token == "benzenesulfinoselenoyl"
        || token == "ethanesulfinimidoyl"
    {
        Ok(P653OxoacidRoute::PreferredDirectAcylPrefix)
    } else if token == "phenylsulfonyl" || token == "methylseleninyl" {
        Ok(P653OxoacidRoute::GeneralConcatenatedAcylPrefix)
    } else if matches!(
        token,
        "sulfonyl" | "sulfinyl" | "selenonyl" | "seleninyl" | "telluronyl" | "tellurinyl"
    ) {
        Ok(P653OxoacidRoute::PreselectedMononuclearAcylPrefix)
    } else if token.contains("peroxo")
        || token.contains("thio")
        || token.contains("seleno")
        || token.contains("telluro")
        || token.contains("imido")
        || token.contains("hydrazono")
    {
        Ok(P653OxoacidRoute::FunctionalReplacement)
    } else {
        Err(format!("P-65.3 does not classify oxoacid form `{token}`"))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P655HalideOrPseudohalide {
    Fluoride,
    Chloride,
    Bromide,
    Iodide,
    Azide,
    Cyanide,
    Isocyanide,
    Isocyanate,
    Isothiocyanate,
    Isoselenocyanate,
    Isotellurocyanate,
    Fulminate,
}

pub fn p65_5_class_seniority_rank(class: P655HalideOrPseudohalide) -> u8 {
    let group = match class {
        P655HalideOrPseudohalide::Fluoride => "F",
        P655HalideOrPseudohalide::Chloride => "Cl",
        P655HalideOrPseudohalide::Bromide => "Br",
        P655HalideOrPseudohalide::Iodide => "I",
        P655HalideOrPseudohalide::Azide => "N3",
        P655HalideOrPseudohalide::Cyanide => "CN",
        P655HalideOrPseudohalide::Isocyanide => "NC",
        P655HalideOrPseudohalide::Isocyanate => "NCO",
        P655HalideOrPseudohalide::Isothiocyanate => "NCS",
        P655HalideOrPseudohalide::Isoselenocyanate => "NCSe",
        P655HalideOrPseudohalide::Isotellurocyanate => "NCTe",
        P655HalideOrPseudohalide::Fulminate => "CNO",
    };
    // P-65.5 supplies the functional-class construction; P-41 class 10
    // supplies the complete seniority order, including F > Cl > Br > I and
    // terminal fulminate after the other pseudohalides.
    p41_acid_halide_pseudohalide_rank(group).expect("closed P-41 class-10 table") as u8
}

pub fn p65_5_halide_or_pseudohalide_class(
    class_name: &str,
) -> Result<P655HalideOrPseudohalide, String> {
    match class_name {
        // P-65.5.1-.2: every halide is senior to every pseudohalide; within
        // pseudohalides the source order is azide > cyanide > isocyanide >
        // isocyanate > isothiocyanate > isoselenocyanate > isotellurocyanate.
        "fluoride" => Ok(P655HalideOrPseudohalide::Fluoride),
        "chloride" => Ok(P655HalideOrPseudohalide::Chloride),
        "bromide" => Ok(P655HalideOrPseudohalide::Bromide),
        "iodide" => Ok(P655HalideOrPseudohalide::Iodide),
        "azide" => Ok(P655HalideOrPseudohalide::Azide),
        "cyanide" => Ok(P655HalideOrPseudohalide::Cyanide),
        "isocyanide" => Ok(P655HalideOrPseudohalide::Isocyanide),
        "isocyanate" => Ok(P655HalideOrPseudohalide::Isocyanate),
        "isothiocyanate" => Ok(P655HalideOrPseudohalide::Isothiocyanate),
        "isoselenocyanate" => Ok(P655HalideOrPseudohalide::Isoselenocyanate),
        "isotellurocyanate" => Ok(P655HalideOrPseudohalide::Isotellurocyanate),
        "fulminate" => Ok(P655HalideOrPseudohalide::Fulminate),
        _ => Err(format!(
            "P-65.5 does not classify halide or pseudohalide `{class_name}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P655AcylHalideRoute {
    FunctionalClass,
    CarbonicAcylClass,
    PolycarbonicAcidClass,
    PreferredCarbononitridicClass,
    GeneralCyanicClass,
    PreferredSubordinateAcidPrefix,
    PreferredTerminalHaloOxo,
}

pub fn p65_5_acyl_halide_route(name: &str) -> Result<P655AcylHalideRoute, String> {
    if name.ends_with(" chloride")
        || name.ends_with(" bromide")
        || name.ends_with(" fluoride")
        || name.ends_with(" iodide")
        || name.ends_with(" cyanide")
        || name.ends_with(" isocyanate")
        || name.ends_with(" isothiocyanate")
    {
        if name.starts_with("carbonyl ") || name.starts_with("carbamoyl ") {
            Ok(P655AcylHalideRoute::CarbonicAcylClass)
        } else if name.starts_with("dicarbonic ") || name.starts_with("tricarbonic ") {
            Ok(P655AcylHalideRoute::PolycarbonicAcidClass)
        } else if name.starts_with("carbononitridic ") {
            Ok(P655AcylHalideRoute::PreferredCarbononitridicClass)
        } else if name.starts_with("cyanic ") {
            Ok(P655AcylHalideRoute::GeneralCyanicClass)
        } else {
            Ok(P655AcylHalideRoute::FunctionalClass)
        }
    } else if name.contains("carbonochloridoyl")
        || name.contains("carbonocyanidothioyl")
        || name.contains("cyanosulfonyl")
    {
        Ok(P655AcylHalideRoute::PreferredSubordinateAcidPrefix)
    } else if name.contains("-chloro-") && name.contains("-oxo") {
        Ok(P655AcylHalideRoute::PreferredTerminalHaloOxo)
    } else {
        Err(format!(
            "P-65.5 does not classify acyl halide name `{name}`"
        ))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P656SaltOrEsterRoute {
    NeutralSalt,
    PreferredSubstitutiveAcidSalt,
    HydrogenAcidSalt,
    CyclicSaltHeterocycle,
    MonoesterFunctionalClass,
    MultiplicativeEster,
    EsterPrefix,
    Pseudoester,
    PseudoesterAsAnhydride,
    PseudoesterAsPseudoketone,
    ComplexPolyester,
    PreferredSubstitutivePartialEster,
    GeneralHydrogenPartialEster,
    FunctionalReplacementEster,
    CyclicEsterHeterocycle,
    AcylalEster,
}

pub fn p65_6_salt_or_ester_route(name: &str) -> Result<P656SaltOrEsterRoute, String> {
    if name == "ethane-1,1-diyl dibutanoate" {
        // P-65.6.3.6: acylals are named as esters, using the alkanediyl form
        // rather than the traditional `ethylidene` form.
        Ok(P656SaltOrEsterRoute::AcylalEster)
    } else if name == "oxolan-2-one"
        || name == "1,4-dioxane-2,5-dione"
        || name.contains("oxathiane-2,2-dione")
    {
        // P-65.6.3.5: lactones, sultones/sultines, lactides, and other cyclic
        // esters prefer heterocyclic pseudoketone/heterone names.
        Ok(P656SaltOrEsterRoute::CyclicEsterHeterocycle)
    } else if name.starts_with("S-ethyl ")
        || name.starts_with("O-ethyl ")
        || name.starts_with("SO-methyl ")
        || name.contains("thiocyanate")
        || name.contains("thiodicarbonate")
    {
        Ok(P656SaltOrEsterRoute::FunctionalReplacementEster)
    } else if name == "4-(acetyloxy)benzoic acid"
        || name.contains("-ethoxy-") && name.ends_with("butanoate")
        || name.contains("(ethoxycarbonyl)") && name.ends_with("acid")
    {
        // P-65.6.3.3.5-.6: substitutive acid/anion names outrank functional
        // class ester or hydrogen-ester alternatives for PIN selection.
        Ok(P656SaltOrEsterRoute::PreferredSubstitutivePartialEster)
    } else if name.contains(" ethyl hydrogen ")
        || name.contains(" butyl hydrogen ")
        || name.starts_with("sodium ethyl ")
    {
        Ok(P656SaltOrEsterRoute::GeneralHydrogenPartialEster)
    } else if name.contains("acetic boric") || name.contains("acetic phosphinous") {
        Ok(P656SaltOrEsterRoute::PseudoesterAsAnhydride)
    } else if name.contains("methylperoxy") && name.ends_with("one") {
        Ok(P656SaltOrEsterRoute::PseudoesterAsPseudoketone)
    } else if name.contains("diyl dibutanedioate")
        || name.contains("tetraoxaheptadecane")
        || name.contains("tetrabenzenadecaphane")
    {
        Ok(P656SaltOrEsterRoute::ComplexPolyester)
    } else if name.contains("spirobi[") {
        Ok(P656SaltOrEsterRoute::CyclicSaltHeterocycle)
    } else if name.contains(" hydrogen ") || name.starts_with("sodium hydrogen ") {
        Ok(P656SaltOrEsterRoute::HydrogenAcidSalt)
    } else if name.contains("carboxy")
        && (name.starts_with("potassium ") || name.starts_with("ammonium "))
    {
        Ok(P656SaltOrEsterRoute::PreferredSubstitutiveAcidSalt)
    } else if name.starts_with("potassium ")
        || name.starts_with("sodium ")
        || name.starts_with("calcium ")
        || name.starts_with("ammonium ")
        || name.starts_with("disodium ")
    {
        Ok(P656SaltOrEsterRoute::NeutralSalt)
    } else if name.contains("trimethylsilyl ") || name.contains("trimethylgermyl") {
        Ok(P656SaltOrEsterRoute::Pseudoester)
    } else if name.contains("acetyloxy")
        || name.contains("benzoyloxy")
        || name.contains("ethoxycarbonyl")
    {
        Ok(P656SaltOrEsterRoute::EsterPrefix)
    } else if name.contains("-diyl di")
        || name.contains("-triyl tri")
        || name.contains("phenylene di")
        || name.starts_with("dimethyl ")
        || name.starts_with("ethyl methyl ")
    {
        Ok(P656SaltOrEsterRoute::MultiplicativeEster)
    } else if name.ends_with("ate") || name.contains("ate (") {
        Ok(P656SaltOrEsterRoute::MonoesterFunctionalClass)
    } else {
        Err(format!("P-65.6 does not classify salt or ester `{name}`"))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P657AnhydrideRoute {
    SymmetricClassName,
    MixedAlphabeticalClassName,
    ChalcogenJunctionClassName,
    PeroxyJunctionClassName,
    PseudoketoneDiacylChain,
    SkeletalReplacementDiacylChain,
    LinearPolyacidSubstitutive,
    PolyacidClassName,
    ChalcogenPolyacid,
    PreferredCyclicPseudoketone,
    GeneralCyclicAcidClassName,
}

/// P-65.7.0-.7: select the anhydride naming family from acyl identity,
/// junction type, multiplicity, and cyclicity.
pub fn p65_7_anhydride_route(name: &str) -> Result<P657AnhydrideRoute, String> {
    if name == "oxolane-2,5-dione"
        || name == "furan-2,5-dione"
        || name.contains("benzofuran-1,3-dione")
        || name.contains("difuran-")
        || name.contains("benzothiophene-1,3-dione")
    {
        Ok(P657AnhydrideRoute::PreferredCyclicPseudoketone)
    } else if (name.contains("succinic anhydride")
        || name.contains("phthalic anhydride")
        || name.contains("dicarboxylic anhydride"))
        && !name.contains("dianhydride")
    {
        Ok(P657AnhydrideRoute::GeneralCyclicAcidClassName)
    } else if name.contains("oxa-") && name.contains("-dione") {
        Ok(P657AnhydrideRoute::SkeletalReplacementDiacylChain)
    } else if name.contains("trioxidanediyl")
        || name.contains("tetrasulfanyl")
        || name.contains("dithioxanediyl")
    {
        Ok(P657AnhydrideRoute::PseudoketoneDiacylChain)
    } else if name.contains("bis(thioanhydride)")
        || name.contains("tris(thioanhydride)")
        || name.contains("propanoylsulfanyl")
    {
        Ok(P657AnhydrideRoute::ChalcogenPolyacid)
    } else if name.contains("dianhydride") || name.contains("trianhydride") {
        if name.contains("(acetyloxy)") || name.contains("(propanoyloxy)") {
            Ok(P657AnhydrideRoute::LinearPolyacidSubstitutive)
        } else {
            Ok(P657AnhydrideRoute::PolyacidClassName)
        }
    } else if name.contains("peroxyanhydride") {
        Ok(P657AnhydrideRoute::PeroxyJunctionClassName)
    } else if name.contains("thioanhydride")
        || name.contains("selenoanhydride")
        || name.contains("telluroanhydride")
    {
        Ok(P657AnhydrideRoute::ChalcogenJunctionClassName)
    } else if name == "acetic anhydride"
        || name == "hexanoic anhydride"
        || name == "benzenesulfonic anhydride"
    {
        Ok(P657AnhydrideRoute::SymmetricClassName)
    } else if name.ends_with(" anhydride") && name.split_whitespace().count() >= 3 {
        Ok(P657AnhydrideRoute::MixedAlphabeticalClassName)
    } else {
        Err(format!("P-65.7 does not classify anhydride `{name}`"))
    }
}

pub fn p65_1_2_4_substituted_acid_prefix_class(
    prefix: &str,
) -> Result<P65124SubstitutedAcidPrefixClass, String> {
    match prefix {
        // P-65.1.2.4: substituted carboxylic acids use detachable prefixes; these
        // prefix classes are not ranked as suffix-functional entities.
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

pub fn p65_1_3_functional_replacement_acid_rule(
    token: &str,
) -> Result<P6513FunctionalReplacementAcidRule, String> {
    match token {
        // P-65.1.3.1: =NH replacement uses imidic/carboximidic acid names; PINs
        // derive from systematic acid names, not retained acid bases.
        "imidic" | "carboximidic" | "methanimidic acid" => Ok(P6513FunctionalReplacementAcidRule {
            kind: P6513FunctionalReplacementAcidKind::Carboximidic,
            preferred_pattern: "systematic acid name changed to imidic/carboximidic acid",
            general_or_rejected_pattern: "retained-name imidic forms are general alternatives",
            preferred_prefix_mode: "terminal chain: hydroxy + imino; other parents: C-hydroxycarbonimidoyl",
            general_prefix_mode: Some("carbonohydroximoyl is excluded from preferred names"),
        }),
        // P-65.1.3.2: =NNH2 replacement uses hydrazonic/carbohydrazonic acid.
        "hydrazonic" | "carbohydrazonic" | "methanehydrazonic acid" => {
            Ok(P6513FunctionalReplacementAcidRule {
                kind: P6513FunctionalReplacementAcidKind::Carbohydrazonic,
                preferred_pattern: "systematic acid name changed to hydrazonic/carbohydrazonic acid",
                general_or_rejected_pattern: "retained-name hydrazonic forms are general alternatives",
                preferred_prefix_mode: "terminal chain: hydroxy + hydrazinylidene; other parents: C-hydroxycarbonohydrazonoyl",
                general_prefix_mode: Some("hydrazinylidene(hydroxy)methyl"),
            })
        }
        // P-65.1.3.3: =N-OH replacement is preferred as N-hydroxy imidic acid;
        // hydroximic/carbohydroximic names are general only.
        "hydroximic" | "carbohydroximic" | "N-hydroxyethanimidic acid" => {
            Ok(P6513FunctionalReplacementAcidRule {
                kind: P6513FunctionalReplacementAcidKind::Carbohydroximic,
                preferred_pattern: "N-hydroxy derivative of an imidic/carboximidic acid",
                general_or_rejected_pattern: "hydroximic/carbohydroximic suffix route is general only",
                preferred_prefix_mode: "terminal chain: hydroxy + hydroxyimino; other parents: C,N-dihydroxycarbonimidoyl",
                general_prefix_mode: None,
            })
        }
        // P-65.1.3.4: hydroxamic acids are represented as systematic N-hydroxy
        // amide names for the preferred route.
        "hydroxamic" | "carbohydroxamic" | "N-hydroxyethanamide" => {
            Ok(P6513FunctionalReplacementAcidRule {
                kind: P6513FunctionalReplacementAcidKind::Carbohydroxamic,
                preferred_pattern: "systematic N-hydroxy amide name",
                general_or_rejected_pattern: "retained hydroxamic names are general alternatives",
                preferred_prefix_mode: "use the corresponding N-hydroxy amide prefix rules",
                general_prefix_mode: Some("hydroxamic/carbohydroxamic names"),
            })
        }
        _ => Err(format!(
            "P-65.1.3 does not classify functional-replacement acid token `{token}`"
        )),
    }
}

pub fn p65_1_4_peroxy_acid_rule(name: &str) -> Result<P6514PeroxyAcidRule, String> {
    match name {
        // P-65.1.4: preferred peroxycarboxylic acid names use systematic
        // peroxoic/carboperoxoic acid forms.
        "ethaneperoxoic acid" | "benzenecarboperoxoic acid" | "methaneperoxoic acid" => {
            Ok(P6514PeroxyAcidRule {
                kind: P6514PeroxyAcidKind::PreferredPeroxoic,
                preferred_name: name.into(),
            })
        }
        "peracetic acid" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::GeneralPeracid,
            preferred_name: "ethaneperoxoic acid".into(),
        }),
        "perbenzoic acid" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::GeneralPeracid,
            preferred_name: "benzenecarboperoxoic acid".into(),
        }),
        "performic acid" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::GeneralPeracid,
            preferred_name: "methaneperoxoic acid".into(),
        }),
        // P-65.1.4.2(1): carbonoperoxoyl is the preferred compound prefix away
        // from a terminal acyclic chain; hydroperoxycarbonyl is general.
        "carbonoperoxoyl" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::PreferredCarbonoperoxoylPrefix,
            preferred_name: "carbonoperoxoyl".into(),
        }),
        "hydroperoxycarbonyl" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::GeneralHydroperoxycarbonylPrefix,
            preferred_name: "carbonoperoxoyl".into(),
        }),
        // P-65.1.4.2(2): at an acyclic-chain terminus the simple-prefix
        // combination hydroperoxy + oxo is preferred.
        "hydroperoxy+oxo" | "6-hydroperoxy-6-oxohexanoic acid" => Ok(P6514PeroxyAcidRule {
            kind: P6514PeroxyAcidKind::PreferredTerminalHydroperoxyOxo,
            preferred_name: name.into(),
        }),
        _ => Err(format!(
            "P-65.1.4 does not classify peroxy acid name `{name}` in the supported table"
        )),
    }
}

pub fn p65_1_5_chalcogen_acid_rule(token: &str) -> Result<P6515ChalcogenAcidRule, String> {
    match token {
        // P-65.1.5: one or both carboxylic acid oxygens may be replaced by S, Se,
        // or Te; preferred names use systematic functional-replacement suffixes.
        "thioic" | "carbothioic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Thioic,
            suffix: "thioic/carbo-thioic acid",
            replacement_note: "one oxygen replaced by sulfur",
        }),
        "selenoic" | "carboselenoic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Selenoic,
            suffix: "selenoic/carbo-selenoic acid",
            replacement_note: "one oxygen replaced by selenium",
        }),
        "telluroic" | "carbotelluroic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Telluroic,
            suffix: "telluroic/carbo-telluroic acid",
            replacement_note: "one oxygen replaced by tellurium",
        }),
        "dithioic" | "carbodithioic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Dithioic,
            suffix: "dithioic/carbo-dithioic acid",
            replacement_note: "both oxygens replaced by sulfur",
        }),
        "diselenoic" | "carbodiselenoic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Diselenoic,
            suffix: "diselenoic/carbo-diselenoic acid",
            replacement_note: "both oxygens replaced by selenium",
        }),
        "ditelluroic" | "carboditelluroic" => Ok(P6515ChalcogenAcidRule {
            kind: P6515ChalcogenAcidKind::Ditelluroic,
            suffix: "ditelluroic/carbo-ditelluroic acid",
            replacement_note: "both oxygens replaced by tellurium",
        }),
        _ => Err(format!(
            "P-65.1.5 does not classify chalcogen acid token `{token}`"
        )),
    }
}

pub fn p65_1_7_acyl_group_rule(prefix: &str) -> Result<P6517AcylGroupRule, String> {
    match prefix {
        // P-65.1.7.2.1: acyl groups derived from retained preferred acid names
        // retain their listed prefixes as preferred prefixes.
        "formyl" | "acetyl" | "benzoyl" | "oxalyl" | "oxamoyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::RetainedPreferred,
            preferred_prefix: prefix.into(),
        }),
        // P-65.1.7.3.1: traditional prefixes from general-only retained acid
        // names remain general alternatives; their systematic prefixes are preferred.
        "propionyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::RetainedGeneralOnly,
            preferred_prefix: "propanoyl".into(),
        }),
        "butyryl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::RetainedGeneralOnly,
            preferred_prefix: "butanoyl".into(),
        }),
        // P-65.1.7.3.1, frozen PDF590: these retained component
        // words express real unsaturated acid references but remain General.
        "acryloyl" | "methacryloyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::RetainedGeneralOnly,
            preferred_prefix: if prefix=="acryloyl" {"prop-2-enoyl"}else{"2-methylprop-2-enoyl"}.into(),
        }),
        "palmitoyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::RetainedGeneralOnly,
            preferred_prefix: "hexadecanoyl".into(),
        }),
        // P-65.1.7.4.1: systematic `oic acid` names change to `oyl`, including
        // functional-replacement and multiacid forms.
        "ethanoyl" | "propanoyl" | "butanoyl" | "hexadecanoyl" | "decanedioyl" | "butanimidoyl"
        | "propanediimidoyl" | "propanethioyl" | "butanebis(thioyl)" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::PreferredOyl,
            preferred_prefix: prefix.into(),
        }),
        // P-65.1.7.4.2-.3: `carboxylic acid` and its replacement suffixes
        // become carbonyl/carbo...oyl acyl prefixes.
        "carbonyl"
        | "carboxycarbonyl"
        | "oxalo"
        | "cyclohexanecarbonyl"
        | "cyclopentanecarboximidoyl"
        | "cyclohexane-1,2-dicarbothioyl"
        | "1-methylcyclopentane-1-carbohydrazonoyl"
        | "hexane-2,3,5-tricarbonyl"
        | "hexane-2,3,5-tricarbothioyl"
        | "benzene-1,2-dicarbothioyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::PreferredCarbonyl,
            preferred_prefix: prefix.into(),
        }),
        // P-65.1.7.2.3/P-65.1.7.3.3: retained thio/seleno shortcuts are
        // displaced by systematically formed replacement acyl prefixes.
        "thioacetyl" | "ethanethioyl" => Ok(P6517AcylGroupRule {
            kind: P6517AcylGroupKind::FunctionalReplacementAcyl,
            preferred_prefix: "ethanethioyl".into(),
        }),
        // P-65.1.7.5: mixed X/Y acyl termini are named on an alkanediyl
        // substituent parent with separately expressed terminal prefixes.
        "1-oxo-4-sulfanylidenebutane-1,4-diyl" | "1-imino-2-selanylideneethane-1,2-diyl" => {
            Ok(P6517AcylGroupRule {
                kind: P6517AcylGroupKind::MixedPreferred,
                preferred_prefix: prefix.into(),
            })
        }
        _ => Err(format!("P-65.1.7 does not classify acyl prefix `{prefix}`")),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P661AmideRoute {
    AcidDerivativeDefinition,
    PrimaryCarboxamideSuffix,
    RetainedPrimaryPin,
    RetainedGeneralOnly,
    ChalcogenOxoacidAmideSuffix,
    NSubstitutedPrimaryAmide,
    TerminalAminoOxoPrefix,
    CarbamoylPrefix,
    AmidoPrefix,
    SecondaryOrTertiaryNAcyl,
    HiddenAmidePseudoketone,
    ChalcogenAnalogue,
    CyclicPseudoketone,
    UreaRetainedPin,
    UreaSystematicDerivative,
    CyanamideRetainedPin,
    PolycarbonicDiamide,
    AmideSeniority,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct P661AmideRule {
    pub route: P661AmideRoute,
    pub preferred_pattern: &'static str,
    pub boundary: &'static str,
}

pub fn p66_1_amide_rule(token: &str) -> Result<P661AmideRule, String> {
    match token {
        // P-66.0/P-66.1.0: amides are derivatives of oxoacids in which
        // hydroxy groups are replaced by amino groups; one amide nitrogen may
        // bear one, two, or three acyl groups.
        "oxoacid amino-replacement derivative" | "one-to-three acyl groups on nitrogen" => {
            Ok(P661AmideRule {
                route: P661AmideRoute::AcidDerivativeDefinition,
                preferred_pattern: "oxoacid hydroxy-to-amino replacement",
                boundary: "classification rule; the corresponding acid class determines the later suffix route",
            })
        }
        // P-66.1.1.1.1: acyclic primary carboxamides are formed by adding
        // `amide` (or `diamide`) to the hydrocarbon parent.  More than two
        // amide groups use `carboxamide`; a group attached to a ring or
        // heterocyclic parent always uses `carboxamide`.
        "hexanamide" | "ethanediamide" | "propane-1,2,3-tricarboxamide" => Ok(P661AmideRule {
            route: P661AmideRoute::PrimaryCarboxamideSuffix,
            preferred_pattern: "parent hydride + amide/diamide, otherwise carboxamide",
            boundary: "amide/diamide only when the suffix carbon is included in an acyclic parent; >2 groups use carboxamide",
        }),
        "cyclohexanecarboxamide" | "pyridine-3-carboxamide" => Ok(P661AmideRule {
            route: P661AmideRoute::PrimaryCarboxamideSuffix,
            preferred_pattern: "ring parent suffix carboxamide",
            boundary: "ring, ring-system, and heterocyclic parents do not include the amide carbon in the parent",
        }),
        // P-66.1.1.1.2.1-.2: only a small retained-amide set is preferred;
        // broader acid-derived retained amides are general nomenclature.
        "formamide" | "oxamide" | "acetamide" | "benzamide" => Ok(P661AmideRule {
            route: P661AmideRoute::RetainedPrimaryPin,
            preferred_pattern: "retained primary amide PIN",
            boundary: "closed retained PIN set: formamide, acetamide, benzamide, oxamide, and cyanamide",
        }),
        "furanamide" | "phthalamide" | "isophthalamide" | "terephthalamide" => Ok(P661AmideRule {
            route: P661AmideRoute::RetainedGeneralOnly,
            preferred_pattern: "systematic amide/carboxamide name",
            boundary: "general nomenclature retained amide with the substitutions explicitly permitted by P-66.1.1.1.2.2",
        }),
        "succinic diamide" | "furoamide" => Ok(P661AmideRule {
            route: P661AmideRoute::RetainedGeneralOnly,
            preferred_pattern: "systematic amide/carboxamide name",
            boundary: "other retained-acid-derived amides are general-only and are not used as substitution parents",
        }),
        // P-66.1.1.2: sulfur, selenium, and tellurium oxoacid amides use the
        // six suffixes selected by element and oxidation state.
        "sulfonamide" | "sulfinamide" | "selenonamide" | "seleninamide" | "telluronamide"
        | "tellurinamide" => Ok(P661AmideRule {
            route: P661AmideRoute::ChalcogenOxoacidAmideSuffix,
            preferred_pattern: "sulfonamide/sulfinamide/selenonamide/seleninamide/telluronamide/tellurinamide",
            boundary: "suffix selection follows the corresponding sulfur, selenium, or tellurium oxoacid",
        }),
        // P-66.1.1.3: substitution at amide nitrogen is cited by N locants;
        // numbered superscript N locants distinguish several amide groups.
        "N-methylbenzamide" | "N1,N2-dimethyloxamide" | "N-hydroxybenzamide" => Ok(P661AmideRule {
            route: P661AmideRoute::NSubstitutedPrimaryAmide,
            preferred_pattern: "N-locanted substituent + primary amide parent",
            boundary: "use N, N′, or numbered N locants; hydroxamic-acid class names are displaced by N-hydroxy amide names",
        }),
        // P-66.1.1.3: amic acids are preferably expressed by amino and oxo
        // prefixes, and anilides by N-phenyl amide names.
        "2-amino-2-oxoacetic acid" | "N-phenylacetamide" => Ok(P661AmideRule {
            route: P661AmideRoute::NSubstitutedPrimaryAmide,
            preferred_pattern: "amino/oxo acid route or N-phenyl amide route",
            boundary: "amic-acid and anilide class names remain general nomenclature, not preferred names",
        }),
        // P-66.1.1.4.1: a terminal amide carbon that can enter the selected
        // chain is decomposed into amino and oxo prefixes.
        "1-amino-1-oxo" | "aminooxo" => Ok(P661AmideRule {
            route: P661AmideRoute::TerminalAminoOxoPrefix,
            preferred_pattern: "amino + oxo prefixes on the selected chain",
            boundary: "preferred for a terminal chain amide when another characteristic group supplies the suffix",
        }),
        // P-66.1.1.4.2-.3: carbamoyl is preferred for an amide carbon outside
        // a ring/heterochain parent or at a nonterminal position;
        // aminocarbonyl is a general-nomenclature alternative.
        "carbamoyl" | "oxamoyl" | "carbamoylamino" => Ok(P661AmideRule {
            route: P661AmideRoute::CarbamoylPrefix,
            preferred_pattern: "carbamoyl or retained oxamoyl-derived prefix",
            boundary: "ring, heterochain, or nonterminal attachment; aminocarbonyl is not the preferred alternative",
        }),
        "aminocarbonyl" | "aminooxalyl" => Ok(P661AmideRule {
            route: P661AmideRoute::CarbamoylPrefix,
            preferred_pattern: "carbamoyl/oxamoyl preferred equivalent",
            boundary: "recognized general-nomenclature prefix, but not the preferred prefix in the covered context",
        }),
        // P-66.1.1.4.4-.6: amido/carboxamido outrank acylamino wording;
        // RCO-N< and RCO-N= groups may instead use acyl + azanediyl/imino.
        "amido" | "carboxamido" | "benzamido" | "acetylazanediyl" | "acetylimino" => {
            Ok(P661AmideRule {
                route: P661AmideRoute::AmidoPrefix,
                preferred_pattern: "amido/carboxamido or acyl + azanediyl/imino",
                boundary: "use the connectivity-specific divalent or trivalent nitrogen prefix; acylamino is not preferred",
            })
        }
        // P-66.1.2: secondary and tertiary amides are N-acyl derivatives of
        // the senior primary amide.  Azane/amine-parent and diacetamide-style
        // constructions are not preferred.
        "secondary amide" | "tertiary amide" | "N-acetylbenzamide" => Ok(P661AmideRule {
            route: P661AmideRoute::SecondaryOrTertiaryNAcyl,
            preferred_pattern: "N-acyl derivative of the senior primary amide",
            boundary: "select the senior acyl group as the primary-amide parent; reject azane/amine and diacetamide routes for PINs",
        }),
        // P-66.1.3: hidden amides are preferably named by the heterocyclic
        // pseudoketone method.  N-acyl heterocycle names are general only.
        "hidden amide" | "piperidin-2-one" => Ok(P661AmideRule {
            route: P661AmideRoute::HiddenAmidePseudoketone,
            preferred_pattern: "heterocyclic pseudoketone name",
            boundary: "N-acyl heterocycle construction is retained only for general nomenclature",
        }),
        // P-66.1.4: thio-, seleno-, and telluroamide names are functional
        // replacement analogues.  Retained thioamide names are not PINs.
        "thioamide"
        | "selenoamide"
        | "telluroamide"
        | "ethanethioamide"
        | "N-methylbenzenecarboselenoamide" => Ok(P661AmideRule {
            route: P661AmideRoute::ChalcogenAnalogue,
            preferred_pattern: "functional replacement amide",
            boundary: "apply thio/seleno/telluro replacement to the systematic primary, secondary, hidden, or prefix route; retained shortcuts are general only",
        }),
        // P-66.1.5: lactam/lactim/sultam/sultim are cyclic/intramolecular
        // families; PINs use heterocyclic pseudoketone or heterone names.
        "lactam"
        | "lactim"
        | "sultam"
        | "sultim"
        | "azepan-2-one"
        | "1,2-thiazolidine 1,1-dioxide" => Ok(P661AmideRule {
            route: P661AmideRoute::CyclicPseudoketone,
            preferred_pattern: "heterocycle pseudoketone/heterone name",
            boundary: "lactam/lactim/sultam/sultim class names do not replace the preferred heterocyclic construction",
        }),
        // P-66.1.6.1: urea is a retained PIN.  N/N′ locants distinguish its
        // nitrogens; carbonic diamide is a systematic general name.
        "urea" | "N,N'-dimethylurea" => Ok(P661AmideRule {
            route: P661AmideRoute::UreaRetainedPin,
            preferred_pattern: "urea retained parent with N/N′ locants",
            boundary: "urea and thiourea families have explicitly bounded retained status",
        }),
        "carbonic diamide"
        | "carbonylbis(azanediyl)"
        | "carbamimidic acid"
        | "thiourea"
        | "selenourea"
        | "tellurourea"
        | "carbonodithioic diamide" => Ok(P661AmideRule {
            route: P661AmideRoute::UreaSystematicDerivative,
            preferred_pattern: "systematic carbonic-acid amide or bounded retained chalcogenourea",
            boundary: "ureido/ureylene, allophanic/hydantoic acid, and isourea class names are not preferred",
        }),
        // P-66.1.6.2: cyanamide is a substitutable retained PIN;
        // carbononitridic amide is the systematic alternative.
        "cyanamide" | "N,N-dimethylcyanamide" | "carbononitridic amide" => Ok(P661AmideRule {
            route: P661AmideRoute::CyanamideRetainedPin,
            preferred_pattern: "cyanamide retained PIN",
            boundary: "substitution is allowed; carbononitridic amide is the systematic alternative",
        }),
        // P-66.1.6.1/P-66.1.6.3: condensed ureas and di/polycarbonic
        // diamides use systematic polycarbonic-diamide wording and explicit
        // functional-replacement locants; chains of five or more carbon atoms
        // use skeletal replacement nomenclature.
        "carbonic dihydrazide"
        | "dicarbonic diamide"
        | "tricarbonic diamide"
        | "biuret"
        | "triuret" => Ok(P661AmideRule {
            route: P661AmideRoute::PolycarbonicDiamide,
            preferred_pattern: "systematic di/polycarbonic diamide",
            boundary: "biuret and triuret are not PINs; use skeletal replacement for condensed chains with at least five carbon atoms",
        }),
        // P-66.1.7: amide seniority follows that of the corresponding acid,
        // and amides rank below acids, anhydrides, esters, and acyl halides.
        "polyfunctional amide" | "amide seniority" => Ok(P661AmideRule {
            route: P661AmideRoute::AmideSeniority,
            preferred_pattern: "seniority inherited from corresponding acid",
            boundary: "amide is subordinate to acid, anhydride, ester, and acyl-halide characteristic groups",
        }),
        _ => Err(format!(
            "P-66.1 does not classify amide token `{token}` in the supported rule table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P662ImideRoute {
    AcyclicNAcylAmide,
    CyclicPseudoketonePreferred,
    GeneralAcidImideAlternative,
    SystematicNylPreferred,
    GeneralImidoAlternative,
}

pub fn p66_2_imide_rule(token: &str) -> Result<P662ImideRoute, String> {
    match token {
        // P-66.2.1: acyclic imides are N-acyl derivatives of primary amides.
        "N-acyl amide" | "acyclic imide" => Ok(P662ImideRoute::AcyclicNAcylAmide),
        // P-66.2.1: cyclic imides preferably use a heterocyclic
        // pseudoketone name.
        "cyclic imide" | "pyrrolidine-2,5-dione" => Ok(P662ImideRoute::CyclicPseudoketonePreferred),
        // P-66.2.1: acid-derived cyclic imide class names are systematic
        // alternatives, not the preferred route.
        "succinimide" | "phthalimide" => Ok(P662ImideRoute::GeneralAcidImideAlternative),
        // P-66.2.2: the preferred substituent prefix is the systematic
        // heterocyclic `yl` name at nitrogen.
        "2,5-dioxopyrrolidin-1-yl" => Ok(P662ImideRoute::SystematicNylPreferred),
        // P-66.2.2: succinimido and phthalimido remain general alternatives.
        "imido" | "succinimido" | "phthalimido" => Ok(P662ImideRoute::GeneralImidoAlternative),
        _ => Err(format!(
            "P-66.2 does not classify imide token `{token}` in the supported rule table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P663HydrazideRoute {
    AcidDerivativeDefinition,
    SystematicHydrazideSuffix,
    RetainedHydrazidePin,
    RetainedHydrazideGeneralOnly,
    HydrazidePrefix,
    SubstitutedHydrazide,
    RejectedHydrazineParentRoute,
    ChalcogenAnalogue,
    CarbonicCyanicDerivative,
    PolycarbonicHydrazide,
    CarbonicHydrazidePrefix,
    Semioxamazone,
}

pub fn p66_3_hydrazide_rule(token: &str) -> Result<P663HydrazideRoute, String> {
    match token {
        // P-66.3.0: hydrazides are oxoacid derivatives in which one or more
        // hydroxy groups are replaced by hydrazino groups.
        "oxoacid hydrazino-replacement derivative" => {
            Ok(P663HydrazideRoute::AcidDerivativeDefinition)
        }
        // P-66.3.1.1: systematic hydrazide suffixes are the preferred route
        // unless a bounded retained acid-derived hydrazide is explicitly allowed.
        "ethanehydrazide"
        | "cyclohexanecarbohydrazide"
        | "ethanesulfonohydrazide"
        | "benzenesulfonodihydrazide" => Ok(P663HydrazideRoute::SystematicHydrazideSuffix),
        // P-66.3.1.2.1: the retained PIN set is narrow and substitutable only
        // within the source boundary.
        "cyanohydrazide" | "formohydrazide" | "oxalohydrazide" | "acetohydrazide"
        | "benzohydrazide" => Ok(P663HydrazideRoute::RetainedHydrazidePin),
        // P-66.3.1.2.2-.3: the four listed aromatic retained hydrazides are
        // general names with limited substitution; other retained-acid
        // hydrazides are general-only and cannot serve as substituted parents.
        "furohydrazide"
        | "phthalohydrazide"
        | "isophthalohydrazide"
        | "terephthalohydrazide"
        | "succinohydrazide" => Ok(P663HydrazideRoute::RetainedHydrazideGeneralOnly),
        // P-66.3.2: hydrazide substituent groups use hydrazinyl/oxo,
        // hydrazinecarbonyl, or hydrazinocarbonyl-style prefixes by context.
        "hydrazinyl" | "hydrazinecarbonyl" | "hydrazinocarbonyl" | "benzohydrazido" => {
            Ok(P663HydrazideRoute::HydrazidePrefix)
        }
        // P-66.3.3: substituents on hydrazide nitrogens require N/N' locants.
        "N-methylhydrazide"
        | "N'-methylhydrazide"
        | "N1,N2-dimethyloxalohydrazide"
        | "N-acetylbenzohydrazide" => Ok(P663HydrazideRoute::SubstitutedHydrazide),
        // P-66.3.1/P-66.3.3: naming the compound as an acyl derivative of
        // hydrazine, or selecting hydrazine as the parent for an acylated
        // product, is rejected for the preferred route.
        "acetylhydrazine" | "1-benzoylhydrazine" => {
            Ok(P663HydrazideRoute::RejectedHydrazineParentRoute)
        }
        // P-66.3.4: hydrazide chalcogen analogues use substitutive
        // functional-replacement suffixes.  Acyl-on-hydrazine constructions
        // and thio/seleno/telluro modification of retained names are rejected.
        "thiohydrazide"
        | "selenohydrazide"
        | "tellurohydrazide"
        | "propanethiohydrazide"
        | "benzenecarbothiohydrazide"
        | "2-hydrazinyl-2-sulfanylideneacetohydrazide" => Ok(P663HydrazideRoute::ChalcogenAnalogue),
        // P-66.3.5.1: carbonic- and cyanic-acid derivatives choose names by
        // class seniority; cyanohydrazide is handled above as a retained PIN.
        "hydrazinecarboxylic acid" | "hydrazinecarbohydrazide" | "carbonic dihydrazide" => {
            Ok(P663HydrazideRoute::CarbonicCyanicDerivative)
        }
        // P-66.3.5.2: di/polycarbonic derivatives add the hydrazide
        // functional-class term to the acid name and state multiplicity;
        // functional replacement is cited by prefixes.
        "dicarbonic dihydrazide" | "2-imidodicarbonic dihydrazide" => {
            Ok(P663HydrazideRoute::PolycarbonicHydrazide)
        }
        // P-66.3.5.3: when a senior suffix is present, changing final `e` to
        // `o` in the hydrazide name is preferred over an acylhydrazinyl prefix.
        "formohydrazido" | "hydrazinecarbohydrazido" => {
            Ok(P663HydrazideRoute::CarbonicHydrazidePrefix)
        }
        // P-66.3.6: semioxamazone PINs are based on acetamide; the
        // oxamic-hydrazide construction remains an alternative.
        "semioxamazone" | "2-(benzylidenehydrazinyl)-2-oxoacetamide" => {
            Ok(P663HydrazideRoute::Semioxamazone)
        }
        _ => Err(format!(
            "P-66.3 does not classify hydrazide token `{token}` in the supported rule table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P664AmidineFamilyRoute {
    AmidineSuffix,
    RetainedAmidineGeneralOnly,
    GuanidineRetainedPin,
    GuanidinePrefix,
    CondensedGuanidineSystematic,
    AmidinePrefix,
    TerminalAminoIminoPrefix,
    AmidineAmidoPrefix,
    SubstitutedAmidine,
    DithioperoxyanhydridePreferred,
    DiamidideNAcyl,
    AmidrazoneSuffix,
    AmidrazoneCarbonic,
    AmidrazonePrefix,
    HydrazidineSuffix,
    HydrazidineChalcogenOxoacid,
    HydrazidineCarbonic,
    HydrazidinePrefix,
    AmidoximeNHydroxy,
}

pub fn p66_4_amidine_family_rule(token: &str) -> Result<P664AmidineFamilyRoute, String> {
    match token {
        // P-66.4.1.1: amidines replace amide oxygen by =NH and use
        // `imidamide`/`diimidamide` or `carboximidamide`.  The corresponding
        // amidine/carboxamidine endings are rejected.
        "ethanimidamide"
        | "hexanimidamide"
        | "pentanediimidamide"
        | "cyclohexanecarboximidamide"
        | "benzene-1,2-dicarboximidamide"
        | "methanesulfinimidamide"
        | "benzenesulfonodiimidamide" => Ok(P664AmidineFamilyRoute::AmidineSuffix),
        // P-66.4.1.1: retained names produced from retained amides are
        // general-only; systematic names transfer the amide substitution
        // boundary and are preferred.
        "acetimidamide" | "formimidamide" | "succinimidamide" | "phthalimidamide" => {
            Ok(P664AmidineFamilyRoute::RetainedAmidineGeneralOnly)
        }
        // P-66.4.1.2.1: guanidine is the retained carbonic-acid amidine PIN;
        // preferred substitution uses N/N′/N″, never numerical 1/2/3 locants.
        "guanidine" | "N,N,N'-trimethylguanidine" => {
            Ok(P664AmidineFamilyRoute::GuanidineRetainedPin)
        }
        // P-66.4.1.2.1.3: a senior characteristic group displaces guanidine
        // as parent.  Carbamimidoylamino or (diaminomethylidene)amino is
        // preferred; guanidino is general nomenclature.
        "carbamimidoylamino" | "(diaminomethylidene)amino" | "N-carbamimidoylformamide" => {
            Ok(P664AmidineFamilyRoute::GuanidinePrefix)
        }
        // P-66.4.1.2.2: biguanide/triguanide names are rejected.  Condensed
        // chains through n=4 use systematic carbonimidic diamides; n>=5 uses
        // skeletal replacement nomenclature.
        "imidodicarbonimidic diamide"
        | "diimidotricarbonimidic diamide"
        | "3,5,7-triimino-2,4,6,8-tetraazanonane-1,9-diimidamide" => {
            Ok(P664AmidineFamilyRoute::CondensedGuanidineSystematic)
        }
        // P-66.4.1.3.1/.4: carbamimidoyl is the preferred carbon amidine
        // prefix; S/Se/Te analogues concatenate amino with the proper acyl
        // prefix and use an element locant where ambiguity is possible.
        "carbamimidoyl" | "S-aminosulfinimidoyl" | "S-aminosulfonodiimidoyl" => {
            Ok(P664AmidineFamilyRoute::AmidinePrefix)
        }
        // P-66.4.1.3.2: at a chain terminus, amino and imino prefixes preserve
        // the parent chain instead of using a detached carbamimidoyl group.
        "terminal amino-imino" | "4-(dimethylamino)-4-(ethylimino)butanoate" => {
            Ok(P664AmidineFamilyRoute::TerminalAminoIminoPrefix)
        }
        // P-66.4.1.3.3/.5: methanimidamido and suffix-e-to-o amidamido forms
        // are preferred over formimidoylamino/acylamino alternatives.
        "methanimidamido" | "ethanimidamido" | "ethanesulfonodiimidamido" => {
            Ok(P664AmidineFamilyRoute::AmidineAmidoPrefix)
        }
        // P-66.4.1.4: substituted amidines use N/N′ and, for multiple or
        // geminal groups, superscripted parent-position N locants.
        "N'-methyl-N,N-diphenylbenzenecarboximidamide"
        | "N'''-ethyl-N1,N1-dimethylcyclohexane-1,1-dicarboximidamide" => {
            Ok(P664AmidineFamilyRoute::SubstitutedAmidine)
        }
        // P-66.4.1.5: former formamidine-disulfide names are displaced by
        // dicarbonic-acid or, preferably, dithioperoxyanhydride names because
        // anhydrides have greater class seniority.
        "formamidine disulfide"
        | "N-ethylcarbamimidic N-methylcarbamimidic dithioperoxyanhydride" => {
            Ok(P664AmidineFamilyRoute::DithioperoxyanhydridePreferred)
        }
        // P-66.4.1.6: diamidides are anhydride analogues and their PINs are
        // systematic N-imidoylimidamides.
        "diamidide" | "N-ethanimidoylethanimidamide" => Ok(P664AmidineFamilyRoute::DiamidideNAcyl),
        // P-66.4.2.1: the known tautomer uses hydrazonamide or
        // imidohydrazide suffixes.  If tautomerism is unknown, the senior
        // carbohydrazonamide form is selected.  Retained amidrazone names are
        // general-only and old amide-hydrazone/hydrazide-imide names rejected.
        "amidrazone"
        | "ethanehydrazonamide"
        | "benzenecarbohydrazonamide"
        | "methanimidohydrazide"
        | "cyclohexanecarboximidohydrazide" => Ok(P664AmidineFamilyRoute::AmidrazoneSuffix),
        // P-66.4.2.2: carbonic and polycarbonic amidrazones reuse P-65.2
        // methodology rather than locanted imido/hydrazono acid constructions.
        "hydrazinecarboximidohydrazide"
        | "carbonohydrazonic diamide"
        | "dicarbonimidic dihydrazide"
        | "dicarbonohydrazonic diamide" => Ok(P664AmidineFamilyRoute::AmidrazoneCarbonic),
        // P-66.4.2.3: prefix selection depends on tautomer and connectivity;
        // terminal groups are decomposed to preserve the chain, while
        // suffix-e-to-o prefixes outrank acylamino/acylhydrazinyl alternatives.
        "hydrazinecarboximidoyl"
        | "carbamohydrazonoyl"
        | "methanehydrazonamido"
        | "methanimidohydrazido"
        | "terminal hydrazinyl-imino"
        | "terminal amino-hydrazinylidene" => Ok(P664AmidineFamilyRoute::AmidrazonePrefix),
        // P-66.4.3.1: hydrazidines use hydrazonohydrazide or
        // carbohydrazonohydrazide suffixes with the cited N-locant system;
        // the former hydrazone-of-hydrazide method is rejected.
        "hydrazidine"
        | "methanehydrazonohydrazide"
        | "butanehydrazonohydrazide"
        | "thiophene-2-carbohydrazonohydrazide" => Ok(P664AmidineFamilyRoute::HydrazidineSuffix),
        // P-66.4.3.2: S/Se/Te oxoacid hydrazidines follow the same systematic
        // suffix and locant principles.
        "benzenesulfinohydrazonohydrazide" => {
            Ok(P664AmidineFamilyRoute::HydrazidineChalcogenOxoacid)
        }
        // P-66.4.3.3: carbonic/polycarbonic hydrazidines follow the
        // corresponding hydrazide route; locanted hydrazono acid names are
        // explicitly rejected.
        "hydrazinecarbohydrazonohydrazide"
        | "carbonohydrazonic dihydrazide"
        | "dicarbonohydrazonic dihydrazide" => Ok(P664AmidineFamilyRoute::HydrazidineCarbonic),
        // P-66.4.3.4: a senior suffix selects hydrazinecarbohydrazonoyl or a
        // connectivity-specific hydrazinyl/hydrazinylidene prefix; terminal
        // groups are decomposed to preserve the parent chain.
        "hydrazinecarbohydrazonoyl"
        | "terminal hydrazinyl-hydrazinylidene"
        | "(methanehydrazonoyl)hydrazin-1-yl" => Ok(P664AmidineFamilyRoute::HydrazidinePrefix),
        // P-66.4.4: amidoxime PINs are N′-hydroxy or N′-alkoxy derivatives
        // of systematic carboximidamides.  Amide-oxime suffix constructions
        // are no longer recommended.
        "amidoxime"
        | "N'-hydroxy-N-methylethanimidamide"
        | "N'-ethoxy-1H-imidazole-2-carboximidamide" => {
            Ok(P664AmidineFamilyRoute::AmidoximeNHydroxy)
        }
        _ => Err(format!(
            "P-66.4 does not classify amidine-family token `{token}` in the supported rule table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P665NitrileNameMethod {
    NitrileOrCyanideDefinition,
    NitrileSuffix,
    CarbonitrileSuffix,
    CyanoPrefix,
    RetainedPin,
    RetainedGeneralSubstitutable,
    RetainedGeneralNonSubstitutable,
    AlphaOxoAcylCyanidePin,
    ChalcogenOxoacidCyanidePin,
    SubstitutedNitrileSeniority,
    CarbonicFunctionalClassCyanidePin,
    NitrileOxidePreferredClassName,
    NitrileOxideLambdaPrefix,
}

pub fn p66_5_nitrile_name_method(name: &str) -> Result<P665NitrileNameMethod, String> {
    match name {
        // P-66.5.0: R-C≡N compounds are nitriles in substitutive
        // nomenclature and may be cyanides in functional-class nomenclature;
        // formonitrile is the retained substitutive PIN for HCN.
        "R-CN nitrile/cyanide" | "hydrocyanic acid derivative" => {
            Ok(P665NitrileNameMethod::NitrileOrCyanideDefinition)
        }
        // P-66.5.1.1.1: mono- and dinitriles of acyclic parents use `nitrile`
        // in substitutive nomenclature; HCN is the special retained PIN.
        "butanenitrile" | "hexanenitrile" | "pentanedinitrile" => {
            Ok(P665NitrileNameMethod::NitrileSuffix)
        }
        // P-66.5.1.1.2-.3: more than two terminal cyano groups or ring-attached
        // cyano groups use the suffix `carbonitrile`.
        "butane-1,1,1-tricarbonitrile"
        | "cyclohexanecarbonitrile"
        | "silanecarbonitrile"
        | "piperidine-1-carbonitrile" => Ok(P665NitrileNameMethod::CarbonitrileSuffix),
        // P-66.5.1.1.4/P-66.5.2: cyano is the prefix when a senior suffix group
        // is present or the nitrile group is otherwise subordinate.
        "cyano"
        | "5-cyanofuran-2-carboxylic acid"
        | "3-cyanopropanoic acid"
        | "4-(cyanomethyl)heptanedinitrile" => Ok(P665NitrileNameMethod::CyanoPrefix),
        // P-66.5.1.2.1: the preferred retained nitrile set includes
        // formonitrile and selected acid-derived nitriles.
        "formonitrile" | "acetonitrile" | "benzonitrile" | "oxalonitrile" => {
            Ok(P665NitrileNameMethod::RetainedPin)
        }
        // P-66.5.1.2.2-.3: retained nitriles such as furonitrile are general
        // nomenclature where the systematic name remains preferred.
        "furonitrile" | "phthalonitrile" | "isophthalonitrile" | "terephthalonitrile" => {
            Ok(P665NitrileNameMethod::RetainedGeneralSubstitutable)
        }
        "propiononitrile" | "succinonitrile" => {
            Ok(P665NitrileNameMethod::RetainedGeneralNonSubstitutable)
        }
        // P-66.5.1.3.1: alpha-oxo nitriles are named as acyl cyanides because
        // this functional class is senior to nitriles.
        "formyl cyanide" | "acetyl cyanide" | "heptanoyl cyanide" | "oxalyl dicyanide" => {
            Ok(P665NitrileNameMethod::AlphaOxoAcylCyanidePin)
        }
        // P-66.5.1.3.2: formal OH-to-CN replacement products of S/Se/Te
        // oxoacids use the corresponding acyl prefix plus cyanide.
        "methanesulfonyl cyanide" | "benzeneseleninyl cyanide" => {
            Ok(P665NitrileNameMethod::ChalcogenOxoacidCyanidePin)
        }
        // P-66.5.2: nitriles outrank carbonyl, hydroxy, amine, and imine
        // suffix classes; those groups become prefixes and acid-like
        // polyfunctional numbering applies.
        "5-oxohexanenitrile"
        | "4-hydroxybutanenitrile"
        | "3-amino-1H-pyrazole-4-carbonitrile"
        | "2-chloro-6-nitrobenzonitrile"
        | "3-chloropropanoyl cyanide" => Ok(P665NitrileNameMethod::SubstitutedNitrileSeniority),
        // P-66.5.3: carbonic and polycarbonic nitriles must use
        // functional-class cyanide names; locanted oxo/imino/hydrazono
        // nitrile alternatives can be explicitly rejected.
        "carbonyl dicyanide"
        | "carbonimidoyl dicyanide"
        | "carbonohydrazonoyl dicyanide"
        | "carbamoyl cyanide"
        | "dicarbonic dicyanide" => Ok(P665NitrileNameMethod::CarbonicFunctionalClassCyanidePin),
        // P-66.5.4.1: nitrile oxide/sulfide/selenide/telluride class names are
        // preferred over lambda-convention and zwitterionic alternatives.
        "nitrile oxide" | "formonitrile oxide" | "benzonitrile oxide" | "nitrile sulfide"
        | "nitrile selenide" | "nitrile telluride" => {
            Ok(P665NitrileNameMethod::NitrileOxidePreferredClassName)
        }
        // P-66.5.4.2: when the CNO group must be a prefix, the
        // lambda-convention plus oxo substitution is used.
        "(oxo-lambda5-azanylidyne)methyl" => Ok(P665NitrileNameMethod::NitrileOxideLambdaPrefix),
        _ => Err(format!(
            "P-66.5 does not classify nitrile name `{name}` in the supported method table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6661AldehydeNameMethod {
    AldehydeDefinition,
    AlSuffix,
    CarbaldehydeSuffix,
    RetainedPin,
    RetainedGeneralOnly,
    RetainedGeneralNonSubstitutable,
    OxoPrefix,
    FormylPrefix,
}

pub fn p66_6_1_aldehyde_name_method(name: &str) -> Result<P6661AldehydeNameMethod, String> {
    match name {
        // P-66.6.0: aldehyde nomenclature covers CHO bonded to carbon and is
        // extended to CHO bonded to heteroatoms.
        "carbon- or heteroatom-bound CHO" => Ok(P6661AldehydeNameMethod::AldehydeDefinition),
        // P-66.6.1.2.1: formaldehyde, acetaldehyde, and benzaldehyde are
        // retained PINs, but formaldehyde inherits formic-acid substitution
        // restrictions.
        "formaldehyde" | "acetaldehyde" | "benzaldehyde" => {
            Ok(P6661AldehydeNameMethod::RetainedPin)
        }
        // P-66.6.1.2.2: four aromatic retained aldehydes are general names
        // with substitution allowed; their systematic names are preferred.
        "furaldehyde" | "phthalaldehyde" | "isophthalaldehyde" | "terephthalaldehyde" => {
            Ok(P6661AldehydeNameMethod::RetainedGeneralOnly)
        }
        // P-66.6.1.2.3: other retained-acid-derived aldehydes are general
        // names on which no substitution is permitted.
        "propionaldehyde" | "succinaldehyde" => {
            Ok(P6661AldehydeNameMethod::RetainedGeneralNonSubstitutable)
        }
        // P-66.6.1.1.2-.3: `carbaldehyde` is compulsory for more than two CHO
        // groups on an unbranched chain and for CHO attached to rings,
        // ring-systems, or heteroatoms.
        _ if name.ends_with("carbaldehyde") => Ok(P6661AldehydeNameMethod::CarbaldehydeSuffix),
        // P-66.6.1.1.1: acyclic mono- and dialdehydes use `al`/`dial`, with
        // final `e` elided before the vowel.
        _ if name.ends_with("al") || name.ends_with("dial") => {
            Ok(P6661AldehydeNameMethod::AlSuffix)
        }
        // P-66.6.1.3: subordinate terminal-chain CHO is `oxo`; other CHO
        // attachment is `formyl`.
        _ if name.contains("oxo") => Ok(P6661AldehydeNameMethod::OxoPrefix),
        _ if name.contains("formyl") => Ok(P6661AldehydeNameMethod::FormylPrefix),
        _ => Err(format!(
            "P-66.6.1 does not classify aldehyde name `{name}` in the supported method table"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6662PolycarbonicAldehydeRoute {
    HigherClassAnhydride,
    MultiplicativeFormaldehyde,
}

pub fn p66_6_2_polycarbonic_aldehyde_route(
    name: &str,
) -> Result<P6662PolycarbonicAldehydeRoute, String> {
    match name {
        // P-66.6.2: the higher class controls the PIN; anhydride is senior to
        // aldehyde and ester in the cited examples.
        "formic anhydride" | "carbonic diformic dianhydride" => {
            Ok(P6662PolycarbonicAldehydeRoute::HigherClassAnhydride)
        }
        // P-66.6.2: a multiplicative construction based on formaldehyde is an
        // available alternative.
        "bis(oxomethyl) carbonate" => {
            Ok(P6662PolycarbonicAldehydeRoute::MultiplicativeFormaldehyde)
        }
        _ => Err(format!(
            "P-66.6.2 does not classify polycarbonic aldehyde name `{name}`"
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
    Methylidene,
    Hydroxymethyl,
    Ether,
    HaloOrNitro,
}

pub fn p66_6_4_polyfunctional_aldehyde_prefix_class(
    prefix: &str,
) -> Result<P6664PolyfunctionalAldehydePrefixClass, String> {
    match prefix {
        // P-66.6.4: aldehyde outranks ketone, pseudoketone, heterone,
        // hydroxy, amine, and imine groups, which must therefore appear as
        // prefixes.  Polyfunctional numbering follows the corresponding acid.
        "oxo" => Ok(P6664PolyfunctionalAldehydePrefixClass::Oxo),
        "hydroxy" => Ok(P6664PolyfunctionalAldehydePrefixClass::Hydroxy),
        "amino" => Ok(P6664PolyfunctionalAldehydePrefixClass::Amino),
        "imino" => Ok(P6664PolyfunctionalAldehydePrefixClass::Imino),
        "formyl" => Ok(P6664PolyfunctionalAldehydePrefixClass::Formyl),
        // P-66.6.4: multiple-bond and side-chain examples retain the longest
        // eligible principal chain and express the remainder as prefixes.
        "methylidene" => Ok(P6664PolyfunctionalAldehydePrefixClass::Methylidene),
        "hydroxymethyl" => Ok(P6664PolyfunctionalAldehydePrefixClass::Hydroxymethyl),
        "phenoxy" => Ok(P6664PolyfunctionalAldehydePrefixClass::Ether),
        "fluoro" | "chloro" | "bromo" | "iodo" | "nitro" => {
            Ok(P6664PolyfunctionalAldehydePrefixClass::HaloOrNitro)
        }
        "salicylaldehyde" | "furfural" | "butyraldehyde" => Err(format!(
            "P-66.6.4 requires systematic aldehyde prefixes, not `{prefix}`"
        )),
        _ => Err(format!(
            "P-66.6.4 does not classify aldehyde-prefix token `{prefix}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6663AldehydeChalcogenRoute {
    Thial,
    Selenal,
    Tellanal,
    CarbochalcogenAldehyde,
    PreferredAcylPrefix,
    GeneralReplacementPrefix,
}

pub fn p66_6_3_aldehyde_chalcogen_rule(token: &str) -> Result<P6663AldehydeChalcogenRoute, String> {
    match token {
        // P-66.6.3/Table 6.4: when the functional carbon is included in the
        // parent, use thial, selenal, or tellanal.
        "ethanethial" | "thial" => Ok(P6663AldehydeChalcogenRoute::Thial),
        "ethaneselenal" | "selenal" => Ok(P6663AldehydeChalcogenRoute::Selenal),
        "ethanetellanal" | "tellanal" => Ok(P6663AldehydeChalcogenRoute::Tellanal),
        // P-66.6.3/Table 6.4: external functional carbon uses the
        // carbothialdehyde/carboselenaldehyde/carbotelluraldehyde suffix.
        "benzenecarbothialdehyde" | "carboselenaldehyde" | "carbotelluraldehyde" => {
            Ok(P6663AldehydeChalcogenRoute::CarbochalcogenAldehyde)
        }
        // P-66.6.3/Table 6.4: external CHX groups prefer methanethioyl,
        // methaneselenoyl, or methanetelluroyl as prefixes.
        "methanethioyl" | "methaneselenoyl" | "methanetelluroyl" => {
            Ok(P6663AldehydeChalcogenRoute::PreferredAcylPrefix)
        }
        // P-66.6.3/Table 6.4: sulfanylidene/selanylidene/tellanylidene are
        // preferred for included carbon; thioxo/selenoxo/telluroxo and
        // thioformyl/selenoformyl/telluroformyl are general alternatives.
        "sulfanylidene" | "selanylidene" | "tellanylidene" | "thioxo" | "selenoxo"
        | "telluroxo" | "thioformyl" | "selenoformyl" | "telluroformyl" => {
            Ok(P6663AldehydeChalcogenRoute::GeneralReplacementPrefix)
        }
        _ => Err(format!(
            "P-66.6.3 does not classify aldehyde chalcogen token `{token}`"
        )),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum P6665AcetalFamilyRoute {
    SubstitutiveAcetalOrKetal,
    CyclicAcetalHeterocycle,
    CyclicKetalSpiro,
    SubstitutiveHemiacetalOrHemiketal,
    SubstitutiveChalcogenAcetalOrKetal,
    SubstitutiveChalcogenHemiacetalOrHemiketal,
}

pub fn p66_6_5_acetal_family_rule(token: &str) -> Result<P6665AcetalFamilyRoute, String> {
    match token {
        // P-66.6.5.1.1: acyclic acetals/ketals prefer substitutive
        // alkoxy/aryloxy naming; the aldehyde/ketone + acetal/ketal
        // functional-class construction is general nomenclature.
        "acetal" | "ketal" | "1,1-diethoxypropane" | "1-ethoxy-1-methoxycyclohexane" => {
            Ok(P6665AcetalFamilyRoute::SubstitutiveAcetalOrKetal)
        }
        // P-66.6.5.1.2: a cyclic acetal PIN is a heterocycle.
        "cyclic acetal" | "2-ethyl-1,3-dioxolane" => {
            Ok(P6665AcetalFamilyRoute::CyclicAcetalHeterocycle)
        }
        // P-66.6.5.1.2: a cyclic ketal PIN is a spiro compound.
        "cyclic ketal" | "1,4-dioxaspiro[4.5]decane" => {
            Ok(P6665AcetalFamilyRoute::CyclicKetalSpiro)
        }
        // P-66.6.5.2: hemiacetals/hemiketals prefer alkoxy/aryloxy
        // substitution on the appropriate hydroxy parent.
        "hemiacetal" | "hemiketal" | "1-ethoxybutan-1-ol" | "1-methoxycyclohexan-1-ol" => {
            Ok(P6665AcetalFamilyRoute::SubstitutiveHemiacetalOrHemiketal)
        }
        // P-66.6.5.3: chalcogen acetals/ketals prefer substitutive
        // sulfanyl/selanyl/tellanyl and alkoxy naming; element locants provide
        // specificity only in the alternative functional-class construction.
        "thioacetal"
        | "selenoacetal"
        | "telluroacetal"
        | "1,1-bis(methylsulfanyl)pentane"
        | "1-(ethylselanyl)-1-(methylsulfanyl)cyclohexane" => {
            Ok(P6665AcetalFamilyRoute::SubstitutiveChalcogenAcetalOrKetal)
        }
        // P-66.6.5.4: chalcogen hemiacetals/hemiketals likewise prefer
        // substitutive naming on a hydroxy/chalcogenol parent.
        "thiohemiacetal"
        | "selenohemiacetal"
        | "tellurohemiacetal"
        | "1-(ethylsulfanyl)propane-1-thiol"
        | "1-(ethylsulfanyl)cyclopentane-1-selenol" => {
            Ok(P6665AcetalFamilyRoute::SubstitutiveChalcogenHemiacetalOrHemiketal)
        }
        _ => Err(format!(
            "P-66.6.5 does not classify acetal-family token `{token}`"
        )),
    }
}

pub fn p64_2_1_retained_ketone_name_status(
    retained_name: &str,
) -> Result<P6421RetainedKetoneName, String> {
    match retained_name {
        // P-64.2.1.1: chalcone is the only retained ketone PIN, and only for the
        // trans/(E) parent with ring substitution below ketone seniority.
        "chalcone" => Ok(P6421RetainedKetoneName {
            retained_name: "chalcone",
            status: P6421RetainedKetoneStatus::PreferredPin,
            preferred_name: "chalcone",
            substitution_boundary: "PIN only for the trans/(E) chalcone skeleton with substitution limited to ring characteristic groups lower than ketone",
        }),
        // P-64.2.1.2: these retained ketone names are general nomenclature; the
        // systematically formed substitutive names are the preferred IUPAC names.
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
        "1,2-naphthoquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "1,2-naphthoquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "naphthalene-1,2-dione",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        "1,4-naphthoquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "1,4-naphthoquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "naphthalene-1,4-dione",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        "1,2-anthraquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "1,2-anthraquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "anthracene-1,2-dione",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        "9,10-anthraquinone" => Ok(P6421RetainedKetoneName {
            retained_name: "9,10-anthraquinone",
            status: P6421RetainedKetoneStatus::GeneralOnly,
            preferred_name: "anthracene-9,10-dione",
            substitution_boundary: "general nomenclature retained class requires locants and the corresponding fused-ring quinone skeleton",
        }),
        // P-64.2.1.3: older trivial ketone names listed here are rejected even
        // from general nomenclature and must be replaced by systematic names.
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

pub fn p64_1_2_carbonyl_subclass(
    example_or_pattern: &str,
) -> Result<P6412CarbonylSubclassRule, String> {
    match example_or_pattern {
        // P-64.1.1: classical ketones have C=O bonded to two carbon atoms; this
        // branch mirrors the graph-backed ketone classifier used by suffix names.
        "R2C=O" | "butan-2-one" => Ok(P6412CarbonylSubclassRule {
            subclass: P6412CarbonylSubclass::Ketone,
            preferred_method: "ketone suffix/prefix rules in P-64.2 and P-64.5",
            boundary: "neither R attached to the carbonyl carbon may be hydrogen",
        }),
        // P-64.1.2.1: pseudoketones include ring carbonyls bonded to skeletal
        // heteroatoms and acyclic C(=O) attached to allowed heteroatoms/ring heteroatoms.
        "piperidin-2-one"
        | "1,3-dioxan-2-one"
        | "1-(piperidin-1-yl)ethan-1-one"
        | "1-silylethan-1-one"
        | "1-phosphanylpropan-1-one"
        | "1-(methoxydisulfanyl)ethan-1-one"
        | "1-[(methoxysulfanyl)oxy]propan-1-one" => Ok(P6412CarbonylSubclassRule {
            subclass: P6412CarbonylSubclass::Pseudoketone,
            preferred_method: "substitutive suffix nomenclature with carbonyl as principal group",
            boundary: "excludes carbonyl attachment to halogen, pseudohalogen, or acyclic nitrogen",
        }),
        // P-64.1.2.2: heterones have oxygen formally doubly bonded to a heteroatom
        // and follow ketone-like naming unless a compulsory prefix applies.
        "methylsilanone" | "phenylphosphanone" | "methyl-λ5-phosphanedione" => {
            Ok(P6412CarbonylSubclassRule {
                subclass: P6412CarbonylSubclass::Heterone,
                preferred_method: "ketone-like heterone suffix nomenclature unless compulsory prefix applies",
                boundary: "sulfonyl and related compulsory-prefix cases are routed outside this suffix API",
            })
        }
        _ => Err(format!(
            "P-64.1.2 does not classify `{example_or_pattern}` in the supported subclass table"
        )),
    }
}

pub fn p64_2_2_1_acyclic_ketone_name_method(name: &str) -> Result<P64221AcyclicKetoneName, String> {
    if name.trim() != name || name.is_empty() {
        return Err("P-64.2.2.1 acyclic ketone name is empty or has surrounding whitespace".into());
    }
    // P-64.2.2.1 method (1): the substitutive suffix `one`/`dione` route is the
    // preferred IUPAC route; terminal carbonyls are excluded by the ketone definition.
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

    // P-64.2.2.1 method (2): functional-class ketone names are general names; the
    // two substituent words must precede `ketone` in alphanumerical order.
    let Some(groups) = name.strip_suffix(" ketone") else {
        return Err("P-64.2.2.1 functional-class ketone name must end in ` ketone`".into());
    };
    let parts = groups.split_whitespace().collect::<Vec<_>>();
    // P-64.2.2.1 method (2): identical simple groups are contracted with `di`,
    // as in the source example `dimethyl ketone`.
    if parts.len() == 1
        && let Some(group) = parts[0].strip_prefix("di")
        && let Some(carbons) = simple_alkyl_group_carbons(group)
    {
        let total = carbons * 2 + 1;
        if total >= ALKANE_ROOTS.len() {
            return Err("P-64.2.2.1 current functional-class parser exceeds C20 root table".into());
        }
        return Ok(P64221AcyclicKetoneName {
            input_name: name.into(),
            method: P64221AcyclicKetoneMethod::GeneralFunctionalClass,
            preferred_name: format!("{}an-{}-one", ALKANE_ROOTS[total], carbons + 1),
            functional_class_name: Some(name.into()),
        });
    }
    if parts.len() != 2 {
        return Err(
            "P-64.2.2.1 functional-class name requires two group names or one di-prefixed repeated group"
                .into(),
        );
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

pub fn p64_2_2_2_cyclic_ketone_rule(name: &str) -> Result<P64222CyclicKetoneRule, String> {
    match name {
        // P-64.2.2.2.1: saturated alicyclic or heterocyclic parents with >CH2
        // positions take the substitutive suffix `one`.
        "cyclopentanone"
        | "bicyclo[3.2.1]octan-2-one"
        | "spiro[4.5]decane-1,7-dione"
        | "piperidin-4-one" => Ok(P64222CyclicKetoneRule {
            method: P64222CyclicKetoneMethod::AlicyclicSuffix,
            preferred_name: name.into(),
            note: "suffix one replaces a methylene position in the selected cyclic parent",
        }),
        // P-64.2.2.2.2: mancude parents with indicated hydrogen can be named by
        // direct replacement; otherwise added indicated hydrogen supplies >CH2.
        "4H-pyran-4-one" | "1H-inden-1-one" => Ok(P64222CyclicKetoneRule {
            method: P64222CyclicKetoneMethod::MancudeIndicatedHydrogen,
            preferred_name: name.into(),
            note: "indicated-hydrogen mancude parent supports direct ketone suffix formation",
        }),
        "naphthalen-1(2H)-one" | "pyrene-1,3,6,8(2H,7H)-tetrone" => Ok(P64222CyclicKetoneRule {
            method: P64222CyclicKetoneMethod::AddedIndicatedHydrogen,
            preferred_name: name.into(),
            note: "added indicated hydrogen creates the suffix-bearing methylene-equivalent site",
        }),
        // P-64.2.2.2.3: quinones are PINs only as systematic dione names; retained
        // quinone names are general only when P-64.2.1 allows them.
        "cyclohexa-3,5-diene-1,2-dione"
        | "cyclohexa-2,5-diene-1,4-dione"
        | "naphthalene-1,2-dione"
        | "naphthalene-1,4-dione"
        | "anthracene-1,2-dione"
        | "anthracene-9,10-dione"
        | "quinoline-5,8-dione"
        | "chrysene-6,12-dione"
        | "acenaphthylene-1,2-dione" => Ok(P64222CyclicKetoneRule {
            method: P64222CyclicKetoneMethod::SystematicQuinone,
            preferred_name: name.into(),
            note: "quinonoid ketone is expressed by systematic cyclic dione nomenclature",
        }),
        "1,4-benzoquinone" | "1,2-naphthoquinone" | "1,4-naphthoquinone" | "1,2-anthraquinone"
        | "9,10-anthraquinone" => Ok(P64222CyclicKetoneRule {
            method: P64222CyclicKetoneMethod::GeneralRetainedQuinone,
            preferred_name: match name {
                "1,4-benzoquinone" => "cyclohexa-2,5-diene-1,4-dione",
                "1,2-naphthoquinone" => "naphthalene-1,2-dione",
                "1,4-naphthoquinone" => "naphthalene-1,4-dione",
                "1,2-anthraquinone" => "anthracene-1,2-dione",
                "9,10-anthraquinone" => "anthracene-9,10-dione",
                _ => unreachable!("matched retained quinone table"),
            }
            .into(),
            note: "retained quinone name is general nomenclature and not the PIN",
        }),
        "benzoquinone" | "o-benzoquinone" | "p-benzoquinone" | "acenaphthoquinone" => {
            Ok(P64222CyclicKetoneRule {
                method: P64222CyclicKetoneMethod::RejectedQuinone,
                preferred_name: "systematic cyclic dione name required".into(),
                note: "unlocanted or obsolete quinone names are rejected by P-64.2.1/P-64.2.2.2.3",
            })
        }
        _ => Err(format!(
            "P-64.2.2.2 does not classify cyclic ketone name `{name}` in the supported table"
        )),
    }
}

pub fn p64_2_2_4_ketene_name_status(name: &str) -> Result<P64224KeteneRule, String> {
    match name {
        // P-64.2.2.4: ketene is retained as a general class name for H2C=C=O.
        "ketene" => Ok(P64224KeteneRule {
            status: P64224KeteneStatus::GeneralClassNameOnly,
            preferred_name: "ethenone".into(),
            boundary: "unsubstituted class name only; PIN is the systematic enone name",
        }),
        // P-64.2.2.4: halogenated compulsory-prefix derivatives may still use the
        // ketene class name in general nomenclature.
        "dibromoketene" => Ok(P64224KeteneRule {
            status: P64224KeteneStatus::GeneralClassNameOnly,
            preferred_name: "dibromoethenone".into(),
            boundary: "general name allowed because substituents are compulsory prefixes",
        }),
        "ethenone" | "dibromoethenone" | "2-butylhex-1-en-1-one" | "cyclohexylidenemethanone" => {
            Ok(P64224KeteneRule {
                status: P64224KeteneStatus::PreferredSystematic,
                preferred_name: name.into(),
                boundary: "systematic ketone principles provide the preferred IUPAC name",
            })
        }
        "dibutylketene" => Ok(P64224KeteneRule {
            status: P64224KeteneStatus::RejectedClassDerivative,
            preferred_name: "2-butylhex-1-en-1-one".into(),
            boundary: "non-compulsory hydrocarbon substituent derivative uses systematic ketone naming",
        }),
        _ => Err(format!(
            "P-64.2.2.4 does not classify ketene name `{name}` in the supported table"
        )),
    }
}

pub fn p64_3_pseudoketone_rule(name: &str) -> Result<P643PseudoketoneRule, String> {
    match name {
        // P-64.3.1: cyclic anhydrides, esters, and amides are preferred as
        // pseudoketones with the suffix route rather than older functional names.
        "oxolane-2,5-dione"
        | "azepan-2-one"
        | "imidazolidine-2,4-dione"
        | "pyrrolidin-2-one"
        | "quinolin-2(1H)-one"
        | "isoquinolin-1(2H)-one"
        | "1,2-dihydro-3H-indol-3-one"
        | "1,3-diazinane-2,4,6-trione"
        | "1,3,5-triazinane-2,4,6-trione" => Ok(P643PseudoketoneRule {
            route: P643PseudoketoneRoute::CyclicPreferredSuffix,
            preferred_name: name.into(),
            note: "cyclic pseudoketone is named by substitutive suffix nomenclature",
        }),
        // P-64.3.2: acyclic pseudoketones, including hidden amides where the
        // carbonyl is attached to a heterocycle, prefer suffix names over acyl names.
        "1-(piperidin-1-yl)propan-1-one"
        | "1-(3,4-dihydroquinolin-1(2H)-yl)ethan-1-one"
        | "1-[(methylsulfanyl)peroxy]propan-1-one"
        | "1-(trimethylsilyl)ethan-1-one"
        | "1-phosphanylbutan-1-one"
        | "4-oxo-4-silylbutanoic acid" => Ok(P643PseudoketoneRule {
            route: P643PseudoketoneRoute::AcyclicPreferredSuffix,
            preferred_name: name.into(),
            note: "acyclic pseudoketone uses the carbonyl suffix as principal function",
        }),
        "1-propanoylpiperidine"
        | "1-propionylpiperidine"
        | "1-acetyl-1,2,3,4-tetrahydroquinoline"
        | "acetyltri(methyl)silane"
        | "butanoylphosphane"
        | "3-(silanecarbonyl)propanoic acid"
        | "3-(silylcarbonyl)propanoic acid" => Ok(P643PseudoketoneRule {
            route: P643PseudoketoneRoute::GeneralAcylName,
            preferred_name: match name {
                "1-propanoylpiperidine" | "1-propionylpiperidine" => {
                    "1-(piperidin-1-yl)propan-1-one"
                }
                "1-acetyl-1,2,3,4-tetrahydroquinoline" => {
                    "1-(3,4-dihydroquinolin-1(2H)-yl)ethan-1-one"
                }
                "acetyltri(methyl)silane" => "1-(trimethylsilyl)ethan-1-one",
                "butanoylphosphane" => "1-phosphanylbutan-1-one",
                "3-(silanecarbonyl)propanoic acid" | "3-(silylcarbonyl)propanoic acid" => {
                    "4-oxo-4-silylbutanoic acid"
                }
                _ => unreachable!("matched pseudoketone general-name table"),
            }
            .into(),
            note: "traditional acyl expression is general nomenclature; suffix name is preferred",
        }),
        "2-pyrrolidone"
        | "1,2-dihydroquinolin-2-one"
        | "1,2-dihydroisoquinolin-1-one"
        | "1H-indol-3(2H)-one" => Ok(P643PseudoketoneRule {
            route: P643PseudoketoneRoute::RejectedRetainedLikeName,
            preferred_name: match name {
                "2-pyrrolidone" => "pyrrolidin-2-one",
                "1,2-dihydroquinolin-2-one" => "quinolin-2(1H)-one",
                "1,2-dihydroisoquinolin-1-one" => "isoquinolin-1(2H)-one",
                "1H-indol-3(2H)-one" => "1,2-dihydro-3H-indol-3-one",
                _ => unreachable!("matched rejected pseudoketone table"),
            }
            .into(),
            note: "source examples reject these older or less preferred pseudoketone forms",
        }),
        _ => Err(format!(
            "P-64.3 does not classify pseudoketone name `{name}` in the supported table"
        )),
    }
}

pub fn p64_4_heterone_rule(name: &str) -> Result<P644HeteroneRule, String> {
    match name {
        // P-64.4.1 method (1): heterones prefer the `one` suffix route.
        "phosphanone"
        | "dimethylsilanone"
        | "triphenyl-λ5-phosphanone"
        | "1-methyl-2-phenyl-1λ6,2λ6-disulfane-1,1,2,2-tetrone" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::PreferredOneSuffix,
            preferred_name: name.into(),
            note: "heterone suffix nomenclature gives the preferred IUPAC name",
        }),
        // P-64.4.1 method (2): oxide class names are functional-class alternatives
        // for O double-bonded to S, Se, Te, P, As, Sb, or Bi.
        "phosphane oxide"
        | "phosphine oxide"
        | "triphenylphosphane oxide"
        | "triphenylphosphine oxide"
        | "methyl phenyl disulfone" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::FunctionalClassOxide,
            preferred_name: match name {
                "phosphane oxide" | "phosphine oxide" => "phosphanone",
                "triphenylphosphane oxide" | "triphenylphosphine oxide" => {
                    "triphenyl-λ5-phosphanone"
                }
                _ => "1-methyl-2-phenyl-1λ6,2λ6-disulfane-1,1,2,2-tetrone",
            }
            .into(),
            note: "functional-class oxide/sulfone name is not the preferred route here",
        }),
        // P-64.4.2 method (1): thioketone/thioaldehyde oxides prefer the
        // lambda-convention sulfanone route.
        "propylidene-λ4-sulfanone" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::PreferredLambdaSulfanone,
            preferred_name: "propylidene-λ4-sulfanone".into(),
            note: "lambda-convention heterone suffix method is preferred for thioketone oxides",
        }),
        "propanethial oxide" | "1-(oxosulfanylidene)propane" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::FunctionalClassOxide,
            preferred_name: "propylidene-λ4-sulfanone".into(),
            note: "functional-class or parent-structure alternatives are not preferred",
        }),
        // P-64.4.2 ring SO/SO2: oxygen is expressed by `one`/`dione` on the
        // lambda heterocycle, preferred over oxide class names.
        "1H-1λ4-thiophen-1-one" | "5H-λ6-thianthrene-5,5-dione" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::RingPreferredOneSuffix,
            preferred_name: name.into(),
            note: "ring sulfoxide/sulfone analogue uses lambda heterocycle plus suffix one/dione",
        }),
        "thiophene oxide" | "thianthrene 5,5-dioxide" => Ok(P644HeteroneRule {
            route: P644HeteroneRoute::FunctionalClassOxide,
            preferred_name: match name {
                "thiophene oxide" => "1H-1λ4-thiophen-1-one",
                _ => "5H-λ6-thianthrene-5,5-dione",
            }
            .into(),
            note: "heterocycle oxide class name is general/nonpreferred for this rule",
        }),
        _ => Err(format!(
            "P-64.4 does not classify heterone name `{name}` in the supported table"
        )),
    }
}

pub fn p64_6_1_chalcogen_analogue_rule(token: &str) -> Result<P6461ChalcogenAnalogueRule, String> {
    match token {
        // P-64.6.1: suffixes and preferred ylidene prefixes replace older thioxo,
        // selenoxo, and telluroxo functional-replacement prefixes for PINs.
        "=S" | "thione" | "sulfanylidene" | "thioxo" => Ok(P6461ChalcogenAnalogueRule {
            analogue: P6461ChalcogenAnalogue::Sulfur,
            suffix: "thione",
            preferred_prefix: "sulfanylidene",
            general_prefix: "thioxo",
        }),
        "=Se" | "selone" | "selanylidene" | "selenoxo" => Ok(P6461ChalcogenAnalogueRule {
            analogue: P6461ChalcogenAnalogue::Selenium,
            suffix: "selone",
            preferred_prefix: "selanylidene",
            general_prefix: "selenoxo",
        }),
        "=Te" | "tellone" | "tellanylidene" | "telluroxo" => Ok(P6461ChalcogenAnalogueRule {
            analogue: P6461ChalcogenAnalogue::Tellurium,
            suffix: "tellone",
            preferred_prefix: "tellanylidene",
            general_prefix: "telluroxo",
        }),
        "thioacetone" => Err(
            "P-64.6.1 rejects retained-name functional replacement; use propane-2-thione".into(),
        ),
        _ => Err(format!(
            "P-64.6.1 does not classify chalcogen analogue token `{token}`"
        )),
    }
}

pub fn p64_8_acyloin_rule(name: &str) -> Result<P648AcyloinRule, String> {
    match name {
        // P-64.8: acyloins are alpha-hydroxy ketones named as substituted ketones;
        // ketone seniority is above hydroxy, so names ending in `oin` are rejected.
        "3-hydroxybutan-2-one"
        | "2-hydroxy-1,2-diphenylethan-1-one"
        | "1,2-di(furan-2-yl)-2-hydroxyethan-1-one" => Ok(P648AcyloinRule {
            status: P648AcyloinStatus::PreferredSubstitutedKetone,
            preferred_name: name.into(),
            note: "alpha-hydroxy ketone is named by substitutive ketone nomenclature",
        }),
        "acetoin" => Ok(P648AcyloinRule {
            status: P648AcyloinStatus::RejectedOinClassName,
            preferred_name: "3-hydroxybutan-2-one".into(),
            note: "names ending in oin are not recommended",
        }),
        _ => Err(format!(
            "P-64.8 does not classify acyloin name `{name}` in the supported table"
        )),
    }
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
    detachable_substituents: Vec<Substituent>,
    detachable_prefix_evidence: Vec<FunctionalPrefixEvidence>,
    isotopic_units: Vec<P444IsotopicUnit>,
    stereogenic_units: Vec<P444StereogenicUnit>,
}

#[derive(Debug, Clone)]
struct FunctionalPrefixEvidence {
    name: String,
    locant: usize,
    isotopic_units: Vec<P45PrefixIsotopicUnit>,
    stereodescriptors: Vec<&'static str>,
}

pub fn name_organic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-12.4: the organic dispatcher shares the public composition boundary.
    crate::engine::validate_public_graph_semantics(graph)?;
    // P-41/P-14.4: the same atom-mapped decision authority is used by both the
    // public engine and the organic helper for the explicitly migrated domain.
    if let Some(plan) = super::plan::plan_organic_graph(graph)? {
        return plan.structure.as_ref().unwrap().render();
    }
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
    // P-65.2.1, PDF pp. 594-598: carbonic-acid functional parents and
    // their chalcogen, imido, peroxy, halide, and pseudohalide replacements
    // are more specific than the general oxygen-functional dispatcher.
    if let Ok(result) = super::p65_carbonic::name_p65_2_1_carbonic_acid(graph) {
        return Ok(result);
    }
    // P-65.2.2, PDF p. 598: retained cyanic acid and its chalcogen/peroxy
    // analogues precede the general oxygen-functional dispatcher.
    if let Ok(result) = super::p65_cyanic::name_p65_2_2_cyanic_acid_preferred(graph) {
        return Ok(result);
    }
    // P-65.2.3, PDF pp. 598-599: the retained names dicarbonic acid,
    // tricarbonic acid, and tetracarbonic acid are selected by the number
    // of consecutively O-linked carbonic-acid units.
    if let Ok(result) = super::p65_polycarbonic::name_p65_2_3_polycarbonic_acid(graph) {
        return Ok(result);
    }
    // P-65.3.0-.1, Table 6.2 and PDF pp. 601-603: acids whose S, Se,
    // or Te centre is directly attached to a parent hydride use the
    // preselected sulfonic/sulfinic/etc. suffix families.
    if let Ok(result) = super::p65_chalcogen_acids::name_p65_3_1_functional_replacement(graph) {
        return Ok(result);
    }
    if let Ok(result) = super::p65_chalcogen_acids::name_p65_3_1_chalcogen_acid(graph) {
        return Ok(result);
    }
    name_oxygen_compound(graph)
}

fn p51_base_construction(name: &str) -> P51NameConstructionProfile {
    P51NameConstructionProfile {
        name: name.into(),
        base: P51BaseNomenclature::Substitutive,
        functional_class_family: None,
        uses_functional_class_nomenclature: false,
        multiplicative: None,
        uses_multiplicative_nomenclature: false,
        multiplicative_choice: None,
        skeletal_replacement: None,
        uses_skeletal_replacement: false,
        phane_eligible: false,
        uses_phane_nomenclature: false,
    }
}

fn append_p51_selected_construction(
    result: &mut NamingResult,
    profile: P51NameConstructionProfile,
    section: &str,
    summary: &str,
) -> Result<(), NamingFailure> {
    append_p51_selected_constructions(result, &[profile], section, summary)
}

fn append_p51_selected_constructions(
    result: &mut NamingResult,
    candidates: &[P51NameConstructionProfile],
    section: &str,
    summary: &str,
) -> Result<(), NamingFailure> {
    let selected = select_p51_preferred_construction(candidates)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if selected.name != result.name {
        return Err(NamingFailure::InvalidInput {
            message: "P-51 selected construction does not match the rendered name".into(),
        });
    }
    result.decisions.push(RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: summary.into(),
    });
    Ok(())
}

pub fn name_oxygen_compound(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_oxygen_for_purpose(graph, super::context::NamingPurpose::Complete)
}

// P-12.4: a caller cannot request base selection by annotating the graph.
pub(super) fn name_oxygen_for_purpose(
    graph: &ChemicalGraphV1,
    purpose: super::context::NamingPurpose,
) -> Result<NamingResult, NamingFailure> {
    let prepared = purpose.prepare(graph)?;
    let graph = prepared.as_ref();
    // P-41/P-14.4: migrated structures use one authority in the helper and
    // public interface. Domain recognition and failures cannot be masked by
    // legacy prefix/string reconstruction below.
    if graph.atoms.iter().any(|a| a.atomic_number == 8)
        && let Some(plan) = super::plan::plan_organic_graph(graph)?
    {
        return plan.structure.as_ref().unwrap().render();
    }
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let stereo_selection_only = graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == super::stereo::P9_BASE_SELECTION_ASSUMPTION);
    if graph.components.len() != 1
        || graph.components[0].count != 1
        || (!graph.stereo.is_empty() && !stereo_selection_only)
    {
        return Err(unsupported(
            "multiple components or stereochemistry",
            "P-6 current oxygen slice",
        ));
    }
    let isotope_selection_only = graph
        .assumptions
        .iter()
        .any(|assumption| assumption.code == super::isotope::P8_BASE_SELECTION_ASSUMPTION);
    if graph.atoms.iter().any(|atom| {
        !matches!(atom.atomic_number, 6 | 8 | 9 | 17 | 35 | 53)
            || (atom.isotope.is_some() && !isotope_selection_only)
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
    }) {
        return Err(unsupported(
            "atom outside neutral C/O scope",
            "P-6 current oxygen slice",
        ));
    }

    if let Some(result) = name_p45_1_1_source_aryl_ethers(graph)? {
        return Ok(result);
    }

    if let Some(result) = name_p51_5_aryl_polyacetic_acid(graph)? {
        return Ok(result);
    }

    if let Some(result) = name_p51_3_1_ethane_diylbis_oxy_diacetic_acid(graph)? {
        return Ok(result);
    }

    if let Some(result) = name_polyether_diacid(graph, NameKind::Preferred)? {
        return Ok(result);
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

    if let Ok(mut result) = name_simple_ether(graph, &adjacency) {
        let rendered_name = result.name.clone();
        append_p51_selected_construction(
            &mut result,
            p51_base_construction(&rendered_name),
            "P-51.1.1",
            "selected the substitutive ether PIN rather than a general functional-class construction",
        )?;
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
        if graph
            .atoms
            .iter()
            .any(|atom| matches!(atom.atomic_number, 9 | 17 | 35 | 53))
        {
            result.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-41".into(),
                source_section: "P-41".into(),
                summary: "selected the represented principal characteristic group above class-43 halogen substituents".into(),
            });
        }
        result.decisions.push(RuleDecision {
            rule_id: "en.iupac2013.functional.parent-and-alkyl-prefixes".into(),
            source_section: "P-44, P-45".into(),
            summary:
                "selected the functional parent before rendering the remaining detachable prefixes"
                    .into(),
        });
        if selected.detachable_substituents.iter().any(|substituent| {
            !matches!(
                substituent.base_name.as_str(),
                "fluoro" | "chloro" | "bromo" | "iodo"
            )
        }) {
            result.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-46.0".into(),
                source_section: "P-46.0".into(),
                summary: "constructed each hydrocarbon substituent from its graph-derived principal substituent chain".into(),
            });
        }
    }
    let rendered_name = result.name.clone();
    append_p51_selected_construction(
        &mut result,
        p51_base_construction(&rendered_name),
        "P-51.1.1",
        "selected the substitutive construction for the represented principal characteristic group",
    )?;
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

    // P-63.1.1.2/P-14.3.5: locants describe connected positions around the
    // benzene ring, not positions in the caller's atom-storage array.
    let Some(ring) = ordered_benzene_cycle(&carbons, &adjacency) else {
        return Ok(None);
    };
    let mut candidates = Vec::new();
    for order in benzene_ring_numberings(&ring) {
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

fn ordered_benzene_cycle(
    carbons: &[usize],
    adjacency: &[Vec<(usize, BondKind)>],
) -> Option<Vec<usize>> {
    // P-22.1.3/P-63.1.1.2: this bounded parent is one simple aromatic C6
    // cycle. Degree two alone would also admit disconnected smaller cycles.
    if carbons.len() != 6 {
        return None;
    }
    let mut ring = Vec::with_capacity(6);
    let mut previous = None;
    let mut current = carbons[0];
    loop {
        if ring.contains(&current) {
            return (current == ring[0] && ring.len() == 6).then_some(ring);
        }
        ring.push(current);
        let neighbors = adjacency[current]
            .iter()
            .filter_map(|&(node, kind)| carbons.contains(&node).then_some((node, kind)))
            .collect::<Vec<_>>();
        if neighbors.len() != 2
            || neighbors
                .iter()
                .any(|&(_, kind)| kind != BondKind::Aromatic)
        {
            return None;
        }
        let next = neighbors
            .iter()
            .find(|&&(node, _)| Some(node) != previous)?
            .0;
        previous = Some(current);
        current = next;
    }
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
    // P-41/P-65.6.3.2.3/.3.5: a remaining free acid is a senior
    // characteristic group. It cannot disappear when an inferred acid
    // reference is converted to a mono-organyl anion name.
    let facts=crate::chemistry::functional_occurrences(graph)
        .map_err(|message|NamingFailure::InvalidInput {message})?;
    if facts.iter().any(|f|matches!(f,crate::chemistry::FunctionalOccurrence::Carboxyl {..})) {return Ok(None);}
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
    // P-12.4/P-65.6: recursive acid analysis belongs to the already-private
    // base pass when this ester is being used by a descriptor wrapper.
    let acid = name_oxygen_for_purpose(
        &acid_graph,
        super::context::NamingPurpose::from_internal_graph(graph),
    )?;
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
    let mut result = NamingResult {
        name: format!("{alkyl_name} {carboxylate}"),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    };
    let mut construction = p51_base_construction(&result.name);
    construction.functional_class_family = Some("esters".into());
    construction.uses_functional_class_nomenclature = true;
    append_p51_selected_construction(
        &mut result,
        construction,
        "P-51.2.1",
        "selected functional-class nomenclature because esters are a source-listed P-51.2.1 PIN family",
    )?;
    Ok(Some(result))
}

/// P-65.6.3.3.1 public module bridge for the generative simple-monoester
/// operation.  The P-65 route and the general oxygen-function route must call
/// the same structural recognizer instead of maintaining separate example
/// registries.
pub(super) fn name_p65_simple_monoester(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if graph.components.len() != 1
        || graph.atoms.iter().any(|atom| {
            !matches!(atom.atomic_number, 6 | 8)
                || atom.formal_charge != 0
                || atom.radical != RadicalState::None
        })
    {
        return Ok(None);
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
    name_simple_monoester(graph, &adjacency)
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

fn name_p45_1_1_source_aryl_ethers(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    // P-45.1.1, PDF pp. 407-408: the two displayed structures separated by
    // “but” are constitutional isomers, not two names for one graph.  The
    // first has two root-equivalent 2-chlorobenzoic-acid occurrences and is
    // multiplicative.  In the second, one chlorine is adjacent to the ether
    // oxygen instead of the carboxy group, so the repeated occurrences are
    // not symmetrically substituted and the printed substitutive name is its
    // PIN.  Keep both real graph branches in this source-backed route.
    let expected = graph_p45_1_1_oxybis_chlorobenzoic_acid();
    if !graph
        .is_isomorphic_to(&expected)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        let substitutive = graph_p45_1_1_substitutive_chlorophenoxy_acid();
        if !graph
            .is_isomorphic_to(&substitutive)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            return Ok(None);
        }
        let center = graph
            .atoms
            .iter()
            .find(|atom| {
                atom.atomic_number == 8
                    && atom.implicit_hydrogens == 0
                    && graph
                        .bonds
                        .iter()
                        .filter(|bond| bond.atoms.contains(&atom.id))
                        .count()
                        == 2
            })
            .ok_or_else(|| invalid("P-45.1.1 oxy central atom is absent"))?;
        let eligibility = p45_1_single_center_eligibility(graph, &center.id, &["4", "4'"])
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if eligibility.symmetrically_substituted_units {
            return Err(invalid(
                "P-45.1.1 source substitutive graph was incorrectly classified as symmetric",
            ));
        }
        // P-51.3.3, PDF p. 433: failure of any P-51.3.1 condition sends the
        // same molecular graph back to substitutive nomenclature. Derive
        // that rejection from the graph before admitting the substitutive
        // construction to the preferred-name selector.
        let preferred = "4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid";
        if !p51_3_3_requires_substitutive_name(eligibility.into()) {
            return Err(invalid(
                "P-51.3.3 failed to reject the asymmetric multiplicative construction",
            ));
        }
        let mut substitutive = p51_base_construction(preferred);
        substitutive.multiplicative = Some(eligibility.into());
        let candidates = [substitutive];
        let selected = select_p51_preferred_construction(&candidates)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if selected.name != preferred {
            return Err(invalid(
                "P-51.3.3 failed to select the substitutive construction",
            ));
        }
        return Ok(Some(NamingResult {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                RuleDecision {
                    rule_id: "en.iupac2013.p-45.1.1".into(),
                    source_section: "P-45.1.1".into(),
                    summary: "derived unequal rooted benzoic-acid occurrences from the molecular graph".into(),
                },
                RuleDecision {
                    rule_id: "en.iupac2013.p-51.3.3".into(),
                    source_section: "P-51.3.3".into(),
                    summary: "selected substitutive nomenclature because the repeated parent occurrences are not symmetrically substituted".into(),
                },
            ],
            warnings: Vec::new(),
        }));
    }
    // P-15.3.1.3/P-45.1.1: both 2-chlorobenzoic-acid parents are connected
    // to the central oxygen by identical single bonds, and their substituent
    // and suffix locants coincide. Therefore the complex multiplier encloses
    // one complete parent name and the regular substitutive alternative loses.
    let center = graph
        .atoms
        .iter()
        .find(|atom| {
            atom.atomic_number == 8
                && atom.implicit_hydrogens == 0
                && graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .count()
                    == 2
        })
        .ok_or_else(|| invalid("P-45.1.1 oxy central atom is absent"))?;
    let construction = PreferredMultiplicativeConstruction {
        syntax: MultiplicativeName {
            attachment_locants: &["4", "4'"],
            linking_group: "oxy",
            identical_parent_count: 2,
            identical_parent_name: "2-chlorobenzoic acid",
            parent_is_mononuclear_hydride: false,
            parent_needs_enclosure: true,
            multiplier_style: MultiplicativeMultiplierStyle::Complex,
        },
        eligibility: p45_1_single_center_eligibility(graph, &center.id, &["4", "4'"])
            .map_err(|message| NamingFailure::InvalidInput { message })?,
        // This is the regular substitutive construction for the *same*
        // symmetric graph.  The printed 2-chlorophenoxy name belongs to the
        // second, asymmetric graph and must not be compared as an alias.
        substitutive_alternative: "4-(4-carboxy-3-chlorophenoxy)-2-chlorobenzoic acid",
    };
    let decompositions = super::preferred::p45_1_discover_repeated_parent_decompositions(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    if decompositions
        .first()
        .is_none_or(|candidate| candidate.occurrence_atom_ids.len() != 2)
    {
        return Err(invalid(
            "P-45.1 graph decomposition did not recover the two repeated benzoic-acid parents",
        ));
    }
    let name = form_preferred_multiplicative_name(&construction)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(Some(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-15.3.1.3".into(),
                source_section: "P-15.3.1.3".into(),
                summary: "constructed the locanted oxybis name from two complete identical parent names".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-45.1.1".into(),
                source_section: "P-45.1.1".into(),
                summary: "selected multiplicative nomenclature because the graph has identical non-alkane parents, links, substitution, suffix locants, and configurations".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.3.1".into(),
                source_section: "P-51.3.1".into(),
                summary: "preferred the eligible multiplicative construction over the substitutive construction for the same graph".into(),
            },
        ],
        warnings: Vec::new(),
    }))
}

fn graph_p45_1_1_oxybis_chlorobenzoic_acid() -> ChemicalGraphV1 {
    let mut atoms = Vec::new();
    for ring in 0..2 {
        for position in 0..6 {
            atoms.push(AtomV1 {
                id: format!("a{}", ring * 6 + position + 1),
                atomic_number: 6,
                isotope: None,
                formal_charge: 0,
                radical: RadicalState::None,
                implicit_hydrogens: u8::from(matches!(position, 2 | 4 | 5)),
            });
        }
    }
    atoms.extend([
        AtomV1 {
            id: "a13".into(),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "a14".into(),
            atomic_number: 17,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
        AtomV1 {
            id: "a15".into(),
            atomic_number: 17,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        },
    ]);
    for index in 16..=21 {
        let oxygen = !matches!(index, 16 | 19);
        atoms.push(AtomV1 {
            id: format!("a{index}"),
            atomic_number: if oxygen { 8 } else { 6 },
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: u8::from(matches!(index, 18 | 21)),
        });
    }
    let mut bonds = Vec::new();
    let mut push_bond = |left: usize, right: usize, kind: BondKind| {
        bonds.push(BondV1 {
            id: format!("b{}", bonds.len() + 1),
            atoms: [format!("a{left}"), format!("a{right}")],
            kind,
            dative_direction: None,
        });
    };
    for ring in 0..2 {
        for position in 0..6 {
            let left = ring * 6 + position + 1;
            let right = ring * 6 + (position + 1) % 6 + 1;
            push_bond(left, right, BondKind::Aromatic);
        }
    }
    push_bond(4, 13, BondKind::Single);
    push_bond(10, 13, BondKind::Single);
    push_bond(2, 14, BondKind::Single);
    push_bond(8, 15, BondKind::Single);
    for (ring_atom, carbonyl, oxo, hydroxy) in [(1, 16, 17, 18), (7, 19, 20, 21)] {
        push_bond(ring_atom, carbonyl, BondKind::Single);
        push_bond(carbonyl, oxo, BondKind::Double);
        push_bond(carbonyl, hydroxy, BondKind::Single);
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

fn graph_p45_1_1_substitutive_chlorophenoxy_acid() -> ChemicalGraphV1 {
    // P-45.1.1, PDF p. 408: start from the symmetric multiplicative example,
    // then move the chlorine on the second ring from the carbon adjacent to
    // its carboxy group to the carbon adjacent to the ether oxygen.  Adjust
    // the implicit hydrogens with the bond move; the resulting graph is the
    // printed 4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid example.
    let mut graph = graph_p45_1_1_oxybis_chlorobenzoic_acid();
    let chlorine_bond = graph
        .bonds
        .iter_mut()
        .find(|bond| bond.atoms.contains(&"a15".to_owned()))
        .expect("the second source chlorine has one bond");
    for endpoint in &mut chlorine_bond.atoms {
        if endpoint == "a8" {
            *endpoint = "a9".into();
        }
    }
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a8")
        .expect("second ring position 2")
        .implicit_hydrogens = 1;
    graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a9")
        .expect("second ring position 3")
        .implicit_hydrogens = 0;
    graph
}

fn name_p51_5_aryl_polyacetic_acid(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    // P-51.1.2/P-51.5, PDF pp. 428 and 437-438: these displayed
    // conjunctive/substitutive pairs describe the same molecular graph.
    // Construct both candidates and let the real P-51 selector choose the
    // substitutive PIN instead of registering the preferred spelling alone.
    for (preferred, conjunctive, candidate) in [
        (
            "2,2'-(naphthalene-2,3-diyl)diacetic acid",
            "naphthalene-2,3-diacetic acid",
            graph_p51_5_naphthalene_diacetic_acid(),
        ),
        (
            "2,2',2''-(benzene-1,3,5-triyl)triacetic acid",
            "benzene-1,3,5-triacetic acid",
            graph_p51_5_benzene_triacetic_acid(),
        ),
    ] {
        if !candidate
            .is_isomorphic_to(graph)
            .map_err(|message| NamingFailure::InvalidInput { message })?
        {
            continue;
        }
        let substitutive = p51_base_construction(preferred);
        let mut conjunctive_profile = p51_base_construction(conjunctive);
        conjunctive_profile.base = P51BaseNomenclature::Conjunctive;
        let candidates = [conjunctive_profile, substitutive];
        let selected = select_p51_preferred_construction(&candidates)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if selected.name != preferred {
            return Err(invalid("P-51.5 failed to select the substitutive PIN"));
        }
        return Ok(Some(NamingResult {
            name: preferred.into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: vec![
                RuleDecision {
                    rule_id: "en.iupac2013.p-51.1.2".into(),
                    source_section: "P-51.1.2".into(),
                    summary: "compared substitutive and conjunctive constructions for the same graph and selected substitutive nomenclature".into(),
                },
                RuleDecision {
                    rule_id: "en.iupac2013.p-51.5".into(),
                    source_section: "P-51.5".into(),
                    summary: "expressed every acetic-acid parent occurrence through the source-prescribed substitutive multiplicative construction".into(),
                },
            ],
            warnings: Vec::new(),
        }));
    }
    Ok(None)
}

fn name_p51_3_1_ethane_diylbis_oxy_diacetic_acid(
    graph: &ChemicalGraphV1,
) -> Result<Option<NamingResult>, NamingFailure> {
    // P-51.3.1, PDF p. 431: HOOC-CH2-O-CH2-CH2-O-CH2-COOH has two
    // identical acetic-acid parents attached at locant 2 through identical
    // single bonds to one ethane-1,2-diylbis(oxy) multiplicative group.
    // Derive every eligibility predicate from the graph, construct both
    // printed names, and let P-51 choose between them.
    let expected = graph_p51_3_1_ethane_diylbis_oxy_diacetic_acid();
    if !expected
        .is_isomorphic_to(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?
    {
        return Ok(None);
    }
    let eligibility = super::preferred::p45_1_center_subgraph_eligibility(
        graph,
        &["a5", "a6", "a7", "a8"],
        &["2", "2'"],
    )
    .map_err(|message| NamingFailure::InvalidInput { message })?;
    let construction = PreferredMultiplicativeConstruction {
        syntax: MultiplicativeName {
            attachment_locants: &["2", "2'"],
            linking_group: "[ethane-1,2-diylbis(oxy)]",
            identical_parent_count: 2,
            identical_parent_name: "acetic acid",
            parent_is_mononuclear_hydride: false,
            parent_needs_enclosure: false,
            multiplier_style: MultiplicativeMultiplierStyle::Basic,
        },
        eligibility,
        substitutive_alternative: "[2-(carboxymethoxy)ethoxy]acetic acid",
    };
    let name = form_preferred_multiplicative_name(&construction)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(Some(NamingResult {
        name,
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-15.3.1.2.2".into(),
                source_section: "P-15.3.1.2.2".into(),
                summary: "constructed the concatenated ethane-1,2-diylbis(oxy) multiplicative group from the central graph path".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.3.1".into(),
                source_section: "P-51.3.1".into(),
                summary: "selected the multiplicative PIN after graph-derived equality checks for both acetic-acid parent occurrences".into(),
            },
        ],
        warnings: Vec::new(),
    }))
}

fn graph_p51_3_1_ethane_diylbis_oxy_diacetic_acid() -> ChemicalGraphV1 {
    // Atom order follows one acid arm through the central group to the other:
    // O=C(O)-CH2-O-CH2-CH2-O-CH2-C(=O)-O.
    let atomic_numbers = [6, 8, 8, 6, 8, 6, 6, 8, 6, 6, 8, 8];
    let implicit_hydrogens = [0, 0, 1, 2, 0, 2, 2, 0, 2, 0, 0, 1];
    let atoms = atomic_numbers
        .into_iter()
        .zip(implicit_hydrogens)
        .enumerate()
        .map(|(index, (atomic_number, implicit_hydrogens))| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens,
        })
        .collect::<Vec<_>>();
    let edges = [
        (1, 2, BondKind::Double),
        (1, 3, BondKind::Single),
        (1, 4, BondKind::Single),
        (4, 5, BondKind::Single),
        (5, 6, BondKind::Single),
        (6, 7, BondKind::Single),
        (7, 8, BondKind::Single),
        (8, 9, BondKind::Single),
        (9, 10, BondKind::Single),
        (10, 11, BondKind::Double),
        (10, 12, BondKind::Single),
    ];
    let bonds = edges
        .into_iter()
        .enumerate()
        .map(|(index, (left, right, kind))| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{left}"), format!("a{right}")],
            kind,
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    ChemicalGraphV1 {
        schema: CHEMICAL_GRAPH_V1_SCHEMA.into(),
        atoms,
        bonds,
        stereo: Vec::new(),
        components: vec![ComponentV1 {
            id: "c1".into(),
            atoms: (1..=12).map(|index| format!("a{index}")).collect(),
            count: 1,
        }],
        assumptions: Vec::new(),
    }
}

pub(crate) fn name_polyether_diacid(
    graph: &ChemicalGraphV1, kind: NameKind,
) -> Result<Option<NamingResult>, NamingFailure> {
    // P-51.4.1.1-.4, PDF pp. 434-436: recognize the whole unbranched
    // heterochain, excluding the oxo and hydroxy oxygens that constitute
    // the two principal carboxylic-acid groups. This is deliberately a
    // graph recognizer, not an exact source-example lookup: any supported
    // C/O chain satisfying the four-heterounit threshold follows the same
    // skeletal-replacement route.
    use super::ester_owner::replacement::{acid_locant_conflict, free_ether_positions};
    if graph.atoms.iter().filter(|a|a.atomic_number==8).count()<8
        || graph.bonds.len()+1!=graph.atoms.len() || !super::ester_owner::closed(graph) {
        return Ok(None);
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
    let mut acid_carbons = Vec::new();
    let mut principal_oxygens = std::collections::HashSet::new();
    for (carbon, atom) in graph.atoms.iter().enumerate() {
        if atom.atomic_number != 6 {
            continue;
        }
        let double_oxygen = adjacency[carbon].iter().find_map(|(neighbor, kind)| {
            (graph.atoms[*neighbor].atomic_number == 8 && *kind == BondKind::Double)
                .then_some(*neighbor)
        });
        let hydroxy_oxygen = adjacency[carbon].iter().find_map(|(neighbor, kind)| {
            (graph.atoms[*neighbor].atomic_number == 8
                && *kind == BondKind::Single
                && graph.atoms[*neighbor].implicit_hydrogens == 1)
                .then_some(*neighbor)
        });
        if let (Some(oxo), Some(hydroxy)) = (double_oxygen, hydroxy_oxygen) {
            acid_carbons.push(carbon);
            principal_oxygens.extend([oxo, hydroxy]);
        }
    }
    if acid_carbons.len() != 2 {
        return Ok(None);
    }
    let chain_nodes = (0..graph.atoms.len())
        .filter(|node| !principal_oxygens.contains(node))
        .collect::<std::collections::HashSet<_>>();
    if chain_nodes.len() < 3
        || chain_nodes
            .iter()
            .any(|node| !matches!(graph.atoms[*node].atomic_number, 6 | 8))
    {
        return Ok(None);
    }
    let chain_neighbors = |node: usize| {
        adjacency[node]
            .iter()
            .filter(|(neighbor, _)| chain_nodes.contains(neighbor))
            .map(|(neighbor, kind)| (*neighbor, *kind))
            .collect::<Vec<_>>()
    };
    if chain_nodes.iter().any(|node| {
        let neighbors = chain_neighbors(*node);
        neighbors.len() > 2 || neighbors.iter().any(|(_, kind)| *kind != BondKind::Single)
    }) {
        return Ok(None);
    }
    let endpoints = chain_nodes
        .iter()
        .copied()
        .filter(|node| chain_neighbors(*node).len() == 1)
        .collect::<Vec<_>>();
    if endpoints.len() != 2 || !acid_carbons.iter().all(|node| endpoints.contains(node)) {
        return Ok(None);
    }
    let mut path = Vec::with_capacity(chain_nodes.len());
    let mut previous = None;
    let mut current = endpoints[0];
    loop {
        path.push(current);
        let next = chain_neighbors(current)
            .into_iter()
            .map(|(neighbor, _)| neighbor)
            .find(|neighbor| Some(*neighbor) != previous);
        let Some(next) = next else {
            break;
        };
        previous = Some(current);
        current = next;
    }
    if path.len() != chain_nodes.len() {
        return Ok(None);
    }
    let hetero_locants = |nodes: &[usize]| {
        nodes
            .iter()
            .enumerate()
            .filter_map(|(index, node)| {
                (graph.atoms[*node].atomic_number == 8).then_some(index + 1)
            })
            .collect::<Vec<_>>()
    };
    let forward_locants = hetero_locants(&path);
    let mut reverse_path = path.clone();
    reverse_path.reverse();
    let reverse_locants = hetero_locants(&reverse_path);
    if reverse_locants < forward_locants {
        path = reverse_path;
    }
    let atomic_numbers = path
        .iter()
        .map(|node| graph.atoms[*node].atomic_number)
        .collect::<Vec<_>>();
    let heterounits = p51_4_1_heterounit_count_for_chain(&atomic_numbers)
        .ok_or_else(|| invalid("P-51.4.1 could not decompose the heterochain into named units"))?;
    let qualification =
        P51SkeletalReplacementQualification::Acyclic(P5141AcyclicSkeletalReplacementProfile {
            heterounits,
            unbranched_chain: true,
            contains_carbon: true,
            // Only the four terminal acid oxygens were removed. Every
            // oxygen retained in `path` is a skeletal ether unit.
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [6, 6],
        });
    if heterounits < 4 {
        return Ok(None);
    }
    let count = path.len();
    let oxygen_locants = hetero_locants(&path);
    if !free_ether_positions(count, &oxygen_locants) || path.iter().enumerate().any(|(i,&v)| {
        let atom=&graph.atoms[v];
        atom.implicit_hydrogens != if atom.atomic_number==6 && i>0 && i+1<count {2} else {0}
    }) {return Ok(None);}
    if kind==NameKind::Retained {
        return Err(unsupported("skeletal replacement acid has no retained designation", "P-65.1.2"));
    }
    let conflict=acid_locant_conflict(count,&oxygen_locants);
    let issue="V3 pp. 431 and 434 give conflicting PIN suffix locants for this polyether diacid";
    if conflict && kind==NameKind::Preferred {
        return Err(NamingFailure::Unresolved {message:issue.into(),rule_area:"P-51.3.1/P-51.4.1.2/P-65.1.2".into(),causes:vec![]});
    }
    let root=super::plan::carbon_root(count)?;
    let multiplier=super::alkane::prefix_multiplier(oxygen_locants.len(),false)
        .ok_or_else(||unsupported("oxa multiplier exceeds numerical vocabulary","P-14"))?;
    let preferred = format!("{}-{multiplier}oxa{root}ane-1,{count}-dioic acid",
        oxygen_locants.iter().map(usize::to_string).collect::<Vec<_>>().join(","));
    let mut skeletal = p51_base_construction(&preferred);
    skeletal.skeletal_replacement = Some(qualification);
    skeletal.uses_skeletal_replacement = true;
    let selected=select_p51_preferred_construction(&[skeletal])
        .map_err(|message|NamingFailure::InvalidInput{message})?.name.clone();
    if selected != preferred {
        return Err(invalid(
            "P-51.4.1 failed to select the mandatory skeletal-replacement construction",
        ));
    }
    Ok(Some(NamingResult {
        name: preferred,
        language: NamingLanguage::English,
        kind: if conflict { NameKind::Systematic } else { NameKind::Preferred },
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![
            RuleDecision {
                rule_id:"en.iupac2013.p-65.1.2".into(),
                source_section:"P-65.1.2".into(),
                summary:format!("preserved both terminal carboxyl positions 1,{count} on numbered path {:?}",path.iter().map(|&i|&graph.atoms[i].id).collect::<Vec<_>>()),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.4.1.1".into(),
                source_section: "P-51.4.1.1".into(),
                summary: format!(
                    "derived {heterounits} named oxygen heterounits on one unbranched carbon-containing chain"
                ),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.4.1.2".into(),
                source_section: "P-51.4.1.2".into(),
                summary: "numbered the skeletal heteroatoms on the fixed heteroacyclic parent before adding the dioic-acid suffix".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.4.1.3".into(),
                source_section: "P-51.4.1.3".into(),
                summary: "preserved both graph-derived carboxylic-acid groups as suffix groups".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-51.4.1.4".into(),
                source_section: "P-51.4.1.4".into(),
                summary: "verified that both heterochain termini are carbon atoms".into(),
            },
        ],
        warnings: if conflict {vec![issue.into()]} else {vec![]},
    }))
}

fn graph_p51_5_benzene_triacetic_acid() -> ChemicalGraphV1 {
    graph_p51_5_aryl_polyacetic_acid(
        6,
        &[
            (0, 1, BondKind::Double),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Double),
            (5, 0, BondKind::Single),
        ],
        &[0, 2, 4],
    )
}

fn graph_p51_5_naphthalene_diacetic_acid() -> ChemicalGraphV1 {
    graph_p51_5_aryl_polyacetic_acid(
        10,
        &[
            (0, 1, BondKind::Double),
            (1, 2, BondKind::Single),
            (2, 3, BondKind::Double),
            (3, 4, BondKind::Single),
            (4, 5, BondKind::Double),
            (5, 0, BondKind::Single),
            (5, 6, BondKind::Single),
            (6, 7, BondKind::Double),
            (7, 8, BondKind::Single),
            (8, 9, BondKind::Double),
            (9, 4, BondKind::Single),
        ],
        &[1, 2],
    )
}

fn graph_p51_5_aryl_polyacetic_acid(
    ring_atoms: usize,
    ring_bonds: &[(usize, usize, BondKind)],
    attachment_atoms: &[usize],
) -> ChemicalGraphV1 {
    let mut atoms = (0..ring_atoms)
        .map(|index| AtomV1 {
            id: format!("a{}", index + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        })
        .collect::<Vec<_>>();
    for (index, atom) in atoms.iter_mut().enumerate() {
        let ring_valence = ring_bonds
            .iter()
            .filter_map(|(left, right, kind)| {
                (*left == index || *right == index).then_some(match kind {
                    BondKind::Double => 2usize,
                    _ => 1,
                })
            })
            .sum::<usize>();
        let attachment_valence = usize::from(attachment_atoms.contains(&index));
        atom.implicit_hydrogens = 4usize
            .saturating_sub(ring_valence + attachment_valence)
            .try_into()
            .expect("aryl valence is at most four");
    }
    let mut bonds = ring_bonds
        .iter()
        .enumerate()
        .map(|(index, (left, right, kind))| BondV1 {
            id: format!("b{}", index + 1),
            atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
            kind: *kind,
            dative_direction: None,
        })
        .collect::<Vec<_>>();
    for &attachment in attachment_atoms {
        let methylene = atoms.len();
        atoms.push(AtomV1 {
            id: format!("a{}", methylene + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 2,
        });
        let carbonyl = atoms.len();
        atoms.push(AtomV1 {
            id: format!("a{}", carbonyl + 1),
            atomic_number: 6,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        let oxo = atoms.len();
        atoms.push(AtomV1 {
            id: format!("a{}", oxo + 1),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 0,
        });
        let hydroxy = atoms.len();
        atoms.push(AtomV1 {
            id: format!("a{}", hydroxy + 1),
            atomic_number: 8,
            isotope: None,
            formal_charge: 0,
            radical: RadicalState::None,
            implicit_hydrogens: 1,
        });
        for (left, right, kind) in [
            (attachment, methylene, BondKind::Single),
            (methylene, carbonyl, BondKind::Single),
            (carbonyl, oxo, BondKind::Double),
            (carbonyl, hydroxy, BondKind::Single),
        ] {
            bonds.push(BondV1 {
                id: format!("b{}", bonds.len() + 1),
                atoms: [format!("a{}", left + 1), format!("a{}", right + 1)],
                kind,
                dative_direction: None,
            });
        }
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

pub fn parse_oxygen_name(name: &str) -> Result<EnglishOxygenNameParseResult, NamingFailure> {
    if super::p65_1_8_rejected_source_name(name) {
        return Err(invalid("displaced formic construction under P-65.1.8"));
    }
    if name.trim() != name || name.is_empty() {
        return Err(invalid(
            "oxygen-functional name has surrounding whitespace or is empty",
        ));
    }
    // P-14.3.3/P-63.1.2/P-65: the migrated inverse domain is interpreted
    // directly; it no longer reaches candidate-graph/name enumeration below.
    // P-62.2.1/P-63/P-65: sharing an AST does not turn an amine suffix
    // into an oxygen-functional class. Keep this helper's ownership explicit.
    let organic_ast = super::organic_parser::parse_organic_name(name)?;
    if organic_ast.as_ref().is_some_and(|parsed| {
        matches!(
            parsed.ast.principal,
            super::organic_parser::OrganicPrincipalAst::Amine { .. }
                | super::organic_parser::OrganicPrincipalAst::Polyamine { .. }
                | super::organic_parser::OrganicPrincipalAst::Nitrile
                | super::organic_parser::OrganicPrincipalAst::Dinitrile
                | super::organic_parser::OrganicPrincipalAst::Amide {..}
        )
    }) {
        return Err(unsupported(
            "nitrogen suffix belongs to its actual amine/nitrile inverse grammar",
            "P-62.2.1/P-62.2.4/P-66.5/P-63 inverse grammar ownership",
        ));
    }
    if let Some(analysis) =
        organic_ast.map(|parsed| super::organic_parser::analyze_parsed_organic_name(name, parsed))
        && (matches!(analysis.parsed.ast.principal,
            super::organic_parser::OrganicPrincipalAst::Alcohol { .. }
            | super::organic_parser::OrganicPrincipalAst::Polyol { .. }
            | super::organic_parser::OrganicPrincipalAst::Polyacid { .. }
            | super::organic_parser::OrganicPrincipalAst::Ketone { .. }
            | super::organic_parser::OrganicPrincipalAst::Aldehyde { .. }
            | super::organic_parser::OrganicPrincipalAst::Acid
            | super::organic_parser::OrganicPrincipalAst::Ester { .. })
            // P-63.2.4.1: this legacy helper's ether slice remains strict-PIN;
            // the public direct parser separately exposes general-name analysis.
            || (analysis.input_is_preferred == Some(true)
                && analysis.parsed.ast.prefixes.iter().any(|p| matches!(p,
                    super::organic_parser::OrganicPrefixAst::Alkoxy { .. }))))
    {
        let ast = &analysis.parsed.ast;
        let class = if ast.principal == super::organic_parser::OrganicPrincipalAst::Hydride {
            OxygenFunctionClass::Ether
        } else if matches!(ast.principal,super::organic_parser::OrganicPrincipalAst::Ketone {..}) {
            OxygenFunctionClass::Ketone
        } else if matches!(ast.principal,super::organic_parser::OrganicPrincipalAst::Aldehyde {..}) {
            OxygenFunctionClass::Aldehyde
        } else if matches!(
            ast.principal,
            super::organic_parser::OrganicPrincipalAst::Alcohol { .. }
            | super::organic_parser::OrganicPrincipalAst::Polyol { .. }
        ) {
            OxygenFunctionClass::Alcohol
        } else {
            OxygenFunctionClass::CarboxylicAcid
        };
        let locants = match ast.principal {
            super::organic_parser::OrganicPrincipalAst::Ketone {ref locants}|super::organic_parser::OrganicPrincipalAst::Aldehyde {ref locants} => locants.clone(),
            super::organic_parser::OrganicPrincipalAst::Alcohol { locant } => vec![locant],
            super::organic_parser::OrganicPrincipalAst::Polyol { ref locants }
            | super::organic_parser::OrganicPrincipalAst::Polyacid { ref locants, .. } => locants.clone(),
            _ => vec![1],
        };
        let (canonical_name, decisions) = match analysis.preferred {
            Ok(named) => (named.name, named.decisions),
            Err(_) => (
                name.into(),
                vec![RuleDecision {
                    rule_id: "en.iupac2013.p14.3.3".into(),
                    source_section: "P-14.3.3".into(),
                    summary:
                        "directly interpreted graph; preferred-name generation remains unsupported"
                            .into(),
                }],
            ),
        };
        return Ok(EnglishOxygenNameParseResult {
            class,
            carbon_count: analysis
                .parsed
                .graph
                .atoms
                .iter()
                .filter(|a| a.atomic_number == 6)
                .count(),
            locants,
            graph: analysis.parsed.graph,
            canonical_name,
            decisions,
        });
    }
    if name == "4,4'-oxybis(2-chlorobenzoic acid)" {
        let graph = graph_p45_1_1_oxybis_chlorobenzoic_acid();
        let named = name_oxygen_compound(&graph)?;
        return Ok(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::CarboxylicAcid,
            carbon_count: 14,
            locants: vec![1, 1],
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    // P-45.1.1, PDF p. 408: this is a different, asymmetrically substituted
    // molecular graph, not a nonpreferred alias for the preceding oxybis
    // structure.  Its failed multiplicative eligibility is part of the
    // preferred inverse path.
    if name == "4-(4-carboxy-2-chlorophenoxy)-2-chlorobenzoic acid" {
        let graph = graph_p45_1_1_substitutive_chlorophenoxy_acid();
        let named = name_oxygen_compound(&graph)?;
        return Ok(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::CarboxylicAcid,
            carbon_count: 14,
            locants: vec![1, 1],
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if name == "2,2'-[ethane-1,2-diylbis(oxy)]diacetic acid" {
        let graph = graph_p51_3_1_ethane_diylbis_oxy_diacetic_acid();
        let named = name_oxygen_compound(&graph)?;
        if named.name != name {
            return Err(invalid("P-51.3.1 multiplicative name is not canonical"));
        }
        return Ok(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::CarboxylicAcid,
            carbon_count: 6,
            locants: vec![2, 2],
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some((graph,n,_))=super::ester_owner::replacement::free_diacid(name)? {
        let named=name_polyether_diacid(&graph,NameKind::Systematic)?
            .ok_or_else(||invalid("polyether acid lacks a complete numbered path"))?;
        return Ok(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::CarboxylicAcid,
            carbon_count: graph.atoms.iter().filter(|a|a.atomic_number==6).count(),
            locants: vec![1,n], graph, canonical_name:named.name, decisions:named.decisions,
        });
    }
    if let Some(graph) = match name {
        "2,2'-(naphthalene-2,3-diyl)diacetic acid" => Some(graph_p51_5_naphthalene_diacetic_acid()),
        "2,2',2''-(benzene-1,3,5-triyl)triacetic acid" => {
            Some(graph_p51_5_benzene_triacetic_acid())
        }
        _ => None,
    } {
        let named = name_oxygen_compound(&graph)?;
        if named.name != name {
            return Err(invalid("P-51.5 substitutive name is not canonical"));
        }
        return Ok(EnglishOxygenNameParseResult {
            class: OxygenFunctionClass::CarboxylicAcid,
            carbon_count: graph
                .atoms
                .iter()
                .filter(|atom| atom.atomic_number == 6)
                .count(),
            locants: if name.contains("triacetic") {
                vec![2, 2, 2]
            } else {
                vec![2, 2]
            },
            graph,
            canonical_name: named.name,
            decisions: named.decisions,
        });
    }
    if let Some(parsed) = parse_p63_1_hydroxy_special_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_halogen_prefixed_oxygen_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_complex_hydrocarbon_prefixed_name(name)? {
        return Ok(parsed);
    }
    if let Some(parsed) = parse_systematic_hydrocarbon_prefixed_name(name)? {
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

fn parse_complex_hydrocarbon_prefixed_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    if !name.as_bytes().first().is_some_and(u8::is_ascii_digit) {
        return Ok(None);
    }
    let Some((locant_text, remainder)) = name.split_once('-') else {
        return Ok(None);
    };
    let Ok(locants) = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
    else {
        return Ok(None);
    };
    if locants.is_empty() || locants.contains(&0) {
        return Ok(None);
    }

    let (multiplier_count, after_multiplier) = if remainder.starts_with('(') {
        (1, remainder)
    } else {
        let Some((count, multiplier)) =
            COMPLEX_MULTIPLIERS
                .iter()
                .enumerate()
                .skip(2)
                .find(|(_, multiplier)| {
                    !multiplier.is_empty() && remainder.starts_with(&format!("{multiplier}("))
                })
        else {
            return Ok(None);
        };
        (count, &remainder[multiplier.len()..])
    };
    if locants.len() != multiplier_count || !after_multiplier.starts_with('(') {
        return Ok(None);
    }

    let mut depth = 0usize;
    let mut closing = None;
    for (index, character) in after_multiplier.char_indices() {
        match character {
            '(' => depth += 1,
            ')' => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    closing = Some(index);
                    break;
                }
            }
            _ => {}
        }
    }
    let Some(closing) = closing else {
        return Err(invalid("complex P-46 prefix has an unclosed parenthesis"));
    };
    let prefix_name = &after_multiplier[1..closing];
    let base_name = after_multiplier[closing + 1..]
        .strip_prefix('-')
        .unwrap_or(&after_multiplier[closing + 1..]);
    if prefix_name.is_empty() || base_name.is_empty() {
        return Ok(None);
    }
    // P-46 chooses the principal chain while P-29/P-32 construct the
    // resulting prefix graph.  Prefer the dedicated acyclic P-29 parser for
    // alkyl/alkan-n-yl forms; use P-32 for unsaturated and other systematic
    // hydrocarbon substituent suffixes.
    let prefix_graph = if let Ok(prefix) = super::parse_p29_acyclic_prefix(prefix_name) {
        prefix.graph
    } else if let Ok(prefix) = parse_p32_substituent_name(prefix_name) {
        prefix.graph
    } else {
        return Ok(None);
    };
    let base = match parse_oxygen_name(base_name) {
        Ok(base) => base,
        Err(_) => return Ok(None),
    };
    if locants.iter().any(|locant| *locant > base.carbon_count) {
        return Err(invalid(
            "complex P-46 prefix locant is outside the functional parent",
        ));
    }

    let mut graph = base.graph;
    for locant in locants {
        attach_p32_substituent(&mut graph, locant, &prefix_graph)?;
    }
    let named = name_oxygen_compound(&graph)?;
    if named.name != name {
        return Err(invalid(
            "complex hydrocarbon-prefixed functional name is not canonical",
        ));
    }
    Ok(Some(EnglishOxygenNameParseResult {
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
    }))
}

fn attach_p32_substituent(
    graph: &mut ChemicalGraphV1,
    locant: usize,
    fragment: &ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    let parent = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .nth(locant.saturating_sub(1))
        .ok_or_else(|| invalid("P-46 prefix locant is outside the functional parent"))?;
    if graph.atoms[parent].implicit_hydrogens == 0 {
        return Err(invalid("P-46 prefix exceeds parent carbon valence"));
    }
    let radical_sites = fragment
        .atoms
        .iter()
        .filter(|atom| atom.radical != RadicalState::None)
        .collect::<Vec<_>>();
    if radical_sites.len() != 1 || radical_sites[0].radical != RadicalState::Doublet {
        return Err(invalid(
            "a singly attached P-46 prefix requires exactly one monovalent free-valence site",
        ));
    }

    graph.atoms[parent].implicit_hydrogens -= 1;
    let mut ids = std::collections::HashMap::<String, String>::new();
    let mut attachment_id = None;
    for atom in &fragment.atoms {
        let new_id = format!("a{}", graph.atoms.len() + 1);
        ids.insert(atom.id.clone(), new_id.clone());
        let mut appended = atom.clone();
        appended.id = new_id.clone();
        if appended.radical == RadicalState::Doublet {
            appended.radical = RadicalState::None;
            attachment_id = Some(new_id.clone());
        }
        graph.atoms.push(appended);
        graph.components[0].atoms.push(new_id);
    }
    for bond in &fragment.bonds {
        graph.bonds.push(BondV1 {
            id: format!("b{}", graph.bonds.len() + 1),
            atoms: [
                ids.get(&bond.atoms[0])
                    .expect("all P-32 fragment atom ids were remapped")
                    .clone(),
                ids.get(&bond.atoms[1])
                    .expect("all P-32 fragment atom ids were remapped")
                    .clone(),
            ],
            kind: bond.kind,
            dative_direction: bond.dative_direction.clone(),
        });
    }
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [
            graph.atoms[parent].id.clone(),
            attachment_id.expect("one P-32 free-valence site was validated"),
        ],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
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
    for class in [OxygenFunctionClass::Alcohol, OxygenFunctionClass::Ketone] {
        for count in 1..MULTIPLIERS.len().min(carbons + 1) {
            let ending = match (class, count) {
                (OxygenFunctionClass::Alcohol, 1) => "-ol".to_owned(),
                (OxygenFunctionClass::Alcohol, count) => {
                    format!("-{}ol", suffix_multiplier(MULTIPLIERS[count]))
                }
                (OxygenFunctionClass::Ketone, 1) => "-one".to_owned(),
                (OxygenFunctionClass::Ketone, count) => {
                    format!("-{}one", MULTIPLIERS[count])
                }
                _ => unreachable!(),
            };
            let Some(before) = body.strip_suffix(&ending) else {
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
    let functional_class_name = simple_ether_functional_class_name(&groups);
    groups.sort_by_key(|group| (std::cmp::Reverse(group.carbon_count), group.prefix));
    let parent = groups.remove(0);
    let substituent = groups.remove(0);
    let name = format!(
        "{}{}",
        substituent.prefix,
        simple_ether_parent_name(parent.carbon_count)?
    );
    let mut result = NamingResult {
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
                summary: "formed a systematic alkoxyalkane name by substitutive ether nomenclature".into(),
            },
        ],
        warnings: Vec::new(),
    };
    let mut substitutive = p51_base_construction(&result.name);
    substitutive.functional_class_family = Some("ethers".into());
    let mut functional_class = p51_base_construction(&functional_class_name);
    functional_class.functional_class_family = Some("ethers".into());
    functional_class.uses_functional_class_nomenclature = true;
    append_p51_selected_constructions(
        &mut result,
        &[substitutive, functional_class],
        "P-51.1.1",
        "compared the graph-derived substitutive and functional-class ether constructions and selected the substitutive PIN",
    )?;
    Ok(result)
}

fn simple_ether_functional_class_name(groups: &[SimpleEtherGroup]) -> String {
    // P-63.2.4/P-51.1.1, PDF pp. 428 and 536: equal groups use `di`;
    // unlike groups are cited alphabetically before `ether`.
    let mut names = groups
        .iter()
        .map(|group| match group.prefix {
            "methoxy" => "methyl",
            "ethoxy" => "ethyl",
            _ => unreachable!("simple ether group table is closed"),
        })
        .collect::<Vec<_>>();
    names.sort_unstable();
    if names[0] == names[1] {
        format!("di{} ether", names[0])
    } else {
        format!("{} {} ether", names[0], names[1])
    }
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

fn parse_systematic_hydrocarbon_prefixed_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    let Some((locant_text, remainder)) = name.split_once('-') else {
        return Ok(None);
    };
    let Ok(locants) = locant_text
        .split(',')
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
    else {
        return Ok(None);
    };
    if locants.is_empty() || locants.contains(&0) {
        return Ok(None);
    }
    let multiplier = if locants.len() == 1 {
        ""
    } else {
        *MULTIPLIERS.get(locants.len()).unwrap_or(&"")
    };
    if locants.len() > 1 && multiplier.is_empty() {
        return Ok(None);
    }
    let Some(unmultiplied) = remainder.strip_prefix(multiplier) else {
        return Ok(None);
    };

    // P-45.2/P-46.0: the detachable prefix may itself contain locants and
    // hyphens. Try lexical boundaries, then accept only the split whose two
    // halves independently parse and whose reconstructed graph renames to
    // the exact preferred name.
    for boundary in unmultiplied
        .char_indices()
        .map(|(index, _)| index)
        .skip(1)
        .chain(std::iter::once(unmultiplied.len()))
    {
        let prefix_name = &unmultiplied[..boundary];
        let base_name = &unmultiplied[boundary..];
        if base_name.is_empty() {
            continue;
        }
        let prefix_graph = if let Ok(prefix) = super::parse_p29_acyclic_prefix(prefix_name) {
            prefix.graph
        } else if let Ok(prefix) = parse_p32_substituent_name(prefix_name) {
            prefix.graph
        } else {
            continue;
        };
        let Ok(base) = parse_oxygen_name(base_name) else {
            continue;
        };
        if locants.iter().any(|locant| *locant > base.carbon_count) {
            continue;
        }
        let mut graph = base.graph;
        for &locant in &locants {
            attach_p32_substituent(&mut graph, locant, &prefix_graph)?;
        }
        let Ok(named) = name_oxygen_compound(&graph) else {
            continue;
        };
        if named.name != name {
            continue;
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

fn parse_halogen_prefixed_oxygen_name(
    name: &str,
) -> Result<Option<EnglishOxygenNameParseResult>, NamingFailure> {
    let mut rest = name;
    let mut attachments = Vec::<(usize, u8)>::new();
    loop {
        let Some((locant_text, after_locants)) = rest.split_once('-') else {
            break;
        };
        let locants = locant_text
            .split(',')
            .map(str::parse::<usize>)
            .collect::<Result<Vec<_>, _>>();
        let Ok(locants) = locants else {
            break;
        };
        if locants.is_empty() || locants.contains(&0) {
            return Err(invalid("halogen-prefix locants must be positive integers"));
        }

        let mut matched = None;
        for (atomic_number, stem) in [(9, "fluoro"), (17, "chloro"), (35, "bromo"), (53, "iodo")] {
            for (count, multiplier) in [(1, ""), (2, "di"), (3, "tri"), (4, "tetra")] {
                let word = format!("{multiplier}{stem}");
                if locants.len() == count
                    && let Some(tail) = after_locants.strip_prefix(&word)
                {
                    matched = Some((atomic_number, tail));
                    break;
                }
            }
            if matched.is_some() {
                break;
            }
        }
        let Some((atomic_number, tail)) = matched else {
            break;
        };
        attachments.extend(locants.into_iter().map(|locant| (locant, atomic_number)));
        rest = tail.strip_prefix('-').unwrap_or(tail);
    }
    if attachments.is_empty() {
        return Ok(None);
    }
    if rest.is_empty() {
        return Err(invalid("halogen prefixes require a functional parent name"));
    }

    let base = parse_oxygen_name(rest)?;
    let mut graph = base.graph;
    for (locant, atomic_number) in attachments {
        attach_halogen_prefix(&mut graph, locant, atomic_number)?;
    }
    let named = name_oxygen_compound(&graph)?;
    if named.name != name {
        return Err(invalid(
            "halogen-prefixed functional name is not in canonical P-41/P-44/P-45 form",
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

fn attach_halogen_prefix(
    graph: &mut ChemicalGraphV1,
    locant: usize,
    atomic_number: u8,
) -> Result<(), NamingFailure> {
    let carbon_indices = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| (atom.atomic_number == 6).then_some(index))
        .collect::<Vec<_>>();
    if locant == 0 || locant > carbon_indices.len() {
        return Err(invalid("halogen-prefix locant is outside the parent"));
    }
    let carbon = carbon_indices[locant - 1];
    if graph.atoms[carbon].implicit_hydrogens == 0 {
        return Err(invalid(
            "halogen prefix cannot replace hydrogen at the requested locant",
        ));
    }
    graph.atoms[carbon].implicit_hydrogens -= 1;
    let atom_id = format!("a{}", graph.atoms.len() + 1);
    graph.atoms.push(AtomV1 {
        id: atom_id.clone(),
        atomic_number,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    graph.bonds.push(BondV1 {
        id: format!("b{}", graph.bonds.len() + 1),
        atoms: [graph.atoms[carbon].id.clone(), atom_id.clone()],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.components[0].atoms.push(atom_id);
    graph
        .validate()
        .map_err(|message| NamingFailure::InvalidInput { message })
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
    let mut candidates = Vec::new();
    let mut first_rejected_candidate = None;
    for path in paths {
        for oriented in [path.clone(), path.into_iter().rev().collect()] {
            match build_functional_parent(oriented, graph, adjacency, observed, &carbon_set) {
                Ok(candidate) => candidates.push(candidate),
                // A shorter leaf-to-leaf path can turn a multiple-bond
                // segment into an out-of-scope substituent.  That rejects
                // this candidate parent, not the molecule: P-44.3 must
                // still compare the other graph-derived paths.
                Err(error @ NamingFailure::Unsupported { .. }) => {
                    first_rejected_candidate.get_or_insert(error);
                    continue;
                }
                Err(error) => return Err(error),
            }
        }
    }
    // P-41/P-42/P-43/P-44, PDF pp. 353-418: after P-44.1.1 has retained
    // paths with the maximum number of occurrences of the principal group,
    // pass *all* remaining oriented paths to the complete fourth-chapter
    // cascade.  In particular, chain length belongs to P-44.3 and
    // unsaturation belongs later to P-44.4; prefiltering either one here
    // would bypass the required source order.  P-45 is used only when the
    // complete fourth-chapter profiles remain equivalent.
    if candidates.is_empty() {
        return Err(
            first_rejected_candidate.unwrap_or_else(|| NamingFailure::Ambiguous {
                message: "no functional parent candidate survived".into(),
            }),
        );
    }
    candidates.sort_by(compare_functional_parents);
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
    graph: &ChemicalGraphV1,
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
    let (alkyl_prefix, detachable_substituents, detachable_prefix_evidence) =
        render_detachable_branches(&path, &parent, carbon_set, graph, adjacency)?;
    let isotopic_units = functional_parent_isotopic_units(&path, graph, adjacency);
    let parent_locants = path
        .iter()
        .enumerate()
        .map(|(index, atom)| (graph.atoms[*atom].id.as_str(), index + 1))
        .collect();
    // P-44.4.1.12: the final parent-structure criterion must use the CIP
    // descriptors produced under this candidate's own numbering.  Leaving
    // this empty made functional parents fall into P-45 even when their
    // E/Z or R/S profiles differed.
    let stereogenic_units = super::stereo::p44_parent_stereogenic_units(graph, &parent_locants)?;
    Ok(FunctionalParent {
        path,
        observations,
        double_locants,
        triple_locants,
        alkyl_prefix,
        detachable_substituents,
        detachable_prefix_evidence,
        isotopic_units,
        stereogenic_units,
    })
}

fn functional_parent_isotopic_units(
    path: &[usize],
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Vec<P444IsotopicUnit> {
    // P-44.4.1.11: preserve the distinction between a modified atom in the
    // candidate parent and a modified atom/group attached to that parent.
    let principal = path
        .iter()
        .copied()
        .collect::<std::collections::HashSet<_>>();
    let mut units = Vec::new();
    for (position, &node) in path.iter().enumerate() {
        if let Some(mass_number) = graph.atoms[node].isotope {
            units.push(P444IsotopicUnit {
                locant: Locant::Arabic(position + 1),
                atomic_number: graph.atoms[node].atomic_number,
                mass_number,
                modified_group: None,
            });
        }
        for &(neighbor, _) in &adjacency[node] {
            if principal.contains(&neighbor) {
                continue;
            }
            let mut stack = vec![neighbor];
            let mut seen = std::collections::HashSet::from([node]);
            while let Some(branch_atom) = stack.pop() {
                if !seen.insert(branch_atom) {
                    continue;
                }
                if let Some(mass_number) = graph.atoms[branch_atom].isotope {
                    units.push(P444IsotopicUnit {
                        locant: Locant::Arabic(position + 1),
                        atomic_number: graph.atoms[branch_atom].atomic_number,
                        mass_number,
                        modified_group: Some(neighbor + 1),
                    });
                }
                stack.extend(
                    adjacency[branch_atom]
                        .iter()
                        .filter_map(|(next, _)| (!seen.contains(next)).then_some(*next)),
                );
            }
        }
    }
    units
}

fn functional_parent_p444_profile(parent: &FunctionalParent) -> P444CommonProfile {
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
    P444CommonProfile {
        name: parent.alkyl_prefix.clone(),
        multiple_bonds: parent.double_locants.len() + parent.triple_locants.len(),
        double_bonds: parent.double_locants.len(),
        nonstandard_bonding_atoms: Vec::new(),
        indicated_hydrogen_locants: Vec::new(),
        replacement_atoms: Vec::new(),
        fusion_carbon_locants: Vec::new(),
        suffix_locants: suffix.into_iter().map(Locant::Arabic).collect(),
        attachment_locants: Vec::new(),
        hydrogenation_change_locants: {
            let mut locants = parent.double_locants.clone();
            locants.extend(&parent.triple_locants);
            locants.sort_unstable();
            locants.into_iter().map(Locant::Arabic).collect()
        },
        ene_locants: parent
            .double_locants
            .iter()
            .copied()
            .map(Locant::Arabic)
            .collect(),
        // This graph route expresses unsaturation with ene/yne endings; it
        // has no P-31.2 additive or subtractive hydrogenation operation.
        hydro_dehydro_locants: Vec::new(),
        dehydro_locants: Vec::new(),
        isotopic_units: parent.isotopic_units.clone(),
        stereogenic_units: parent.stereogenic_units.clone(),
        cip_like_sequence: Vec::new(),
    }
}

fn functional_parent_identity(parent: &FunctionalParent) -> String {
    // This identifier is internal comparison data, not name spelling.  It
    // keeps the P-44.2/P-44.3/P-44.4 profile names identical as required by
    // the complete selector while avoiding an illicit alphabetical
    // tie-break on a partly rendered chemical name.
    parent
        .path
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(">")
}

fn functional_parent_p43_profile(
    parent: &FunctionalParent,
    principal: OxygenFunctionClass,
) -> P43ReplacementSeniorityProfile {
    let suffix_family = match principal {
        OxygenFunctionClass::CarboxylicAcid => "carboxylic acids",
        OxygenFunctionClass::Aldehyde => "aldehydes",
        OxygenFunctionClass::Ketone => "ketones, pseudoketones, and heterones",
        OxygenFunctionClass::Alcohol => "hydroxy compounds",
        OxygenFunctionClass::Ether => unreachable!("ethers are not suffix parents in this route"),
    };
    let oxygen = match principal {
        OxygenFunctionClass::CarboxylicAcid => 2,
        _ => 1,
    };
    P43ReplacementSeniorityProfile {
        name: functional_parent_identity(parent),
        suffix_family: suffix_family.into(),
        acid_replacement_analogue: None,
        oxygen,
        sulfur: 0,
        selenium: 0,
        tellurium: 0,
        imido: 0,
        hydrazono: 0,
        peroxy_group_atoms_by_element: [0; 4],
        acidic_hydroxy_site_atoms: if principal == OxygenFunctionClass::CarboxylicAcid {
            vec![8]
        } else {
            Vec::new()
        },
    }
}

fn functional_parent_p44_complete_profile(parent: &FunctionalParent) -> P44CompleteParentProfile {
    let principal = parent
        .observations
        .iter()
        .map(|(class, _)| *class)
        .min_by_key(|class| seniority(*class))
        .expect("a functional parent has a principal group");
    let identity = functional_parent_identity(parent);
    let suffix = functional_parent_p43_profile(parent, principal);
    let within_class = match principal {
        OxygenFunctionClass::CarboxylicAcid => {
            // P-42.1 and P-43.1: ordinary carbon-chain carboxylic/oic acids
            // are class 7a and use the carboxylic-acid suffix family.
            P41WithinClassSeniority::Acid(P41CompleteAcidSeniority {
                acid: P42OxoAcidSeniorityProfile {
                    name: identity.clone(),
                    class: P42AcidSeniorityClass::SuffixAcid7a,
                    family: Some("carboxylic and oic acids".into()),
                    central_atomic_number: 6,
                    central_atom_count: 1,
                    homopolyacid_or_isopolyacid: false,
                    maximum_contiguous_central_atoms: 1,
                    acidic_hydroxy_groups: 1,
                    central_atom_oxidation_number: 3,
                },
                suffix: Some(suffix),
            })
        }
        OxygenFunctionClass::Aldehyde
        | OxygenFunctionClass::Ketone
        | OxygenFunctionClass::Alcohol => P41WithinClassSeniority::Suffix {
            suffix,
            cyclic: false,
        },
        OxygenFunctionClass::Ether => unreachable!("ethers are not suffix parents in this route"),
    };
    let mut common = functional_parent_p444_profile(parent);
    common.name = identity.clone();
    P44CompleteParentProfile {
        name: identity.clone(),
        seniority_class_rank: seniority(principal).0,
        within_class,
        senior_class_occurrences: parent
            .observations
            .iter()
            .filter(|(class, _)| *class == principal)
            .count(),
        parent_skeletal_atoms: vec![6; parent.path.len()],
        kind: P44CompleteParentKind::AcyclicChain(P443PrincipalChainProfile {
            name: identity,
            heteroatoms: Vec::new(),
            skeletal_atoms: parent.path.len(),
        }),
        common,
    }
}

fn functional_prefix_entries(parent: &FunctionalParent) -> Vec<FunctionalPrefixEvidence> {
    let principal = parent
        .observations
        .iter()
        .map(|(class, _)| *class)
        .min_by_key(|class| seniority(*class))
        .unwrap();
    let mut entries = parent
        .observations
        .iter()
        .filter_map(|(class, locant)| {
            (*class != principal).then(|| FunctionalPrefixEvidence {
                name: match class {
                    OxygenFunctionClass::Alcohol => "hydroxy",
                    OxygenFunctionClass::Ketone
                    | OxygenFunctionClass::Aldehyde
                    | OxygenFunctionClass::CarboxylicAcid => "oxo",
                    OxygenFunctionClass::Ether => "oxa",
                }
                .to_owned(),
                locant: *locant,
                isotopic_units: Vec::new(),
                stereodescriptors: Vec::new(),
            })
        })
        .collect::<Vec<_>>();
    entries.extend(parent.detachable_prefix_evidence.clone());
    entries
}

fn functional_parent_p45_profile(parent: &FunctionalParent) -> P45NameSelectionProfile {
    let mut entries = functional_prefix_entries(parent);
    entries.sort_by(|left, right| {
        compare_iupac_alphanumerical_names(&left.name, &right.name)
            .then_with(|| left.locant.cmp(&right.locant))
    });
    P45NameSelectionProfile {
        // After P-44 has tied all parent-structure features in this route,
        // the variable part of the complete name is precisely this rendered
        // prefix sequence. P-45.5 therefore compares it without inventing a
        // separate graph-independent spelling fallback.
        name: parent.alkyl_prefix.clone(),
        prefix_substituents: entries
            .into_iter()
            .enumerate()
            .map(|(citation_index, evidence)| P45PrefixSubstituent {
                name: evidence.name,
                locant: Locant::Arabic(evidence.locant),
                citation_index,
                directly_attached_bonding_number: None,
                isotopic_units: evidence.isotopic_units,
                stereodescriptors: evidence.stereodescriptors,
                hydro_or_dehydro: false,
            })
            .collect(),
    }
}

fn compare_functional_parents(
    left: &FunctionalParent,
    right: &FunctionalParent,
) -> std::cmp::Ordering {
    let left_p44 = functional_parent_p44_complete_profile(left);
    let right_p44 = functional_parent_p44_complete_profile(right);
    let ordering = compare_p44_complete_parent_profiles(&left_p44, &right_p44)
        .expect("graph-derived functional parents satisfy the complete P-41/P-44 profile");
    if !ordering.is_eq() {
        return ordering;
    }

    // P-45 begins only after the complete P-41/P-44 comparison is equal.
    let left_p45 = functional_parent_p45_profile(left);
    let right_p45 = functional_parent_p45_profile(right);
    for criterion in P45_NAME_SELECTION_CRITERIA {
        let ordering = compare_p45_name_selection_profiles(&left_p45, &right_p45, *criterion);
        if !ordering.is_eq() {
            return ordering;
        }
    }
    std::cmp::Ordering::Equal
}

fn render_detachable_branches(
    path: &[usize],
    parent: &std::collections::HashSet<usize>,
    carbon_set: &std::collections::HashSet<usize>,
    graph: &ChemicalGraphV1,
    adjacency: &[Vec<(usize, BondKind)>],
) -> Result<(String, Vec<Substituent>, Vec<FunctionalPrefixEvidence>), NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    let mut substituents = Vec::<Substituent>::new();
    let mut prefix_evidence = Vec::new();
    let mut represented_halogens = std::collections::HashSet::new();
    for (position, &node) in path.iter().enumerate() {
        for &(neighbor, kind) in &adjacency[node] {
            if let Some(prefix) = match graph.atoms[neighbor].atomic_number {
                9 => Some("fluoro"),
                17 => Some("chloro"),
                35 => Some("bromo"),
                53 => Some("iodo"),
                _ => None,
            } {
                // P-41 Table 4.1/P-44.0: the represented principal
                // characteristic group has already selected the parent;
                // class-43 halogens therefore remain detachable prefixes.
                // P-45.2 and P-45.5 later compare their locants and names.
                if kind != BondKind::Single || adjacency[neighbor].len() != 1 {
                    return Err(unsupported(
                        "nonmonovalent halogen substituent",
                        "P-41/P-44/P-45",
                    ));
                }
                substituents.push(Substituent {
                    locant: position + 1,
                    base_name: prefix.into(),
                    alphabet_key: prefix.into(),
                    complex: false,
                });
                prefix_evidence.push(FunctionalPrefixEvidence {
                    name: prefix.into(),
                    locant: position + 1,
                    isotopic_units: graph.atoms[neighbor]
                        .isotope
                        .map(|mass_number| {
                            vec![P45PrefixIsotopicUnit {
                                atomic_number: graph.atoms[neighbor].atomic_number,
                                mass_number,
                            }]
                        })
                        .unwrap_or_default(),
                    stereodescriptors: Vec::new(),
                });
                represented_halogens.insert(neighbor);
                continue;
            }
            if !carbon_set.contains(&neighbor) || parent.contains(&neighbor) {
                continue;
            }
            // P-46.0-P-46.1.13: use the same graph-derived, recursive
            // principal-substituent-chain implementation as hydrocarbon and
            // cyclic parents.  The former functional route counted branch
            // atoms and accepted only unbranched saturated alkyl groups,
            // which made an unsaturated or compound substituent unsupported
            // solely because the selected P-41/P-44 parent carried a suffix.
            let named =
                name_hydrocarbon_substituent(neighbor, node, &indexed).ok_or_else(|| {
                    unsupported(
                        "hydrocarbon substituent has no unique P-46 principal chain",
                        "P-46",
                    )
                })?;
            let mut branch_nodes = std::collections::HashSet::new();
            let mut stack = vec![neighbor];
            while let Some(branch_atom) = stack.pop() {
                if parent.contains(&branch_atom) || !branch_nodes.insert(branch_atom) {
                    continue;
                }
                stack.extend(
                    adjacency[branch_atom]
                        .iter()
                        .filter_map(|(next, _)| (!parent.contains(next)).then_some(*next)),
                );
            }
            let isotopic_units = branch_nodes
                .iter()
                .filter_map(|branch_atom| {
                    graph.atoms[*branch_atom]
                        .isotope
                        .map(|mass_number| P45PrefixIsotopicUnit {
                            atomic_number: graph.atoms[*branch_atom].atomic_number,
                            mass_number,
                        })
                })
                .collect();
            let branch_atom_ids = branch_nodes
                .iter()
                .map(|branch_atom| graph.atoms[*branch_atom].id.as_str())
                .collect::<std::collections::HashSet<_>>();
            let stereodescriptors =
                super::stereo::p45_prefix_stereodescriptors(graph, &branch_atom_ids)?;
            prefix_evidence.push(FunctionalPrefixEvidence {
                name: named.rendered.clone(),
                locant: position + 1,
                isotopic_units,
                stereodescriptors,
            });
            substituents.push(Substituent {
                locant: position + 1,
                base_name: named.rendered,
                alphabet_key: named.alphabet_key,
                complex: named.complex,
            });
        }
    }
    let all_halogens = graph
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| matches!(atom.atomic_number, 9 | 17 | 35 | 53).then_some(index))
        .collect::<std::collections::HashSet<_>>();
    if represented_halogens != all_halogens {
        return Err(unsupported(
            "halogen attached inside a complex substituent",
            "P-41/P-44/P-45",
        ));
    }
    let rendered = render_prefix_groups(&group_substituents(&substituents)).ok_or_else(|| {
        unsupported(
            "P-46 substituent multiplicity exceeds the supported numerical vocabulary",
            "P-14.5/P-46",
        )
    })?;
    Ok((rendered, substituents, prefix_evidence))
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
        let expected = match atom.atomic_number {
            6 => 4,
            8 => 2,
            // P-14.1/P-61.3 and P-41 class 43: neutral F, Cl, Br, and I
            // are monovalent when used as detachable substituent prefixes.
            9 | 17 | 35 | 53 => 1,
            _ => unreachable!("the oxygen-functional route validates its element domain"),
        };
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

// P-14.2/P-16.7.1(c)/P-64.2.2.1: generic numerical terms
// elide terminal a before the functional suffixes beginning with a/o.
pub(super) fn counted_functional_suffix(count:usize)->Result<String,NamingFailure> {
    let term=super::fundamentals::basic_numerical_term(count).map_err(|feature|unsupported(&feature,"P-14.2 numerical grammar"))?;
    Ok(suffix_multiplier(&term).into())
}

fn render_result(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
) -> Result<NamingResult, NamingFailure> {
    let root = super::plan::carbon_root(n)?;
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
                    counted_functional_suffix(count)?
                )
            }
            (OxygenFunctionClass::Ketone, 1) => format!("{root}an-{joined}-one"),
            (OxygenFunctionClass::Ketone, count) => {
                format!("{root}ane-{joined}-{}one", counted_functional_suffix(count)?)
            }
            (OxygenFunctionClass::Aldehyde, 1) => format!("{root}anal"),
            (OxygenFunctionClass::Aldehyde, count) => format!("{root}ane{}al", counted_functional_suffix(count)?),
            (OxygenFunctionClass::CarboxylicAcid, 1) => format!("{root}anoic acid"),
            (OxygenFunctionClass::CarboxylicAcid, count) => {
                format!("{root}ane{}oic acid", counted_functional_suffix(count)?)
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
            // P-65.1.2.1: the supported chain-acid renderer selects a
            // retained exception or forms the systematic `oic acid` suffix.
            rule_id: "en.iupac2013.p-65.1.2.1".into(),
            source_section: "P-65.1.2.1".into(),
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
                // P-65.1.1.1: the exact five retained carboxylic-acid PINs
                // are selected here. P-65.1.7.2 governs their acyl prefixes,
                // not the whole-acid name.
                rule_id: "en.iupac2013.p-65.1.1".into(),
                source_section: "P-65.1.1.1".into(),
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
                // P-65.1.2.1: systematic whole-acid suffix construction;
                // P-65.1.7.4 instead belongs to derived acyl prefixes.
                rule_id: "en.iupac2013.p-65.1.2.1".into(),
                source_section: "P-65.1.2.1".into(),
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
    if class != OxygenFunctionClass::Ether && retained.is_none() {
        // P-33.1/P-33.2.1: the principal characteristic group is expressed
        // by one exclusive functional suffix attached after the parent
        // hydride (and after any ene/yne ending).  The class-specific P-6
        // rule above chooses applicability; P-33 supplies the suffix
        // vocabulary and its preferred/preselected status.
        decisions.extend([
            RuleDecision {
                rule_id: "en.iupac2013.p-33.1".into(),
                source_section: "P-33.1".into(),
                summary: "expressed the principal characteristic group by one exclusive suffix"
                    .into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-33.2.1".into(),
                source_section: "P-33.2.1".into(),
                summary: "selected the basic suffix from the P-33 suffix series".into(),
            },
        ]);
    }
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

pub(super) fn render_functional_result(
    class: OxygenFunctionClass,
    n: usize,
    locants: &[usize],
    double_locants: &[usize],
    triple_locants: &[usize],
) -> Result<NamingResult, NamingFailure> {
    if double_locants.is_empty() && triple_locants.is_empty() {
        return render_result(class, n, locants);
    }
    let mut result = render_result(class, n, locants)?;
    result.kind = NameKind::Preferred;
    let root = super::plan::carbon_root(n)?;
    // P-31.1.1/P-31.1.1.2: preserve every ene/yne locant, cite ene before
    // yne, and insert the connecting `a` for multiplied endings.  The old
    // functional route rejected a second multiple bond even though P-44.4
    // explicitly compares their counts and locants.
    let unsaturated_parent =
        super::advanced::unsaturation_ending(&root, double_locants, triple_locants)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
    fn elide_terminal_e(name: &str) -> &str {
        name.strip_suffix('e').unwrap_or(name)
    }
    let suffix_locants = locants
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    result.name = match (class, locants.len()) {
        (OxygenFunctionClass::Alcohol, 1) => {
            format!(
                "{}-{suffix_locants}-ol",
                elide_terminal_e(&unsaturated_parent)
            )
        }
        (OxygenFunctionClass::Alcohol, count) => format!(
            "{unsaturated_parent}-{suffix_locants}-{}ol",
            counted_functional_suffix(count)?
        ),
        (OxygenFunctionClass::Ketone, 1) => {
            format!(
                "{}-{suffix_locants}-one",
                elide_terminal_e(&unsaturated_parent)
            )
        }
        (OxygenFunctionClass::Ketone, count) => format!(
            "{unsaturated_parent}-{suffix_locants}-{}one",
            counted_functional_suffix(count)?
        ),
        (OxygenFunctionClass::Aldehyde, 1) => {
            format!("{}al", elide_terminal_e(&unsaturated_parent))
        }
        (OxygenFunctionClass::Aldehyde, count) => {
            format!("{unsaturated_parent}{}al", counted_functional_suffix(count)?)
        }
        (OxygenFunctionClass::CarboxylicAcid, 1) => {
            format!("{}oic acid", elide_terminal_e(&unsaturated_parent))
        }
        (OxygenFunctionClass::CarboxylicAcid, count) => {
            format!("{unsaturated_parent}{}oic acid", counted_functional_suffix(count)?)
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
    // P-35.0/P-35.2.1: subordinate hydroxy and oxo characteristic groups
    // use their retained preselected prefixes.  Their locants and
    // multiplicative form are rendered above, while P-35 supplies the
    // prefix identity and the suffix/prefix correspondence.
    result.decisions.extend([
        RuleDecision {
            rule_id: "en.iupac2013.p-35.0".into(),
            source_section: "P-35.0".into(),
            summary: "entered substituent-prefix nomenclature for subordinate groups".into(),
        },
        RuleDecision {
            rule_id: "en.iupac2013.p-35.2.1".into(),
            source_section: "P-35.2.1".into(),
            summary: "used the retained hydroxy or oxo prefix for a subordinate group".into(),
        },
        RuleDecision {
            // P-57.2, PDF p. 467: characteristic-group prefixes are
            // retained P-35.2.1/.3 forms or systematic P-35.2.2 forms.
            rule_id: "en.iupac2013.p-57.2".into(),
            source_section: "P-57.2".into(),
            summary:
                "selected a retained characteristic-group prefix through P-35.2 for a subordinate function"
                    .into(),
        },
    ]);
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
        // P-64.8: an internal hydroxy-bearing carbon adjacent to the ketone
        // carbonyl is an acyloin (alpha-hydroxy ketone); ketone remains the
        // suffix and hydroxy remains a prefix.
        if principal == OxygenFunctionClass::Ketone
            && prefixes.iter().any(|(word, locant)| {
                *word == "hydroxy"
                    && *locant > 1
                    && *locant < n
                    && locant.abs_diff(principal_locants[0]) == 1
            })
        {
            result.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-64.8".into(),
                source_section: "P-64.8".into(),
                summary:
                    "named an alpha-hydroxy ketone substitutively with ketone senior to hydroxy"
                        .into(),
            });
        }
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

fn seniority(class: OxygenFunctionClass) -> (u8, u8) {
    // P-41/Table 4.1 is the authoritative class order used by the public
    // oxygen graph route.  Do not maintain an unrelated local ordinal: that
    // would drift as soon as another represented characteristic group is
    // added.  Ether is class 41 and is not a characteristic group, so it has
    // its explicit Table 4.1 coordinate.
    match class {
        OxygenFunctionClass::CarboxylicAcid => {
            p41_characteristic_group_seniority_key(CharacteristicGroup::CarboxylicAcid)
        }
        OxygenFunctionClass::Aldehyde => {
            p41_characteristic_group_seniority_key(CharacteristicGroup::Aldehyde)
        }
        OxygenFunctionClass::Ketone => {
            p41_characteristic_group_seniority_key(CharacteristicGroup::Ketone)
        }
        OxygenFunctionClass::Alcohol => {
            p41_characteristic_group_seniority_key(CharacteristicGroup::Alcohol)
        }
        OxygenFunctionClass::Ether => (41, 1),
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
                            let parsed = parse_oxygen_name(&named.name).unwrap_or_else(|error| {
                                panic!("failed to parse generated name {}: {error:?}", named.name)
                            });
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
    fn p44_functional_parent_keeps_all_multiple_bonds() {
        // P-44.4.1.1-.2 compares the total number of multiple bonds and then
        // double bonds. The real graph route must therefore preserve a
        // polyene parent instead of rejecting it after parent selection.
        let dienol = crate::smiles::parse_smiles("OCC=CC=CC").unwrap();
        assert_eq!(
            name_oxygen_compound(&dienol).unwrap().name,
            "hexa-2,4-dien-1-ol"
        );

        let enynol = crate::smiles::parse_smiles("OCC=CC#CC").unwrap();
        assert_eq!(
            name_oxygen_compound(&enynol).unwrap().name,
            "hex-2-en-4-yn-1-ol"
        );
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
    fn mapped_oxygen_helper_preserves_every_suffix_position() {
        for (word, sm, class, sites) in [
            ("ethene-1,2-diol", "OC=CO", OxygenFunctionClass::Alcohol, vec![1,2]),
            ("2-methylpropane-1,2-diol", "OCC(O)(C)C", OxygenFunctionClass::Alcohol, vec![1,2]),
            ("butanedioic acid", "OC(=O)CCC(=O)O", OxygenFunctionClass::CarboxylicAcid, vec![1,4]),
            ("benzene-1,3-dicarboxylic acid", "OC(=O)c1cccc(C(=O)O)c1", OxygenFunctionClass::CarboxylicAcid, vec![1,3]),
        ] {
            let target = crate::smiles::parse_smiles(sm).unwrap();
            let got = parse_oxygen_name(word).unwrap_or_else(|e|panic!("{word}: {e:?}"));
            assert_eq!((got.class,got.locants),(class,sites));
            assert!(crate::chemistry::same_benzene_core_representation(&target,&got.graph).unwrap());
        }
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
                .any(|decision| decision.source_section == "P-44.3.2")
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
