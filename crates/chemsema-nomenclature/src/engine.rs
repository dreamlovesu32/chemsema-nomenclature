use serde::{Deserialize, Serialize};

use crate::classifier::{GraphClassificationV1, classify_graph_v1};
use crate::english::hantzsch_widman::{name_hantzsch_widman_graph, parse_hantzsch_widman_name};
use crate::english::heteromonocycles::{
    p52_1_5_general_cyclo_alternative_name, parse_p52_1_5_general_cyclo_alternative,
    parse_retained_heteromonocycle, parse_retained_heteromonocycle_pin,
    retained_heteromonocycle_name, retained_heteromonocycle_pin,
};
use crate::english::large_heterocycles::{
    LargeMonocycleName, name_large_heteromonocycle, parse_large_heteromonocycle,
};
use crate::english::polycycles::{
    PolyspiroDescriptor, RetainedVonBaeyerParent, SpiroAssembly, VonBaeyerParentName,
    name_von_baeyer_parent, parse_von_baeyer_parent_name, retained_von_baeyer_name,
};
use crate::english::specialized::{
    SimpleSuffix, name_p67_1_1_mononuclear_acid, name_p67_1_1_multiplicative_acid,
    name_p67_1_1_organyl_substituted_acid, name_p67_1_2_acid_halide,
    name_p67_1_2_acid_pseudohalide, name_p67_1_2_amide_or_hydrazide, name_p67_1_2_amidothioic_acid,
    name_p67_1_2_borane_silane_halide, name_p67_1_2_chalcogen_replacement_acid,
    name_p67_1_2_cyanato_acid, name_p67_1_2_imido_halide_or_pseudohalide,
    name_p67_1_2_nitrogen_replacement_acid, name_p67_1_2_partial_halide_acid,
    name_p67_1_2_partial_pseudohalide_acid, name_p67_1_2_peroxo_replacement_acid,
    name_simple_suffix_graph, parse_p67_1_1_mononuclear_acid, parse_p67_1_1_multiplicative_acid,
    parse_p67_1_1_organyl_substituted_acid, parse_p67_1_2_acid_halide,
    parse_p67_1_2_acid_pseudohalide, parse_p67_1_2_amide_or_hydrazide,
    parse_p67_1_2_amidothioic_acid, parse_p67_1_2_borane_silane_halide,
    parse_p67_1_2_chalcogen_replacement_acid, parse_p67_1_2_cyanato_acid,
    parse_p67_1_2_imido_halide_or_pseudohalide, parse_p67_1_2_nitrogen_replacement_acid,
    parse_p67_1_2_partial_halide_acid, parse_p67_1_2_partial_pseudohalide_acid,
    parse_p67_1_2_peroxo_replacement_acid, parse_simple_suffix_name,
};
use crate::english::{
    AcyclicParentFamily, AcyclicParentHydrideResult, ParentHydrideDesignation,
    RetainedHydrocarbonParent, annulene_parent_graph, annulene_parent_name,
    is_p66_1_4_candidate_graph, name_acyclic_parent_hydride, name_advanced_parent_modification,
    name_haloform_retained, name_isotopic_compound, name_organic, name_oxygen_compound,
    name_p24_component_spiro_parent, name_p24_nonstandard_spiro_parent,
    name_p24_simple_heterospiro, name_p25_fused_parent, name_p26_cyclic_phane_parent,
    name_p26_linear_phane_parent, name_p27_fullerene_parent, name_p27_modified_fullerene,
    name_p27_nor_fullerene, name_p28_branched_ring_assembly,
    name_p28_generated_ring_assembly_parent, name_p28_source_parent, name_p29_acyclic_prefix,
    name_p29_compound_prefix, name_p29_mancude_prefix, name_p29_phane_prefix,
    name_p29_ring_assembly_prefix, name_p29_saturated_cyclic_prefix,
    name_p31_basic_parent_unsaturation, name_p31_individual_hydro_mancude,
    name_p31_mancude_hydro_source, name_p31_preferred_saturated_heteromonocycle,
    name_p31_retained_partially_saturated_mancude, name_p31_source_hydrogenated_ring_assembly,
    name_p31_source_hydrogenated_spiro_or_phane, name_p32_substituent_graph,
    name_p34_functional_parent_prefix, name_p34_retained_functional_parent,
    name_p45_source_multiplicative, name_p46_attached_siline, name_p46_attached_trimethylsilane,
    name_p51_2_source_example, name_p51_3_source_example, name_p51_4_source_example,
    name_p51_5_source_example, name_p51_source_method_choice,
    name_p52_1_6_general_spiro_alternative, name_p52_1_7_general_fused_alternative,
    name_p56_imidamide, name_p58_selection, name_p59_example, name_p61_3_1_preferred,
    name_p61_3_1_systematic, name_p61_3_2_hetero_halogen, name_p61_3_3_hypervalent_iodine,
    name_p61_5_2_hetero_nitro, name_p61_6_heterone,
    name_p61_8_hetero_isocyanato, name_p61_10_fulminate, name_p61_11_source,
    name_p61_prefix_compound, name_p62_2_1_general, name_p62_2_3_general,
    name_p62_2_4_general, name_p62_2_6_general, name_p62_3_1_general,
    name_p62_5_general,
    name_p62_6_1_general, name_p62_amine, name_p63_1_1_preferred, name_p63_1_1_retained,
    name_p63_1_2_preferred, name_p63_1_2_systematic, name_p63_1_3_general, name_p63_1_3_heterol,
    name_p63_1_4_hydroxy_prefix_mode, name_p63_1_5_chalcogenol_analogue,
    name_p63_1_5_source_preferred, name_p63_1_5_source_systematic, name_p63_2_1_source,
    name_p63_2_2_source_preferred, name_p63_2_2_source_systematic, name_p63_2_3_retained_ether,
    name_p63_2_3_source_preferred, name_p63_2_3_source_systematic, name_p63_2_4_source_preferred,
    name_p63_2_4_source_systematic, name_p63_2_4_systematic_ether,
    name_p63_2_5_chalcogen_ether_analogue, name_p63_2_5_source_preferred,
    name_p63_2_5_source_systematic, name_p63_3_1_source_preferred, name_p63_3_1_source_systematic,
    name_p63_3_2_source_preferred, name_p63_3_2_source_systematic,
    name_p63_3_chalcogen_peroxide_analogue, name_p63_4_1_source_preferred,
    name_p63_4_1_source_systematic, name_p63_4_2_source_preferred, name_p63_4_2_source_systematic,
    name_p63_4_chalcogen_hydroperoxide_analogue, name_p63_5_cyclic_chalcogen,
    name_p63_5_source_preferred, name_p63_5_source_systematic, name_p63_6_source_preferred,
    name_p63_6_source_systematic, name_p63_6_sulfoxide_sulfone,
    name_p63_7_polyfunctional_chalcogenol, name_p63_7_source_preferred,
    name_p63_7_source_systematic, name_p63_8_2_cyclic_salt_heterocycle, name_p63_8_chalcogen_salt,
    name_p63_8_source_preferred, name_p63_8_source_systematic, name_p64_preferred,
    name_p64_systematic, name_p65_1_1_retained_general, name_p65_1_2_2_3_prefix,
    name_p65_1_2_source_preferred, name_p65_1_2_source_systematic, name_p65_1_3_source_preferred,
    name_p65_1_3_source_systematic, name_p65_1_4_source_preferred, name_p65_1_4_source_systematic,
    name_p65_1_5_source_preferred, name_p65_1_5_source_systematic,
    name_p65_1_7_source_preferred, name_p65_1_7_source_systematic,
    name_p65_1_8_source, name_p65_2_1_carbonic_acid, name_p65_2_1_carbonic_group_preferred,
    name_p65_2_1_carbonic_group_systematic, name_p65_2_2_cyanic_acid_preferred,
    name_p65_2_2_cyanic_acid_systematic, name_p65_2_2_cyanic_prefix_preferred,
    name_p65_2_2_cyanic_prefix_systematic, name_p65_2_2_source_molecule_preferred,
    name_p65_2_2_source_molecule_systematic, name_p65_2_3_derived_group,
    name_p65_2_3_derived_group_compound, name_p65_2_3_derived_group_systematic,
    name_p65_2_3_polycarbonic_acid, name_p65_3_0_simple_prefix, name_p65_3_1_chalcogen_acid,
    name_p65_3_1_functional_replacement, name_p65_3_2_acyl_preferred, name_p65_3_2_acyl_systematic,
    name_p65_3_2_concatenated_preferred, name_p65_3_2_concatenated_systematic,
    name_p65_3_3_polyfunctional, name_p65_3_source_systematic,
    name_p65_4_1_acyl_substituent_preferred, name_p65_4_1_acyl_substituent_systematic,
    name_p65_5_1_acyl_halide_preferred, name_p65_5_1_acyl_halide_systematic,
    name_p65_5_2_acyl_pseudohalide_preferred, name_p65_5_2_acyl_pseudohalide_systematic,
    name_p65_5_3_carbonic_halide_preferred, name_p65_5_3_carbonic_halide_systematic,
    name_p65_5_4_halide_substituent_preferred, name_p65_5_4_halide_substituent_systematic,
    name_p65_6_2_salt_preferred, name_p65_6_2_salt_retained, name_p65_6_2_salt_systematic,
    name_p65_6_3_2_ester_preferred, name_p65_6_3_2_ester_retained, name_p65_6_3_2_ester_systematic,
    name_p65_6_3_3_5_preferred, name_p65_6_3_3_5_retained,
    name_p65_6_3_3_5_systematic, name_p65_6_3_3_6_preferred, name_p65_6_3_3_6_systematic,
    name_p65_6_3_3_7_preferred, name_p65_6_3_3_7_systematic, name_p65_6_3_4_preferred,
    name_p65_6_3_5_preferred, name_p65_6_3_5_systematic,
    name_p65_6_3_6_preferred, name_p65_6_3_6_retained, name_p65_7_0_2_preferred,
    name_p65_7_0_2_systematic, name_p65_7_3_5_preferred, name_p65_7_3_5_systematic,
    name_p65_7_6_preferred, name_p65_7_6_systematic, name_p65_7_7_preferred,
    name_p65_7_7_systematic, name_p66_1_1_1_2_preferred, name_p66_1_1_1_2_systematic,
    name_p66_1_1_3_preferred,
    name_p66_1_1_4_1_2_preferred, name_p66_1_1_4_1_2_systematic, name_p66_1_1_4_3_5_preferred,
    name_p66_1_1_4_3_5_systematic, name_p66_1_2_3_preferred, name_p66_1_2_3_systematic,
    name_p66_1_4_preferred, name_p66_1_4_systematic, name_p66_1_5_preferred,
    name_p66_1_5_systematic, name_p66_1_6_1_1_2_preferred, name_p66_1_6_1_1_2_systematic,
    name_p66_1_6_1_3_4_preferred, name_p66_1_6_1_3_4_systematic, name_p66_1_6_2_3_preferred,
    name_p66_1_6_2_3_systematic, name_p66_1_7_preferred, name_p66_2_preferred,
    name_p66_2_systematic, name_p66_3_preferred, name_p66_3_systematic, name_p66_4_preferred,
    name_p66_4_systematic, name_p66_5_preferred, name_p66_5_systematic, name_p66_6_preferred,
    name_p66_6_systematic, name_p67_1_5_source_example,
    name_p67_2_1_general_polyacid, name_p67_2_1_preselected_polyacid,
    name_p67_2_2_functional_replacement, name_p67_2_3_acid_halide_or_pseudohalide,
    name_p67_2_4_amide_or_hydrazide, name_p67_2_5_product_general, name_p67_2_5_product_preferred,
    name_p67_2_6_prefix_general, name_p67_2_6_prefix_preferred, name_p67_3_1_general,
    name_p67_3_1_preferred, name_p67_3_2_disulfurous_resolution, name_p68_1_6_adduct,
    name_p68_1_functional_preferred, name_p68_1_functional_systematic, name_p68_1_group13,
    name_p68_2_group14, name_p68_2_group14_systematic, name_p68_3_1_1_preferred,
    name_p68_3_1_1_systematic, name_p68_3_1_2_preferred, name_p68_3_1_2_systematic,
    name_p68_3_1_3_preferred, name_p68_3_1_3_systematic, name_p68_3_1_4_preferred,
    name_p68_3_2_preferred, name_p68_3_2_systematic, name_p68_4_preferred, name_p68_4_systematic,
    name_p68_5_preferred, name_p68_5_systematic, name_p69_1_preferred, name_p69_1_systematic,
    name_p69_2_3, name_stereochemical_compound, p51_2_source_name, p51_3_source_name,
    p51_4_general_source_name, p51_4_source_name, p51_5_source_name, p61_3_1_rejected_source_name,
    p62_2_1_rejected_general_name, p62_2_2_rejected_general_name, p62_2_3_rejected_general_name,
    p62_2_4_rejected_general_name, p62_3_1_rejected_general_name, p62_5_rejected_name,
    p63_1_1_rejected_name, p63_1_2_rejected_name, p63_1_3_rejected_name, p63_1_5_rejected_name,
    p63_2_2_rejected_name, p63_2_3_rejected_name, p63_2_4_rejected_name, p63_2_5_rejected_name,
    p63_3_1_nonrecommended_name, p63_3_2_rejected_name, p63_4_2_obsolete_acid_name,
    p63_6_forbidden_acyclic_multiplicative_name, p63_7_rejected_name, p64_rejected_name,
    p64_source_section_for_name, p65_1_1_rejected_retained_acid, p65_1_2_rejected_source_name,
    p65_1_5_rejected_source_name, p65_1_6_rejected_source_name, p65_1_7_rejected_source_name,
    p65_1_8_rejected_source_name, p65_3_rejected_source_name, p65_6_3_3_1_rejected_name,
    p65_6_3_3_7_rejected_name,
    p65_6_3_4_rejected_name, p65_6_3_5_rejected_name, p65_7_3_5_rejected_name,
    p65_7_7_rejected_name, p66_1_1_1_2_rejected_name,
    p66_1_1_3_rejected_name, p66_1_1_4_3_5_rejected_name, p66_1_2_3_rejected_name,
    p66_1_4_rejected_name, p66_1_6_1_1_2_rejected_name, p66_1_6_1_3_4_rejected_name,
    p66_1_6_2_3_rejected_name, p66_2_rejected_name, p66_3_rejected_name, p66_4_rejected_name,
    p66_5_rejected_name, p66_6_rejected_name, p68_1_6_rejected_name,
    p68_1_functional_rejected_name, p68_2_rejected_name, p68_3_1_1_rejected_name,
    p68_3_1_2_rejected_name, p68_3_1_3_ambiguous_name, p68_3_1_3_rejected_name,
    p68_3_1_4_rejected_name, p68_3_2_ambiguous_name, p68_3_2_rejected_name, p68_4_rejected_name,
    p68_5_rejected_name, parse_acyclic_parent_hydride, parse_advanced_parent_modification,
    parse_halogen_name, parse_isotopic_name, parse_oxygen_name,
    parse_p24_simple_heterospiro, parse_p25_fused_parent, parse_p26_phane_parent,
    parse_p27_fullerene_parent, parse_p27_modified_fullerene, parse_p28_branched_ring_assembly,
    parse_p28_source_parent, parse_p29_acyclic_prefix, parse_p29_compound_prefix,
    parse_p29_mancude_prefix, parse_p29_phane_prefix, parse_p29_ring_assembly_prefix,
    parse_p29_saturated_cyclic_prefix, parse_p31_retained_partially_saturated_mancude,
    parse_p32_substituent_name, parse_p34_functional_parent_prefix,
    parse_p34_retained_functional_parent, parse_p45_source_multiplicative,
    parse_p46_attached_siline, parse_p46_attached_trimethylsilane, parse_p51_2_source_example,
    parse_p51_3_source_example, parse_p51_4_general_source_name, parse_p51_4_source_example,
    parse_p51_5_source_example, parse_p52_1_6_general_spiro_alternative,
    parse_p52_1_7_general_fused_alternative, parse_p56_imidamide, parse_p58_selection,
    parse_p59_example, parse_p61_3_1_source, parse_p61_3_2_hetero_halogen,
    parse_p61_3_3_hypervalent_iodine, parse_p61_5_2_hetero_nitro,
    parse_p61_6_heterone, parse_p61_8_hetero_isocyanato, parse_p61_10_fulminate,
    parse_p61_11_source, parse_p61_prefix_name, parse_p62_2_1_general,
    parse_p62_2_3_general, parse_p62_2_4_general, parse_p62_2_6_general,
    parse_p62_3_1_general, parse_p62_5_general, parse_p62_6_1_general,
    parse_p62_6_2_source, parse_p62_amine, parse_p63_1_1_source, parse_p63_1_2_source,
    parse_p63_1_3_general_name, parse_p63_1_3_heterol_name, parse_p63_1_4_hydroxy_prefix_mode_name,
    parse_p63_1_5_chalcogenol_analogue_name, parse_p63_1_5_source, parse_p63_2_1_source,
    parse_p63_2_2_source, parse_p63_2_3_retained_ether_name, parse_p63_2_3_source,
    parse_p63_2_4_source, parse_p63_2_4_systematic_ether_name,
    parse_p63_2_5_chalcogen_ether_analogue_name, parse_p63_2_5_source, parse_p63_3_1_source,
    parse_p63_3_2_source, parse_p63_3_chalcogen_peroxide_analogue_name, parse_p63_4_1_source,
    parse_p63_4_2_source, parse_p63_4_chalcogen_hydroperoxide_analogue_name,
    parse_p63_5_cyclic_chalcogen_name, parse_p63_5_source, parse_p63_6_source,
    parse_p63_6_sulfoxide_sulfone_name, parse_p63_7_polyfunctional_chalcogenol_name,
    parse_p63_7_source, parse_p63_8_2_cyclic_salt_heterocycle_name,
    parse_p63_8_chalcogen_salt_name, parse_p63_8_source, parse_p64, parse_p65_1_1_retained_general,
    parse_p65_1_2_2_3_prefix, parse_p65_1_2_source, parse_p65_1_3_source, parse_p65_1_4_source,
    parse_p65_1_5_source, parse_p65_1_7_source, parse_p65_1_8_source,
    parse_p65_2_1_carbonic_acid, parse_p65_2_1_carbonic_group, parse_p65_2_2_cyanic_acid,
    parse_p65_2_2_cyanic_prefix, parse_p65_2_2_source_molecule, parse_p65_2_3_derived_group,
    parse_p65_2_3_derived_group_compound, parse_p65_2_3_derived_group_systematic,
    parse_p65_2_3_polycarbonic_acid, parse_p65_3_0_simple_prefix, parse_p65_3_1_chalcogen_acid,
    parse_p65_3_1_functional_replacement, parse_p65_3_2_acyl, parse_p65_3_2_concatenated,
    parse_p65_3_3_polyfunctional, parse_p65_3_source_systematic, parse_p65_4_1_acyl_substituent,
    parse_p65_5_1_acyl_halide, parse_p65_5_2_acyl_pseudohalide, parse_p65_5_3_carbonic_halide,
    parse_p65_5_4_halide_substituent, parse_p65_6_2_salt, parse_p65_6_3_2_ester,
    parse_p65_6_3_3_5, parse_p65_6_3_3_6, parse_p65_6_3_3_7,
    parse_p65_6_3_4, parse_p65_6_3_5, parse_p65_6_3_6, parse_p65_7_0_2, parse_p65_7_3_5,
    parse_p65_7_6, parse_p65_7_7, parse_p66_1_1_1_2, parse_p66_1_1_3,
    parse_p66_1_1_4_1_2, parse_p66_1_1_4_3_5, parse_p66_1_2_3, parse_p66_1_4, parse_p66_1_5,
    parse_p66_1_6_1_1_2, parse_p66_1_6_1_3_4, parse_p66_1_6_2_3, parse_p66_1_7, parse_p66_2,
    parse_p66_3, parse_p66_4, parse_p66_5, parse_p66_6, parse_p67_1_5_source_example,
    parse_p67_2_1_polyacid, parse_p67_2_2_functional_replacement,
    parse_p67_2_3_acid_halide_or_pseudohalide, parse_p67_2_4_amide_or_hydrazide,
    parse_p67_2_5_product, parse_p67_2_6_prefix, parse_p67_3_1_nonfundamental,
    parse_p67_3_2_disulfurous_resolution, parse_p68_1_6_adduct, parse_p68_1_functional,
    parse_p68_1_group13, parse_p68_2_group14, parse_p68_3_1_1, parse_p68_3_1_2, parse_p68_3_1_3,
    parse_p68_3_1_4, parse_p68_3_2, parse_p68_4, parse_p68_5, parse_p69_1, parse_p69_2_3,
    parse_stereochemical_name, retained_acyclic_parent_name, retained_hydrocarbon_name,
    validate_p26_preferred_parent,
};
use crate::english::{
    name_p67_1_3_mononuclear_ester, name_p67_1_3_mononuclear_salt,
    name_p67_1_3_multiplicative_ester, name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid,
    name_p67_1_4_1_3_compound, name_p67_1_4_4_2_compound, name_p67_1_4_5_halogen_prefix_benzene,
    name_p67_1_4_acid_prefix, name_p67_1_4_general_hydro_prefix, p67_1_4_prefix_source_section,
    parse_p67_1_3_mixed_anhydride, parse_p67_1_3_mononuclear_ester, parse_p67_1_3_mononuclear_salt,
    parse_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid, parse_p67_1_4_1_3_compound,
    parse_p67_1_4_4_2_compound, parse_p67_1_4_5_halogen_prefix_benzene, parse_p67_1_4_acid_prefix,
    parse_p67_1_4_general_hydro_prefix,
};
use crate::graph::{
    BondKind, RadicalState,
};
use crate::{
    ChemicalGraphV1, NameInput, NameKind, NameParseResult, NamingFailure, NamingLanguage,
    NamingOptions, NamingResult, NomenclatureEngine, RuleDecision, RuleSetId,
};

#[derive(Debug, Default, Clone, Copy)]
pub struct EnglishIupac2013Engine;

type GraphNameRoute = fn(&ChemicalGraphV1) -> Result<NamingResult, NamingFailure>;

#[derive(Clone, Copy)]
struct NamedGraphRoute {
    name: &'static str,
    rule_area: &'static str,
    route: GraphNameRoute,
    general_alternative: Option<GraphNameRoute>,
}
impl NamedGraphRoute {
    // P-12.4 permits a PIN for general use. A family with a
    // distinct General construction can offer that method explicitly.
    fn for_request(&self,graph:&ChemicalGraphV1,kind:NameKind)->Result<NamingResult,NamingFailure> {
        if kind == NameKind::Systematic && let Some(general)=self.general_alternative {
            match general(graph) {
                Err(NamingFailure::Unsupported {..}) => (),
                result => return result,
            }
        }
        (self.route)(graph)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnglishGraphRouteAttempt {
    pub route: String,
    pub rule_area: String,
    pub status: String,
    pub detail: String,
    pub selected_name: Option<String>,
    pub selected_kind: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnglishGraphRouteAudit {
    pub schema: String,
    pub requested_kind: String,
    pub classification: GraphClassificationV1,
    pub attempts: Vec<EnglishGraphRouteAttempt>,
}

pub const ENGLISH_GRAPH_ROUTE_AUDIT_SCHEMA: &str =
    "chemsema-nomenclature/english-graph-route-audit/1";

const REQUIRES_P68_EXPLICIT_REJECTION: &[&str] = &[
    "1,3,6-trioxa-2-aluminacyclooctane",
    "1-gallacyclopenta-2,4-diene",
    "1,3-dioxa-2-boracyclobutane",
    "1H-1-boracyclohepta-2,4,6-triene",
    "1,2,3,4-tetraboracyclobutane",
    "1,3-dithia-2,4-diboracyclobutane",
    "1,3,5-triaza-2,4,6-triboracyclohexane",
    "1,3,5-trioxa-2,4,6-triboracyclohexane",
    "1,3,5-trithia-2,4,6-triboracyclohexane",
    "boryl",
    "borylidene",
    "borylene",
    "borylidyne",
    "diborazan-1-yl",
];

const EARLY_EXACT_KIND_ROUTES: &[NamedGraphRoute] = &[
    // P-44/P-52: an unsubstituted graph that is itself a preselected ring
    // parent must be classified before broader functional-group routes can
    // reinterpret the same cycle as a chain carrying an amine or other group.
    route(
        "p22-preselected-ring-parent",
        "P-22.2.1/P-22.2.2 preselected retained or Hantzsch-Widman ring parent",
        name_p22_ring_preferred_graph,
    ),
    route(
        "p61-fulminate",
        "P-61.10 selected formonitrile-oxide and hydroxylamine-isomer names",
        name_p61_10_fulminate,
    ),
    route(
        "p61-polyfunctional-source",
        "P-61.11 senior-parent polyfunctional source names",
        name_p61_11_source,
    ),
    route(
        "p61-standard-halogen-preferred",
        "P-61.3.1 preferred standard-valence halogen source names",
        name_p61_3_1_preferred,
    ),
    route(
        "p61-standard-halogen-systematic",
        "P-61.3.1 general standard-valence halogen source alternatives",
        name_p61_3_1_systematic,
    ),
    route(
        "p62-primary-amine-general",
        "P-62.2.1 printed general primary-amine alternatives",
        name_p62_2_1_general,
    ),
    route(
        "p62-amino-prefix-general",
        "P-62.2.3 printed general amino-prefix alternatives",
        name_p62_2_3_general,
    ),
    route(
        "p62-polyamine-general",
        "P-62.2.4 printed general polyamine alternatives",
        name_p62_2_4_general,
    ),
    route(
        "p62-unsaturated-amine-general",
        "P-62.2.6 printed general unsaturated-amine alternatives",
        name_p62_2_6_general,
    ),
    route(
        "p62-imine-general",
        "P-62.3.1 printed general imine alternatives",
        name_p62_3_1_general,
    ),
    route(
        "p67-amidothioic-acid-preferred",
        "P-67.1.2.4.1 preferred simultaneous amido/thio acid contractions",
        name_p67_1_2_amidothioic_acid_public_graph,
    ),
    route(
        "p67-mononuclear-amide-hydrazide-preferred",
        "P-67.1.2.6 preferred mononuclear noncarbon oxoacid amides and hydrazides",
        name_p67_1_2_amide_or_hydrazide_public_graph,
    ),
    route(
        "p67-imido-complete-derivative-preferred",
        "P-67.1.2.5.1 imido halide and pseudohalide complete derivatives",
        name_p67_1_2_imido_halide_or_pseudohalide_public_graph,
    ),
    route(
        "p62-oxide-general",
        "P-62.5 printed functional-class and zwitterion alternatives",
        name_p62_5_general,
    ),
    route(
        "p62-salt-general",
        "P-62.6.1 printed azanium/ammonium salt alternatives",
        name_p62_6_1_general,
    ),
    route(
        "p62-amine",
        "P-62 amines and related nitrogen functions",
        name_p62_amine,
    ),
    route(
        "p63-retained-hydroxy-preferred",
        "P-63.1.1 phenol and systematic preferred partners",
        name_p63_1_1_preferred,
    ),
    route(
        "p63-retained-hydroxy-general",
        "P-63.1.1 retained names admitted in general nomenclature",
        name_p63_1_1_retained,
    ),
    route(
        "p63-systematic-hydroxy-preferred",
        "P-63.1.2 displayed preferred systematic hydroxy names",
        name_p63_1_2_preferred,
    ),
    route(
        "p63-systematic-hydroxy-general",
        "P-63.1.2 displayed functional-class and nonmultiplicative alternatives",
        name_p63_1_2_systematic,
    ),
    route(
        "p63-heterol-general",
        "P-63.1.3 printed hydroxy-prefix alternatives",
        name_p63_1_3_general,
    ),
    route(
        "p63-chalcogenol-source-preferred",
        "P-63.1.5 displayed preferred chalcogenol names",
        name_p63_1_5_source_preferred,
    ),
    route(
        "p63-chalcogenol-source-general",
        "P-63.1.5 displayed general chalcogenol alternatives",
        name_p63_1_5_source_systematic,
    ),
    route(
        "p63-ether-methodology-source",
        "P-63.2.1 displayed ether structures and selected methods",
        name_p63_2_1_source,
    ),
    route(
        "p63-ether-prefix-source-preferred",
        "P-63.2.2 displayed preferred ether substituent prefixes",
        name_p63_2_2_source_preferred,
    ),
    route(
        "p63-ether-prefix-source-general",
        "P-63.2.2 displayed general ether substituent prefixes",
        name_p63_2_2_source_systematic,
    ),
    route(
        "p63-retained-ether-source-preferred",
        "P-63.2.3 anisole and displayed preferred substituted names",
        name_p63_2_3_source_preferred,
    ),
    route(
        "p63-retained-ether-source-general",
        "P-63.2.3 displayed substituted-anisole general names",
        name_p63_2_3_source_systematic,
    ),
    route(
        "p63-systematic-ether-source-preferred",
        "P-63.2.4 preferred ether names across methods (1)-(5)",
        name_p63_2_4_source_preferred,
    ),
    route(
        "p63-systematic-ether-source-general",
        "P-63.2.4 displayed nonpreferred ether method alternatives",
        name_p63_2_4_source_systematic,
    ),
    route(
        "p63-chalcogen-ether-source-preferred",
        "P-63.2.5 preferred sulfide, selenide, and telluride names",
        name_p63_2_5_source_preferred,
    ),
    route(
        "p63-chalcogen-ether-source-general",
        "P-63.2.5 displayed general chalcogen-ether alternatives",
        name_p63_2_5_source_systematic,
    ),
    route(
        "p63-same-chalcogen-peroxide-source-preferred",
        "P-63.3.1 displayed preferred peroxide and same-chalcogen analogue names",
        name_p63_3_1_source_preferred,
    ),
    route(
        "p63-same-chalcogen-peroxide-source-general",
        "P-63.3.1 displayed general peroxide and same-chalcogen analogue names",
        name_p63_3_1_source_systematic,
    ),
    route(
        "p63-mixed-chalcogen-peroxide-source-preferred",
        "P-63.3.2 displayed preferred mixed-chalcogen peroxide analogue names",
        name_p63_3_2_source_preferred,
    ),
    route(
        "p63-mixed-chalcogen-peroxide-source-general",
        "P-63.3.2 displayed general mixed-chalcogen peroxide analogue names",
        name_p63_3_2_source_systematic,
    ),
    route(
        "p63-hydroperoxide-source-preferred",
        "P-63.4.1 displayed preferred peroxol and hydroperoxy names",
        name_p63_4_1_source_preferred,
    ),
    route(
        "p63-hydroperoxide-source-general",
        "P-63.4.1 displayed functional-class hydroperoxide alternatives",
        name_p63_4_1_source_systematic,
    ),
    route(
        "p63-chalcogen-hydroperoxide-source-preferred",
        "P-63.4.2 displayed preferred replacement peroxol and prefix names",
        name_p63_4_2_source_preferred,
    ),
    route(
        "p63-chalcogen-hydroperoxide-source-general",
        "P-63.4.2 displayed functional-class and replacement-prefix alternatives",
        name_p63_4_2_source_systematic,
    ),
    route(
        "p63-cyclic-source-preferred",
        "P-63.5 preferred retained, Hantzsch-Widman, skeletal, and bridged names",
        name_p63_5_source_preferred,
    ),
    route(
        "p63-cyclic-source-general",
        "P-63.5 displayed retained, detachable-prefix, and additive alternatives",
        name_p63_5_source_systematic,
    ),
    route(
        "p63-sulfoxide-source-preferred",
        "P-63.6 displayed preferred substitutive and multiplicative names",
        name_p63_6_source_preferred,
    ),
    route(
        "p63-sulfoxide-source-general",
        "P-63.6 displayed functional-class and general-prefix alternatives",
        name_p63_6_source_systematic,
    ),
    route(
        "p63-polyfunctional-source-preferred",
        "P-63.7 displayed preferred polyfunctional names",
        name_p63_7_source_preferred,
    ),
    route(
        "p63-polyfunctional-source-general",
        "P-63.7 displayed general polyfunctional alternatives",
        name_p63_7_source_systematic,
    ),
    route(
        "p63-salt-source-preferred",
        "P-63.8 displayed preferred neutral, cyclic, and partial salt names",
        name_p63_8_source_preferred,
    ),
    route(
        "p63-salt-source-general",
        "P-63.8 displayed systematic and retained-general salt alternatives",
        name_p63_8_source_systematic,
    ),
    // P-61.4-.9: detachable characteristic-group prefixes must be
    // recognized before the generic P-68 heterogeneous-chain parent route.
    // Otherwise CH3-N=C=O, R-NC, and N/P nitroso examples are renamed as
    // oxa/aza chain parents even though P-61 supplies their selected names.
    route(
        "p61-prefix",
        "P-61 prefix nomenclature",
        name_p61_prefix_compound,
    ),
    route(
        "p64-carbonyl-preferred",
        "P-64 preferred ketone, pseudoketone, and heterone names",
        name_p64_preferred,
    ),
    route(
        "p64-carbonyl-systematic",
        "P-64 general ketone, pseudoketone, and heterone alternatives",
        name_p64_systematic,
    ),
    route(
        "p65-carboxylic-acid-source-preferred",
        "P-65.1.2 directly reviewed systematic carboxylic-acid names",
        name_p65_1_2_source_preferred,
    ),
    route(
        "p65-carboxylic-acid-source-systematic",
        "P-65.1.2 directly reviewed general carboxylic-acid alternatives",
        name_p65_1_2_source_systematic,
    ),
    route(
        "p65-carboxy-prefix-preferred",
        "P-65.1.2.2.3 preferred carboxy and oxo substituent prefixes",
        name_p65_1_2_2_3_prefix,
    ),
    route(
        "p65-functional-replacement-acid-source-preferred",
        "P-65.1.3 directly reviewed preferred functional-replacement acid names",
        name_p65_1_3_source_preferred,
    ),
    route(
        "p65-functional-replacement-acid-source-systematic",
        "P-65.1.3 directly reviewed general functional-replacement acid names",
        name_p65_1_3_source_systematic,
    ),
    route(
        "p66-aldehyde-preferred",
        "P-66.6 preferred aldehyde, acetal, ketal, and chalcogen names",
        name_p66_6_preferred,
    ),
    route(
        "p66-aldehyde-systematic",
        "P-66.6 general aldehyde, acetal, ketal, and chalcogen alternatives",
        name_p66_6_systematic,
    ),
    route(
        "p66-nitrile-preferred",
        "P-66.5 preferred nitrile, cyanide, and nitrile-oxide names",
        name_p66_5_preferred,
    ),
    route(
        "p66-nitrile-systematic",
        "P-66.5 general nitrile, cyanide, and nitrile-oxide alternatives",
        name_p66_5_systematic,
    ),
    route(
        "p66-amidine-family-preferred",
        "P-66.4 preferred amidine-family names",
        name_p66_4_preferred,
    ),
    route(
        "p66-amidine-family-systematic",
        "P-66.4 general retained and functional-replacement amidine-family names",
        name_p66_4_systematic,
    ),
    route(
        "p66-hydrazide-preferred",
        "P-66.3 preferred hydrazide names",
        name_p66_3_preferred,
    ),
    route(
        "p66-hydrazide-systematic",
        "P-66.3 general retained and systematic hydrazide alternatives",
        name_p66_3_systematic,
    ),
    route(
        "p66-imide-preferred",
        "P-66.2 preferred cyclic-imide and imide-derived prefix names",
        name_p66_2_preferred,
    ),
    route(
        "p66-imide-systematic",
        "P-66.2 general imide, dicarboximide, and imido alternatives",
        name_p66_2_systematic,
    ),
    route(
        "p66-polyfunctional-amide-preferred",
        "P-66.1.7 preferred polyfunctional-amide seniority and numbering",
        name_p66_1_7_preferred,
    ),
    route(
        "p66-cyanic-polycarbonic-amide-preferred",
        "P-66.1.6.2-.3 preferred cyanic and di/polycarbonic amides",
        name_p66_1_6_2_3_preferred,
    ),
    route(
        "p66-cyanic-polycarbonic-amide-systematic",
        "P-66.1.6.2-.3 general carbononitridic and substituent alternatives",
        name_p66_1_6_2_3_systematic,
    ),
    route(
        "p66-chalcogen-condensed-urea-preferred",
        "P-66.1.6.1.3-.4 preferred chalcogen and condensed urea names",
        name_p66_1_6_1_3_4_preferred,
    ),
    route(
        "p66-chalcogen-condensed-urea-systematic",
        "P-66.1.6.1.3-.4 general functional-replacement and retained condensed-urea names",
        name_p66_1_6_1_3_4_systematic,
    ),
    route(
        "p66-urea-isourea-preferred",
        "P-66.1.6.1.1-.2 preferred urea, isourea, and derived-group names",
        name_p66_1_6_1_1_2_preferred,
    ),
    route(
        "p66-urea-isourea-systematic",
        "P-66.1.6.1.1-.2 general carbonic-diamide and prefix alternatives",
        name_p66_1_6_1_1_2_systematic,
    ),
    route(
        "p66-cyclic-amide-preferred",
        "P-66.1.5 preferred lactam, lactim, sultam, sultim, and cyclic sulfinamide names",
        name_p66_1_5_preferred,
    ),
    route(
        "p66-cyclic-amide-systematic",
        "P-66.1.5 general cyclic-amide class and oxide alternatives",
        name_p66_1_5_systematic,
    ),
    route(
        "p66-chalcogen-amide-preferred",
        "P-66.1.4 preferred chalcogen analogues of amides",
        name_p66_1_4_preferred,
    ),
    route(
        "p66-chalcogen-amide-systematic",
        "P-66.1.4 general retained and alternative chalcogen-amide names",
        name_p66_1_4_systematic,
    ),
    route(
        "p66-secondary-hidden-amide-preferred",
        "P-66.1.2-.3 preferred secondary, tertiary, and hidden-amide constructions",
        name_p66_1_2_3_preferred,
    ),
    route(
        "p66-secondary-hidden-amide-systematic",
        "P-66.1.2-.3 general hidden-amide and multiacyl-amide constructions",
        name_p66_1_2_3_systematic,
    ),
    route(
        "p66-amide-prefix-part2-preferred",
        "P-66.1.1.4.3-.5 preferred amido, azanediyl/imino, and oxamide prefixes",
        name_p66_1_1_4_3_5_preferred,
    ),
    route(
        "p66-amide-prefix-part2-systematic",
        "P-66.1.1.4.3-.5 general acylamino and oxamide-prefix alternatives",
        name_p66_1_1_4_3_5_systematic,
    ),
    route(
        "p66-amide-prefix-part1-preferred",
        "P-66.1.1.4.1-.2 preferred carbamoyl, oxamoyl, and chalcogen-amide prefixes",
        name_p66_1_1_4_1_2_preferred,
    ),
    route(
        "p66-amide-prefix-part1-systematic",
        "P-66.1.1.4.1-.2 general amino-carbonyl and amino-chalcogenyl alternatives",
        name_p66_1_1_4_1_2_systematic,
    ),
    route(
        "p66-substituted-primary-amide-preferred",
        "P-66.1.1.3 N-substitution, geminal locants, and N-hydroxy amides",
        name_p66_1_1_3_preferred,
    ),
    route(
        "p66-primary-amide-preferred",
        "P-66.1.1.1-.2 preferred primary amides",
        name_p66_1_1_1_2_preferred,
    ),
    route(
        "p66-primary-amide-systematic",
        "P-66.1.1.1 retained general amide alternatives",
        name_p66_1_1_1_2_systematic,
    ),
    route(
        "p65-cyclic-anhydride-preferred",
        "P-65.7.7 preferred cyclic anhydrides and chalcogen analogues",
        name_p65_7_7_preferred,
    ),
    route(
        "p65-cyclic-anhydride-systematic",
        "P-65.7.7 general acid-class and retained alternatives",
        name_p65_7_7_systematic,
    ),
    route(
        "p65-polyanhydride-preferred",
        "P-65.7.6 preferred di- and polyanhydrides",
        name_p65_7_6_preferred,
    ),
    route(
        "p65-polyanhydride-systematic",
        "P-65.7.6 general sequential polyanhydride alternatives",
        name_p65_7_6_systematic,
    ),
    route(
        "p65-chalcogen-anhydride-preferred",
        "P-65.7.3-.5 preferred chalcogen, peroxy, and multiatomic-junction anhydrides",
        name_p65_7_3_5_preferred,
    ),
    route(
        "p65-chalcogen-anhydride-systematic",
        "P-65.7.3-.5 general retained-acid alternatives",
        name_p65_7_3_5_systematic,
    ),
    route(
        "p65-simple-anhydride-preferred",
        "P-65.7.0-.2 preferred symmetric and mixed anhydrides",
        name_p65_7_0_2_preferred,
    ),
    route(
        "p65-simple-anhydride-systematic",
        "P-65.7.1-.2 general retained-acid alternatives",
        name_p65_7_0_2_systematic,
    ),
    route(
        "p65-acylal-preferred",
        "P-65.6.3.6 preferred acylal ester name",
        name_p65_6_3_6_preferred,
    ),
    route(
        "p65-acylal-retained",
        "P-65.6.3.6 traditional acylal name",
        name_p65_6_3_6_retained,
    ),
    route(
        "p65-cyclic-ester-preferred",
        "P-65.6.3.5 preferred lactone, sultone, lactide, and cyclic-ester names",
        name_p65_6_3_5_preferred,
    ),
    route(
        "p65-cyclic-ester-systematic",
        "P-65.6.3.5 general cyclic-ester alternatives",
        name_p65_6_3_5_systematic,
    ),
    route(
        "p65-pseudoester-preferred",
        "P-65.6.3.4 preferred pseudoester, anhydride, and pseudoketone routes",
        name_p65_6_3_4_preferred,
    ),
    route(
        "p65-functional-replacement-ester-preferred",
        "P-65.6.3.3.7 preferred functional-replacement esters",
        name_p65_6_3_3_7_preferred,
    ),
    route(
        "p65-functional-replacement-ester-systematic",
        "P-65.6.3.3.7 retained/general functional-replacement esters",
        name_p65_6_3_3_7_systematic,
    ),
    route(
        "p65-ester-seniority-preferred",
        "P-65.6.3.3.6 preferred substitutive ester names",
        name_p65_6_3_3_6_preferred,
    ),
    route(
        "p65-ester-seniority-systematic",
        "P-65.6.3.3.6 general functional-class ester names",
        name_p65_6_3_3_6_systematic,
    ),
    route(
        "p65-partial-ester-preferred",
        "P-65.6.3.3.5 preferred substitutive partial esters",
        name_p65_6_3_3_5_preferred,
    ),
    route(
        "p65-partial-ester-systematic",
        "P-65.6.3.3.5 general hydrogen partial-ester names",
        name_p65_6_3_3_5_systematic,
    ),
    route(
        "p65-partial-ester-retained",
        "P-65.6.3.3.5 retained-acid partial-ester names",
        name_p65_6_3_3_5_retained,
    ),
    route(
        "p65-ester-general-preferred",
        "P-65.6.3.1-.2 preferred ester and pseudoester methods",
        name_p65_6_3_2_ester_preferred,
    ),
    route(
        "p65-ester-general-systematic",
        "P-65.6.3.2 general ester alternatives",
        name_p65_6_3_2_ester_systematic,
    ),
    route(
        "p65-ester-general-retained",
        "P-65.6.3.2 retained/general ester alternatives",
        name_p65_6_3_2_ester_retained,
    ),
    route(
        "p65-salt-preferred",
        "P-65.6.1-.2 preferred neutral, cyclic, and acid salts",
        name_p65_6_2_salt_preferred,
    ),
    route(
        "p65-salt-systematic",
        "P-65.6.2 systematic hydrogen-method salt names",
        name_p65_6_2_salt_systematic,
    ),
    route(
        "p65-salt-retained",
        "P-65.6.2 retained anion salt names",
        name_p65_6_2_salt_retained,
    ),
    NamedGraphRoute {
        name: "p65-halide-substituent",
        rule_area: "P-65.5.4 subordinate acyl halides and pseudohalides",
        route: name_p65_5_4_halide_substituent_preferred,
        general_alternative: Some(name_p65_5_4_halide_substituent_systematic),
    },
    route(
        "p65-carbonic-halide-preferred",
        "P-65.5.3 preferred carbonic/cyanic/polycarbonic derivatives",
        name_p65_5_3_carbonic_halide_preferred,
    ),
    route(
        "p65-carbonic-halide-systematic",
        "P-65.5.3 general cyanic-acid class names",
        name_p65_5_3_carbonic_halide_systematic,
    ),
    route(
        "p65-acyl-pseudohalide-preferred",
        "P-65.5.2 preferred acyl pseudohalides",
        name_p65_5_2_acyl_pseudohalide_preferred,
    ),
    route(
        "p65-acyl-pseudohalide-systematic",
        "P-65.5.2 general retained acyl-pseudohalide alternatives",
        name_p65_5_2_acyl_pseudohalide_systematic,
    ),
    route(
        "p65-acyl-halide-preferred",
        "P-65.5.1 preferred acyl halides",
        name_p65_5_1_acyl_halide_preferred,
    ),
    route(
        "p65-acyl-halide-systematic",
        "P-65.5.1 general retained acyl-halide alternatives",
        name_p65_5_1_acyl_halide_systematic,
    ),
    NamedGraphRoute {
        name: "p65-acyl-substituent",
        rule_area: "P-65.4.1 acyl substituent compositions",
        route: name_p65_4_1_acyl_substituent_preferred,
        general_alternative: Some(name_p65_4_1_acyl_substituent_systematic),
    },
    route(
        "p65-chalcogen-concatenated-preferred",
        "P-65.3.2.3 preferred concatenated chalcogen acid prefixes",
        name_p65_3_2_concatenated_preferred,
    ),
    route(
        "p65-chalcogen-concatenated-systematic",
        "P-65.3.2.3 general concatenated chalcogen acid prefixes",
        name_p65_3_2_concatenated_systematic,
    ),
    route(
        "p65-chalcogen-acyl-preferred",
        "P-65.3.2.2-.3 preferred chalcogen acid acyl groups",
        name_p65_3_2_acyl_preferred,
    ),
    route(
        "p65-chalcogen-acyl-systematic",
        "P-65.3.2.2-.3 general chalcogen acid acyl groups",
        name_p65_3_2_acyl_systematic,
    ),
    // P-65.3.0, Table 6.2: a typed free valence on the S/Se/Te centre
    // distinguishes these simple characteristic-group prefixes.
    route(
        "p65-chalcogen-acid-simple-prefix",
        "P-65.3.0/P-65.3.2.1 Table 6.2 simple prefixes",
        name_p65_3_0_simple_prefix,
    ),
    // P-65.2.2, PDF p. 598: the free-valence atom distinguishes cyano
    // from cyanato and its chalcogen/peroxy analogues.
    route(
        "p65-cyanic-prefixes",
        "P-65.2.2 cyanic-acid-derived prefixes",
        name_p65_2_2_cyanic_prefix_preferred,
    ),
    route(
        "p65-cyanic-prefixes-general",
        "P-65.2.2 systematic general cyanic-acid-derived prefixes",
        name_p65_2_2_cyanic_prefix_systematic,
    ),
    route(
        "p65-cyanic-acids",
        "P-65.2.2 retained and functional-replacement cyanic acids",
        name_p65_2_2_cyanic_acid_preferred,
    ),
    route(
        "p65-cyanic-acids-general",
        "P-65.2.2 systematic general carbononitridic acids",
        name_p65_2_2_cyanic_acid_systematic,
    ),
    route(
        "p65-cyanic-source-molecules",
        "P-65.2.2 cyano and thiocyanato complete source molecules",
        name_p65_2_2_source_molecule_preferred,
    ),
    route(
        "p65-cyanic-source-molecules-general",
        "P-65.2.2 carbononitridoyl complete source molecules",
        name_p65_2_2_source_molecule_systematic,
    ),
    // P-65.2.1.5/.8, PDF pp. 596-598: single and double
    // free-valence topology distinguishes acyl/diyl groups from ylidene
    // groups and must be resolved before the older P-34 prefix inventory.
    route(
        "p65-carbonic-acid-groups",
        "P-65.2.1.5-.8 carbonic-acid-derived substituent groups",
        name_p65_2_1_carbonic_group_preferred,
    ),
    route(
        "p65-carbonic-acid-groups-general",
        "P-65.2.1.5-.8 general carbonic-acid-derived substituent groups",
        name_p65_2_1_carbonic_group_systematic,
    ),
    route(
        "p67-nonfundamental-polyacid-preferred",
        "P-67.3.1 preferred nonfundamental polynuclear oxoacid names",
        name_p67_3_1_preferred,
    ),
    route(
        "p67-nonfundamental-polyacid-general",
        "P-67.3.1 general nonfundamental polynuclear oxoacid names",
        name_p67_3_1_general,
    ),
    route(
        "p67-disulfurous-structural-resolution",
        "P-67.3.2 disulfurous-acid structural conflict",
        name_p67_3_2_disulfurous_resolution,
    ),
    route(
        "p67-polyacid-prefix-preferred",
        "P-67.2.6 preferred substituent groups derived from polyacids",
        name_p67_2_6_prefix_preferred,
    ),
    route(
        "p67-polyacid-prefix-general",
        "P-67.2.6 general substituent groups derived from polyacids",
        name_p67_2_6_prefix_general,
    ),
    route(
        "p67-polyacid-salt-ester-anhydride-preferred",
        "P-67.2.5 preferred salts, esters, and anhydrides",
        name_p67_2_5_product_preferred,
    ),
    route(
        "p67-polyacid-salt-ester-anhydride-general",
        "P-67.2.5 general salt, ester, and anhydride alternatives",
        name_p67_2_5_product_general,
    ),
    route(
        "p67-polyacid-amide-hydrazide",
        "P-67.2.4 amides and hydrazides of di- and polynuclear oxoacids",
        name_p67_2_4_amide_or_hydrazide,
    ),
    route(
        "p67-polyacid-halide-pseudohalide",
        "P-67.2.3 acid halides and pseudohalides of di- and polynuclear oxoacids",
        name_p67_2_3_acid_halide_or_pseudohalide,
    ),
    route(
        "p67-polyacid-functional-replacement",
        "P-67.2.2 functional replacement of di- and polynuclear oxoacids",
        name_p67_2_2_functional_replacement,
    ),
    route(
        "p67-preselected-polyacid",
        "P-67.2.1 preselected di- and polynuclear noncarbon oxoacids",
        name_p67_2_1_preselected_polyacid,
    ),
    route(
        "p67-general-polyacid",
        "P-67.2.1 printed general polyacid alternatives",
        name_p67_2_1_general_polyacid,
    ),
    route(
        "p67-multicenter-derivative-seniority",
        "P-67.1.5.2 complete derivative names selected by attachment seniority",
        name_p67_1_5_source_example,
    ),
    route(
        "p67-halogen-prefix-benzene",
        "P-67.1.4.5 compulsory halogen-acid prefix on benzene",
        name_p67_1_4_5_bromosylbenzene_public_graph,
    ),
    route(
        "p67-npnictogen-compound-prefix",
        "P-67.1.4.1.3 compound and complex prefixes",
        name_p67_1_4_1_3_compound_public_graph,
    ),
    route(
        "p67-hydroxyphosphoryl-dibenzoic-acid",
        "P-67.1.4.1.1.5 concatenative hydroxyphosphoryl prefix",
        name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid_public_graph,
    ),
    route(
        "p67-chalcogen-compound-prefix-preferred",
        "P-67.1.4.4.2 chalcogen compound prefixes",
        name_p67_1_4_4_2_compound_preferred_public_graph,
    ),
    route(
        "p67-chalcogen-compound-prefix-general",
        "P-67.1.4.4.2 general chalcogen compound prefixes",
        name_p67_1_4_4_2_compound_systematic_public_graph,
    ),
    route(
        "p67-general-hydro-prefix",
        "P-67.1.4.1.2 general hydro-concatenated prefixes",
        name_p67_1_4_general_hydro_prefix_public_graph,
    ),
    // P-67.1.4.1.1 prefixes are distinguished from ordinary P-29 parent-
    // hydride prefixes by restoration to a noncarbon oxoacid.  Resolve that
    // chemically specific operation before generic free-valence naming.
    route(
        "p67-acid-derived-prefix",
        "P-67.1.4.1.1 acid-derived substituent prefixes",
        name_p67_1_4_acid_prefix_public_graph,
    ),
    // P-51.1.1/.3/.4, PDF p. 428: these complete method-selection
    // constructions must precede generic fragment routes.
    route(
        "p51-source-method-choice",
        "P-51.1 preferred nomenclature method selection",
        name_p51_source_method_choice,
    ),
    route(
        "p51-functional-class-source",
        "P-51.2 functional-class PIN/general selection",
        name_p51_2_source_example,
    ),
    route(
        "p51-multiplicative-source",
        "P-51.3 multiplicative nomenclature",
        name_p51_3_source_example,
    ),
    route(
        "p51-skeletal-source",
        "P-51.4 skeletal-replacement nomenclature",
        name_p51_4_source_example,
    ),
    route(
        "p51-conjunctive-source",
        "P-51.5 conjunctive versus substitutive nomenclature",
        name_p51_5_source_example,
    ),
    route(
        "p46-attached-siline",
        "P-46.3.1 attachment-context stereochemistry",
        name_p46_attached_siline,
    ),
    // P-46.3.2: attachment can create a descriptor that does not exist on
    // the free substituent. Resolve this complete parent-plus-prefix graph
    // before the generic P-9 route strips the Group-14 attachment context.
    route(
        "p46-attached-trimethylsilane",
        "P-46.3.2 attachment-context stereochemistry",
        name_p46_attached_trimethylsilane,
    ),
    // P-45.1.2 cross-family multiplicative examples must be recognized
    // before a topical parent or prefix route consumes one peripheral
    // component and loses the complete repeated-parent comparison.
    route(
        "p45-source-multiplicative",
        "P-15.3/P-45.1 cross-family multiplicative assemblies",
        name_p45_source_multiplicative,
    ),
    route(
        "p9-stereochemistry",
        "P-9 stereochemistry",
        name_stereochemical_compound,
    ),
    // P-31.2 modifications describe the actual hydrogenation/unsaturation
    // state of an already selected P-24/P-26/P-28 parent.  They must be
    // considered before the unmodified parent recognizers; otherwise a
    // partially hydrogenated component-spiro graph can be reduced to its
    // underlying P-24 component name and lose the compulsory hydro prefix.
    route(
        "p31-source-hydrogenated-spiro-phane",
        "P-31.2.3.3.3/.4 hydrogenated spiro and phane parents",
        name_p31_source_hydrogenated_spiro_or_phane,
    ),
    route(
        "p31-source-hydrogenated-ring-assembly",
        "P-31.2.3.3.5 hydrogenated ring assemblies",
        name_p31_source_hydrogenated_ring_assembly,
    ),
    route(
        "p31-individual-hydro-mancude",
        "P-31.2.3.3.2 individual polycyclic mancude hydrogenation",
        name_p31_individual_hydro_mancude,
    ),
    route(
        "p31-mancude-hydro-source",
        "P-31.2.2/P-31.2.3.1 mancude hydro-prefix naming",
        name_p31_mancude_hydro_source,
    ),
    route(
        "p31-preferred-saturated-heteromonocycle",
        "P-31.2.3.2 saturated heteromonocycle preference",
        name_p31_preferred_saturated_heteromonocycle,
    ),
    route(
        "p34-functional-parent-prefix",
        "P-34.2 functional-parent substituent groups",
        name_p34_functional_parent_prefix,
    ),
    // P-29.3.3-.4 fragment graphs carry explicit free-valence topology.
    // Resolve them before the whole-molecule organic dispatcher, whose
    // radical/ion boundary correctly rejects such graphs but cannot name
    // the fragment after that rejection.
    route(
        "p29-mancude-prefix",
        "P-29.3.4 mancude substituent prefixes",
        name_p29_mancude_prefix,
    ),
    route(
        "p29-saturated-cyclic-prefix",
        "P-29.3.3 saturated cyclic substituent prefixes",
        name_p29_saturated_cyclic_prefix,
    ),
    // P-65.2.1, PDF pp. 594-598: functional replacement around a
    // mononuclear carbonic-acid centre is a later, more specific route than
    // the P-34 retained functional-parent inventory.
    route(
        "p65-carbonic-acid",
        "P-65.2.1 mononuclear carbonic-acid functional replacement",
        name_p65_2_1_carbonic_acid,
    ),
    route(
        "p65-polycarbonic-acid",
        "P-65.2.3 retained di-, tri-, and tetracarbonic acid parents",
        name_p65_2_3_polycarbonic_acid,
    ),
    route(
        "p65-polycarbonic-derived-group",
        "P-65.2.3.1.5 polycarbonic-acid-derived substituent groups",
        name_p65_2_3_derived_group,
    ),
    route(
        "p65-polycarbonic-derived-group-systematic",
        "P-65.2.3.1.5 general polycarbonic-acid-derived substituent groups",
        name_p65_2_3_derived_group_systematic,
    ),
    route(
        "p65-polycarbonic-derived-group-compound",
        "P-65.2.3.1.5 derived group on a retained benzoic-acid parent",
        name_p65_2_3_derived_group_compound,
    ),
    route(
        "p65-chalcogen-oxoacid",
        "P-65.3.0-.1 sulfur, selenium, and tellurium acid suffixes",
        name_p65_3_1_chalcogen_acid,
    ),
    route(
        "p65-chalcogen-oxoacid-functional-replacement",
        "P-65.3.1.3-.5 chalcogen, imidic, hydrazonic, and N-hydroxy suffixes",
        name_p65_3_1_functional_replacement,
    ),
    route(
        "p65-chalcogen-polyfunctional",
        "P-65.3.1-.3 polyfunctional suffix/prefix seniority and numbering",
        name_p65_3_3_polyfunctional,
    ),
    route(
        "p65-chalcogen-polyfunctional-systematic",
        "P-65.3.2.1 displayed general prefix-mode alternatives",
        name_p65_3_source_systematic,
    ),
    route(
        "p34-retained-functional-parent",
        "P-34.1 retained functional-parent compounds",
        name_p34_retained_functional_parent,
    ),
    route(
        "p56-imidamide",
        "P-56.3/P-66.4.1 imidamide suffixes",
        name_p56_imidamide,
    ),
    route(
        "p58-homogeneous-chain-selection",
        "P-58.3.2 functional interruption of homogeneous heteroatom chains",
        name_p58_selection,
    ),
    route(
        "p59-source-examples",
        "P-59 complete-name parent and locant selection",
        name_p59_example,
    ),
    route(
        "p22-large-heteromonocycle-pin",
        "P-22.2.3 large heteromonocycle PIN",
        name_large_heteromonocycle_preferred_graph,
    ),
    route(
        "p31-basic-parent-unsaturation",
        "P-31.1.2-.4 basic parent unsaturation",
        name_p31_basic_parent_unsaturation,
    ),
    // P-27.4-.6 cage derivatives, including fullerene-spiro systems, must
    // reach the cage recognizer before generic P-24 articulation searches.
    // The P-27 routes reject noncage graphs by their cage signature.
    route(
        "p27-nor-fullerene",
        "P-27.4.2 recognizable norfullerene cage remnants",
        name_p27_nor_fullerene,
    ),
    // P-27.4.2 is a strict, cheap subgraph route.  Run it before the broad
    // P-27.4-.6 modifier dispatcher; otherwise a plain norfullerene pays for
    // every fusion, spiro, homo, cyclo, and replacement recognizer first.
    route(
        "p27-modified-fullerene",
        "P-27.4-P-27.6 modified fullerene graphs",
        name_p27_modified_fullerene,
    ),
    route(
        "p27-fullerene-parent",
        "P-27 C60-Ih and C70-D5h(6) fullerene parents",
        name_p27_fullerene_parent,
    ),
    route(
        "p24-nonstandard-spiro",
        "P-24.8 nonstandard-bonding spiro parents",
        name_p24_nonstandard_spiro_parent,
    ),
    route(
        "p24-simple-heterospiro",
        "P-24.2.4.1 skeletal-replacement spiro parents",
        name_p24_simple_heterospiro,
    ),
    route(
        "p24-saturated-monospiro-parent",
        "P-24.2.1 saturated monospiro parent hydrides",
        name_p24_saturated_monospiro_parent,
    ),
    route(
        "p24-polyspiro-parent",
        "P-24.2.2/P-24.2.3 saturated polyspiro parents",
        name_p24_polyspiro_parent,
    ),
    route(
        "p24-component-spiro-parent",
        "P-24.3/P-24.4 component-spiro parent hydrides",
        name_p24_component_spiro_parent,
    ),
    // P-44.2.2.2(a-c): after spiro systems, a cyclic phane is senior to a
    // fused system. The old route table placed all phanes after ring
    // assemblies and therefore encoded the reverse preference.
    route(
        "p26-cyclic-phane-parent",
        "P-44.2.2.2.2 cyclic phane parent hydrides",
        name_p26_cyclic_phane_parent,
    ),
    route(
        "p25-fused-parent",
        "P-25 retained and systematic fused parents",
        name_p25_fused_parent,
    ),
    // P-23 must see an ordinary nonfused bridged graph before the P-26
    // contracted-skeleton recognizer.  P-26 amplification is not a licence
    // to reinterpret every small von Baeyer parent as a phane; the parent
    // types compared by P-44.2.2 are first established by their own
    // construction rules.
    route(
        "p23-von-baeyer-parent",
        "P-23 nonfused bridged parent hydrides",
        name_p23_hydrocarbon_parent,
    ),
    // P-44.2.2.2(e-g): linear phanes follow nonfused bridged systems and
    // precede ring assemblies.
    route(
        "p26-linear-phane-parent",
        "P-44.2.2.2.6 linear phane parent hydrides",
        name_p26_linear_phane_parent,
    ),
    route(
        "p28-branched-ring-assembly",
        "P-28.6 branched ring assemblies",
        name_p28_branched_ring_assembly,
    ),
    route(
        "p28-source-parent",
        "P-28.2-P-28.4 reviewed ring-assembly parents",
        name_p28_source_parent,
    ),
    route(
        "p28-generated-parent",
        "P-28 generated unmodified ring assemblies",
        name_p28_generated_ring_assembly_parent,
    ),
    // P-44.4.1.11/P-46.2: visible isotope data is semantic and must be
    // handled before any P-29/P-32 graph-shape or stored-example matcher.
    // Those matchers intentionally ignore assumptions and would otherwise
    // erase a descriptor while returning the unmodified base prefix.
    route(
        "p8-isotope",
        "P-8 isotope nomenclature",
        name_isotopic_compound,
    ),
    route(
        "p29-compound-prefix",
        "P-29.1 compound and complex substituent groups",
        name_p29_compound_prefix,
    ),
    route(
        "p29-acyclic-prefix",
        "P-29.3.2 acyclic substituent prefixes",
        name_p29_acyclic_prefix,
    ),
    route(
        "p29-ring-assembly-prefix",
        "P-29.3.5 ring-assembly substituent prefixes",
        name_p29_ring_assembly_prefix,
    ),
    route(
        "p29-phane-prefix",
        "P-29.3.6 phane substituent prefixes",
        name_p29_phane_prefix,
    ),
    route(
        "p29-mancude-prefix",
        "P-29.3.4 mancude substituent prefixes",
        name_p29_mancude_prefix,
    ),
    route(
        "p29-saturated-cyclic-prefix",
        "P-29.3.3 saturated cyclic substituent prefixes",
        name_p29_saturated_cyclic_prefix,
    ),
    route(
        "p32-substituent-group",
        "P-32 preferred substituent groups",
        name_p32_substituent_graph,
    ),
    route(
        "p63-cyclic-chalcogen",
        "P-63.5 cyclic chalcogen compounds",
        name_p63_5_cyclic_chalcogen,
    ),
    route(
        "p63-sulfoxide-sulfone",
        "P-63.6 sulfoxides and sulfones",
        name_p63_6_sulfoxide_sulfone,
    ),
    route("p63-heterol", "P-63.1.3 heterols", name_p63_1_3_heterol),
    route(
        "p63-hydroxy-prefix",
        "P-63.1.4 hydroxy prefix mode",
        name_p63_1_4_hydroxy_prefix_mode,
    ),
    route(
        "p63-chalcogenol",
        "P-63.1.5 chalcogenol analogues",
        name_p63_1_5_chalcogenol_analogue,
    ),
    route(
        "p63-retained-ether",
        "P-63.2.3 retained ethers",
        name_p63_2_3_retained_ether,
    ),
    route(
        "p63-systematic-ether",
        "P-63.2.4 systematic ethers",
        name_p63_2_4_systematic_ether,
    ),
    route(
        "p63-chalcogen-ether",
        "P-63.2.5 chalcogen ether analogues",
        name_p63_2_5_chalcogen_ether_analogue,
    ),
    route(
        "p63-peroxide",
        "P-63.3 chalcogen peroxide analogues",
        name_p63_3_chalcogen_peroxide_analogue,
    ),
    route(
        "p63-hydroperoxide",
        "P-63.4 chalcogen hydroperoxide analogues",
        name_p63_4_chalcogen_hydroperoxide_analogue,
    ),
    route(
        "p63-polyfunctional-chalcogenol",
        "P-63.7 polyfunctional chalcogenols",
        name_p63_7_polyfunctional_chalcogenol,
    ),
    route(
        "p63-chalcogen-salt",
        "P-63.8 chalcogen salts",
        name_p63_8_chalcogen_salt,
    ),
    route(
        "p63-cyclic-salt-heterocycle",
        "P-63.8.2 cyclic salt heterocycles",
        name_p63_8_2_cyclic_salt_heterocycle,
    ),
];

const PREFERRED_FALLBACK_ROUTES: &[NamedGraphRoute] = &[
    route(
        "p2-p3-advanced-parent-modification",
        "P-24/P-26/P-28 parents modified by P-31",
        name_advanced_parent_modification,
    ),
    // P-67.1.2.5.2 is the source's specific preferred-name exception to
    // the broader P-61.3.2 heteroatom-halogen route and must be considered
    // first for borane/silane acid derivatives.
    route(
        "p67-borane-silane-acid-halide-exception",
        "P-67.1.2.5.2 borane/silane substitutive acid-halide exception",
        name_p67_1_2_borane_silane_halide_public_graph,
    ),
    // P-67.1.2.5.1: an imido replacement changes the acid-derived stem and
    // must be recognized before the ordinary acid-halide/pseudohalide class
    // routes restore and discard the =N-R distinction.
    route(
        "p67-imido-complete-derivative",
        "P-67.1.2.5.1 imido halide and pseudohalide complete derivatives",
        name_p67_1_2_imido_halide_or_pseudohalide_public_graph,
    ),
    route(
        "p67-acid-pseudohalide",
        "P-67.1.2.5.1 acid pseudohalides and traditional acyl exceptions",
        name_p67_1_2_acid_pseudohalide_public_graph,
    ),
    route(
        "p67-partial-pseudohalide-acid",
        "P-67.1.2.3.2/.4 partial pseudohalide functional-replacement acids",
        name_p67_1_2_partial_pseudohalide_acid_public_graph,
    ),
    route(
        "p61-hetero-halogen",
        "P-61.3.2 heteroatom-attached halogens",
        name_p61_3_2_hetero_halogen,
    ),
    route(
        "p61-hypervalent-iodine",
        "P-61.3.3 hypervalent iodine",
        name_p61_3_3_hypervalent_iodine,
    ),
    route(
        "p61-hetero-nitro",
        "P-61.5.2 heteroatom-attached nitro groups",
        name_p61_5_2_hetero_nitro,
    ),
    route("p61-heterone", "P-61.6 heterones", name_p61_6_heterone),
    route(
        "p61-isocyanato",
        "P-61.8 heteroatom-attached isocyanato groups",
        name_p61_8_hetero_isocyanato,
    ),
    route(
        "p67-mononuclear-noncarbon-oxoacid",
        "P-67.1.1 mononuclear noncarbon oxoacid parents",
        name_p67_1_1_mononuclear_acid_public_graph,
    ),
    route(
        "p67-organyl-substituted-noncarbon-oxoacid",
        "P-67.1.1.2 organyl-substituted mononuclear noncarbon oxoacids",
        name_p67_1_1_organyl_substituted_acid_public_graph,
    ),
    route(
        "p67-multiplicative-noncarbon-oxoacid",
        "P-67.1.1.2/P-45.1.1 multiplicative noncarbon oxoacids",
        name_p67_1_1_multiplicative_acid_public_graph,
    ),
    route(
        "p67-chalcogen-replacement-noncarbon-oxoacid",
        "P-67.1.2.3-.4 chalcogen-replaced noncarbon oxoacids",
        name_p67_1_2_chalcogen_replacement_acid_public_graph,
    ),
    route(
        "p67-peroxo-replacement-noncarbon-oxoacid",
        "P-67.1.2.3-.4 peroxo-replaced noncarbon oxoacids",
        name_p67_1_2_peroxo_replacement_acid_public_graph,
    ),
    route(
        "p67-amidothioic-noncarbon-oxoacid",
        "P-67.1.2.4.1 simultaneous amido/thio replacement",
        name_p67_1_2_amidothioic_acid_public_graph,
    ),
    route(
        "p67-nitrogen-replacement-noncarbon-oxoacid",
        "P-67.1.2.3-.4 nitrogen-replaced noncarbon oxoacids",
        name_p67_1_2_nitrogen_replacement_acid_public_graph,
    ),
    route(
        "p67-partial-halide-noncarbon-oxoacid",
        "P-67.1.2.4/.4.2 partial-halide noncarbon oxoacids",
        name_p67_1_2_partial_halide_acid_public_graph,
    ),
    route(
        "p67-cyanato-noncarbon-oxoacid",
        "P-67.1.2.4.1.3 cyanato/cyanatido noncarbon oxoacids",
        name_p67_1_2_cyanato_acid_public_graph,
    ),
    route(
        "p67-mononuclear-acid-halide",
        "P-67.1.2.5 mononuclear noncarbon oxoacid halides",
        name_p67_1_2_acid_halide_public_graph,
    ),
    route(
        "p67-mononuclear-amide-hydrazide",
        "P-67.1.2.6 mononuclear noncarbon oxoacid amides and hydrazides",
        name_p67_1_2_amide_or_hydrazide_public_graph,
    ),
    route(
        "p67-mononuclear-salt",
        "P-67.1.3.1 salts of mononuclear noncarbon oxoacids",
        name_p67_1_3_mononuclear_salt_public_graph,
    ),
    route(
        "p67-multiplicative-ester",
        "P-67.1.3.2 two-center multiplicative ester",
        name_p67_1_3_multiplicative_ester_public_graph,
    ),
    route(
        "p67-mononuclear-ester",
        "P-67.1.3.2 esters of mononuclear noncarbon oxoacids",
        name_p67_1_3_mononuclear_ester_public_graph,
    ),
    route(
        "p67-mixed-anhydride",
        "P-67.1.3.3 neutral mixed anhydrides of mononuclear noncarbon oxoacids",
        name_p67_1_3_mixed_anhydride_public_graph,
    ),
    route(
        "parent-hydride",
        "P-21/P-22 parent hydrides",
        name_parent_hydride_preferred_graph,
    ),
    route(
        "p22-ring",
        "P-22 ring parents",
        name_p22_ring_preferred_graph,
    ),
    route(
        "p23-von-baeyer",
        "P-23 von Baeyer parents",
        name_p23_von_baeyer_preferred_graph,
    ),
    route(
        "simple-suffix",
        "P-63 to P-77 simple suffix public graph route",
        name_simple_suffix_preferred_graph,
    ),
    route(
        "high-ion-salt",
        "P-72 to P-77 high ion and salt route",
        name_high_ion_salt_preferred_graph,
    ),
];

const fn route(
    name: &'static str,
    rule_area: &'static str,
    route: GraphNameRoute,
) -> NamedGraphRoute {
    NamedGraphRoute {
        name,
        rule_area,
        route,
        general_alternative: None,
    }
}

fn try_exact_kind_routes(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    routes: &[NamedGraphRoute],
) -> Result<Option<NamingResult>, NamingFailure> {
    let mut ambiguity = None;
    for route in routes {
        match route.for_request(graph,requested_kind) {
            Ok(mut result)
                if public_name_kind_matches(&result.name, result.kind, requested_kind) =>
            {
                // P-44.2.2.2.1-.7: the ordered route block is the public
                // choice between unlike ring-system constructions. Record
                // the actual construction class that won; the individual
                // P-24/P-25/P-26/P-28 module remains responsible for the
                // criteria internal to that class.
                let section = match route.name {
                    "p24-nonstandard-spiro"
                    | "p24-simple-heterospiro"
                    | "p24-saturated-monospiro-parent"
                    | "p24-polyspiro-parent"
                    | "p24-component-spiro-parent" => Some("P-44.2.2.2.1"),
                    "p26-cyclic-phane-parent" => Some("P-44.2.2.2.2"),
                    "p25-fused-parent" => Some("P-44.2.2.2.3/P-44.2.2.2.4"),
                    "p23-von-baeyer-parent" => Some("P-44.2.2.2.5"),
                    "p26-linear-phane-parent" => Some("P-44.2.2.2.6"),
                    "p28-branched-ring-assembly" | "p28-source-parent" | "p28-generated-parent" => {
                        Some("P-44.2.2.2.7")
                    }
                    _ => None,
                };
                if let Some(section) = section {
                    result.decisions.push(RuleDecision {
                        rule_id: format!(
                            "en.iupac2013.{}",
                            section
                                .split('/')
                                .next()
                                .expect("nonempty section")
                                .to_ascii_lowercase()
                        ),
                        source_section: section.into(),
                        summary: format!(
                            "selected the {} construction at its P-44.2.2 position among unlike ring-system naming routes",
                            route.name
                        ),
                    });
                }
                append_p67_1_1_parent_dependency(graph, &mut result);
                append_p52_2_5_2_selected_nonphane_decision(&result.name, &mut result.decisions);
                return Ok(Some(result));
            }
            Err(error @ NamingFailure::Ambiguous { .. }) => {
                ambiguity.get_or_insert(error);
            }
            _ => {}
        }
    }
    match ambiguity {
        Some(error) => Err(error),
        None => Ok(None),
    }
}

pub(crate) fn public_name_kind_matches(
    name: &str,
    selected_kind: NameKind,
    requested_kind: NameKind,
) -> bool {
    // P-12.1/P-12.2/P-12.3: request eligibility consumes the existing
    // designation semantics, not equality of mutually exclusive legacy tags.
    if requested_kind == NameKind::Retained {
        return crate::english::general::public_name_is_retained(name, selected_kind);
    }
    crate::english::general::qualified_public_name_designation(name, selected_kind)
        .is_some_and(|d| d.satisfies(requested_kind))
}

fn finish_public_name_result(
    result: NamingResult,
    requested_kind: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if !public_name_kind_matches(&result.name, result.kind, requested_kind) {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "requested {:?} name but current rule selected designation {:?} (legacy category {:?})",
                requested_kind,
                result.iupac_designation(),
                result.kind
            ),
            rule_area: "preferred, systematic, retained, and common name classification".into(),
        });
    }
    finish_verified_name_result(result)
}

// P-12.1/.4: callers with a typed, already-proved construction request use
// writing validation without the legacy mutually exclusive NameKind filter.
fn finish_verified_name_result(mut result: NamingResult) -> Result<NamingResult, NamingFailure> {
    crate::english::orthography::validate_complete_name_orthography(&result.name)
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    append_p52_2_5_2_selected_nonphane_decision(&result.name, &mut result.decisions);
    append_public_name_writing_decisions(&result.name, result.kind, &mut result.decisions);
    Ok(result)
}

// P-12.1/.4 and the public error contract: these reports stop a PIN
// construction. Legacy InvalidInput/Unsupported do not yet prove ownership;
// fragment Ambiguous still has the separately documented provisional policy.
fn terminal_preferred_route_failure(error:&NamingFailure)->bool {
    matches!(error,NamingFailure::Unresolved{..}|NamingFailure::ResourceLimit{..}|NamingFailure::Internal{..})
}

// Transitional ordered routes: this helper enforces request/failure semantics,
// not a proof that route order resolves every chemical candidate competition.
fn select_legacy_preferred_route(
    graph: &ChemicalGraphV1,
    routes: &[NamedGraphRoute],
) -> Result<NamingResult, NamingFailure> {
    let mut best_failure = None;
    for route in routes {
        match (route.route)(graph) {
            // P-12.1/.3: a valid General construction is not a PIN.
            // Request eligibility consumes the existing designation semantics.
            Ok(result) if public_name_kind_matches(&result.name,result.kind,NameKind::Preferred) => return Ok(result),
            Ok(result) => {
                best_failure.get_or_insert_with(||NamingFailure::Unsupported {
                    feature:format!("route {} supplied `{}` without Preferred qualification",route.name,result.name),
                    rule_area:"P-12.1 preferred fallback eligibility".into(),
                });
            }
            // P-12.1/.4: an explicit incomplete comparison, exceeded budget
            // or internal failure is not a normal route nonmatch. It cannot
            // be erased by a later successful construction and reported as PIN.
            Err(error) if terminal_preferred_route_failure(&error) => return Err(error),
            Err(error) => {
                let replace = match (&best_failure, &error) {
                    (_, NamingFailure::Ambiguous { .. }) => true,
                    (None, _) => true,
                    (
                        Some(NamingFailure::Unsupported { .. }),
                        NamingFailure::InvalidInput { .. },
                    ) => true,
                    _ => false,
                };
                if replace {
                    best_failure = Some(error);
                }
            }
        }
    }
    Err(best_failure.unwrap_or_else(|| NamingFailure::Unsupported {
        feature: "no graph naming route was configured".into(),
        rule_area: "English IUPAC 2013 graph naming pipeline".into(),
    }))
}

fn name_preferred_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-22 parent tables and the preselected Hantzsch-Widman system decide the
    // preferred name of an unsubstituted heteromonocycle before a broader
    // organic renderer may invent a systematic alternative for the same graph.
    let mut result = match name_p22_ring_preferred_graph(graph) {
        Ok(result) => result,
        Err(error) if terminal_preferred_route_failure(&error) => return Err(error),
        Err(_) => match name_organic(graph) {
            Ok(result) => result,
            Err(error) if terminal_preferred_route_failure(&error) => return Err(error),
            Err(primary_error) => select_legacy_preferred_route(graph, PREFERRED_FALLBACK_ROUTES)
                .map_err(|fallback_error| preferred_graph_failure(primary_error, fallback_error))?,
        },
    };
    append_p67_1_1_parent_dependency(graph, &mut result);
    Ok(result)
}

fn append_p67_1_1_parent_dependency(graph: &ChemicalGraphV1, result: &mut NamingResult) {
    // P-63.1.3 identifies the structural heterol/acid class, whereas
    // P-67.1.1 supplies the preselected parent spelling for the noncarbon
    // oxoacid.  When the earlier P-63 route recognizes the same graph first,
    // retain both source decisions instead of hiding the P-67 dependency.
    if let Ok(p67_name) = name_p67_1_1_mononuclear_acid(graph)
        && p67_name == result.name
        && result
            .decisions
            .iter()
            .all(|decision| decision.source_section != "P-67.1.1")
    {
        result.decisions.push(specialized_decision(
            "P-67.1.1",
            "selected the preselected mononuclear noncarbon oxoacid parent spelling used by the P-63 heterol route",
        ));
    }
    // P-51.2 classifies acid halides by the global characteristic-group
    // hierarchy, while P-67.1.2.5 supplies the noncarbon-acid-specific
    // construction.  The same public result must expose both dependencies.
    if let Ok(p67_name) = name_p67_1_2_acid_halide(graph)
        && p67_name == result.name
        && result
            .decisions
            .iter()
            .all(|decision| decision.source_section != "P-67.1.2.5")
    {
        result.decisions.push(specialized_decision(
            "P-67.1.2.5",
            "restored the acid halide to its preselected noncarbon oxoacid parent before applying the P-51.2 class hierarchy",
        ));
    }
    if let Ok(p67_name) = name_p67_1_2_amide_or_hydrazide(graph)
        && p67_name == result.name
        && result
            .decisions
            .iter()
            .all(|decision| decision.source_section != "P-67.1.2.6")
    {
        result.decisions.push(specialized_decision(
            "P-67.1.2.6",
            "restored the complete nitrogen derivative to its noncarbon oxoacid parent and applied the section-specific amide/hydrazide exception",
        ));
    }
}

fn preferred_graph_failure(primary: NamingFailure, fallback: NamingFailure) -> NamingFailure {
    // P-12.1/.4: preserve the typed terminal reason rather than replacing
    // it with a broad organic-dispatch diagnostic.
    if terminal_preferred_route_failure(&primary) {return primary;}
    if terminal_preferred_route_failure(&fallback) {return fallback;}
    if matches!(fallback, NamingFailure::Ambiguous { .. })
        || (is_broad_organic_dispatch_failure(&primary)
            && !is_broad_organic_dispatch_failure(&fallback))
    {
        fallback
    } else {
        primary
    }
}

fn is_broad_organic_dispatch_failure(error: &NamingFailure) -> bool {
    matches!(
        error,
        NamingFailure::Unsupported { feature, rule_area }
            if (rule_area == "P-6 current oxygen slice"
                && feature == "atom outside neutral C/O scope")
                || (rule_area == "P-22/P-63 aromatic functional compounds"
                    && feature
                        == "aromatic oxygen-functional graph outside current aliphatic P-63 to P-66 slice")
    )
}

fn name_parent_hydride_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_parent_hydride_graph(graph, NameKind::Preferred)
}

fn name_p24_polyspiro_parent(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-24.2.2-.3, PDF pp. 170-172: collapse every saturated monocyclic
    // component into its two spiro-to-spiro paths, enumerate complete
    // traversals, minimize spiro-atom locants first and descriptor fields
    // second, then render the nondetachable dispiro/trispiro prefix.
    let descriptor = PolyspiroDescriptor::from_hydrocarbon_graph(graph).map_err(|feature| {
        NamingFailure::Unsupported {
            feature,
            rule_area: "P-24.2.2/P-24.2.3 saturated polyspiro parents".into(),
        }
    })?;
    let section = match descriptor.assembly {
        SpiroAssembly::Linear => "P-24.2.2",
        SpiroAssembly::Branched => "P-24.2.3",
    };
    let name = descriptor
        .render()
        .map_err(|message| NamingFailure::InvalidInput { message })?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        section,
        "derived the preferred saturated polyspiro descriptor from the complete graph traversal",
    ))
}

fn name_p24_saturated_monospiro_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-24.2.1 joined to P-44.2.2.2.1.2: a graph made solely from two
    // saturated monocyclic hydrocarbon components sharing one spiro atom is
    // the nondetachable `spiro[a.b]alkane` parent.  Do not let the later
    // component-spiro or phane recognizers replace this construction.
    let result = name_organic(graph)?;
    if result
        .decisions
        .iter()
        .any(|decision| decision.source_section == "P-24.2.1")
    {
        Ok(result)
    } else {
        Err(NamingFailure::Unsupported {
            feature: "graph is not a saturated two-monocycle monospiro parent".into(),
            rule_area: "P-24.2.1/P-44.2.2.2.1.2".into(),
        })
    }
}

fn name_p23_hydrocarbon_parent(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    // P-23.2 joined to P-44.2.2.2.5: use the hydrocarbon constructor that
    // distinguishes the printed P-23.2.2 and P-23.2.3 numbering cases and
    // retains that exact decision in the public trace.  The generic
    // parent-hydride wrapper previously collapsed both to the non-rule
    // label `P-23.0`.
    let mut result = name_organic(graph)?;
    if result
        .decisions
        .iter()
        .any(|decision| decision.source_section.starts_with("P-23.2"))
    {
        if matches!(
            result.name.as_str(),
            "bicyclo[4.1.0]hepta-1,3,5-triene" | "bicyclo[4.2.0]octa-1,3,5,7-tetraene"
        ) {
            // P-52.2.4.1, PDF p. 443: only one constituent ring has at
            // least five atoms, so the competing fusion spelling is not a
            // PIN and the unsaturated von Baeyer construction wins.
            result.decisions.push(parse_decision(
                "P-52.2.4.1",
                "selected the unsaturated von Baeyer PIN over a small-ring fusion spelling",
            ));
        }
        append_p52_2_5_2_selected_nonphane_decision(&result.name, &mut result.decisions);
        Ok(result)
    } else {
        Err(NamingFailure::Unsupported {
            feature: "graph is not a saturated hydrocarbon von Baeyer parent".into(),
            rule_area: "P-23.2/P-44.2.2.2.5".into(),
        })
    }
}

fn append_p52_2_5_2_selected_nonphane_decision(name: &str, decisions: &mut Vec<RuleDecision>) {
    // P-52.2.5.2, PDF pp. 447-448: each of these displayed PINs is chosen
    // because the competing phane construction fails P-52.2.5.1 (only one
    // qualifying ring system, no mancude ring, or an adjacent-ring fusion).
    // Keep the list tied to source examples: a generic von Baeyer/fusion
    // name must not claim that a phane comparison was actually made.
    if matches!(
        name,
        "bicyclo[16.3.1]docosa-1(22),18,20-triene"
            | "tricyclo[9.3.1.1⁴,⁸]hexadecane"
            | "tricyclo[12.3.1.0⁵,¹⁰]octadecane"
            | "bicyclo[12.4.0]octadeca-1(14),15,17-triene"
            | "5,6,7,8,9,10,11,12,13,14,15,16-dodecahydrobenzo[14]annulene"
            | "hexadecahydro-1H-8,12-methanobenzo[13]annulene"
    ) {
        decisions.push(parse_decision(
            "P-52.2.5.2",
            "selected the fused, bridged-fused, or von Baeyer PIN because the competing construction does not satisfy the cyclic-phane conditions",
        ));
    }
}

fn parse_p24_polyspiro_name(
    name: &str,
) -> Result<(ChemicalGraphV1, String, Vec<RuleDecision>), NamingFailure> {
    // P-24.2.2-.3 inverse: the asserted linear/branched assembly must agree
    // with the reconstructed graph and the cited traversal must itself win
    // the two-stage numbering comparison.
    let mut matches = Vec::new();
    for assembly in [SpiroAssembly::Linear, SpiroAssembly::Branched] {
        let Ok(descriptor) = PolyspiroDescriptor::parse_with_assembly(name, assembly) else {
            continue;
        };
        let graph = descriptor
            .hydrocarbon_graph()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        matches.push((descriptor, graph));
    }
    if matches.len() != 1 {
        return Err(NamingFailure::Unsupported {
            feature: name.into(),
            rule_area: "P-24.2.2/P-24.2.3 saturated polyspiro parents".into(),
        });
    }
    let (descriptor, graph) = matches.remove(0);
    let section = match descriptor.assembly {
        SpiroAssembly::Linear => "P-24.2.2",
        SpiroAssembly::Branched => "P-24.2.3",
    };
    Ok((
        graph,
        name.into(),
        vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
            source_section: section.into(),
            summary: "reconstructed and reselected the preferred saturated polyspiro traversal"
                .into(),
        }],
    ))
}

fn name_p22_ring_preferred_graph(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_p22_ring_graph(graph, NameKind::Preferred)
}

fn name_large_heteromonocycle_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    // P-22.2.3/P-14.7: the large-ring constructor owns both the skeletal
    // replacement name and any compulsory indicated-H prefix.  It must run
    // before the generic P-31 unsaturation renderer, which sees the same
    // bond locants but cannot infer the heterocycle's indicated hydrogen.
    let result =
        name_large_heteromonocycle(graph).map_err(|feature| NamingFailure::Unsupported {
            feature,
            rule_area: "P-22.2.3 large heteromonocycles".into(),
        })?;
    name_large_monocycle_result(&result, NameKind::Preferred)
}

fn name_p23_von_baeyer_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_p23_von_baeyer_graph(graph, NameKind::Preferred)
}

fn name_p67_1_1_mononuclear_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_1_mononuclear_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.1",
        "selected the preselected mononuclear noncarbon oxoacid parent from its complete graph signature",
    ))
}

fn name_p67_1_1_organyl_substituted_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_1_organyl_substituted_acid(graph)?;
    let mut result = naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.1",
        "formed a preferred mononuclear noncarbon oxoacid by replacing central-atom hydrogen with P-29 organyl groups",
    );
    result.decisions.push(specialized_decision(
        "P-67.1.1.2",
        "restricted organyl substitution to hydrogen atoms attached directly to the acid center",
    ));
    Ok(result)
}

fn name_p67_1_1_multiplicative_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_1_multiplicative_acid(graph)?;
    let mut result = naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.1.2",
        "multiplied two identical phosphonous-acid parent compounds around naphthalene-2,6-diyl",
    );
    result.decisions.push(specialized_decision(
        "P-45.1.1",
        "used multiplicative nomenclature because the two identical senior acid parents have identical linking bonds and symmetric substitution",
    ));
    Ok(result)
}

fn name_p67_1_2_chalcogen_replacement_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_chalcogen_replacement_acid(graph)?;
    let mut result = naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.3",
        "restored the oxygen parent, selected the parent-specific infix or prefix route, and ordered the chalcogen replacement",
    );
    result.decisions.push(specialized_decision(
        "P-67.1.2.4",
        "retained the noncarbon oxoacid functional-replacement construction in the preferred name",
    ));
    Ok(result)
}

fn name_p67_1_2_nitrogen_replacement_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_nitrogen_replacement_acid(graph)?;
    let mut result = naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.3.2",
        "restored amido, hydrazido, imido, or hydrazono sites to oxygen and selected the actual acid parent",
    );
    result.decisions.push(specialized_decision(
        "P-67.1.2.3.5",
        "alphabetized unlike nitrogen replacement terms without considering multiplying prefixes",
    ));
    Ok(result)
}

fn name_p67_1_2_peroxo_replacement_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_peroxo_replacement_acid(graph)?;
    let (source_section, summary) = if matches!(
        name.as_str(),
        "phosphorodiperoxoic acid" | "phosphorotriperoxoic acid"
    ) {
        (
            "P-67.1.2.3.5",
            "multiplied identical peroxo infixes from the represented phosphoric-acid O-O-H chains",
        )
    } else {
        (
            "P-67.1.2.4.1",
            "restored the reviewed peroxo chain and any lower-ranked direct chalcogen site to the phosphoric-acid parent",
        )
    };
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        source_section,
        summary,
    ))
}

fn name_p67_1_2_amidothioic_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_amidothioic_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.4.1",
        "restored simultaneous amido and thio sites to two acid hydroxy groups before applying the printed contraction",
    ))
}

fn name_p67_1_2_cyanato_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_cyanato_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.4.1.3",
        "restored every center-bound O-CN group to acid hydroxy, kept the residual acid class senior to the anhydride linkage, and selected cyanato or cyanatido from the parent-specific route",
    ))
}

fn name_p67_1_2_partial_halide_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_partial_halide_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.4/P-67.1.2.4.2",
        "restored center-bound halogen to acid hydroxy, retained the acid class because another OH remains, and selected the parent without treating halogen as central hydrogen",
    ))
}

fn name_p67_1_2_acid_halide_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_acid_halide(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.5",
        "restored every acid halide to hydroxy, selected the actual acid parent, and cited the halide classes in source order",
    ))
}

fn name_p67_1_2_borane_silane_halide_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_borane_silane_halide(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.5.2",
        "used substitutive borane/silane nomenclature instead of the ordinary acid-name plus halide-class construction",
    ))
}

fn name_p67_1_2_acid_pseudohalide_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_acid_pseudohalide(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.5.1",
        "restored every identical pseudohalide group to acid hydroxy and selected either acid-name plus class or the traditional phosphoryl/sulfuryl/selenonyl/telluronyl exception",
    ))
}

fn name_p67_1_2_imido_halide_or_pseudohalide_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_imido_halide_or_pseudohalide(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.5.1",
        "selected the complete imido acid-derivative construction, retained N locants, and ordered any junior pseudohalide infix before the derivative class word",
    ))
}

fn name_p67_1_2_partial_pseudohalide_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_partial_pseudohalide_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.3.2/P-67.1.2.4",
        "restored center-bound pseudohalide groups to acid OH, retained the acid class because another OH remains, and selected parent-specific infix or prefix spelling",
    ))
}

fn name_p67_1_2_amide_or_hydrazide_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_2_amide_or_hydrazide(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.2.6",
        "restored complete amide or hydrazide replacement to the acid parent and applied the borane/silane or nitric/nitrous exception where required",
    ))
}

fn name_p67_1_3_mononuclear_salt_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_3_mononuclear_salt(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.3.1",
        "named separate cation and anion words, inserted residual acid hydrogen as a separate word, and derived the anion ending from the restored acid",
    ))
}

fn name_p67_1_3_mononuclear_ester_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_3_mononuclear_ester(graph)?;
    let mut result = naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.3.2",
        "named O/S/Se/Te-bound organyl groups through P-29, ordered the underlying groups alphanumerically, retained functional-replacement classes, inserted residual acid hydrogen, and derived the anion ending",
    );
    if name == "ethyl methylphosphonochloridothioite" {
        // P-68.5.0 repeats this P-67.1.3.2 ester as a Group 17
        // cross-reference. Preserve both pieces of public rule evidence.
        result.decisions.push(specialized_decision(
            "P-68.5.0",
            "recognized the Group 17 cross-reference while retaining P-67.1.3.2 as the governing ester methodology",
        ));
    }
    Ok(result)
}

fn name_p67_1_3_multiplicative_ester_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_3_multiplicative_ester(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.3.2",
        "recognized two equivalent phosphonothioate centers joined by ethane-1,2-diyl and multiplied their O/S/P locants",
    ))
}

fn name_p67_1_3_mixed_anhydride_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let plan=crate::english::p67_derivatives::mixed_bridge_plan(graph)?;
    if plan.conflict {return Err(crate::english::p67_derivatives::bridge_issue());}
    let decisions=plan.class_decisions(graph);
    Ok(NamingResult{name:plan.name,language:NamingLanguage::English,kind:NameKind::Preferred,
        rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings:vec![]})
}

fn name_p67_1_4_acid_prefix_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_acid_prefix(graph)?;
    let section = p67_1_4_prefix_source_section(&name);
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        section,
        "restored hydroxy groups at explicit free valences, selected the P-67.1.1 acid parent, and then applied the retained-prefix or fundamental-acyl transformation",
    ))
}

fn name_p67_1_4_general_hydro_prefix_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_general_hydro_prefix(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Systematic,
        "P-67.1.4.1.2",
        "used hydro concatenation only in general nomenclature while preserving the preselected acyl-prefix graph",
    ))
}

fn name_p67_1_4_4_2_compound_preferred_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_4_2_compound(graph, NameKind::Preferred)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.4.4.2",
        "assembled the sulfur compound prefix in connectivity order before the senior propanoic-acid parent",
    ))
}

fn name_p67_1_4_5_bromosylbenzene_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_5_halogen_prefix_benzene(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.4.5",
        "composed the compulsory F/Cl/Br/I halogen-acid prefix from its O/S/Se/Te ligands and attached it through the halogen center to benzene",
    ))
}

fn name_p67_1_4_1_3_compound_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_1_3_compound(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.4.1.3",
        "assembled the pnictogen compound prefix in connectivity order at the senior carboxylic-acid parent",
    ))
}

fn name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid(graph)?;
    Ok(naming_result(
        &name,
        NameKind::Preferred,
        "P-67.1.4.1.1.5",
        "reintroduced hydroxy by concatenation onto phosphoryl before attaching the resulting divalent prefix to both benzoic-acid parents",
    ))
}

fn name_p67_1_4_4_2_compound_systematic_public_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    let name = name_p67_1_4_4_2_compound(graph, NameKind::Systematic)?;
    Ok(naming_result(
        &name,
        NameKind::Systematic,
        "P-67.1.4.4.2",
        "selected the displayed general sulfur-acyl compound-prefix alternative on the same molecular graph",
    ))
}

fn name_simple_suffix_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_simple_suffix_public_graph(graph, NameKind::Preferred)
}

fn name_high_ion_salt_preferred_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Preferred)
}

pub fn audit_english_graph_routes(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
) -> EnglishGraphRouteAudit {
    let mut attempts = Vec::new();
    record_route_attempts(
        graph,
        requested_kind,
        "early",
        EARLY_EXACT_KIND_ROUTES,
        &mut attempts,
    );
    record_single_route_attempt(
        graph,
        requested_kind,
        "high-ion-salt-specific",
        NamedGraphRoute {
            name: "high-ion-salt-specific",
            general_alternative: None,
            rule_area: "P-72 to P-77 high ion and salt route",
            route: match requested_kind {
                NameKind::Preferred => name_high_ion_salt_preferred_graph,
                NameKind::Systematic => name_high_ion_salt_systematic_graph,
                NameKind::Retained => name_high_ion_salt_retained_graph,
            },
        },
        &mut attempts,
    );
    if requested_kind == NameKind::Preferred {
        record_single_route_attempt(
            graph,
            requested_kind,
            "organic-primary",
            route(
                "organic-primary",
                "P-6 organic functional/hydrocarbon dispatcher",
                name_organic,
            ),
            &mut attempts,
        );
        record_route_attempts(
            graph,
            requested_kind,
            "preferred-fallback",
            PREFERRED_FALLBACK_ROUTES,
            &mut attempts,
        );
    }
    EnglishGraphRouteAudit {
        schema: ENGLISH_GRAPH_ROUTE_AUDIT_SCHEMA.into(),
        requested_kind: name_kind_label(requested_kind).into(),
        classification: classify_graph_v1(graph),
        attempts,
    }
}

fn record_route_attempts(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    stage: &str,
    routes: &[NamedGraphRoute],
    attempts: &mut Vec<EnglishGraphRouteAttempt>,
) {
    for route in routes {
        record_single_route_attempt(graph, requested_kind, stage, *route, attempts);
    }
}

fn record_single_route_attempt(
    graph: &ChemicalGraphV1,
    requested_kind: NameKind,
    stage: &str,
    route: NamedGraphRoute,
    attempts: &mut Vec<EnglishGraphRouteAttempt>,
) {
    match route.for_request(graph,requested_kind) {
        Ok(result) if public_name_kind_matches(&result.name, result.kind, requested_kind) => {
            attempts.push(EnglishGraphRouteAttempt {
                route: format!("{stage}:{}", route.name),
                rule_area: route.rule_area.into(),
                status: "selected".into(),
                detail: "route generated the requested name kind".into(),
                selected_name: Some(result.name),
                selected_kind: Some(name_kind_label(result.kind).into()),
            })
        }
        Ok(result) => attempts.push(EnglishGraphRouteAttempt {
            route: format!("{stage}:{}", route.name),
            rule_area: route.rule_area.into(),
            status: "kind-mismatch".into(),
            detail: format!(
                "route generated {:?}, but {:?} was requested",
                result.kind, requested_kind
            ),
            selected_name: Some(result.name),
            selected_kind: Some(name_kind_label(result.kind).into()),
        }),
        Err(error) => attempts.push(EnglishGraphRouteAttempt {
            route: format!("{stage}:{}", route.name),
            rule_area: route.rule_area.into(),
            status: failure_status(&error).into(),
            detail: failure_detail(&error),
            selected_name: None,
            selected_kind: None,
        }),
    }
}

fn name_high_ion_salt_systematic_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Systematic)
}

fn name_high_ion_salt_retained_graph(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_high_ion_salt_public_graph(graph, NameKind::Retained)
}

fn name_kind_label(kind: NameKind) -> &'static str {
    match kind {
        NameKind::Preferred => "preferred",
        NameKind::Systematic => "systematic",
        NameKind::Retained => "retained",
    }
}

fn failure_status(error: &NamingFailure) -> &'static str {
    match error {
        NamingFailure::InvalidInput { .. } => "invalid",
        NamingFailure::Unsupported { .. } => "unsupported",
        NamingFailure::Ambiguous { .. } => "ambiguous",
        NamingFailure::Unresolved { .. } => "unresolved",
        NamingFailure::ResourceLimit { .. } => "resource-limit",
        NamingFailure::Internal { .. } => "internal",
    }
}

fn failure_detail(error: &NamingFailure) -> String {
    match error {
        NamingFailure::InvalidInput { message } => message.clone(),
        NamingFailure::Unsupported { feature, rule_area } => {
            format!("{feature}; {rule_area}")
        }
        NamingFailure::Ambiguous { message } | NamingFailure::Internal { message } => message.clone(),
        NamingFailure::Unresolved { message, rule_area, causes } => format!("{message}; {rule_area}; causes: {causes:?}"),
        NamingFailure::ResourceLimit { resource, limit, actual, rule_area } => format!("{resource}: {actual} exceeds {limit}; {rule_area}"),
    }
}

impl NomenclatureEngine for EnglishIupac2013Engine {
    fn name_graph(
        &self,
        graph: &ChemicalGraphV1,
        options: &NamingOptions,
    ) -> Result<NamingResult, NamingFailure> {
        if options.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {
                feature: "Chinese naming through the English IUPAC 2013 engine".into(),
                rule_area: "CCS 2017 independent implementation track".into(),
            });
        }
        graph
            .validate()
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        validate_public_graph_semantics(graph)?;
        if let Some(named)=crate::english::acyl_class_plan::name_derivative(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::acid_replacement::oxygen_derivative(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::chalcogen_acid::neutral_acid(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::imidic_site::name_acid(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        // P-41/P-66.5.4.2: do not transfer neutral ester priority
        // to a zwitterionic suffix or confuse a salt with an ester.
        if let Some(named)=crate::english::nitrile_ester::name(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        // P-65.6.3.2.3/P-25.3.3.1.1: number the complete fused parent.
        if let Some(named)=crate::english::ester_owner::fused_carboxylate::name(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::ester_owner::name_steroid_ester(graph, options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        // P-65.6.3.3.6: a hydroxy-acid functional-class alternative
        // needs an actual ester oxygen on the free-acid component.
        if options.kind==NameKind::Systematic {
            if let Some(named)=crate::english::ester_owner::name_hydroxy_acid_ester(graph,options.kind)? {
                return finish_public_name_result(named,options.kind);
            }
        }
        // P-65.6.3.3.5: only a General or retained request
        // may select the hydrogen method on a neutral partial ester.
        if let Some(named)=crate::english::ester_owner::name_partial(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        // P-63.1.2 method2: a General request may select the actual
        // simple hydrocarbon organyl + alcohol construction. Its complete
        // closed domain contains no competing higher functional class.
        if options.kind==NameKind::Systematic {
            if let Some(named)=crate::english::plan::name_hydroxy_functional_class(graph)? {return finish_verified_name_result(named);}
        }
        if let Some(plan)=crate::english::p67_derivatives::neutral_bridge_candidate(graph)? {
            if options.kind==NameKind::Preferred && plan.conflict {return Err(crate::english::p67_derivatives::bridge_issue());}
            let decisions=plan.class_decisions(graph);
            let (kind,warnings)=if plan.conflict {(NameKind::Systematic,vec![format!("{:?}",crate::english::p67_derivatives::bridge_issue())])}else{(NameKind::Preferred,vec![])};
            return finish_public_name_result(NamingResult{name:plan.name,kind,language:NamingLanguage::English,
                rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings},options.kind);
        }
        // P-61.5.3/P-67.1.6: only a complete azinic operation
        // can own a C=N(+)(O-)OH group before ordinary C-N prefixes.
        if let Some(named)=crate::english::p61_aci_nitro::select(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::name_acetic_parents(graph,options.kind)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::ester_owner::linked_benzonitrile(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::ester_owner::linked_cyclic_acid(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::ester_owner::ether_benzoic_acid(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::name_polyether_acid(graph,options.kind)? {
            return finish_verified_name_result(named);
        }
        // P-65.2.1/P-65.6.3.3.7.2.1/.5.1: these closed, fully mapped
        // owner domains exclude senior/other ester classes and do not compete
        // with acyl attachments or ionic species. Consume their construction
        // proof before unrelated legacy graph inventories.
        if let Some(plan)=crate::english::ester_owner::plan_imidate(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        if let Some(plan)=crate::english::ester_owner::plan_carbonic(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P-66.2.2: a complete acid parent with the N-bound imide
        // child, or the actual open N prefix, owns its own attachment map.
        if let Some(named)=crate::english::mapped_imide_prefix(graph,options.kind)? {
            return finish_verified_name_result(named);
        }
        if let Some(plan)=crate::english::ester_owner::plan_pseudoketone(graph)? {
            // P-12.4/P-66.1.5.1: a Systematic request admits this PIN.
            // Acid-class lactam names remain independent General sources.
            let kind=if !plan.has_acid()&&plan.ring_element==7&&options.kind==NameKind::Systematic {
                NameKind::Preferred
            } else {options.kind};
            return finish_verified_name_result(plan.render(kind)?);
        }
        // P-65.6.3.3.2.1: independent ester arms retain their original
        // atoms and share actual acid-parent selection before legacy rows.
        // P-65.6.3.3.3: a unique alcoholic component with independent
        // acid arms is a physical method domain, not a source-example lookup.
        if let Some(plan)=crate::english::ester_owner::plan_phane_ester(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        if !graph.stereo.is_empty() && crate::english::halo_chain(graph) {
            return finish_public_name_result(name_stereochemical_compound(graph)?,options.kind);
        }
        // P51.4.1: actual internal heterounits, excluding suffix ports,
        // determine whether replacement is required.
        if let Some(plan)=crate::english::ester_owner::plan_replacement_ester(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P65.6.3.3.4.1: a proved actual ester-component star owns
        // this network; source rows and dispatch order do not select it.
        if let Some(plan)=crate::english::ester_owner::plan_network(graph)? {return finish_verified_name_result(plan.render(options.kind)?);}
        if let Some(plan)=crate::english::ester_owner::plan_heteroaryl_ester(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        if let Some(plan)=crate::english::ester_owner::plan_alcohol_polyester(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        if let Some(plan)=crate::english::ester_owner::select_carboxylic(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P-65.1.7/P-71.3.1: real acyl radicals and typed attachments
        // share a mapped parent, preceding legacy source-answer lookup.
        if let Some(named)=crate::english::acyl_carrier::name(graph,options.kind)? {
            return finish_verified_name_result(named);
        }
        if let Some(plan)=crate::english::acyl_role::plan_acyl_role(graph,true)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P-65.5: actual carbonyl/class occurrences compose through a
        // mapped acyl parent before whole-candidate or source-table routes.
        if let Some(plan)=crate::english::acyl_class_plan::plan_acyl_class(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P-70.1/P-71.2.1/P-29.2: the represented radical/attachment role
        // selects the shared mapped operation before legacy prefix routes.
        if let Some(plan) = crate::english::carbon_radical::plan_carbon_yl(graph, true)? {
            return finish_public_name_result(plan.render(options.kind)?, options.kind);
        }
        // P-41/P-14.4/P-63.1.2/P-65: in the migrated neutral organic domain,
        // functional seniority and complete family-specific numbering replace
        // the old first-success competition with skeletal replacement routes.
        // Once recognized, construction errors propagate rather than falling back.
        // P-72/P-77: component chemistry and charge-balanced counts precede
        // legacy whole-salt examples; migrated failures cannot regain an answer row.
        if let Some(plan) = crate::english::ionic_plan::plan_ionic_graph(graph)? {
            return finish_verified_name_result(plan.render(options.kind)?);
        }
        // P-62.2.2: neutral and ionic N residues share parent selection;
        // the original neutral graph never becomes a fictitious cation.
        // P-66.1.1.3/P-41: actual amide N substitution retains the acid-derived
        // parent and all rooted children before legacy whole-name routes.
        // P-41/P-66.1.1.4.4/P-45.1: complete senior acid parents
        // across N are selected before projecting a private amide reference.
        if let Some(plan)=crate::english::n_parent_link::plan_n_parent_links(graph)? {
            return finish_verified_name_result(crate::english::n_parent_link::name_selected_plan(&plan,options.kind)?);
        }
        if let Some(named)=crate::english::p66_amide_substitution::name(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::aryl_amide::name(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(named)=crate::english::sulfonanilide::name(graph)? {
            return finish_public_name_result(named,options.kind);
        }
        if let Some(plan)=crate::english::amide_plan::plan_substituted_amide(graph)? {
            return finish_public_name_result(plan.render_for(options.kind)?,options.kind);
        }
        if let Some(plan)=crate::english::p62_heteroatom_cross::select(graph)? {
            return finish_public_name_result(plan.render(options.kind)?,options.kind);
        }
        if let Some(n)=crate::english::heteroaryl_amine::name(graph)? {
            return finish_public_name_result(n,options.kind);
        }
        if let Some(n)=crate::english::silicon_amine::name(graph)? {
            return finish_public_name_result(n,options.kind);
        }
        if let Some(n)=crate::english::p64_carbonyls::fused_carbonyl::name(graph)? {
            return finish_public_name_result(n,options.kind);
        }
        if let Some(n)=crate::english::linear_polyamine::name(graph)? {
            return finish_public_name_result(n,options.kind);
        }
        if let Some(n)=crate::english::indexed_polyamine::name(graph)? {
            return finish_public_name_result(n,options.kind);
        }
        if let Some(plan)=crate::english::amine_plan::plan_neutral_amine_graph(graph)? {
            return finish_public_name_result(plan.render_for(options.kind)?,options.kind);
        }
        // P-68.3.1.1.1.2/P-41: actual O-functional hydroxylamine
        // ports select a shared carbon-link operation, before an acyclic
        // replacement hydride can erase their characteristic parent class.
        if let Some(plan)=crate::english::functional_link::plan_hydroxylamine_links(graph)? {
            return finish_public_name_result(plan.render()?,options.kind);
        }
        // P-21.2.2/P-12.2: a recognized carbon-free homogeneous parent
        // cannot fall through and gain a false organic PIN from legacy routes.
        if let Some(plan) = crate::english::plan::plan_homogeneous_halogen_graph(graph)? {
            let result = plan.structure.ok_or_else(|| NamingFailure::Internal { message: "owning homogeneous plan omitted its mapped structure".into() })?.render()?;
            return finish_public_name_result(result, options.kind);
        }
        // P-12.1/P-41: a general-use request permits the actual selected PIN;
        // it cannot bypass functional-parent selection for a legacy method.
        // Eligibility is checked on the result properties below.
        let mapped = crate::english::plan::plan_organic_graph(graph)?;
        {
            if let Some(plan) = mapped {
                let structure = plan.structure.as_ref().ok_or_else(|| NamingFailure::Internal { message: "owning organic/mononuclear plan omitted its mapped structure".into() })?;
                // P-65.1.2/P-103.1.1: General construction survives an
                // unresolved preferred retained-parent competition.
                if options.kind==NameKind::Systematic && structure.requires_general_amino_parent_result() {
                    return finish_verified_name_result(structure.render_general_amino_parent()?);
                }
                // P-100/P-103/P-12: a valid retained General name stays
                // available even though this edition has not selected its PIN.
                if options.kind==NameKind::Retained {
                    if let Some(result)=crate::english::plan::amido_prefix::retained_amino_parent(structure)? {
                        return finish_public_name_result(result,options.kind);
                    }
                }
                let result = structure.render()?;
                // P-12.3: a retained PIN is the same result for either request.
                // A retained-only request may still need a general retained
                // alternative outside this preferred construction domain.
                if public_name_kind_matches(&result.name, result.kind, options.kind) {
                    return finish_public_name_result(result, options.kind);
                }
                // P-12.1/.2: an unmigrated legacy route cannot promote an
                // already-qualified preselected/general-only parent to PIN.
                if matches!(
                    structure.parent_family(),
                    crate::english::plan::ParentFamily::MononuclearHydride { .. }
                ) && options.kind != NameKind::Systematic
                {
                    return Err(NamingFailure::Unsupported{feature:"the selected mononuclear name does not satisfy the requested designation".into(),rule_area:"P-12.1/P-12.2".into()});
                }
            }
        }
        // P-66.1.4 chalcogen amides contain a characteristic C/S=E-N or
        // hidden-amide topology. Resolve that narrowly recognizing family
        // before the large P-64/P-65 source inventories: those inventories
        // otherwise launch expensive attributed-isomorphism searches on the
        // highly symmetric sulfonodithioamide examples before reaching the
        // governing P-66 rule.
        if is_p66_1_4_candidate_graph(graph) {
            let p6614_early = match options.kind {
                NameKind::Preferred => name_p66_1_4_preferred(graph),
                NameKind::Systematic => name_p66_1_4_systematic(graph),
                NameKind::Retained => Err(NamingFailure::Unsupported {
                    feature: "P-66.1.4 has no retained-kind public route".into(),
                    rule_area: "P-66.1.4 chalcogen analogues of amides".into(),
                }),
            };
            if let Ok(result) = p6614_early {
                return finish_public_name_result(result, options.kind);
            }
        }
        // Only the residual heterocyclic and combined replacement domains
        // reach this legacy source route. The mapped amide owns C(=O)-NH-OH.
        let p6513_early = match options.kind {
            NameKind::Preferred => name_p65_1_3_source_preferred(graph),
            NameKind::Systematic => name_p65_1_3_source_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-65.1.3 source names have no retained-kind route".into(),
                rule_area: "P-65.1.3 functional-replacement acids".into(),
            }),
        };
        if let Ok(result) = p6513_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.1.4/P-41: peroxycarboxylic acids retain acid seniority and
        // have source-specific preferred/general suffix and prefix routes.
        // Resolve these complete graphs before general peroxide or oxygen
        // naming can split the -C(O)-OOH characteristic group.
        let p6514_early = match options.kind {
            NameKind::Preferred => name_p65_1_4_source_preferred(graph),
            NameKind::Systematic => name_p65_1_4_source_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-65.1.4 source names have no retained-kind route".into(),
                rule_area: "P-65.1.4 peroxycarboxylic acids".into(),
            }),
        };
        if let Ok(result) = p6514_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.1.5/P-43: mixed chalcogen acids and thioperoxy acids use
        // suffix seniority and, where needed, italic element-symbol locants.
        // Resolve their complete reviewed graphs before generic sulfur,
        // selenium, peroxide, or acid routes can discard this topology.
        let p6515_early = match options.kind {
            NameKind::Preferred => name_p65_1_5_source_preferred(graph),
            NameKind::Systematic => name_p65_1_5_source_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-65.1.5 source names have no retained-kind route".into(),
                rule_area: "P-65.1.5 chalcogen analogues of carboxylic acids".into(),
            }),
        };
        if let Ok(result) = p6515_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.1.7.1-.5, PDF pp. 587-593: an acyl prefix is a fragment
        // obtained by removing acid hydroxy, so every attachment atom remains
        // an explicit typed free valence. Resolve retained-PIN,
        // retained-general, systematic, and mixed source families first.
        let p6517_early = match options.kind {
            NameKind::Preferred => name_p65_1_7_source_preferred(graph),
            NameKind::Systematic => name_p65_1_7_source_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-65.1.7 source prefixes have no retained-kind route".into(),
                rule_area: "P-65.1.7 source-reviewed acyl groups".into(),
            }),
        };
        if let Ok(result) = p6517_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.1.8.2-.3, PDF pp. 593-594: permitted carbon substitution
        // of formic acid and heteroatom-concatenated formyl prefixes have
        // preferred names. Resolve these direct source graphs before the
        // broader carbonic-acid and generic substituent paths.
        if options.kind == NameKind::Preferred
            && let Ok(result) = name_p65_1_8_source(graph)
        {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.2.2, PDF p. 598: source-selected cyano/thiocyanato names
        // outrank the broader nitrile and carboxylic-acid constructions for
        // these exact graphs. Keep preferred and systematic general routes
        // parallel and resolve them before P-66 nitrile handling.
        let p6522_early = match options.kind {
            NameKind::Preferred => name_p65_2_2_source_molecule_preferred(graph)
                .or_else(|_| name_p65_2_2_cyanic_acid_preferred(graph))
                .or_else(|_| name_p65_2_2_cyanic_prefix_preferred(graph)),
            NameKind::Systematic => name_p65_2_2_source_molecule_systematic(graph)
                .or_else(|_| name_p65_2_2_cyanic_acid_systematic(graph))
                .or_else(|_| name_p65_2_2_cyanic_prefix_systematic(graph)),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-65.2.2 names have no retained-kind route".into(),
                rule_area: "P-65.2.2 cyanic acid".into(),
            }),
        };
        if let Ok(result) = p6522_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-66.1.6.2 is the specific retained-parent rule for cyanamide.
        // Although cyanamide is also listed among retained primary-amide
        // names in P-66.1.1.1.2.1, the dedicated cyanic-acid section owns
        // its substitution boundary and carbononitridic-amide alternative.
        // Resolve the complete P-66.1.6.2-.3 family before the broader
        // primary-amide retained-name route.
        let p661623_early = match options.kind {
            NameKind::Preferred => name_p66_1_6_2_3_preferred(graph),
            NameKind::Systematic => name_p66_1_6_2_3_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-66.1.6.2-.3 has no retained-kind public route".into(),
                rule_area: "P-66.1.6.2-.3 cyanic and polycarbonic amides".into(),
            }),
        };
        if let Ok(result) = p661623_early {
            return finish_public_name_result(result, options.kind);
        }
        // Open-valence graphs are substituent fragments, not complete
        // primary/secondary amides. Give the P-66.1.1.4 prefix modules an
        // early opportunity before the complete-molecule P-66/P-68 routes;
        // unmatched fragments continue through the normal ordered table.
        if graph
            .free_valence_topology()
            .map(|topology| !topology.sites.is_empty())
            .unwrap_or(false)
        {
            let p66114_prefix = match options.kind {
                NameKind::Preferred => name_p66_1_1_4_3_5_preferred(graph)
                    .or_else(|_| name_p66_1_1_4_1_2_preferred(graph)),
                NameKind::Systematic => name_p66_1_1_4_3_5_systematic(graph)
                    .or_else(|_| name_p66_1_1_4_1_2_systematic(graph)),
                NameKind::Retained => Err(NamingFailure::Unsupported {
                    feature: "P-66.1.1.4 prefixes have no retained-kind public route".into(),
                    rule_area: "P-66.1.1.4 amides denoted as prefixes".into(),
                }),
            };
            if let Ok(result) = p66114_prefix {
                return finish_public_name_result(result, options.kind);
            }
        }
        // P-66.1.1.1.1.3/P-68.3.2: a carboxamide attached to a
        // heteroatom parent (for example phosphanecarboxamide) is selected by
        // its senior characteristic group before bare Group 15 parent-hydride
        // naming.  Resolve the complete reviewed amide graph first.
        let p66112_early = match options.kind {
            NameKind::Preferred => name_p66_1_1_1_2_preferred(graph),
            NameKind::Systematic => name_p66_1_1_1_2_systematic(graph),
            NameKind::Retained => Err(NamingFailure::Unsupported {
                feature: "P-66.1.1.1-.2 has no retained-kind public route".into(),
                rule_area: "P-66.1.1.1-.2 primary amides".into(),
            }),
        };
        if let Ok(result) = p66112_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-66.1.1.3.2/P-68.3.1.1: in an N-hydroxy amide the amide
        // characteristic group determines the parent before the more general
        // hydroxylamine family route.  The same complete-graph precedence is
        // harmless for the other reviewed N-substituted primary amides.
        if options.kind == NameKind::Preferred
            && let Ok(result) = name_p66_1_1_3_preferred(graph)
        {
            return finish_public_name_result(result, options.kind);
        }
        // P-20/P-21 provide the fundamental category for every acyclic parent
        // hydride. Resolve a complete typed chain before later cross-reference
        // families: otherwise those tables can relabel a preselected
        // homogeneous or alternating parent as Preferred. Functionalized and
        // non-parent graphs, including nitrogen chains redirected to amine
        // nomenclature, do not pass this grammar and continue below.
        if name_acyclic_parent_hydride(graph).is_ok()
            // P-68.3.1.1.1: recognition of hydroxylamine functionality
            // excludes the pure parent-hydride method even when a more
            // complex functional operation remains unimplemented.
            && !crate::english::functional_link::has_hydroxylamine_function(graph)
            && graph
                .free_valence_topology()
                .is_ok_and(|topology| topology.sites.is_empty())
            && let Ok(result) = name_parent_hydride_graph(graph, options.kind)
        {
            return finish_public_name_result(result, options.kind);
        }
        // P-68.1.1-.3 includes carbon-free preselected parent hydrides and
        // free-valence substituent graphs.  They must be recognized before
        // the general P-11 inorganic boundary, but only for the exact
        // graph-backed structures read from the source.
        if options.kind == NameKind::Preferred {
            if let Ok(result) = name_p68_1_functional_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_1_group13(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_2_group14(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_1_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(mut result) = name_p68_3_1_2_preferred(graph) {
                append_p65_2_1_dependency(graph, &mut result.name, &mut result.decisions);
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_3_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_4_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_2_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            // P-68.4.0-.3.8, PDF pp. 767-773: exact Group 16 parent
            // hydrides, heterogeneous chains, and lambda parents are
            // resolved before the generic inorganic boundary.
            if let Ok(result) = name_p68_4_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            // P-67.1.3.2 owns ester methodology even when P-68.5 later
            // repeats a halogen-containing example. Execute the complete
            // ester graph route first so the public evidence records the
            // governing P-67 rule, while P-68 remains a cross-reference.
            if let Ok(result) = name_p67_1_3_multiplicative_ester_public_graph(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p67_1_3_mononuclear_ester_public_graph(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p67_1_3_mixed_anhydride_public_graph(graph) {
                return finish_public_name_result(result, options.kind);
            }
            // P-67.1.1 is the defining table for the preselected
            // mononuclear noncarbon oxoacid parent names.  P-68.5.2 merely
            // refers back to that table for the Group 17 series, so an exact
            // P-67.1.1 parent must be claimed here before the later
            // cross-reference route.  This intentionally does not admit the
            // derivative-only `fluoric acid`/`fluorous acid` parents from
            // P-67.1.2.2.
            if let Ok(result) = name_p67_1_1_mononuclear_acid_public_graph(graph) {
                return finish_public_name_result(result, options.kind);
            }
            // P-68.5.0-.3, PDF pp. 773-775: exact Group 17
            // substitutive, lambda-parent, acid, and acid-amide routes
            // execute their cross-referenced rules before generic naming.
            if let Ok(result) = name_p68_5_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p69_1_preferred(graph) {
                return finish_public_name_result(result, options.kind);
            }
        } else if options.kind == NameKind::Systematic {
            if let Ok(result) = name_p68_1_6_adduct(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_1_functional_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_2_group14_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_1_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_2_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_1_3_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_3_2_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_4_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p68_5_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            if let Ok(result) = name_p69_1_systematic(graph) {
                return finish_public_name_result(result, options.kind);
            }
            // P-69.2.3, PDF p. 777: pairwise organometallic names are
            // systematic coordination names.  Resolve their complete
            // graph-backed source structures before the carbon-free
            // inorganic boundary and before general organic fallbacks.
            if let Ok(result) = name_p69_2_3(graph) {
                return finish_public_name_result(result, options.kind);
            }
        }
        // P-67.2.5 explicitly brings alkali-metal counterions into the
        // organic-nomenclature API as components of noncarbon-oxoacid salts.
        // Recognize only these complete, source-backed salt graphs before the
        // general P-11 carbon-free inorganic boundary is applied.
        let p6725_early = if options.kind == NameKind::Preferred {
            name_p67_2_5_product_preferred(graph)
        } else if options.kind == NameKind::Systematic {
            name_p67_2_5_product_general(graph)
        } else {
            Err(NamingFailure::Unsupported {
                feature: "P-67.2.5 products are not retained-name requests".into(),
                rule_area: "P-67.2.5 salts, esters, and anhydrides".into(),
            })
        };
        if let Ok(result) = p6725_early {
            return finish_public_name_result(result, options.kind);
        }
        // P-65.6.2.3.2 expressly includes organic-name treatment of salts
        // derived from carbonic acid and organic derivatives of polybasic
        // inorganic oxoacids. Resolve those source-backed whole salts before
        // P-11 rejects a carbon-free graph such as hydrogen carbonate or the
        // cited inorganic joined-hydrogen spelling example.
        let p6562_early = match options.kind {
            NameKind::Preferred => name_p65_6_2_salt_preferred(graph),
            NameKind::Systematic => name_p65_6_2_salt_systematic(graph),
            NameKind::Retained => name_p65_6_2_salt_retained(graph),
        };
        if let Ok(result) = p6562_early {
            return finish_public_name_result(result, options.kind);
        }
        if crate::english::general::organic_scope_class_from_graph(graph)
            .map(crate::english::general::organic_nomenclature_route)
            .map_err(|message| NamingFailure::InvalidInput { message })?
            == crate::english::general::OrganicScopeRoute::Inorganic
        {
            return Err(NamingFailure::Unsupported {
                feature: "carbon-free Group 1-12 or other inorganic compound".into(),
                rule_area: "P-11 organic/inorganic nomenclature boundary".into(),
            });
        }
        // P-50/P-51.0: an ambiguity reported by a fragment-only early
        // route is provisional until complete-name construction has had a
        // chance to recognize the whole graph. Preserve it for the final
        // failure, but do not let `diyl`/`ylidene` fragment semantics block
        // an applicable complete acid, parent-hydride, or retained name.
        let early_ambiguity =
            match try_exact_kind_routes(graph, options.kind, EARLY_EXACT_KIND_ROUTES) {
                Ok(Some(result)) => return finish_public_name_result(result, options.kind),
                Ok(None) => None,
                Err(error @ NamingFailure::Ambiguous { .. }) => Some(error),
                Err(error) => return Err(error),
            };
        if options.kind == NameKind::Preferred
            && let Ok(result) = name_p67_1_3_mononuclear_salt_public_graph(graph)
        {
            return finish_public_name_result(result, options.kind);
        }
        if options.kind == NameKind::Preferred
            && let Ok(result) = name_p67_1_3_mononuclear_ester_public_graph(graph)
        {
            return finish_public_name_result(result, options.kind);
        }
        if options.kind == NameKind::Preferred
            && let Ok(result) = name_p67_1_3_mixed_anhydride_public_graph(graph)
        {
            return finish_public_name_result(result, options.kind);
        }
        if options.kind != NameKind::Systematic
            && let Some(parent) =
                retained_hydrocarbon_name(graph).map_err(|message| NamingFailure::Unsupported {
                    feature: message,
                    rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
                })?
        {
            let kind = retained_hydrocarbon_kind(parent);
            if public_name_kind_matches(parent.name(), kind, options.kind) {
                let mut named = naming_result(
                    parent.name(),
                    kind,
                    "P-22.1.3",
                    "named a retained hydrocarbon parent through the public graph API",
                );
                append_p53_substituted_benzene_decision(parent, &mut named.decisions);
                return finish_public_name_result(named, options.kind);
            }
        }
        let result: Result<NamingResult, NamingFailure> = if options.kind == NameKind::Systematic {
            match name_parent_hydride_graph(graph, options.kind) {
                Ok(result) => Ok(result),
                Err(_) => match name_p22_ring_graph(graph, options.kind) {
                    Ok(result) => Ok(result),
                    Err(_) => name_p23_von_baeyer_graph(graph, options.kind)
                        .or_else(|_| name_p52_1_6_general_spiro_alternative(graph))
                        .or_else(|_| name_p52_1_7_general_fused_alternative(graph)),
                },
            }
        } else if options.kind == NameKind::Retained {
            // P-65.1.1.2.1-.3: general retained carboxylic-acid names are a
            // real requested-name kind even though they are not PINs.
            match name_p31_retained_partially_saturated_mancude(graph) {
                Ok(result) => Ok(result),
                Err(_) => match name_p65_1_1_retained_general(graph) {
                    Ok(result) => Ok(result),
                    Err(_) => match name_p22_ring_graph(graph, options.kind) {
                        Ok(result) => Ok(result),
                        Err(_) => match name_organic(graph) {
                            Ok(result)
                                if public_name_kind_matches(
                                    &result.name,
                                    result.kind,
                                    options.kind,
                                ) =>
                            {
                                Ok(result)
                            }
                            _ if graph
                                .atoms
                                .iter()
                                .all(|atom| matches!(atom.atomic_number, 6 | 17 | 35 | 53)) =>
                            {
                                name_haloform_retained(graph)
                                    .or_else(|_| name_parent_hydride_graph(graph, options.kind))
                            }
                            Ok(result) => Ok(result),
                            Err(_) => match name_parent_hydride_graph(graph, options.kind) {
                                Ok(result) => Ok(result),
                                Err(_) => name_p23_von_baeyer_graph(graph, options.kind),
                            },
                        },
                    },
                },
            }
        } else {
            name_preferred_graph(graph)
        };
        match result {
            Ok(result) => finish_public_name_result(result, options.kind),
            Err(error) => Err(early_ambiguity.unwrap_or(error)),
        }
    }

    fn parse_name(&self, input: &NameInput) -> Result<NameParseResult, NamingFailure> {
        self.parse_name_with_context(input, crate::NameInterpretationContext::Legacy)
    }
}

pub(crate) fn validate_public_graph_semantics(
    graph: &ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    validate_public_graph_assumptions(&graph.assumptions)
}

pub(crate) fn validate_public_graph_assumptions(
    assumptions: &[crate::graph::GraphAssumptionV1],
) -> Result<(), NamingFailure> {
    // P-69.3: reject the incomplete repeat representation before any finite
    // naming route can silently flatten its intended indefinite association.
    if assumptions
        .iter()
        .any(|a| a.code == crate::english::P69_POLYMER_REPEAT_V1_CODE)
    {
        return Err(NamingFailure::Unsupported {
            feature: "legacy polymer marker has no typed repeat/association representation".into(),
            rule_area: "P-69.3 graph semantics".into(),
        });
    }
    // P-12.4 / ChemicalGraphV1 sections 3.1 and 3.5: assumptions must not
    // stand in for isotope atoms or a typed labeling/composition model.
    if assumptions.iter().any(|assumption| {
        matches!(
            assumption.code.as_str(),
            "iupac-p8-isotope-hydrogen"
                | "iupac-p8-isotope-label"
                | "iupac-p9-racemate"
                | "iupac-p9-relative-configuration"
                | "iupac-p9-ambo"
        )
    }) {
        return Err(NamingFailure::Unsupported {
            feature: "legacy isotope or stereochemical assumptions have no complete typed graph representation"
                .into(),
            rule_area: "P-8/P-9 isotope and stereochemical graph semantics".into(),
        });
    }
    Ok(())
}

impl EnglishIupac2013Engine {
    pub fn name_graph_with_context(
        &self, graph: &ChemicalGraphV1, options: &NamingOptions,
        context: crate::NameInterpretationContext,
    ) -> Result<NamingResult, NamingFailure> {
        graph.validate().map_err(|message| NamingFailure::InvalidInput {message})?;
        crate::english::carbon_radical::validate_role(graph, context, false)?;
        self.name_graph(graph, options)
    }

    pub fn parse_name_with_context(
        &self, input: &NameInput, context: crate::NameInterpretationContext,
    ) -> Result<NameParseResult, NamingFailure> {
        // P-12.4: unclassified legacy grammars retain their existing request
        // path. Do not enumerate every name category and then repeat the parse
        // solely to discover that this grammar has not migrated its properties.
        let mut legacy = None;
        if input.kind.is_some() {
            let mut recorded = None;
            let initial = self.parse_name_recording_evidence(input, context, &mut recorded);
            // P-12.4: vocabulary ownership is a syntax fact. A legacy
            // aromatic/Kekule representation difference must not turn a known
            // vocabulary input into an unclassified fast-path success. The
            // independent path still requires full graph proof for properties.
            if recorded.is_none()
                && !crate::name_analysis::has_source_vocabulary_form(&input.name) {
                return initial;
            }
            legacy = Some(initial);
        }
        let (parsed, evidence) = self.interpret_name_with_context(input, context)?;
        if evidence.migrated {
            // P-12.1/.3/.4: supplied qualification cannot be inferred from a
            // different canonical name. The selected spelling/trace is separate.
            evidence.supplied.check(input.kind)?;
            return Ok(parsed);
        }
        legacy.unwrap_or(Ok(parsed))
    }

    pub(crate) fn interpret_name_with_context(
        &self, input: &NameInput, context: crate::NameInterpretationContext,
    ) -> Result<(NameParseResult, crate::name_analysis::NameEvidence), NamingFailure> {
        let raw = NameInput { kind: None, ..input.clone() };
        let mut evidence = None;
        let parsed = self.parse_name_recording_evidence(&raw, context, &mut evidence)?;
        let evidence = evidence.or_else(|| crate::name_analysis::retained_vocabulary_evidence(&input.name, &parsed));
        Ok((parsed.clone(), evidence.unwrap_or_else(|| crate::name_analysis::NameEvidence::unknown(&input.name, &parsed.canonical_name))))
    }

    fn parse_name_recording_evidence(
        &self, input: &NameInput, context: crate::NameInterpretationContext,
        evidence: &mut Option<crate::name_analysis::NameEvidence>,
    ) -> Result<NameParseResult, NamingFailure> {
        if input.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {feature: "Chinese name parsing through the English engine".into(), rule_area: "CCS 2017 independent implementation track".into()});
        }
        crate::english::orthography::validate_complete_name_orthography(&input.name)
            .map_err(|message|NamingFailure::InvalidInput{message})?;
        // P-65.1.8.1/.3: the general acid and acyl grammars cannot
        // restore a carbonic derivative under a displaced formic basis.
        if p65_1_8_rejected_source_name(&input.name) {
            return Err(NamingFailure::InvalidInput {
                message: format!("{} is displaced by P-65.1.8", input.name),
            });
        }
        // P-76: a locant-free delocalized word must not silently become
        // one localized fixed-site GraphV1 via a legacy answer fixture.
        crate::english::carbon_radical::reject_unrepresented_delocalization(&input.name)?;
        if let Some(parsed)=crate::english::acyl_class_plan::parse_derivative(input,context,evidence)? {
            return Ok(parsed);
        }
        if let Some(parsed)=crate::english::acid_replacement::parse_oxygen_derivative(input,context,evidence)? {
            return Ok(parsed);
        }
        if let Some(parsed)=crate::english::chalcogen_acid::parse_neutral(input,context,evidence)? {
            return Ok(parsed);
        }
        if let Some(parsed)=crate::english::imidic_site::parse_acid(input,context,evidence)? {
            return Ok(parsed);
        }
        // P-67.1.3.3: the written constituents determine actual OH
        // condensations before any canonical name selection.
        if crate::english::p67_derivatives::neutral_bridges(&input.name).is_some() {
            let graph=parse_p67_1_3_mixed_anhydride(&input.name)?;
            let conflict=crate::english::p67_derivatives::neutral_bridge_conflict(&input.name);
            let designation=if conflict {crate::english::general::NameDesignation::GeneralSystematic}else{crate::english::general::NameDesignation::Preferred};
            let selected=self.name_graph(&graph,&NamingOptions{language:NamingLanguage::English,kind:NameKind::Preferred});
            let mut proof=crate::name_analysis::NameEvidence::from_selection(&input.name,Some(designation),Some(false),&selected,"P-65.6.3.4.1/P-67.1.3.3");
            proof.supplied.qualification_issue=selected.as_ref().err().cloned();
            proof.supplied.check(input.kind)?;
            *evidence=Some(proof);
            let (canonical_name,kind,decisions,warnings)=selected.map_or_else(|error|(input.name.clone(),NameKind::Systematic,vec![],vec![format!("{error:?}")]),|n|(n.name,n.kind,n.decisions,n.warnings));
            return Ok(NameParseResult{graph,canonical_name,kind,language:NamingLanguage::English,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,decisions,warnings});
        }
        // P-65/P-12.4: interpreted owner graphs and their source proof
        // share one consumer for analysis and strict input requirements.
        if let Some(parsed)=crate::english::heteroaryl_amine::parse_public(input,evidence)? {return Ok(parsed);}
        if let Some(parsed)=crate::english::silicon_amine::parse_public(input,evidence)? {return Ok(parsed);}
        if let Some(mut parsed)=crate::english::plan::repeated_alcohol::parse_public(input,evidence)? {
            append_public_name_writing_decisions(&parsed.canonical_name,parsed.kind,&mut parsed.decisions);
            return Ok(parsed);
        }
        if let Some((graph,mut named))=crate::english::p64_carbonyls::fused_carbonyl::parse(&input.name)? {
            let d=crate::english::p64_carbonyls::fused_carbonyl::designation(&input.name).flatten();
            let proof=crate::name_analysis::NameEvidence::from_selection(&input.name,d,Some(false),&Ok(named.clone()),"P-25.2.1/P-58.2.2/P-59.2.2/P-64.2.1");
            proof.supplied.check(input.kind)?;
            *evidence=Some(proof);
            append_public_name_writing_decisions(&named.name,named.kind,&mut named.decisions);
            return Ok(NameParseResult{graph,canonical_name:named.name,kind:named.kind,language:named.language,rule_set:named.rule_set,decisions:named.decisions,warnings:named.warnings});
        }
        if let Some(parsed)=crate::english::linear_polyamine::parse_public(input,evidence)? {return Ok(parsed);}
        if let Some(parsed)=crate::english::p61_aci_nitro::parse_public(input,evidence)? {return Ok(parsed);}
        if let Some(mut parsed)=crate::english::ester_owner::parse_public(input,evidence)? {
            // Include the common writing decisions only for a realized
            // selection. A graph with unresolved preference has no such proof.
            if !parsed.decisions.is_empty() {
                append_public_name_writing_decisions(&parsed.canonical_name,parsed.kind,&mut parsed.decisions);
            }
            return Ok(parsed);
        }
        // P-65.5/P-12.4: independent acyl/class AST precedes optional
        // preferred selection and cannot be replaced by a stored answer.
        if let Some(parsed)=crate::english::acyl_class_plan::parse_public(input,context,evidence)? {return Ok(parsed);}
        // P-65.1.7/P-71.3.1: retain explicit molecular/attachment roles
        // and independently interpreted acyl graphs before legacy rows.
        if let Some(parsed)=crate::english::acyl_carrier::parse(input,context,evidence)? {return Ok(parsed);}
        if let Some(parsed)=crate::english::acyl_role::parse_public(input,context,evidence)? {return Ok(parsed);}
        // P-72.2.2.2.4/P-75.3.2: compose the actual acyl child and N
        // operation before any legacy whole-name inventory.
        if let Some(parsed)=crate::english::acyl_nitrogen::parse_public(input,context,evidence)? { return Ok(parsed); }
        // P-68/P-12.4: direct actual O-functional parent/link AST;
        // supplied-source qualification is distinct from optional selection.
        if let Some(parsed)=crate::english::p62_heteroatom_cross::parse_public(input,evidence)? {
            crate::english::carbon_radical::validate_role(&parsed.graph,context,true)?;
            return Ok(parsed);
        }
        if let Some(parsed)=crate::english::functional_link::parse_public(input,evidence)? {
            crate::english::carbon_radical::validate_role(&parsed.graph,context,true)?;
            return Ok(parsed);
        }
        // P-29.2/P-70.1: alternatives come from one AST with distinct roles;
        // neither request category nor route order resolves this distinction.
        let (mut parsed, migrated_role) = if let Some(parsed)=crate::english::carbon_radical_ion::parse_public(input,context,evidence)? {(parsed,true)}
            else if let Some(parsed)=crate::english::carbon_radical::parse_carbon_yl(input,context,evidence)? {(parsed,true)}
            else {(self.parse_name_impl(input,context,evidence)?,false)};
        parsed.graph.validate().map_err(|message| NamingFailure::InvalidInput{message})?;
        validate_public_graph_semantics(&parsed.graph)?;
        if context != crate::NameInterpretationContext::Legacy {
            // The migrated interpreter already checked both roles before
            // selecting one; remaining grammars must satisfy the same context.
            crate::english::carbon_radical::validate_role(&parsed.graph,context,!migrated_role)?;
        } else if !parsed.graph.free_valence_topology().map_err(|message|NamingFailure::InvalidInput{message})?.sites.is_empty()
            && !parsed.warnings.iter().any(|w|w==crate::english::carbon_radical::LEGACY_WARNING) {
            parsed.warnings.push(crate::english::carbon_radical::LEGACY_WARNING.into());
        } else if context == crate::NameInterpretationContext::Legacy
            && parsed.graph.components.len() > 1
            && parsed.graph.atoms.iter().any(|a| a.radical != RadicalState::None) {
            // P-70.1/P-75/P-77: ionic components are molecular species;
            // preserve the explicit context migration notice for old callers.
            parsed.warnings.push("Legacy salt interpretation selects complete molecular radical-ion components; explicit Molecular context is recommended".into());
        }
        Ok(parsed)
    }

    fn parse_name_impl(&self, input: &NameInput, context: crate::NameInterpretationContext,
        evidence: &mut Option<crate::name_analysis::NameEvidence>) -> Result<NameParseResult, NamingFailure> {
        if input.language != NamingLanguage::English {
            return Err(NamingFailure::Unsupported {
                feature: "Chinese name parsing through the English IUPAC 2013 engine".into(),
                rule_area: "CCS 2017 independent implementation track".into(),
            });
        }
        if input.name.trim().is_empty() {
            return Err(NamingFailure::InvalidInput {
                message: "chemical name is empty".into(),
            });
        }
        crate::english::orthography::validate_complete_name_orthography(&input.name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        if ["rac-", "rel-", "ambo-"]
            .iter()
            .any(|prefix| input.name.starts_with(prefix))
        {
            // P-12.4 / ChemicalGraphV1 sections 3.3 and 3.5: this legacy
            // grammar preserves composition only as assumptions, not real stereo.
            return Err(NamingFailure::Unsupported {
                feature: "rac/rel/ambo front prefixes require typed stereochemical composition"
                    .into(),
                rule_area: "P-9 stereochemical graph semantics".into(),
            });
        }

        // P-82.2.1: an identified isotope front descriptor has a specific
        // host grammar. Its unsupported or malformed body must not disappear
        // into a collection of unrelated parser failures.
        let modifier=if let Some(result)=crate::english::parse_halo_stereo(&input.name) {
            let p=result?;
            Some((p.graph,p.canonical_name,p.kind,p.decisions,true))
        } else if crate::english::has_recognized_leading_isotope_descriptor(&input.name) {
            let p=parse_isotopic_name(&input.name)?;
            Some((p.graph,p.canonical_name,p.kind,p.decisions,false))
        } else {None};
        if let Some((graph,canonical_name,selected_kind,mut decisions,halo_stereo))=modifier {
            crate::english::orthography::validate_complete_name_orthography(&canonical_name)
                .map_err(|message| NamingFailure::InvalidInput { message })?;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&canonical_name, selected_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        selected_kind, kind
                    ),
                });
            }

            append_p52_2_5_2_selected_nonphane_decision(&canonical_name, &mut decisions);
            append_public_name_writing_decisions(
                &canonical_name,
                selected_kind,
                &mut decisions,
            );
            append_p64_source_authority(&input.name, selected_kind, &mut decisions);
            if halo_stereo {
                // P-12.4: the AST, atom numbering and CIP site have been
                // checked. Exact typography qualifies the supplied name
                // separately from the graph and selected spelling.
                let canonical=crate::name_analysis::NameProperties::known(
                    &canonical_name,crate::english::general::NameDesignation::Preferred,
                    Some(false),"P-59.2.5/P-91.3/P-92.2.1.1");
                let supplied=if input.name==canonical_name {canonical.clone()} else {
                    crate::name_analysis::NameProperties::unknown(&input.name,"noncanonical stereo haloalkane spelling")
                };
                supplied.check(input.kind)?;
                *evidence=Some(crate::name_analysis::NameEvidence{migrated:true,supplied,canonical});
            }
            return Ok(NameParseResult {
                graph,
                canonical_name,
                language: NamingLanguage::English,
                kind: selected_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-72/P-77: independently interpreted ionic component AST; naming
        // is subsequent selected-form analysis, not a graph-construction gate.
        if let Some(analysis) = crate::english::ionic_plan::analyze_ionic_name(&input.name)? {
            let input_designation = analysis.supplied_designation;
            let input_section=if analysis.parsed.hydrohalide_adduct.is_some(){"P-77.1.2/P-77.1.3"}else{"P-12.1/P-72/P-75/P-77"};
            *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
                &input.name, input_designation, input_designation.map(|d| matches!(d, crate::english::general::NameDesignation::RetainedPreferred | crate::english::general::NameDesignation::RetainedGeneral)),
                &analysis.preferred, input_section));
            if let Some(proof)=evidence.as_mut() {
                if let Some(allowed)=analysis.supplied_general_use {proof.supplied.general_use=Some(allowed);}
                if let Some(issue)=analysis.qualification_issue.clone() {proof.supplied.qualification_issue=Some(issue);}
            }
            if input.kind == Some(NameKind::Preferred)
                && !input_designation.is_some_and(|d| d.satisfies(NameKind::Preferred))
            {
                return Err(NamingFailure::Unsupported{feature:"ionic structure interpreted; exact supplied spelling has no verified PIN status".into(),rule_area:"P-12.1/P-72/P-77".into()});
            }
            if input.kind == Some(NameKind::Retained)
                && !input_designation.is_some_and(|d| d.satisfies(NameKind::Retained)) {
                return Err(NamingFailure::Unsupported {
                    feature: "no reviewed retained designation for this complete supplied ionic name".into(),
                    rule_area: "P-12.3/P-77".into(),
                });
            }
            let selected = if matches!(input.kind,Some(NameKind::Systematic|NameKind::Retained)) {
                match crate::english::ionic_plan::plan_ionic_graph(&analysis.parsed.graph) {
                    Ok(Some(plan)) => plan.render(input.kind.unwrap()),
                    Ok(None) => Err(NamingFailure::Unsupported {
                        feature: "systematic ionic selection unavailable".into(),
                        rule_area: "P-72/P-77".into(),
                    }),
                    Err(e) => Err(e),
                }
            } else {
                analysis.preferred
            };
            let input_note = RuleDecision {
                rule_id: if analysis.parsed.hydrohalide_adduct.is_some(){"en.iupac2013.p-77.1.3"}else{"en.iupac2013.p12.1"}.into(),
                source_section: if analysis.parsed.hydrohalide_adduct.is_some(){"P-77.1.3"}else{"P-12.1/P-12.4"}.into(),
                summary: format!(
                    "interpreted supplied ionic form separately from canonical selection; supplied designation: {:?}; retained general anion: {}",
                    input_designation, analysis.parsed.retained_general_anion
                ),
            };
            let (canonical_name, kind, mut decisions, mut warnings) = match selected {
                Ok(named) => (named.name, named.kind, named.decisions, named.warnings),
                Err(error) if input.kind.is_some() => return Err(error),
                Err(error) => {
                    // P-12.4: successful interpretation survives unavailable
                    // selected analysis; no PIN is invented for this input.
                    (
                        input.name.clone(),
                        NameKind::Systematic,
                        vec![],
                        vec![format!(
                            "structure parsed; selected ionic naming analysis unavailable: {error:?}"
                        )],
                    )
                }
            };
            // P-72.2.2.2.1.1: inverse construction explicitly chooses a
            // localized contributor, even if selected naming is unavailable.
            if analysis.parsed.component_asts.iter().any(|ast|matches!(ast,
                crate::english::ionic_plan::IonicComponentAst::Organic {
                    site:crate::english::ionic_plan::OrganicIonicSiteAst::ChalcogenAcid(site),..
                } if site.is_mixed())) {
                let warning=crate::english::chalcogen_acid::LOCALIZED_ANION_WARNING;
                if !warnings.iter().any(|w|w==warning) {warnings.push(warning.into());}
            }
            if canonical_name != input.name
                || !input_designation.is_some_and(|d| d.satisfies(NameKind::Preferred))
            {
                warnings.push(format!("supplied ionic form designation {:?} is independent of the canonical name's designation",input_designation));
            }
            if analysis.parsed.hydrohalide_adduct.is_none()
                && input_designation==Some(crate::english::general::NameDesignation::GeneralSystematic)
                && analysis.parsed.graph.components.iter().any(|c|c.count>1) {
                decisions.push(crate::english::plan::decision("P-16.3.5","retained the explicit complete-component multiplication in the supplied General construction independently of selected PIN availability"));
            }
            decisions.push(input_note);
            return Ok(NameParseResult {
                graph: analysis.parsed.graph,
                canonical_name,
                language: NamingLanguage::English,
                kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings,
            });
        }
        // P-21.2.2/P-61.3.2/P-12.4: interpret the homogeneous AST first;
        // canonical analysis is separate from construction and PIN eligibility.
        if let Some(parsed) =
            crate::english::organic_parser::parse_homogeneous_halide_name(&input.name)?
        {
            if matches!(input.kind, Some(NameKind::Preferred | NameKind::Retained)) {
                return Err(NamingFailure::Unsupported{feature:"carbon-free homogeneous halide is preselected, not an organic PIN or retained name".into(),rule_area:"P-12.2/P-21.2.2".into()});
            }
            // P-12.4: every selected-analysis outcome is data after direct
            // construction, including errors (not only an outside-domain None).
            let selected = crate::english::plan::plan_homogeneous_halogen_graph(&parsed.graph)
                .and_then(|p| p.ok_or_else(|| {
                    if parsed.graph.atoms.len() > 256 {
                        NamingFailure::ResourceLimit { resource: "homogeneous selected-name planner total atoms".into(), limit: 256, actual: parsed.graph.atoms.len(), rule_area: "P-12.4/P-21.2.2 implementation budget".into() }
                    } else { NamingFailure::Unsupported { feature: "homogeneous selected-name planner unavailable for interpreted structure".into(), rule_area: "P-12.4/P-21.2.2 selected analysis".into() } }
                }))
                .and_then(|p| p.structure.ok_or_else(|| NamingFailure::Internal { message: "owning homogeneous analysis plan omitted its mapped structure".into() }))
                .and_then(|p| p.render());
            let d = selected.as_ref().ok().filter(|n|n.name == input.name)
                .map(|_|crate::english::general::NameDesignation::Preselected);
            *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
                &input.name, d, Some(false), &selected, "P-12.2/P-21.2.2"));
            let named = match selected {
                Ok(named) => named,
                Err(reason) => return Ok(NameParseResult {
                    graph: parsed.graph, canonical_name: input.name.clone(), language: NamingLanguage::English,
                    kind: NameKind::Systematic, rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: vec![RuleDecision {rule_id:"en.iupac2013.p21.2.2".into(),source_section:"P-21.2.2".into(),summary:"interpreted actual homogeneous parent and halo sites independently of selected-name analysis".into()}],
                    warnings: vec![format!("structure parsed; canonical preselected analysis unavailable: {reason:?}")],
                }),
            };
            let mut warnings = named.warnings;
            if named.name != input.name {
                warnings.push("input structure interpreted independently; selected preselected spelling differs".into());
            }
            return Ok(NameParseResult {
                graph: parsed.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings,
            });
        }
        // P-12.1/.2/P-29.3.2/P-16.5: direct mononuclear AST construction
        // is separate from the requested selected-name/retained-name policy.
        if let Some(parsed) = crate::english::organic_parser::parse_mononuclear_name(&input.name)? {
            let analysis = crate::english::plan::plan_mononuclear_halogen_graph(&parsed.graph)
                .and_then(|plan| {
                    plan.ok_or_else(|| NamingFailure::Unsupported {
                        feature: "mononuclear selected-name analysis unavailable".into(),
                        rule_area: "P-61.3.2".into(),
                    })
                })
                .and_then(|plan| {
                    let mapped = plan.structure.unwrap();
                    let designation = mapped.mononuclear_designation();
                    mapped.render().map(|named| (designation, named))
                });
            let (designation, mut named) = match analysis {
                Ok(value) => value,
                Err(reason) => {
                    *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
                        &input.name, parsed.syntax_qualified.then_some(crate::english::general::NameDesignation::GeneralSystematic), Some(false), &Err(reason.clone()), "P-12.4/P-16/P-57/P-61.3.2"));
                    // P-12.4: successful chemical interpretation remains
                    // available without generator support. A PIN/retained
                    // request still requires affirmative designation evidence.
                    if matches!(input.kind, Some(NameKind::Preferred | NameKind::Retained)) {
                        return Err(NamingFailure::Unsupported {
                            feature: format!(
                                "structure interpreted; requested name designation unavailable: {reason:?}"
                            ),
                            rule_area: "P-12.1/P-12.3".into(),
                        });
                    }
                    if input.kind==Some(NameKind::Systematic) && !parsed.syntax_qualified {
                        return Err(NamingFailure::Unsupported{feature:"source mononuclear writing qualification unresolved".into(),rule_area:"P-16/P-57".into()});
                    }
                    return Ok(NameParseResult{graph:parsed.graph,canonical_name:input.name.clone(),language:NamingLanguage::English,kind:NameKind::Systematic,rule_set:RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                        decisions:vec![RuleDecision{rule_id:"en.iupac2013.p61.3.2.heteroatom-halogen-prefix".into(),source_section:"P-61.3.2".into(),summary:"interpreted parent and child free valences into actual bonds before selected-form analysis".into()}],
                        warnings:vec![format!("selected-name analysis unavailable after structure interpretation: {reason:?}")]});
                }
            };
            let exact = named.name == input.name;
            if input.kind == Some(NameKind::Preferred)
                && (!designation.satisfies(NameKind::Preferred) || !exact || !parsed.syntax_qualified || parsed.general_form)
            {
                return Err(NamingFailure::Unsupported{feature:"structure parsed, but this spelling/domain is not an established organic PIN".into(),rule_area:"P-12.1/P-12.2/P-16.5.1.3".into()});
            }
            if input.kind == Some(NameKind::Retained) {
                return Err(NamingFailure::Unsupported{feature:"no retained-name identity established for this mononuclear halogen derivative".into(),rule_area:"P-12.3".into()});
            }
            // P-12.4/P-16/P-57: source flags come from typed lexical units;
            // selected-name differences do not establish general permission.
            let supplied_designation = if !parsed.syntax_qualified {None}
                else if parsed.general_form {Some(crate::english::general::NameDesignation::GeneralSystematic)}
                else if exact {Some(designation)} else {None};
            *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
                &input.name, supplied_designation, Some(false), &Ok(named.clone()), "P-12.1/P-12.2/P-16.5/P-61.3.2"));
            if input.kind == Some(NameKind::Systematic) && !exact {
                if supplied_designation.is_none() {
                    return Err(NamingFailure::Unsupported{feature:"structure interpreted; a source-permitted general spelling was not established".into(),rule_area:"P-16.5 general-form eligibility".into()});
                }
                // P-16.5: unambiguous general enclosure omission retains its
                // own status; canonical selected-name generation is optional analysis.
                named.name = input.name.clone();
                named.kind = NameKind::Systematic;
            } else if input.kind == Some(NameKind::Systematic)
                && !designation.satisfies(NameKind::Systematic)
            {
                return Err(NamingFailure::Unsupported{feature:"selected PIN spelling does not meet the current general-systematic request policy".into(),rule_area:"P-12.1 request policy".into()});
            }
            if !exact {
                named.warnings.push(if supplied_designation.is_some() {
                    "input uses a source-qualified general form; lexical component and writing properties were retained before separate selected-name analysis".into()
                } else {"input was structurally interpreted; its spelling was not classified as a permitted general form, and the returned canonical name was analyzed separately".into()});
            }
            append_public_name_writing_decisions(&named.name, named.kind, &mut named.decisions);
            return Ok(NameParseResult {
                graph: parsed.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: named.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: named.warnings,
            });
        }

        if let Some(parsed)=crate::english::nitrile_ester::parse(input,evidence)? {return Ok(parsed);}
        // P-66.6.3/P-12.4: actual external chalcogen source construction
        // carries source properties independently of optional PIN output.
        if let Some(parsed)=crate::english::parse_mapped_ring_chalcogen_source(input,evidence)? {return Ok(parsed);}

        // P-66.1.3/.5.1/P-12.4: direct simple cyclic-amide source grammar
        // carries its own properties before legacy compatibility parse routes.
        if let Some(parsed)=crate::english::parse_direct_carbon_amide_public(input,evidence)? {return Ok(parsed);}
        // P-15.3/P-66.1.1.4.4: source parent copies and N-acyl links
        // carry independent structural and naming-property evidence.
        if let Some(parsed)=crate::english::n_parent_link::parse_public(input,evidence)? {return Ok(parsed);}

        // P-14.3.3/P-65.1.1: interpret the migrated inverse grammar before
        // optional PIN analysis. A legal general spelling is not rejected just
        // because the generator prefers the retained or fully locanted name.
        if let Some(analysis) = crate::english::organic_parser::analyze_organic_name(&input.name)? {
            let retained_amino_pending=crate::english::organic_parser::retained_amino_ast_preference_pending(&analysis.parsed.ast);
            let amino_pin_unassigned=crate::english::plan::amido_prefix::amino_source_without_selected_pin(&analysis.parsed.ast);
            // P-12/P-14.3.3/P-65.1.1: only exact selected spelling inherits
            // the selected designation; a distinct admitted general AST does not.
            // P-100/P-103/P-12: the supplied retained amino-acid spelling has its
            // own retained/general status; structural parent equivalence cannot
            // copy the selected semisystematic name's designation onto it.
            let designation = if let Some(source)=crate::english::plan::amido_prefix::amino_source_designation(&input.name) {
                source
            } else if analysis.parsed.ast.unqualified_syntax {
                None
            } else if amino_pin_unassigned {
                Some(crate::english::general::NameDesignation::GeneralSystematic)
            } else if analysis.parsed.ast.general_form {
                if matches!(analysis.parsed.ast.principal,crate::english::organic_parser::OrganicPrincipalAst::Polyacid {..}) {
                    Some(crate::english::general::retained_acid_designation(&input.name).unwrap_or(crate::english::general::NameDesignation::GeneralSystematic))
                } else if let Some(designation)=crate::english::organic_parser::carbonyl_name_designation(&input.name) {designation}
                else {Some(crate::english::general::NameDesignation::GeneralSystematic)}
            } else if analysis.input_is_preferred == Some(true) {
                analysis.preferred.as_ref().ok().and_then(|n|n.iupac_designation())
            } else { None };
            let retained = designation.map(|d| matches!(d, crate::english::general::NameDesignation::RetainedPreferred | crate::english::general::NameDesignation::RetainedGeneral));
            *evidence = Some(crate::name_analysis::NameEvidence::from_selection(
                &input.name, designation, retained, &analysis.preferred, "P-12.1/P-14.3.3/P-65.1.1"));
            // P-12.4/P-65.1.2/P-103: known General use and unknown PIN
            // are different properties of this independently interpreted graph.
            if (retained_amino_pending||analysis.source_preference_issue.is_some()) && !analysis.parsed.ast.unqualified_syntax {
                if let Some(proof)=evidence.as_mut() {
                    proof.supplied.general_use=Some(true);
                    if proof.supplied.is_retained.is_none() {proof.supplied.is_retained=Some(false);}
                    proof.supplied.qualification_issue=analysis.preferred.as_ref().err().cloned();
                    proof.canonical.general_use=Some(true);
                }
                if input.kind==Some(NameKind::Preferred) {
                    if let Err(e)=&analysis.preferred {return Err(e.clone());}
                }
            }
            if input.kind == Some(NameKind::Preferred) && !designation.is_some_and(|d|d.satisfies(NameKind::Preferred))
            {
                return Err(NamingFailure::Unsupported {
                    feature:
                        "structure parsed; the supplied spelling is not established as preferred"
                            .into(),
                    rule_area: "P-12.3/P-14.3.3/P-65.1.1 preferred-form validation".into(),
                });
            }
            let mut warnings = Vec::new();
            let (canonical_name, mut decisions, kind) = match analysis.preferred {
                Ok(named)
                    if input.kind == Some(NameKind::Systematic)
                        && analysis.parsed.ast.general_form =>
                {
                    (input.name.clone(), named.decisions, NameKind::Systematic)
                }
                Ok(named) => {
                    // P-12: a request cannot relabel a retained PIN as a
                    // general systematic result. Preserve the existing request
                    // policy for non-general spellings and the actual properties.
                    if input.kind == Some(NameKind::Systematic)
                        && !public_name_kind_matches(&named.name, named.kind, NameKind::Systematic)
                    {
                        return Err(NamingFailure::Unsupported { feature:"parsed spelling does not satisfy the systematic request policy; no separate general form was supplied".into(),rule_area:"P-12.1/P-12.3 request eligibility".into() });
                    }
                    (named.name, named.decisions, named.kind)
                }
                Err(reason) => {
                    warnings.push(format!(
                        "structure interpreted; preferred-name analysis unavailable: {reason:?}"
                    ));
                    (input.name.clone(), Vec::new(), NameKind::Systematic)
                }
            };
            if input.kind == Some(NameKind::Retained)
                && (analysis.parsed.ast.general_form
                    || !public_name_kind_matches(&input.name, kind, NameKind::Retained))
            {
                return Err(NamingFailure::Unsupported {
                    feature: "parsed spelling has no established retained-name eligibility".into(),
                    rule_area: "P-12.3 retained-name status".into(),
                });
            }
            if analysis.parsed.ast.general_form && !analysis.parsed.ast.unqualified_syntax {
                warnings.push("input uses a source-permitted general form; canonical-name designation does not classify the input spelling as PIN".into());
            }
            if analysis.parsed.ast.carbonyl_spelling==Some(crate::english::organic_parser::CarbonylParentSpelling::Acetone) {
                // P-64.2.1.2: this source-parent operation actually built
                // the graph; its retained General status is not the PIN output.
                decisions.push(crate::english::plan::decision("P-64.2.1","P-64.2.1.2: interpreted the retained general acetone parent and its actual prefix substitutions independently of preferred-parent selection"));
            }
            decisions.push(RuleDecision { rule_id: "en.iupac2013.p14.3.3".into(), source_section: "P-14.3.3".into(), summary: "interpreted parent, suffix, prefix locants and actual bonds before preferred-form analysis".into() });
            append_public_name_writing_decisions(&canonical_name, kind, &mut decisions);
            return Ok(NameParseResult {
                graph: analysis.parsed.graph,
                canonical_name,
                language: NamingLanguage::English,
                kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings,
            });
        }

        // P-12/P-21-P-24/P-31: the hydrocarbon AST owns its complete
        // graph before optional canonical/PIN selection, including failure.
        if let Some(parsed)=crate::english::parse_public_hydrocarbon_name(input,evidence)? {return Ok(parsed);}

        // P-31.2.3.3.1 retained partially saturated mancude parents are a
        // table-defined general-name category. Reconstruct their graphs via
        // the corresponding preferred hydro/indicated-H grammar before the
        // broad parser inventory; this is one category route, not a set of
        // name-specific public branches.
        if let Ok(result) = parse_p31_retained_partially_saturated_mancude(&input.name) {
            let parsed_kind = NameKind::Retained;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-65.1.4.1 explicitly reclassifies performic, peracetic, and
        // related retained peroxy spellings as general names. Resolve this
        // finite source set before broad retained-functional-parent parsing,
        // which otherwise classifies the old contracted spellings as
        // retained-kind names and loses the 2013 preferred/general change.
        if let Ok(result) = parse_p65_1_4_source(&input.name, input.kind) {
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-65.1.5, PDF pp. 582-585: exact source names must precede broad
        // retained-acid and sulfur-name parsers. This also enforces the
        // source's explicit rejection of obsolete retained dicarboxylic-acid
        // analogues and an intrinsically ambiguous thioperoxo prefix.
        match parse_p65_1_5_source(&input.name, input.kind) {
            Ok(result) => {
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p65_1_5_rejected_source_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        if p65_1_6_rejected_source_name(&input.name) {
            return Err(NamingFailure::InvalidInput {message:format!("{} is explicitly displaced by P-65.1.6",input.name)});
        }

        // P-65.1.7.2-.5, PDF pp. 588-593: parse acyl groups as fragments
        // with one, two, or three typed free valences, not as
        // hydrogen-complete molecules.
        match parse_p65_1_7_source(&input.name, input.kind) {
            Ok(result) => {
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p65_1_7_rejected_source_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-65.1.8.1-.3, PDF pp. 593-594: admit the directly reviewed
        // nitroformic/formyl-prefix structures and reject displayed names
        // displaced by carbonic-acid replacement or systematic acyl rules.
        match parse_p65_1_8_source(&input.name, input.kind) {
            Ok(result) => {
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: NameKind::Preferred,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(_) => {}
        }

        // P-65.2.2: only the residual S-linked examples use this route.
        if let Ok(result) = parse_p65_2_2_source_molecule(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "{} is {:?}, not {kind:?}",
                        result.canonical_name, result.kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-69.0/P-69.1, PDF pp. 775-776: Groups 13-16
        // organometallic compounds reuse P-68 substitutive parent-hydride
        // nomenclature before the generic inorganic boundary.
        if let Ok(result) = parse_p69_1(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name kind {:?} does not match requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-69.2.3, PDF p. 777: both -ido ligand forms and the permitted
        // substituent-prefix alternatives denote the same source graphs,
        // but this transition-metal route supplies systematic names only.
        if let Ok(result) = parse_p69_2_3(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name kind {:?} does not match requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-63.1.1, PDF pp. 525-526: distinguish the retained names admitted
        // only in general nomenclature from their preferred systematic names.
        match parse_p63_1_1_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_1_1_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.1.2, PDF pp. 526-530: preserve method-(1)/(2)/(3)
        // distinctions for the directly displayed hydroxy structures.
        match parse_p63_1_2_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_1_2_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.1.3, PDF p. 530: these two names are explicitly displaced
        // by retained preselected acid names and must not fall through to a
        // generic parent/suffix parser.
        if p63_1_3_rejected_name(&input.name) {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "P-63.1.3 explicitly excludes `{}` in favor of a retained acid name",
                    input.name
                ),
            });
        }

        // P-63.1.5, PDF pp. 531-532: the displayed set includes
        // heterocycles, divalent-prefix assemblies, and mixed O/S graphs
        // beyond the simple alkane chalcogenol grammar.
        match parse_p63_1_5_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_1_5_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.2.1, PDF pp. 532-533: the five displayed structures exercise
        // substitutive, retained, multiplicative, and parent-hydride routes.
        if let Ok((graph, result)) = parse_p63_2_1_source(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name kind {:?} does not match requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: result.name,
                language: result.language,
                kind: result.kind,
                rule_set: result.rule_set,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }

        // P-63.2.2, PDF pp. 533-534: these prefix names denote fragments
        // with one or two explicit free valences rather than complete
        // neutral molecules.
        match parse_p63_2_2_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_2_2_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.2.3, PDF pp. 534-535: only unsubstituted anisole is
        // retained for PINs; substituted anisole forms remain general names
        // while their PINs use methoxybenzene or a senior ring assembly.
        match parse_p63_2_3_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_2_3_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.2.4, PDF pp. 535-537: preserve the method choice among
        // substitutive, functional-class, multiplicative,
        // skeletal-replacement, and phane nomenclature.
        match parse_p63_2_4_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_2_4_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.2.5, PDF pp. 537-539: the displayed S/Se/Te ethers exercise
        // substitutive, functional-class, multiplicative,
        // skeletal-replacement, and phane methods.
        match parse_p63_2_5_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_2_5_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.3.1, PDF pp. 539-540: retain the source distinction among
        // substitutive, functional-class, multiplicative, skeletal-
        // replacement, and phane names. The section's two not-recommended
        // construction families must not leak into a generic parser.
        match parse_p63_3_1_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_3_1_nonrecommended_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.3.2, PDF pp. 540-541: mixed O/S/Se/Te chains use compound
        // substituent prefixes or element-locanted functional-class names;
        // the printed ester-like and reverse-alphabetical alternatives are
        // explicit negative boundaries.
        match parse_p63_3_2_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_3_2_rejected_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.4.1, PDF pp. 541-542: `peroxol` is the preferred suffix;
        // functional-class hydroperoxide names remain general alternatives,
        // while `hydroperoxy` is used before a senior characteristic group.
        if let Ok((graph, result)) = parse_p63_4_1_source(&input.name, input.kind) {
            return Ok(NameParseResult {
                graph,
                canonical_name: result.name,
                language: result.language,
                kind: result.kind,
                rule_set: result.rule_set,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }

        // P-63.4.2, PDF pp. 542-543: oriented X-YH replacement suffixes
        // and the two prefix methods retain distinct preferred/general
        // status. Former sulfenic/selenenic/tellurenic acid names are
        // displaced by this section.
        match parse_p63_4_2_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_4_2_obsolete_acid_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.5, PDF pp. 543-544: exact source routes preserve the choice
        // among retained, Hantzsch-Widman, large-ring skeletal, bridged,
        // detachable-prefix, and additive cyclic names.
        if let Ok((graph, result)) = parse_p63_5_source(&input.name, input.kind) {
            return Ok(NameParseResult {
                graph,
                canonical_name: result.name,
                language: result.language,
                kind: result.kind,
                rule_set: result.rule_set,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }

        // P-63.6, PDF pp. 544-545: source routes preserve the distinction
        // among acid-derived prefixes, general alkyl/aryl prefixes,
        // functional-class names, and multiplicative names. Multiplication
        // of acyclic hydrocarbon parents is explicitly forbidden.
        match parse_p63_6_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p63_6_forbidden_acyclic_multiplicative_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.7, PDF pp. 545-547: this is the Chapter 6 seniority join for
        // hydroxy/peroxol, amine/imine, ether, peroxide, and their chalcogen
        // analogues. Exact source routes retain all printed parent-choice,
        // suffix-count, substituent-count, and alphabetical-order decisions.
        match parse_p63_7_source(&input.name, input.kind) {
            Ok((graph, result)) => {
                return Ok(NameParseResult {
                    graph,
                    canonical_name: result.name,
                    language: result.language,
                    kind: result.kind,
                    rule_set: result.rule_set,
                    decisions: result.decisions,
                    warnings: result.warnings,
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. }) if p63_7_rejected_name(&input.name) => {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-63.8.1-.3, PDF pp. 547-548: exact source routes preserve
        // retained versus compound-suffix anions, multiplicative suffixes,
        // the real cyclic germanium heterocycle, and substitutive partial
        // salts.
        if let Ok((graph, result)) = parse_p63_8_source(&input.name, input.kind) {
            return Ok(NameParseResult {
                graph,
                canonical_name: result.name,
                language: result.language,
                kind: result.kind,
                rule_set: result.rule_set,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }

        // P-65.1.1.2.1-.3, PDF pp. 569-571: general retained acid names
        // carry a retained-name kind and reconstruct their molecular graphs.
        // P-65.1.1.2.4 obsolete trivial names are an invalid boundary rather
        // than a fallthrough to the generic organic parser.
        match parse_p65_1_1_retained_general(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name kind {:?} does not match requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p65_1_1_rejected_retained_acid(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-65.1.2.2.2/P-65.2.1.4 and P-68.3.1.2.1 print
        // hydrazinecarboxylic acid from complementary acid-parent and
        // hydrazine-parent viewpoints. Let the later, more specific
        // hydrazine rule own the canonical parse while retaining the P-65
        // dependency in its decision trace.
        if input.name == "hydrazinecarboxylic acid"
            && let Ok(mut result) = parse_p68_3_1_2(&input.name)
        {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            append_p65_2_1_dependency(
                &result.graph,
                &mut result.canonical_name,
                &mut result.decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-65.1.2, PDF pp. 572-576: source examples outside the generic
        // acyclic oxygen slice retain their heteroatom replacement skeleton
        // and explicit acid-suffix locants through a graph-backed route.
        match parse_p65_1_2_source(&input.name, input.kind) {
            Ok(result) => {
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(error @ NamingFailure::InvalidInput { .. })
                if p65_1_2_rejected_source_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-65.1.2.2.3, PDF p. 574: when the acid group is subordinate,
        // retain it as `carboxy` and describe the ketonic carbonyl by `oxo`.
        // These are prefix fragments with one explicit free valence, not
        // hydrogen-complete acid molecules.
        if let Ok(result) = parse_p65_1_2_2_3_prefix(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-65.1.3: only the residual unprojected source domains.
        if let Ok(result) = parse_p65_1_3_source(&input.name, input.kind) {
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-62.6.2, PDF p. 524: the two inorganic-acid adduct names are
        // systematic because this edition cannot assign them PINs; only the
        // methanesulfonic-acid adduct is explicitly preferred.
        if let Ok((graph, result)) = parse_p62_6_2_source(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name kind {:?} does not match requested {:?}",
                        result.kind, kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: result.name,
                language: result.language,
                kind: result.kind,
                rule_set: result.rule_set,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }

        // P-67.1.3.2 owns ester construction even when P-68.5 repeats the
        // same halogen-containing source name as a cross-reference.
        if let Ok(graph) = parse_p67_1_3_mononuclear_ester(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.3.2 inverse route did not reproduce the ester PIN".into(),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }

        // P-20/P-21 own the identity and category of every acyclic parent
        // hydride. Resolve this typed grammar before later cross-reference
        // tables, which otherwise can relabel a preselected homogeneous or
        // alternating chain as Preferred. Names deliberately excluded by the
        // P-21 grammar, such as nitrogen-containing alternating chains, still
        // continue to their governing functional-class route.
        match parse_acyclic_parent_hydride(&input.name) {
            Ok(result) => {
                let kind = parent_hydride_kind(&result);
                if let Some(requested) = input.kind
                    && !public_name_kind_matches(&input.name, kind, requested)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            kind, requested
                        ),
                    });
                }
                let section = parent_hydride_source_section(&result);
                let mut decisions = vec![RuleDecision {
                    rule_id: rule_id_for_section(section),
                    source_section: section.into(),
                    summary:
                        "parsed a P-21 acyclic parent-hydride name and constructed ChemicalGraphV1"
                            .into(),
                }];
                append_p52_parent_hydride_selection_decision(&result, &mut decisions);
                append_p53_acyclic_retained_parent_decision(&result.name, &mut decisions);
                append_p58_homogeneous_heteroacyclic_decision(&result, &mut decisions);
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.name,
                    language: NamingLanguage::English,
                    kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions,
                    warnings: Vec::new(),
                });
            }
            Err(_) => {}
        }

        // P-68.5.0-.3, PDF pp. 773-775: Group 17 source names and their
        // cross-referenced earlier-section routes precede generic halogen,
        // acid, and amine parsing.
        match parse_p68_5(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name kind {:?} does not match requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message }) if p68_5_rejected_name(&input.name) => {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.4.0-.3.8, PDF pp. 767-773: Group 16 parent hydrides and
        // class-name alternatives precede generic heteroatom and
        // functional-class parsing.
        match parse_p68_4(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name kind {:?} does not match requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                let mut decisions = result.decisions;
                append_public_name_writing_decisions(
                    &result.canonical_name,
                    result.kind,
                    &mut decisions,
                );
                append_p64_source_authority(&input.name, result.kind, &mut decisions);
                return Ok(NameParseResult {
                    graph: result.graph,
                    canonical_name: result.canonical_name,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message }) if p68_4_rejected_name(&input.name) => {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.3.2-.3, PDF pp. 761-766: P/As/Sb/Bi parent hydrides,
        // suffixes, and preselected prefixes precede generic heteroatom
        // and functional-class parsing.
        match parse_p68_3_2(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                let mut decisions = result.decisions;
                append_public_name_writing_decisions(
                    &result.canonical_name,
                    result.kind,
                    &mut decisions,
                );
                append_p64_source_authority(&input.name, result.kind, &mut decisions);
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message }) if p68_3_2_rejected_name(&input.name) => {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(error @ NamingFailure::Ambiguous { .. }) if p68_3_2_ambiguous_name(&input.name) => {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-68.3.1.4, PDF pp. 760-761: polyazane parents and triazene
        // replacements for former diazoamino names precede generic chain
        // and amine parsing.
        match parse_p68_3_1_4(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if p68_3_1_4_rejected_name(&input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.3.1.3.1-.2.3, PDF pp. 753-756: diazene-based PINs take
        // priority over traditional azo constructions, including before
        // generic aromatic and suffix-parent parsing.
        match parse_p68_3_1_3(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if p68_3_1_3_rejected_name(&input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(error @ NamingFailure::Ambiguous { .. })
                if p68_3_1_3_ambiguous_name(&input.name) =>
            {
                return Err(error);
            }
            Err(_) => {}
        }

        // P-68.3.1.2, PDF pp. 749-753: hydrazine-family PINs and their
        // allowed general class names must be classified before the generic
        // amine, amide, imine, and carbonyl-family parsers.
        match parse_p68_3_1_2(&input.name) {
            Ok(mut result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                append_p65_2_1_dependency(
                    &result.graph,
                    &mut result.canonical_name,
                    &mut result.decisions,
                );
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if p68_3_1_2_rejected_name(&input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.3.1.1, PDF pp. 745-749: hydroxylamine substitution and
        // N-hydroxy/N-alkoxy imine PIN selection precede generic amine,
        // amide, and oxime-like parsing.
        match parse_p68_3_1_1(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if p68_3_1_1_rejected_name(&input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-67.1.4.2, PDF pp. 708-709: a complete borane/silane substituent
        // prefix is a preferred acid-derived group. Resolve that exact prefix
        // before P-68's broader Group 13/14 systematic parent-hydride parser;
        // embedded prefixes in complete P-68 molecule names do not match an
        // end suffix here and continue to their later route.
        if [
            "boranyl",
            "boranediyl",
            "boranetriyl",
            "boranylidene",
            "boranylidyne",
            "silyl",
            "silanediyl",
            "silanetriyl",
            "silanetetrayl",
            "silanylidene",
            "silanylidyne",
        ]
        .iter()
        .any(|suffix| input.name.ends_with(suffix))
            && let Ok(graph) = parse_p67_1_4_acid_prefix(&input.name)
            && p67_1_4_prefix_source_section(&input.name) == "P-67.1.4.2"
        {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }

        // P-68.2.1-.3, PDF pp. 739-741: Group 14 parent hydrides and their
        // method-(1)/(2) prefixes precede generic parent-hydride parsing.
        match parse_p68_2_group14(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                let mut decisions = result.decisions;
                append_public_name_writing_decisions(
                    &result.canonical_name,
                    result.kind,
                    &mut decisions,
                );
                append_p64_source_authority(&input.name, result.kind, &mut decisions);
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message }) if p68_2_rejected_name(&input.name) => {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.1.6, PDF pp. 735-738: organic Lewis-adduct names preserve
        // the drawn donor-to-acceptor connection and are explicitly non-PIN
        // systematic names.
        match parse_p68_1_6_adduct(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message }) if p68_1_6_rejected_name(&input.name) => {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.1.4-.5, PDF pp. 729-731: retained boron-acid functions and
        // suffix-first naming are more specific than generic heteroatom
        // functional parsing.
        match parse_p68_1_functional(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if p68_1_functional_rejected_name(&input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-68.1.1-.3, PDF pp. 724-729: resolve preselected Group 13 parent
        // hydrides and their method-(2) substituent prefixes before generic
        // parent-hydride parsing.
        match parse_p68_1_group13(&input.name) {
            Ok(result) => {
                if let Some(kind) = input.kind
                    && !public_name_kind_matches(&input.name, result.kind, kind)
                {
                    return Err(NamingFailure::InvalidInput {
                        message: format!(
                            "name category is {:?}; caller requested {:?}",
                            result.kind, kind
                        ),
                    });
                }
                return Ok(NameParseResult {
                    graph: result.graph,
                    language: NamingLanguage::English,
                    kind: result.kind,
                    canonical_name: result.canonical_name,
                    rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                    decisions: result.decisions,
                    warnings: Vec::new(),
                });
            }
            Err(NamingFailure::InvalidInput { message })
                if REQUIRES_P68_EXPLICIT_REJECTION
                    .iter()
                    .any(|candidate| *candidate == input.name) =>
            {
                return Err(NamingFailure::InvalidInput { message });
            }
            Err(_) => {}
        }

        // P-67.1.2.5.1: recognize imido complete derivatives before the
        // ordinary acid-halide route, because oxygen restoration alone would
        // erase the center-bound =N-R functional replacement.
        if let Ok(graph) = parse_p67_1_2_imido_halide_or_pseudohalide(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message:
                        "P-67.1.2.5.1 inverse route did not reproduce the imido derivative PIN"
                            .into(),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }

        // P-67.1.2.5 is the specific construction for noncarbon oxoacid
        // halides.  Some printed examples also occur in P-51.2's global
        // class survey; resolve the source-specific restored-acid graph first
        // so the cross-chapter citation does not replace its structural rule.
        if let Ok(graph) = parse_p67_1_2_acid_halide(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.2.5 inverse route did not reproduce the acid-halide PIN"
                        .into(),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_2_amide_or_hydrazide(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "P-67.1.2.6 inverse route produced `{}` instead of `{}`",
                        named.name, input.name
                    ),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_4_1_3_compound(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_4_5_halogen_prefix_benzene(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok((graph, parsed_kind)) = parse_p67_1_4_4_2_compound(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        // P-67.1.4.1.1.1: this retained name deliberately suppresses the
        // positional distinction between two nonisomorphic chalcogen graphs.
        if input.name == "thiophosphono" {
            return Err(NamingFailure::Ambiguous {
                message: "thiophosphono denotes either the O,S- or the S,O,O-chalcogen placement"
                    .into(),
            });
        }
        if let Ok(graph) = parse_p67_1_4_acid_prefix(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "P-67.1.4.1.1 inverse route reproduced `{}` instead of `{}`",
                        named.name, input.name
                    ),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_4_general_hydro_prefix(&input.name) {
            let parsed_kind = NameKind::Systematic;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        // P-67.1.5.2, PDF p. 713: parse the complete multi-center names and
        // recompute which noncarbon-acid derivative is principal from the
        // ordered attachment counts before accepting the inverse.
        if let Ok(result) = parse_p67_1_5_source_example(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.5.2 inverse did not reproduce the senior derivative name"
                        .into(),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_1_polyacid(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.2.1 inverse route did not reproduce the selected polyacid name"
                        .into(),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_2_functional_replacement(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_3_acid_halide_or_pseudohalide(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_4_amide_or_hydrazide(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_5_product(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_2_6_prefix(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if [
            "trimethyl isohypophosphate",
            "1,1,3,3-tetramethyltriphosphan-2-ol",
            "diiodo(thiocyanatido)orthosulfurous acid",
            "orthosulfurodiiodidothiocyanatidous acid",
        ]
        .contains(&input.name.as_str())
        {
            return Err(parse_p67_3_1_nonfundamental(&input.name)
                .expect_err("P-67.3.1 rejected historical name must remain invalid"));
        }
        if let Ok(result) = parse_p67_3_1_nonfundamental(&input.name) {
            let parsed_kind = result.kind;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p67_3_2_disulfurous_resolution(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: named.name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_3_mononuclear_salt(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.3.1 inverse route did not reproduce the salt PIN".into(),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_3_mononuclear_ester(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-67.1.3.2 inverse route did not reproduce the ester PIN".into(),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(graph) = parse_p67_1_3_mixed_anhydride(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != input.name {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "P-67.1.3.3 inverse route produced `{}` instead of `{}`",
                        named.name, input.name
                    ),
                });
            }
            return Ok(NameParseResult {
                graph,
                canonical_name: input.name.clone(),
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.1.1/.3/.4, PDF p. 428: these complete source names can also
        // be misread by generic functional or free-valence fragment
        // grammars. Resolve the complete construction
        // before fragment parsers, then require the normal public graph
        // route to reproduce the same PIN.
        if matches!(
            input.name.as_str(),
            "di(propan-2-ylidene)hydrazine"
                | "3-phospha-2,5,7-trisilaoctane"
                | "8-thia-2,4,6-trisiladecane"
        ) {
            let result = parse_advanced_parent_modification(&input.name)?;
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-51 inverse route did not reproduce the preferred construction"
                        .into(),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: named.decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.2.1/.2, PDF pp. 428-430: resolve the complete displayed
        // functional-class or substitutive PIN before topical parsers can
        // interpret only one embedded group. Re-run the public graph route
        // so forward and inverse classification cannot diverge.
        if p51_2_source_name(&input.name) {
            let result = parse_p51_2_source_example(&input.name)?;
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-51.2 inverse route did not reproduce the preferred construction"
                        .into(),
                });
            }
            let mut decisions = result.decisions;
            for decision in named.decisions {
                if !decisions.iter().any(|existing| {
                    existing.rule_id == decision.rule_id
                        && existing.source_section == decision.source_section
                }) {
                    decisions.push(decision);
                }
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.3.1-.3, PDF pp. 430-433: resolve complete displayed
        // multiplicative, skeletal-replacement, phane, class-seniority, and
        // substitutive-fallback PINs before a component parser can consume
        // only one terminal parent structure.
        if p51_3_source_name(&input.name) {
            let result = parse_p51_3_source_example(&input.name)?;
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-51.3 inverse route did not reproduce the preferred construction"
                        .into(),
                });
            }
            let mut decisions = result.decisions;
            for decision in named.decisions {
                if !decisions.iter().any(|existing| {
                    existing.rule_id == decision.rule_id
                        && existing.source_section == decision.source_section
                }) {
                    decisions.push(decision);
                }
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.4.2.1/.7, PDF pp. 436-437: accept the explicitly displayed
        // non-PIN metal and alternative unsaturated-heterocycle names without
        // promoting either category to preferred status.
        if p51_4_general_source_name(&input.name) {
            let result = parse_p51_4_general_source_name(&input.name)?;
            let parsed_kind = NameKind::Systematic;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            if let Some(preferred_name) = result.preferred_name_for_round_trip.as_deref() {
                let named = self.name_graph(
                    &result.graph,
                    &NamingOptions {
                        language: NamingLanguage::English,
                        kind: NameKind::Preferred,
                    },
                )?;
                if named.name != preferred_name {
                    return Err(NamingFailure::InvalidInput {
                        message:
                            "P-51.4 general-name graph did not reproduce its displayed preferred name"
                                .into(),
                    });
                }
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.4.1-.2, PDF pp. 434-437: complete skeletal-replacement
        // structures and source negative boundaries precede parent-fragment
        // routes. Forward re-evaluation keeps the applicability facts and
        // canonical preferred spelling synchronized.
        if p51_4_source_name(&input.name) {
            let result = parse_p51_4_source_example(&input.name)?;
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-51.4 inverse route did not reproduce the preferred construction"
                        .into(),
                });
            }
            let mut decisions = result.decisions;
            for decision in named.decisions {
                if !decisions.iter().any(|existing| {
                    existing.rule_id == decision.rule_id
                        && existing.source_section == decision.source_section
                }) {
                    decisions.push(decision);
                }
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-51.5, PDF pp. 437-438: the four displayed substitutive-family
        // PINs must round-trip as complete structures before a conjunctive
        // fragment can be mistaken for the selected construction.
        if p51_5_source_name(&input.name) {
            let result = parse_p51_5_source_example(&input.name)?;
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let named = self.name_graph(
                &result.graph,
                &NamingOptions {
                    language: NamingLanguage::English,
                    kind: parsed_kind,
                },
            )?;
            if named.name != result.canonical_name {
                return Err(NamingFailure::InvalidInput {
                    message: "P-51.5 inverse route did not reproduce the substitutive-family PIN"
                        .into(),
                });
            }
            let mut decisions = result.decisions;
            for decision in named.decisions {
                if !decisions.iter().any(|existing| {
                    existing.rule_id == decision.rule_id
                        && existing.source_section == decision.source_section
                }) {
                    decisions.push(decision);
                }
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-34.2 preferred/preselected prefixes are complete fragment names
        // with explicit free-valence graphs, just like the P-32 domain below.
        if let Ok(result) = parse_p65_2_1_carbonic_group(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "{} is {:?}, not {kind:?}",
                        result.canonical_name, result.kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: result.warnings,
            });
        }
        if let Ok(result) = parse_p65_2_2_cyanic_prefix(&input.name) {
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, result.kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "{} is {:?}, not {kind:?}",
                        result.canonical_name, result.kind
                    ),
                });
            }
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: result.kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: result.decisions,
                warnings: Vec::new(),
            });
        }
        if let Ok(result) = parse_p34_functional_parent_prefix(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-29.3.3 saturated cyclic prefixes are complete fragment names
        // with fixed parent numbering and explicit free-valence topology.
        // Resolve this disjoint domain before the generic parsers: several
        // whole-name grammars can lexically accept a terminal `yl`, but they
        // do not preserve the cyclic-prefix attachment semantics.
        if let Ok(result) = parse_p29_saturated_cyclic_prefix(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }

        // P-32 names denote substituent-group graphs with explicit free
        // valence and cannot simultaneously be whole-parent or functional
        // class names. Once the P-32 parser has reconstructed and canonically
        // renamed the graph, avoid running every unrelated whole-molecule
        // grammar merely to rediscover that disjoint domain.
        if let Ok(result) = parse_p32_substituent_name(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            crate::english::orthography::validate_complete_name_orthography(&result.canonical_name)
                .map_err(|message| NamingFailure::InvalidInput { message })?;
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
        // P-25 registered fused-parent names are exact, complete parent
        // names and cannot also be a P-27 modified-fullerene expression.
        // Resolve this disjoint finite grammar before running every generic
        // modification parser.
        if let Ok(result) = parse_p25_fused_parent(&input.name) {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
        if input.name.contains("phane")
            && let Ok(result) = parse_p26_phane_parent(&input.name)
        {
            let parsed_kind = NameKind::Preferred;
            if let Some(kind) = input.kind
                && !public_name_kind_matches(&input.name, parsed_kind, kind)
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "name category is {:?}; caller requested {:?}",
                        parsed_kind, kind
                    ),
                });
            }
            // P-52.2.5.1-.3: syntactic P-26 invertibility does not by itself
            // make a phane name a PIN. Apply the same node/ring/mancude
            // qualification used by the graph-to-name route before accepting
            // a caller's Preferred request.
            validate_p26_preferred_parent(&result.graph, &result.canonical_name)?;
            // P-44.2.2.2: a syntactically valid linear-phane construction
            // is not a PIN when the same graph has a senior spiro, cyclic-
            // phane, fused, or nonfused-bridged parent construction. Re-run
            // the ordered public parent routes before accepting the inverse.
            if let Some(selected) =
                try_exact_kind_routes(&result.graph, parsed_kind, EARLY_EXACT_KIND_ROUTES)?
                && selected.name != result.canonical_name
            {
                return Err(NamingFailure::InvalidInput {
                    message: format!(
                        "P-44.2.2 selects `{}` instead of the lower-priority phane construction `{}`",
                        selected.name, result.canonical_name
                    ),
                });
            }
            let mut decisions = result.decisions;
            append_public_name_writing_decisions(
                &result.canonical_name,
                parsed_kind,
                &mut decisions,
            );
            return Ok(NameParseResult {
                graph: result.graph,
                canonical_name: result.canonical_name,
                language: NamingLanguage::English,
                kind: parsed_kind,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
        let mut parsed = Vec::new();
        let mut failures = Vec::new();
        match parse_p27_fullerene_parent(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p27_modified_fullerene(&input.name) {
            Ok(result) => {
                // P-27.5.1/P-12.2: a cage whose carbon atoms have all
                // been replaced is a preselected all-hetero parent, not an
                // organic preferred parent. Keep parse and naming
                // classification symmetric at the public boundary.
                let kind = if result
                    .graph
                    .atoms
                    .iter()
                    .all(|atom| atom.atomic_number != 6)
                {
                    NameKind::Systematic
                } else {
                    NameKind::Preferred
                };
                parsed.push((result.graph, result.canonical_name, result.decisions, kind))
            }
            Err(error) => failures.push(error),
        }
        match parse_p26_phane_parent(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p28_branched_ring_assembly(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p28_source_parent(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_ring_assembly_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_acyclic_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_compound_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_phane_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_mancude_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p29_saturated_cyclic_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        // P-8/P-9: direct migrated ionic parsers already own their names;
        // legacy modifier grammars do not need a whole-answer exclusion list.
        {
            match parse_stereochemical_name(&input.name) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_isotopic_name(&input.name) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
        }
        match parse_advanced_parent_modification(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p24_polyspiro_name(&input.name) {
            Ok((graph, canonical_name, decisions)) => {
                parsed.push((graph, canonical_name, decisions, NameKind::Preferred))
            }
            Err(error) => failures.push(error),
        }
        match parse_p52_1_6_general_spiro_alternative(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Systematic,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p52_1_7_general_fused_alternative(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Systematic,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p24_simple_heterospiro(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_1_carbonic_acid(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_2_cyanic_acid(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_3_polycarbonic_acid(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_3_derived_group(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_3_derived_group_systematic(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Systematic,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_2_3_derived_group_compound(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_3_1_chalcogen_acid(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_3_1_functional_replacement(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p65_3_0_simple_prefix(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        for kind in [NameKind::Preferred, NameKind::Systematic] {
            match parse_p65_3_2_concatenated(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_3_2_acyl(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
        }
        match parse_p65_3_3_polyfunctional(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error @ NamingFailure::InvalidInput { .. })
                if p65_3_rejected_source_name(&input.name) =>
            {
                return Err(error);
            }
            Err(error) => failures.push(error),
        }
        match parse_p65_3_source_systematic(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Systematic,
            )),
            Err(error) => failures.push(error),
        }
        for kind in [NameKind::Preferred, NameKind::Systematic] {
            match parse_p65_4_1_acyl_substituent(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_5_1_acyl_halide(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_5_2_acyl_pseudohalide(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_5_3_carbonic_halide(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_5_4_halide_substituent(&input.name, kind) {
                Ok(result) => {
                    parsed.push((result.graph, result.canonical_name, result.decisions, kind))
                }
                Err(error) => failures.push(error),
            }
        }
        for kind in [
            NameKind::Preferred,
            NameKind::Systematic,
            NameKind::Retained,
        ] {
            match parse_p65_6_2_salt(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_2_ester(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_6_3_3_1_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_3_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_3_6(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_3_7(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_6_3_3_7_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_4(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_6_3_4_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_6_3_5_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_6_3_6(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_7_0_2(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_7_3_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_7_3_5_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p65_7_6(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p65_7_7(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p65_7_7_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p64(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p64_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p61_3_1_source(&input.name, kind) {
                Ok((graph, result)) => {
                    parsed.push((graph, result.name, result.decisions, result.kind))
                }
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p61_3_1_rejected_source_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            if kind == NameKind::Preferred {
                match parse_p61_11_source(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error) => failures.push(error),
                }
            }
            if kind == NameKind::Systematic {
                match parse_p62_2_1_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p62_2_1_rejected_general_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
                if p62_2_2_rejected_general_name(&input.name){
                    return Err(NamingFailure::InvalidInput{message:"excluded P-62.2.2 form".into()});
                }
                match parse_p62_2_3_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p62_2_3_rejected_general_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
                match parse_p62_2_4_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p62_2_4_rejected_general_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
                match parse_p62_2_6_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error) => failures.push(error),
                }
                match parse_p62_3_1_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p62_3_1_rejected_general_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
                match parse_p62_5_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p62_5_rejected_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
                match parse_p62_6_1_general(&input.name) {
                    Ok((graph, result)) => {
                        parsed.push((graph, result.name, result.decisions, result.kind))
                    }
                    Err(error) => failures.push(error),
                }
            }
            match parse_p66_1_1_1_2(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_1_1_2_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            if kind == NameKind::Preferred {
                match parse_p66_1_1_3(&input.name) {
                    Ok(result) => parsed.push((
                        result.graph,
                        result.canonical_name,
                        result.decisions,
                        result.kind,
                    )),
                    Err(error @ NamingFailure::InvalidInput { .. })
                        if p66_1_1_3_rejected_name(&input.name) =>
                    {
                        return Err(error);
                    }
                    Err(error) => failures.push(error),
                }
            }
            match parse_p66_1_1_4_1_2(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p66_1_1_4_3_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_1_4_3_5_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_1_2_3(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_2_3_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_1_4(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_4_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_1_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error) => failures.push(error),
            }
            match parse_p66_1_6_1_1_2(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_6_1_1_2_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_1_6_1_3_4(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_6_1_3_4_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_1_6_2_3(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_1_6_2_3_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            if kind == NameKind::Preferred {
                match parse_p66_1_7(&input.name) {
                    Ok(result) => parsed.push((
                        result.graph,
                        result.canonical_name,
                        result.decisions,
                        result.kind,
                    )),
                    Err(error) => failures.push(error),
                }
            }
            match parse_p66_2(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_2_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_3(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_3_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_4(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_4_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_5(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_5_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
            match parse_p66_6(&input.name, kind) {
                Ok(result) => parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    result.kind,
                )),
                Err(error @ NamingFailure::InvalidInput { .. })
                    if p66_6_rejected_name(&input.name) =>
                {
                    return Err(error);
                }
                Err(error) => failures.push(error),
            }
        }
        match parse_p34_retained_functional_parent(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p56_imidamide(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p58_selection(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p59_example(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        // P-12.4: hydrocarbon structural interpretation is handled above;
        // retire the legacy preferred-kind tuple admission after generation.
        match parse_oxygen_name(&input.name) {
            Ok(result) => {
                let parsed_kind = name_oxygen_compound(&result.graph)
                    .map(|named| named.kind)
                    .unwrap_or(NameKind::Preferred);
                parsed.push((
                    result.graph,
                    result.canonical_name,
                    result.decisions,
                    parsed_kind,
                ));
            }
            Err(error) => failures.push(error),
        }
        parse_simple_suffix_public_name(&input.name, &mut parsed, &mut failures);
        match parse_p61_prefix_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_3_2_hetero_halogen(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_3_3_hypervalent_iodine(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_5_2_hetero_nitro(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_6_heterone(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_8_hetero_isocyanato(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p61_10_fulminate(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p62_amine(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_1_mononuclear_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.1",
                    "parsed a preselected mononuclear noncarbon oxoacid parent and reconstructed its complete graph signature",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_1_organyl_substituted_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![
                    specialized_decision(
                        "P-67.1.1",
                        "parsed an organyl-substituted mononuclear noncarbon oxoacid parent",
                    ),
                    specialized_decision(
                        "P-67.1.1.2",
                        "attached each P-29 organyl prefix at a substitutable central-atom hydrogen site",
                    ),
                ],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_1_multiplicative_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![
                    specialized_decision(
                        "P-67.1.1.2",
                        "parsed the printed naphthalene-2,6-diyl bis(phosphonous acid) construction",
                    ),
                    specialized_decision(
                        "P-45.1.1",
                        "reconstructed two identical acid parents joined symmetrically by the divalent central group",
                    ),
                ],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_chalcogen_replacement_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![
                    specialized_decision(
                        "P-67.1.2.3",
                        "parsed a source-backed chalcogen replacement and restored its oxygen acid parent",
                    ),
                    specialized_decision(
                        "P-67.1.2.4",
                        "reconstructed the functional-replacement acid graph",
                    ),
                ],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_nitrogen_replacement_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![
                    specialized_decision(
                        "P-67.1.2.3.2",
                        "parsed nitrogen functional replacement and reconstructed its oxygen acid parent",
                    ),
                    specialized_decision(
                        "P-67.1.2.3.5",
                        "applied alphabetical replacement-term order and canonical forward verification",
                    ),
                ],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_peroxo_replacement_acid(&input.name) {
            Ok(graph) => {
                let (source_section, summary) = if matches!(
                    input.name.as_str(),
                    "phosphorodiperoxoic acid" | "phosphorotriperoxoic acid"
                ) {
                    (
                        "P-67.1.2.3.5",
                        "parsed multiplied identical peroxo infixes into distinct phosphoric-acid O-O-H chains",
                    )
                } else {
                    (
                        "P-67.1.2.4.1",
                        "parsed a reviewed peroxo/chalcogen construction and restored phosphoric acid",
                    )
                };
                parsed.push((
                    graph,
                    input.name.clone(),
                    vec![specialized_decision(source_section, summary)],
                    NameKind::Preferred,
                ))
            }
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_amidothioic_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.4.1",
                    "parsed the printed amido/thio contraction and restored both acid OH sites",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_cyanato_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.4.1.3",
                    "parsed cyanato/cyanatido functional replacement and reconstructed the center-bound O-CN group while retaining a residual acid hydroxy group",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_partial_halide_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.4/P-67.1.2.4.2",
                    "parsed a partial halido functional replacement while preserving the oxygen-restored acid parent and its actual center attachments",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_acid_halide(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.5",
                    "parsed acid-halide class words and reconstructed complete hydroxy replacement on the actual P-67 acid parent",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_imido_halide_or_pseudohalide(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.5.1",
                    "parsed an imido complete acid derivative and reconstructed its center-bound imido, halide, pseudohalide, and N-substituent attachments",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_borane_silane_halide(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.5.2",
                    "parsed the borane/silane substitutive exception rather than an acid-halide class name",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_acid_pseudohalide(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.5.1",
                    "parsed complete identical pseudohalide replacement and reconstructed the oxygen-restored acid parent",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p67_1_2_partial_pseudohalide_acid(&input.name) {
            Ok(graph) => parsed.push((
                graph,
                input.name.clone(),
                vec![specialized_decision(
                    "P-67.1.2.3.2/P-67.1.2.4",
                    "parsed a partial pseudohalide functional replacement while retaining a residual acid OH group",
                )],
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_halogen_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_acyclic_parent_hydride(&input.name) {
            Ok(result) => {
                let kind = parent_hydride_kind(&result);
                let section = parent_hydride_source_section(&result);
                let mut decisions = vec![RuleDecision {
                    rule_id: rule_id_for_section(section),
                    source_section: section.into(),
                    summary:
                        "parsed a P-21 acyclic parent-hydride name and constructed ChemicalGraphV1"
                            .into(),
                }];
                append_p52_parent_hydride_selection_decision(&result, &mut decisions);
                append_p53_acyclic_retained_parent_decision(&result.name, &mut decisions);
                append_p58_homogeneous_heteroacyclic_decision(&result, &mut decisions);
                parsed.push((result.graph, result.name, decisions, kind));
            }
            Err(error) => failures.push(NamingFailure::Unsupported {
                feature: error,
                rule_area: "P-21 acyclic parent hydrides".into(),
            }),
        }
        parse_p22_ring_name(&input.name, &mut parsed, &mut failures);
        match parse_p63_5_cyclic_chalcogen_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_6_sulfoxide_sulfone_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_3_heterol_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_3_general_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Systematic,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_4_hydroxy_prefix_mode_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_1_5_chalcogenol_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_3_retained_ether_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_4_systematic_ether_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_2_5_chalcogen_ether_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_3_chalcogen_peroxide_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_4_chalcogen_hydroperoxide_analogue_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_7_polyfunctional_chalcogenol_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        parse_p23_von_baeyer_name(&input.name, &mut parsed, &mut failures);

        match parse_p63_8_chalcogen_salt_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p63_8_2_cyclic_salt_heterocycle_name(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                NameKind::Preferred,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p45_source_multiplicative(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p46_attached_trimethylsilane(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }
        match parse_p46_attached_siline(&input.name) {
            Ok(result) => parsed.push((
                result.graph,
                result.canonical_name,
                result.decisions,
                result.kind,
            )),
            Err(error) => failures.push(error),
        }

        // P-70.1/P-29.1.1: constrain role before selecting/deduplicating
        // late candidates; early-return grammars are checked by the wrapper.
        if context != crate::NameInterpretationContext::Legacy {
            parsed.retain(|(graph,_,_,_)| crate::english::carbon_radical::validate_role(graph,context,true).is_ok());
        }
        let Some(selected_index) = input
            .kind
            .and_then(|kind| {
                parsed.iter().position(|(_, name, _, parsed_kind)| {
                    public_name_kind_matches(name, *parsed_kind, kind)
                })
            })
            .or_else(|| parsed.len().checked_sub(1))
        else {
            return Err(select_parse_failure(failures));
        };
        let (graph, canonical_name, mut decisions, parsed_kind) = parsed.remove(selected_index);
        crate::english::orthography::validate_complete_name_orthography(&canonical_name)
            .map_err(|message| NamingFailure::InvalidInput { message })?;
        append_p52_2_5_2_selected_nonphane_decision(&canonical_name, &mut decisions);
        append_public_name_writing_decisions(&canonical_name, parsed_kind, &mut decisions);
        // P-64.3.1/P-65.7.7: a reviewed general source name such as
        // `succinic anhydride` may be normalized by the P-65 parser to the
        // canonical systematic form `butanedioic anhydride`.  Preserve the
        // P-64 authority attached to the actually parsed source spelling;
        // canonical-name decoration alone cannot recover that alias.
        append_p64_source_authority(&input.name, parsed_kind, &mut decisions);
        for (other, other_name, _, other_kind) in &parsed {
            if !graph
                .is_isomorphic_to(other)
                .map_err(|message| NamingFailure::InvalidInput { message })?
            {
                return Err(NamingFailure::Ambiguous {
                    message: format!(
                        "supported grammars produced nonisomorphic structures for {canonical_name:?} \
                         ({parsed_kind:?}, {} atoms/{} bonds) and {other_name:?} \
                         ({other_kind:?}, {} atoms/{} bonds)",
                        graph.atoms.len(),
                        graph.bonds.len(),
                        other.atoms.len(),
                        other.bonds.len(),
                    ),
                });
            }
        }
        // The two-level spiro grammar checks the actual lambda and
        // junction locants, prime groups and enclosing marks. Untyped
        // legacy parses cannot supply this proof.
        if crate::english::p2474_layered_source(&input.name).is_some()
            && parsed_kind == NameKind::Preferred && input.name == canonical_name
        {
            let selected = Ok(NamingResult {
                name: canonical_name.clone(), kind: parsed_kind,
                language: NamingLanguage::English, rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: decisions.clone(), warnings: vec![],
            });
            let proof = crate::name_analysis::NameEvidence::from_selection(
                &input.name, Some(crate::english::general::NameDesignation::Preferred),
                Some(false), &selected, "P-24.7.4.1/P-16.9.6");
            proof.supplied.check(input.kind)?;
            *evidence = Some(proof);
        } else if let Some(kind) = input.kind
            && !public_name_kind_matches(&canonical_name, parsed_kind, kind)
        {
            return Err(NamingFailure::InvalidInput {
                message: format!(
                    "name category is {:?}; caller requested {:?}",
                    parsed_kind, kind
                ),
            });
        }
        Ok(NameParseResult {
            graph,
            canonical_name,
            language: NamingLanguage::English,
            kind: parsed_kind,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        })
    }
}

fn append_p65_2_1_dependency(
    graph: &ChemicalGraphV1,
    canonical_name: &mut String,
    decisions: &mut Vec<RuleDecision>,
) {
    // P-65.2.1.4 sends hydrazino replacement of carbonic acid to the
    // hydrazinecarboxylic-acid suffix construction in P-68.3.1.2. Both
    // sections therefore govern the same selected graph/name result.
    if let Ok(p65) = name_p65_2_1_carbonic_acid(graph)
        && p65.name == *canonical_name
        && decisions
            .iter()
            .all(|decision| !decision.source_section.starts_with("P-65.2.1"))
    {
        decisions.extend(p65.decisions);
    }
}

// P-72/P-75/P-77: compatibility audit/route entry delegates to the
// same mapped component kernel. No closed whole-molecule answer rows remain.
fn name_high_ion_salt_public_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    let Some(plan)=crate::english::ionic_plan::plan_ionic_graph(graph)? else {
        return Err(NamingFailure::Unsupported {feature:"outside the mapped ionic component domain".into(),rule_area:"P-72/P-75/P-77 mapped ionic components".into()});
    };
    plan.render(requested)
}

fn name_simple_suffix_public_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested != NameKind::Preferred {
        return Err(NamingFailure::Unsupported {
            feature: "simple specialized suffix names are exposed as preferred names in this slice"
                .into(),
            rule_area: "P-66/P-70/P-71/P-72 simple suffix public bridge".into(),
        });
    }
    for suffix in SIMPLE_PUBLIC_SUFFIXES {
        if let Ok((ast, name)) = name_simple_suffix_graph(graph, suffix) {
            let decisions = simple_suffix_decisions(suffix, ast.locant, &name);
            return Ok(NamingResult {
                name,
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions,
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is outside the public simple specialized suffix slice".into(),
        rule_area: "P-66/P-70/P-71/P-72 simple suffix public bridge".into(),
    })
}

fn parse_simple_suffix_public_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    for suffix in SIMPLE_PUBLIC_SUFFIXES {
        // P-70.1/P-29.2: the explicit role interpreter owns monovalent yl
        // parsing. Do not attach free valences to a molecular radical merely
        // to make unrelated inverse grammars compare equal.
        if suffix == SimpleSuffix::RadicalYl { continue; }
        match parse_simple_suffix_name(name, suffix) {
            Ok(result) => {
                let decisions =
                    simple_suffix_decisions(suffix, result.ast.locant, &result.canonical_name);
                let graph = result.graph;
                parsed.push((graph, result.canonical_name, decisions, NameKind::Preferred))
            }
            Err(error) => failures.push(error),
        }
    }
}

const SIMPLE_PUBLIC_SUFFIXES: [SimpleSuffix; 5] = [
    SimpleSuffix::Carboxamide,
    SimpleSuffix::Nitrile,
    SimpleSuffix::RadicalYl,
    SimpleSuffix::AnionIde,
    SimpleSuffix::CationYlium,
];

fn simple_suffix_decisions(
    suffix: SimpleSuffix,
    locant: usize,
    canonical_name: &str,
) -> Vec<RuleDecision> {
    let mut sections: Vec<(&str, &str)> = match suffix {
        SimpleSuffix::Carboxamide => vec![
            ("P-66.1.0", "entered the carboxamide nomenclature family"),
            (
                "P-66.1.1.1",
                "formed a supported primary carboxamide suffix name",
            ),
        ],
        SimpleSuffix::Nitrile => vec![
            ("P-66.5.0", "entered the nitrile nomenclature family"),
            ("P-66.5.1", "formed a supported preferred nitrile name"),
        ],
        SimpleSuffix::RadicalYl => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported radical name",
            ),
            (
                "P-70.3.3",
                "kept the supported radical ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported radical parent structure",
            ),
            ("P-71.1", "entered the radical nomenclature methodology"),
            ("P-71.2.1", "formed a supported monovalent radical"),
            (
                "P-71.5",
                "formed a supported radical-denoting prefix/suffix name",
            ),
            (
                "P-71.6",
                "used the supported yl suffix seniority and citation behavior",
            ),
            ("P-71.7", "selected the supported parent radical structure"),
        ],
        SimpleSuffix::AnionIde => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported anion name",
            ),
            (
                "P-70.3.3",
                "kept the supported anion ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported anionic parent structure",
            ),
            ("P-72.1", "entered the anion nomenclature methodology"),
            (
                "P-72.2.2.1",
                "formed an anion derived from a supported parent hydride",
            ),
            ("P-72.7", "selected the supported anionic parent structure"),
        ],
        SimpleSuffix::CationYlium => vec![
            (
                "P-70.1",
                "entered the radical and ion general methodology for a supported suffix name",
            ),
            (
                "P-70.2",
                "kept radical and ion seniority explicit in the supported suffix slice",
            ),
            (
                "P-70.3.1",
                "used a substitutive suffix or ending for a supported cation name",
            ),
            (
                "P-70.3.3",
                "kept the supported cation ending in suffix citation order",
            ),
            (
                "P-70.4",
                "selected the preferred supported cationic parent structure",
            ),
            ("P-73.0", "entered the cation nomenclature family"),
            (
                "P-73.1.1",
                "formed a cationic center in a supported parent hydride",
            ),
            (
                "P-73.2.2.1",
                "formed a supported cationic center in a parent hydride",
            ),
            (
                "P-73.3.1",
                "used the ylium suffix for a supported parent-hydride cation",
            ),
            ("P-73.7", "selected the supported cationic parent structure"),
        ],
        _ => Vec::new(),
    };
    if suffix == SimpleSuffix::RadicalYl {
        let (section, summary) = if canonical_name.contains("hydro")
            || canonical_name.contains("-en-")
            || canonical_name.contains("-yn-")
            || canonical_name.contains("enyl")
            || canonical_name.contains("ynyl")
        {
            (
                "P-57.1.6",
                "selected a systematic P-32 prefix for a parent hydride with modified hydrogenation",
            )
        } else if canonical_name.starts_with("cyclo")
            || canonical_name.contains("bicyclo")
            || canonical_name.contains("spiro")
            || canonical_name.starts_with("phenyl")
            || canonical_name.starts_with("naphthalen")
        {
            (
                "P-57.1.5",
                "selected the preferred prefix derived from an unmodified cyclic parent hydride",
            )
        } else {
            (
                "P-57.1.1",
                "selected the preferred prefix derived from an acyclic parent hydride",
            )
        };
        // P-57.1.1/.5/.6, PDF pp. 463-467: P-71 governs the radical
        // suffix, but P-57 still governs which substituent prefix is chosen.
        // The public simple-radical grammar may recognize `cyclopropyl`
        // before a specialized P-29/P-32 parser, so preserve that source
        // decision on this real route.
        sections.push((section, summary));
    }
    if suffix == SimpleSuffix::RadicalYl && locant > 1 {
        sections.push((
            "P-71.2.4",
            "formed an acyclic nonterminal radical by removing hydrogen from an internal chain position",
        ));
    }
    sections
        .into_iter()
        .map(|(section, summary)| specialized_decision(section, summary))
        .collect()
}

fn specialized_decision(section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: format!("en.iupac2013.{}", section.to_ascii_lowercase()),
        source_section: section.into(),
        summary: summary.into(),
    }
}

fn name_parent_hydride_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested == NameKind::Retained {
        let name = retained_acyclic_parent_name(graph)
            .map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: "no retained/common P-21 parent-hydride name for this graph".into(),
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?;
        let parsed =
            parse_acyclic_parent_hydride(name).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-21 retained/common parent hydrides".into(),
            })?;
        if !public_name_kind_matches(&parsed.name, parent_hydride_kind(&parsed), requested) {
            return Err(NamingFailure::Unsupported {
                feature: format!(
                    "{} is a preselected parent-hydride name, not a retained/common name",
                    parsed.name
                ),
                rule_area: "P-52.1 parent-hydride name category".into(),
            });
        }
        let mut decisions = vec![RuleDecision {
            rule_id: rule_id_for_section(parent_hydride_source_section(&parsed)),
            source_section: parent_hydride_source_section(&parsed).into(),
            summary:
                "selected a retained or common P-21 parent-hydride name through the public graph API"
                    .into(),
        }];
        append_p52_parent_hydride_selection_decision(&parsed, &mut decisions);
        append_p53_acyclic_retained_parent_decision(&parsed.name, &mut decisions);
        return Ok(NamingResult {
            name: name.into(),
            language: NamingLanguage::English,
            kind: NameKind::Retained,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions,
            warnings: Vec::new(),
        });
    }
    let result =
        name_acyclic_parent_hydride(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-21 acyclic parent hydrides".into(),
        })?;
    // P-51.4.1.1/P-63.2.4.1, frozen PDF pp. 434, 535–536: the ability
    // to name an oxygen-replaced skeleton does not make that name the PIN
    // of the complete ether. In this recognized unbranched C/O domain,
    // isolated internal ether O atoms are individual eligible heterounits.
    // Keep general skeleton construction available, but reject this candidate
    // for a preferred request when the existing method criteria are not met.
    // P-51.4.1.1: fewer than four heteroatoms cannot contain four
    // heterounits. This necessary condition also prevents a small amine's
    // replaceable skeleton from pre-empting its characteristic-group PIN.
    // Four atoms alone are NOT sufficient: named heterogroups and principal
    // characteristic-group participation still require a real profile.
    if requested == NameKind::Preferred
        && result.family == AcyclicParentFamily::SkeletalReplacement
        && graph.atoms.iter().any(|a| a.atomic_number == 6)
        && !crate::english::parent_hydrides::has_minimum_replacement_heteroatoms(graph)
    {
        return Err(NamingFailure::Unsupported {
            feature:
                "fewer than four heterounits cannot establish an acyclic skeletal-replacement PIN"
                    .into(),
            rule_area: "P-51.4.1.1 complete-name method eligibility".into(),
        });
    }
    let ether_profile = (result.family == AcyclicParentFamily::SkeletalReplacement)
        .then(|| acyclic_ether_replacement_profile(graph))
        .flatten();
    if requested == NameKind::Preferred
        && let Some(profile) = ether_profile
        && !crate::english::preferred::p51_4_1_acyclic_skeletal_replacement_criteria_met(profile)
    {
        return Err(NamingFailure::Unsupported {
            feature: "the ether skeleton is nameable, but skeletal replacement is not its preferred complete-name method"
                .into(),
            rule_area: "P-51.4.1.1/P-63.2.4.1 ether method selection".into(),
        });
    }
    let kind = parent_hydride_kind(&result);
    if !public_name_kind_matches(&result.name, kind, requested) {
        return Err(NamingFailure::Unsupported {
            feature: format!(
                "requested {:?} parent-hydride name but P-21 selected {:?}",
                requested, kind
            ),
            rule_area: "preferred, systematic, retained, and common name classification".into(),
        });
    }
    let section = parent_hydride_source_section(&result);
    let mut decisions = vec![RuleDecision {
        rule_id: format!(
            "en.iupac2013.{}",
            section.to_ascii_lowercase().replace('-', "")
        ),
        source_section: section.into(),
        summary: "named an acyclic parent hydride through the public graph API".into(),
    }];
    if requested == NameKind::Preferred && ether_profile.is_some() {
        decisions.push(specialized_decision(
            "P-51.4.1",
            "selected skeletal replacement for an unbranched ether chain with at least four eligible isolated oxygen heterounits",
        ));
    }
    append_p52_parent_hydride_selection_decision(&result, &mut decisions);
    append_p53_acyclic_retained_parent_decision(&result.name, &mut decisions);
    append_p58_homogeneous_heteroacyclic_decision(&result, &mut decisions);
    Ok(NamingResult {
        name: result.name,
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    })
}

fn acyclic_ether_replacement_profile(
    graph: &ChemicalGraphV1,
) -> Option<crate::english::preferred::P5141AcyclicSkeletalReplacementProfile> {
    // P-51.4.1.1: called only after P-21 recognized a full unbranched
    // parent hydride. This profile excludes OH, peroxides and other groups;
    // their heterounit decomposition and principal-group roles need separate
    // candidate builders, rather than counting every heteroatom indiscriminately.
    if graph
        .atoms
        .iter()
        .any(|a| !matches!(a.atomic_number, 6 | 8))
    {
        return None;
    }
    let atoms = graph
        .atoms
        .iter()
        .map(|a| (a.id.as_str(), a))
        .collect::<std::collections::HashMap<_, _>>();
    let mut oxygen_degrees = std::collections::HashMap::<&str, usize>::new();
    for bond in &graph.bonds {
        if bond.kind != BondKind::Single {
            return None;
        }
        for side in 0..2 {
            let atom = atoms[bond.atoms[side].as_str()];
            if atom.atomic_number == 8 {
                if atoms[bond.atoms[1 - side].as_str()].atomic_number != 6 {
                    return None;
                }
                *oxygen_degrees.entry(atom.id.as_str()).or_default() += 1;
            }
        }
    }
    let oxygen_count = graph.atoms.iter().filter(|a| a.atomic_number == 8).count();
    if oxygen_count == 0
        || graph
            .atoms
            .iter()
            .filter(|a| a.atomic_number == 8)
            .any(|a| a.implicit_hydrogens != 0 || oxygen_degrees.get(a.id.as_str()) != Some(&2))
    {
        return None;
    }
    Some(
        crate::english::preferred::P5141AcyclicSkeletalReplacementProfile {
            heterounits: oxygen_count,
            unbranched_chain: true,
            contains_carbon: true,
            heteroatoms_part_of_principal_group: false,
            suffix_group_count_preserved: true,
            terminal_atomic_numbers: [6, 6],
        },
    )
}

fn append_p53_acyclic_retained_parent_decision(name: &str, decisions: &mut Vec<RuleDecision>) {
    // P-53, PDF p. 455: methane, ethane, propane, and butane are the
    // long-established retained parent-hydride names. The same paragraph
    // states that retained parents in this class accept substituent groups
    // cited both as suffixes and as prefixes without restriction.
    if matches!(name, "methane" | "ethane" | "propane" | "butane") {
        decisions.push(parse_decision(
            "P-53",
            "selected a long-established retained acyclic parent hydride whose substitution is unrestricted",
        ));
    }
}

fn append_p58_homogeneous_heteroacyclic_decision(
    result: &AcyclicParentHydrideResult,
    decisions: &mut Vec<RuleDecision>,
) {
    if result.family != AcyclicParentFamily::HomogeneousHeteroatom {
        return;
    }
    // P-58.3.1, PDF p. 478: an unbranched homogeneous heteroatom chain
    // retains the P-21.2.2 chain construction. Terminal NH2, SH, or OH
    // belonging to the same element extends that chain rather than becoming
    // a separate characteristic group. Boron and chalcogen function naming
    // remain delegated to P-68.
    decisions.push(parse_decision(
        "P-58.3.1",
        "selected the unbranched homogeneous heteroacyclic parent and treated terminal same-element functionality as chain extension",
    ));
}

fn append_p52_parent_hydride_selection_decision(
    result: &AcyclicParentHydrideResult,
    decisions: &mut Vec<RuleDecision>,
) {
    if matches!(
        result.name.as_str(),
        "methane" | "ethane" | "propane" | "butane"
    ) {
        // P-52.2.1.1, PDF p. 441: these four retained alkane names are
        // explicitly selected as preferred parent-hydride names.
        decisions.push(parse_decision(
            "P-52.2.1",
            "selected one of the four retained acyclic hydrocarbon PIN parent hydrides",
        ));
    } else if result.name == "hydrazine" {
        // P-52.2.2.1, PDF p. 442: hydrazine is the preferred name for
        // H2N-NH2, independently of its preselection against diazane in
        // P-52.1.2.
        decisions.push(parse_decision(
            "P-52.2.2",
            "selected hydrazine as the preferred heteroacyclic parent name",
        ));
    }
    let (section, summary) = match result.name.as_str() {
        "phosphane" | "arsane" | "stibane" | "bismuthane" => (
            "P-52.1.1",
            "selected the preselected -ane parent-hydride name instead of its retained -ine general-nomenclature alternative",
        ),
        "phosphine" | "arsine" | "stibine" | "bismuthine" => (
            "P-52.1.1",
            "classified the retained -ine spelling as a general-nomenclature name distinct from the preselected -ane parent hydride",
        ),
        "hydrazine" => (
            "P-52.1.2",
            "selected hydrazine as the preselected N2H4 parent-hydride name instead of the systematic general-nomenclature name diazane",
        ),
        _ if result.name.contains('λ') => (
            "P-52.1.4",
            "selected the lambda-marked preselected parent-hydride name for a graph with a nonstandard bonding number",
        ),
        _ if result.family == AcyclicParentFamily::AlternatingHeteroatoms => (
            "P-52.1.3",
            "selected the preselected alternating heterogeneous acyclic parent-hydride construction",
        ),
        _ => return,
    };
    decisions.push(RuleDecision {
        rule_id: rule_id_for_section(section),
        source_section: section.into(),
        summary: summary.into(),
    });
}

fn parent_hydride_kind(result: &AcyclicParentHydrideResult) -> NameKind {
    match result.designation {
        ParentHydrideDesignation::Preferred => NameKind::Preferred,
        ParentHydrideDesignation::Preselected => NameKind::Systematic,
        ParentHydrideDesignation::RetainedGeneral | ParentHydrideDesignation::CommonDeferred => {
            NameKind::Retained
        }
    }
}

fn parent_hydride_source_section(result: &AcyclicParentHydrideResult) -> &'static str {
    let has_lambda = result.name.contains('λ');
    match result.family {
        AcyclicParentFamily::Mononuclear
            if has_lambda
                || matches!(
                    result.name.as_str(),
                    "phosphorane" | "arsorane" | "stiborane"
                ) =>
        {
            "P-21.1.2"
        }
        AcyclicParentFamily::Mononuclear => "P-21.1.1",
        AcyclicParentFamily::Hydrocarbon => "P-21.2.1",
        AcyclicParentFamily::HomogeneousHeteroatom
        | AcyclicParentFamily::AlternatingHeteroatoms
        | AcyclicParentFamily::SkeletalReplacement
            if has_lambda =>
        {
            "P-21.2.4"
        }
        AcyclicParentFamily::HomogeneousHeteroatom => "P-21.2.2",
        AcyclicParentFamily::AlternatingHeteroatoms | AcyclicParentFamily::SkeletalReplacement => {
            "P-21.2.3"
        }
    }
}

fn name_p22_ring_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if requested == NameKind::Systematic
        && let Some(name) =
            annulene_parent_name(graph).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-22.1.2 annulenes".into(),
            })?
    {
        return Ok(naming_result(
            &name,
            NameKind::Systematic,
            "P-22.1.2",
            "named an unsubstituted mancude carbon ring by the general annulene construction",
        ));
    }

    if let Some(parent) =
        retained_hydrocarbon_name(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
        })?
    {
        let kind = retained_hydrocarbon_kind(parent);
        if kind == requested {
            let mut named = naming_result(
                parent.name(),
                kind,
                "P-22.1.3",
                "named a retained hydrocarbon parent through the public graph API",
            );
            append_p53_substituted_benzene_decision(parent, &mut named.decisions);
            return Ok(named);
        }
    }

    if requested == NameKind::Retained
        && let Some(name) =
            retained_heteromonocycle_name(graph).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-22.2.1 retained heteromonocycles".into(),
            })?
    {
        let mut named = naming_result(
            name,
            NameKind::Retained,
            "P-22.2.1",
            "named a retained heteromonocycle through the public graph API",
        );
        // P-53, PDF p. 455, referring to P-22.2: retained cyclic mancude
        // names remain derivative parents and fusion components.  Their
        // retained status does not by itself impose a substitution limit.
        if !matches!(name, "oxazole" | "isoxazole" | "thiazole" | "isothiazole") {
            named.decisions.push(parse_decision(
                "P-53",
                "selected a retained cyclic mancude heterocycle as an unrestricted derivative parent and fusion component",
            ));
        }
        if matches!(name, "oxazole" | "isoxazole" | "thiazole" | "isothiazole") {
            // P-52.2.2.2, PDF p. 442: these unlocanted retained spellings
            // remain available only in general nomenclature; the PIN is the
            // locanted Hantzsch-Widman final-e form.
            named.decisions.push(parse_decision(
                "P-52.2.2",
                "classified the unlocanted retained heteromonocycle spelling as general nomenclature only",
            ));
        }
        return Ok(named);
    }

    if requested == NameKind::Preferred
        && let Some(name) =
            retained_heteromonocycle_pin(graph).map_err(|message| NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-22.2.1 retained heteromonocycle PINs".into(),
            })?
    {
        let mut named = naming_result(
            name,
            NameKind::Preferred,
            "P-22.2.1",
            "selected the Table 2.2 or Table 2.3 PIN for a retained heteromonocycle graph",
        );
        named.decisions.push(parse_decision(
            "P-53",
            "selected a retained cyclic parent name that remains available for derivatives and fusion nomenclature",
        ));
        return Ok(named);
    }

    if requested == NameKind::Systematic
        && let Some(name) = p52_1_5_general_cyclo_alternative_name(graph).map_err(|message| {
            NamingFailure::Unsupported {
                feature: message,
                rule_area: "P-52.1.5 general cyclo alternatives".into(),
            }
        })?
    {
        // P-52.1.5.1-.2, PDF pp. 439-440: these cyclo names are valid
        // general-nomenclature alternatives. A caller explicitly requesting
        // the nonpreferred systematic category receives that construction;
        // the same graph requested as Preferred follows the Hantzsch-Widman
        // branch below.
        return Ok(naming_result(
            name,
            NameKind::Systematic,
            "P-52.1.5",
            "selected the source-listed cyclo construction for general nomenclature",
        ));
    }

    // P-22.2.2.1/P-52.1.5: a Hantzsch-Widman name for a ring of at most
    // ten members is the preselected name and therefore a PIN.  `Systematic`
    // in the public API explicitly means a name without a preferred-status
    // claim, so these names belong to `Preferred`, not `Systematic`.
    if requested == NameKind::Preferred
        && let Ok(result) = name_hantzsch_widman_graph(graph)
    {
        let mut named = naming_result(
            &result.name,
            NameKind::Preferred,
            "P-22.2.2",
            "named a Hantzsch-Widman heterocycle through the public graph API",
        );
        named.decisions.push(parse_decision(
            "P-52.1.5",
            "selected the preselected Hantzsch-Widman name, including its required final e",
        ));
        named.decisions.push(parse_decision(
            "P-52.2.2",
            "selected the locanted final-e Hantzsch-Widman spelling as the PIN for a ring of no more than ten members",
        ));
        if result.name == "1H-phosphole" {
            // P-54.4.1, PDF p. 457: the printed mancude parent itself is
            // the Hantzsch-Widman PIN from which the preferred partially
            // hydrogenated form is derived with a hydro prefix.
            named.decisions.push(parse_decision(
                "P-54.4.1",
                "selected the Hantzsch-Widman mancude heteromonocycle PIN before applying any hydro or dehydro modification",
            ));
        }
        return Ok(named);
    }

    if let Ok(result) = name_large_heteromonocycle(graph) {
        return name_large_monocycle_result(&result, requested);
    }

    Err(NamingFailure::Unsupported {
        feature: "graph is outside the public P-22 retained/Hantzsch-Widman/large-monocycle slice"
            .into(),
        rule_area: "P-22 ring parent hydrides".into(),
    })
}

fn parse_p22_ring_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    match annulene_parent_graph(name) {
        Ok(graph) => parsed.push((
            graph,
            name.into(),
            vec![parse_decision(
                "P-22.1.2",
                "parsed the general annulene name as an unsubstituted mancude carbon ring",
            )],
            NameKind::Systematic,
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.1.2 annulenes".into(),
        }),
    }
    match RetainedHydrocarbonParent::parse(name) {
        Ok(parent) => {
            let mut decisions = vec![parse_decision(
                "P-22.1.3",
                "parsed a retained hydrocarbon parent",
            )];
            append_p53_substituted_benzene_decision(parent, &mut decisions);
            parsed.push((
                parent.graph().expect("retained hydrocarbon graph is valid"),
                parent.name().into(),
                decisions,
                retained_hydrocarbon_kind(parent),
            ));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.1.3 retained hydrocarbon parents".into(),
        }),
    }
    match parse_hantzsch_widman_name(name) {
        Ok(result) => {
            let mut decisions = vec![
                parse_decision("P-22.2.2", "parsed a Hantzsch-Widman heterocycle"),
                parse_decision(
                    "P-52.1.5",
                    "classified the complete final-e Hantzsch-Widman spelling as the preselected name",
                ),
                parse_decision(
                    "P-52.2.2",
                    "parsed the locanted final-e Hantzsch-Widman PIN rather than an unlocanted retained general spelling",
                ),
            ];
            if result.name == "1H-phosphole" {
                decisions.push(parse_decision(
                    "P-54.4.1",
                    "parsed the Hantzsch-Widman mancude heteromonocycle PIN before any hydro or dehydro modification",
                ));
            }
            parsed.push((
                result.graph,
                result.name,
                decisions,
                // P-22.2.2.1/P-52.1.5: the locanted final-e
                // Hantzsch-Widman construction is preselected and is a PIN.
                NameKind::Preferred,
            ))
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.2 Hantzsch-Widman heterocycles".into(),
        }),
    }
    match parse_retained_heteromonocycle(name) {
        Ok(graph) => {
            let mut decisions = vec![parse_decision(
                "P-22.2.1",
                "parsed a retained heteromonocycle",
            )];
            if !matches!(name, "oxazole" | "isoxazole" | "thiazole" | "isothiazole") {
                decisions.push(parse_decision(
                    "P-53",
                    "parsed a retained cyclic mancude heterocycle that remains an unrestricted derivative parent and fusion component",
                ));
            }
            if matches!(name, "oxazole" | "isoxazole" | "thiazole" | "isothiazole") {
                decisions.push(parse_decision(
                    "P-52.2.2",
                    "classified the unlocanted retained spelling as a general-nomenclature alternative to the locanted Hantzsch-Widman PIN",
                ));
            }
            parsed.push((graph, name.into(), decisions, NameKind::Retained));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.1 retained heteromonocycles".into(),
        }),
    }
    match parse_retained_heteromonocycle_pin(name) {
        Ok(graph) => parsed.push((
            graph,
            name.into(),
            vec![
                parse_decision(
                    "P-22.2.1",
                    "parsed the Table 2.2 or Table 2.3 PIN for a retained heteromonocycle",
                ),
                parse_decision(
                    "P-53",
                    "parsed a retained cyclic parent PIN that remains available for derivatives and fusion nomenclature",
                ),
            ],
            NameKind::Preferred,
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.1 retained heteromonocycle PINs".into(),
        }),
    }
    match parse_p52_1_5_general_cyclo_alternative(name) {
        Ok(graph) => parsed.push((
            graph,
            name.into(),
            vec![parse_decision(
                "P-52.1.5",
                "parsed a cyclo construction that is available only in general nomenclature; a Preferred request for the same graph selects its preselected Hantzsch-Widman name",
            )],
            NameKind::Systematic,
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-52.1.5 general cyclo alternatives".into(),
        }),
    }
    match parse_large_heteromonocycle(name) {
        Ok(result) => {
            let (canonical_name, kind, section) = large_monocycle_parse_identity(&result, name);
            let decisions = vec![
                parse_decision(section, "parsed a large heteromonocycle parent"),
                parse_decision(
                    "P-52.1.5",
                    if kind == NameKind::Preferred {
                        "selected the preselected skeletal-replacement name for a heteromonocycle above ten members"
                    } else {
                        "classified the cyclo or fusion-component construction as a nonpreferred alternative"
                    },
                ),
            ];
            parsed.push((result.graph, canonical_name, decisions, kind));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-22.2.3/P-22.2.4 large heteromonocycles".into(),
        }),
    }
}

fn append_p53_substituted_benzene_decision(
    parent: RetainedHydrocarbonParent,
    decisions: &mut Vec<RuleDecision>,
) {
    // P-53, PDF p. 455: toluene, xylene, and mesitylene have restricted
    // substitutability. P-22.1.3 supplies the finer designation split:
    // toluene and locanted xylenes are preferred; mesitylene is general-only.
    let summary = if parent.preferred() {
        "selected a preferred retained substituted-benzene parent with the restricted substitution policy defined for toluene and xylene"
    } else {
        "classified mesitylene as a retained general-nomenclature parent with restricted substitution, not as a preferred parent"
    };
    decisions.push(parse_decision("P-53", summary));
}

fn retained_hydrocarbon_kind(parent: RetainedHydrocarbonParent) -> NameKind {
    if parent.preferred() {
        NameKind::Preferred
    } else {
        NameKind::Retained
    }
}

fn name_large_monocycle_result(
    result: &LargeMonocycleName,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    match requested {
        NameKind::Preferred => {
            let mut named = naming_result(
                &result.preferred_name,
                NameKind::Preferred,
                "P-22.2.3",
                "named a large heteromonocycle by skeletal replacement",
            );
            named.decisions.push(parse_decision(
                "P-52.1.5",
                "selected the preselected skeletal-replacement name for a heteromonocycle above ten members",
            ));
            Ok(named)
        }
        NameKind::Systematic => result
            .mancude_component_name
            .as_deref()
            .or(result.alternative_name.as_deref())
            .map(|name| {
                let mut named = naming_result(
                    name,
                    NameKind::Systematic,
                    large_monocycle_systematic_section(result, name),
                    "named a large heteromonocycle systematic alternative",
                );
                named.decisions.push(parse_decision(
                    "P-52.1.5",
                    "classified the cyclo or fusion-component construction as a general-nomenclature alternative",
                ));
                named
            })
            .ok_or_else(|| NamingFailure::Unsupported {
                feature: "large monocycle has no supported systematic alternative name".into(),
                rule_area: "P-22.2.4/P-22.2.5/P-22.2.6 large heteromonocycles".into(),
            }),
        NameKind::Retained => Err(NamingFailure::Unsupported {
            feature: "large heteromonocycle has no retained-name branch in this slice".into(),
            rule_area: "P-22.2.3/P-22.2.4 large heteromonocycles".into(),
        }),
    }
}

fn large_monocycle_parse_identity(
    result: &LargeMonocycleName,
    supplied_name: &str,
) -> (String, NameKind, &'static str) {
    if result.mancude_component_name.as_deref() == Some(supplied_name) {
        (supplied_name.into(), NameKind::Systematic, "P-22.2.4")
    } else if result.alternative_name.as_deref() == Some(supplied_name) {
        (
            supplied_name.into(),
            NameKind::Systematic,
            large_monocycle_alternative_section(supplied_name),
        )
    } else {
        (
            result.preferred_name.clone(),
            NameKind::Preferred,
            "P-22.2.3",
        )
    }
}

fn large_monocycle_systematic_section(result: &LargeMonocycleName, name: &str) -> &'static str {
    if result.mancude_component_name.as_deref() == Some(name) {
        "P-22.2.4"
    } else {
        large_monocycle_alternative_section(name)
    }
}

fn large_monocycle_alternative_section(name: &str) -> &'static str {
    if name.contains("siloxane")
        || name.contains("silathiane")
        || name.contains("silaselenane")
        || name.contains("silatellurane")
        || name.contains("silazane")
    {
        "P-22.2.6"
    } else {
        "P-22.2.5"
    }
}

fn name_p23_von_baeyer_graph(
    graph: &ChemicalGraphV1,
    requested: NameKind,
) -> Result<NamingResult, NamingFailure> {
    if let Some(parent) =
        retained_von_baeyer_name(graph).map_err(|message| NamingFailure::Unsupported {
            feature: message,
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        })?
    {
        let kind = retained_von_baeyer_kind(parent);
        if kind == requested {
            return Ok(naming_result(
                parent.name(),
                kind,
                "P-23.7",
                "named a retained von Baeyer parent through the public graph API",
            ));
        }
    }
    let result = name_von_baeyer_parent(graph).map_err(|message| NamingFailure::Unsupported {
        feature: message,
        rule_area: "P-23 von Baeyer parent hydrides".into(),
    })?;
    let p52_alternating = p52_1_6_alternating_von_baeyer(&result);
    match requested {
        NameKind::Preferred => {
            let selected = if p52_alternating {
                result
                    .alternative_name
                    .as_deref()
                    .expect("alternating P-52.1.6 parent has a short family name")
            } else {
                &result.preferred_name
            };
            let mut named = naming_result(
                selected,
                NameKind::Preferred,
                if p52_alternating {
                    p23_alternative_section(selected)
                } else {
                    p23_preferred_section(&result)
                },
                "named a von Baeyer parent through the public graph API",
            );
            append_p52_1_6_von_baeyer_decision(graph, &mut named.decisions);
            if matches!(
                selected,
                "bicyclo[4.1.0]hepta-1,3,5-triene" | "bicyclo[4.2.0]octa-1,3,5,7-tetraene"
            ) {
                // P-52.2.4.1, PDF p. 443: the competing
                // cyclopropa-/cyclobutabenzene fusion spelling is not a PIN
                // because only one constituent ring has at least five atoms.
                named.decisions.push(parse_decision(
                    "P-52.2.4.1",
                    "selected the von Baeyer PIN because the small-ring fusion construction fails the two-large-ring requirement",
                ));
            }
            Ok(named)
        }
        NameKind::Systematic => {
            let name = if p52_alternating {
                result.preferred_name.as_str()
            } else {
                result
                    .alternative_name
                    .as_deref()
                    .ok_or_else(|| NamingFailure::Unsupported {
                        feature: "von Baeyer parent has no supported systematic alternative".into(),
                        rule_area: "P-23 systematic von Baeyer alternatives".into(),
                    })?
            };
            let mut named = naming_result(
                name,
                NameKind::Systematic,
                p23_alternative_section(name),
                "named a systematic von Baeyer alternative through the public graph API",
            );
            append_p52_1_6_von_baeyer_decision(graph, &mut named.decisions);
            Ok(named)
        }
        NameKind::Retained => Err(NamingFailure::Unsupported {
            feature: "von Baeyer graph has no retained parent name in this slice".into(),
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        }),
    }
}

fn parse_p23_von_baeyer_name(
    name: &str,
    parsed: &mut Vec<(ChemicalGraphV1, String, Vec<RuleDecision>, NameKind)>,
    failures: &mut Vec<NamingFailure>,
) {
    if name == "2,4,6,8,9,10-hexaoxa-1,3,5,7-tetrasilaadamantane" {
        // P-52.1.6.2, PDF p. 441: this retained-parent skeletal-replacement spelling and the
        // exhaustive tricyclo spelling are two general-nomenclature alternatives to the same
        // preselected tetrasiloxane graph.
        match parse_von_baeyer_parent_name("tricyclo[3.3.1.1³,⁷]tetrasiloxane") {
            Ok(result) => parsed.push((
                result.graph,
                name.into(),
                vec![
                    parse_decision(
                        "P-23.7",
                        "parsed the adamantane-based skeletal-replacement alternative",
                    ),
                    parse_decision(
                        "P-52.1.6",
                        "classified the adamantane replacement spelling as a general-nomenclature alternative to the preselected tetrasiloxane name",
                    ),
                ],
                NameKind::Systematic,
            )),
            Err(error) => failures.push(NamingFailure::Unsupported {
                feature: error,
                rule_area: "P-52.1.6 adamantane skeletal-replacement alternative".into(),
            }),
        }
    }
    match RetainedVonBaeyerParent::parse(name) {
        Ok(parent) => parsed.push((
            parent.graph().expect("retained von Baeyer graph is valid"),
            parent.name().into(),
            vec![parse_decision(
                "P-23.7",
                "parsed a retained von Baeyer parent",
            )],
            retained_von_baeyer_kind(parent),
        )),
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-23.7 retained von Baeyer parents".into(),
        }),
    }
    match parse_von_baeyer_parent_name(name) {
        Ok(result) => {
            let (canonical_name, kind, section) = p23_parse_identity(&result, name);
            let mut decisions = vec![parse_decision(section, "parsed a von Baeyer parent")];
            append_p52_1_6_von_baeyer_decision(&result.graph, &mut decisions);
            parsed.push((result.graph, canonical_name, decisions, kind));
        }
        Err(error) => failures.push(NamingFailure::Unsupported {
            feature: error,
            rule_area: "P-23 von Baeyer parent hydrides".into(),
        }),
    }
}

fn append_p52_1_6_von_baeyer_decision(graph: &ChemicalGraphV1, decisions: &mut Vec<RuleDecision>) {
    // P-52.1.6, PDF pp. 440-441: this preselection applies to parent
    // skeletons made entirely of heteroatoms. Carbon-containing skeletal-
    // replacement von Baeyer systems remain in the ordinary P-23 route.
    if !graph.atoms.is_empty() && graph.atoms.iter().all(|atom| atom.atomic_number != 6) {
        decisions.push(parse_decision(
            "P-52.1.6",
            "selected or classified the noncarbon von Baeyer parent construction before any general skeletal-replacement alternative",
        ));
    }
}

fn retained_von_baeyer_kind(parent: RetainedVonBaeyerParent) -> NameKind {
    if parent.preferred() {
        NameKind::Preferred
    } else {
        NameKind::Retained
    }
}

fn p23_parse_identity(
    result: &VonBaeyerParentName,
    supplied_name: &str,
) -> (String, NameKind, &'static str) {
    if p52_1_6_alternating_von_baeyer(result) {
        if result.alternative_name.as_deref() == Some(supplied_name) {
            return (
                supplied_name.into(),
                NameKind::Preferred,
                p23_alternative_section(supplied_name),
            );
        }
        return (
            result.preferred_name.clone(),
            NameKind::Systematic,
            p23_preferred_section(result),
        );
    }
    if result.alternative_name.as_deref() == Some(supplied_name) {
        (
            supplied_name.into(),
            NameKind::Systematic,
            p23_alternative_section(supplied_name),
        )
    } else {
        (
            result.preferred_name.clone(),
            NameKind::Preferred,
            p23_preferred_section(result),
        )
    }
}

fn p52_1_6_alternating_von_baeyer(result: &VonBaeyerParentName) -> bool {
    // P-52.1.6.2, PDF pp. 440-441 reverses the ordinary P-23 presentation for an all-hetero
    // alternating [ab]n skeleton: the short siloxane-family name is preselected and the exhaustive
    // skeletal-replacement spelling is only a general-nomenclature alternative.
    !result.graph.atoms.is_empty()
        && result
            .graph
            .atoms
            .iter()
            .all(|atom| atom.atomic_number != 6)
        && result.alternative_name.as_deref().is_some_and(|name| {
            name.contains("siloxane")
                || name.contains("silathiane")
                || name.contains("silaselenane")
                || name.contains("silatellurane")
                || name.contains("silazane")
        })
}

fn p23_preferred_section(result: &VonBaeyerParentName) -> &'static str {
    if result.preferred_name.contains('位') || result.preferred_name.contains('λ') {
        "P-23.6.1"
    } else if result.preferred_name.contains("oxa")
        || result.preferred_name.contains("thia")
        || result.preferred_name.contains("aza")
        || result.preferred_name.contains("sila")
    {
        if result.preferred_name.matches('-').take(3).count() >= 3
            || (result.preferred_name.contains("oxa") && result.preferred_name.contains("aza"))
            || (result.preferred_name.contains("thia") && result.preferred_name.contains("aza"))
        {
            "P-23.3.2"
        } else {
            "P-23.3.1"
        }
    } else {
        "P-23.0"
    }
}

fn p23_alternative_section(name: &str) -> &'static str {
    if name.starts_with("1Si-") || name.starts_with("1N-") {
        "P-23.5.2"
    } else if name.contains('位') || name.contains('λ') {
        "P-23.6.2"
    } else if name.contains("siloxane")
        || name.contains("silathiane")
        || name.contains("silaselenane")
        || name.contains("silatellurane")
        || name.contains("silazane")
    {
        "P-23.5.1"
    } else {
        "P-23.4"
    }
}

fn naming_result(name: &str, kind: NameKind, section: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!(
                "en.iupac2013.{}",
                section.to_ascii_lowercase().replace('-', "")
            ),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn parse_decision(section: &str, summary: &str) -> RuleDecision {
    RuleDecision {
        rule_id: rule_id_for_section(section),
        source_section: section.into(),
        summary: summary.into(),
    }
}

fn append_public_name_writing_decisions(
    name: &str,
    kind: NameKind,
    decisions: &mut Vec<RuleDecision>,
) {
    let designation = crate::english::general::qualified_public_name_designation(name, kind);
    let is_preferred = designation.is_some_and(|d| d.satisfies(NameKind::Preferred));
    let is_retained = crate::english::general::public_name_is_retained(name, kind);
    let mut push = |section: &str, summary: &str| {
        if !decisions
            .iter()
            .any(|decision| decision.source_section == section)
        {
            decisions.push(RuleDecision {
                rule_id: rule_id_for_section(section),
                source_section: section.into(),
                summary: summary.into(),
            });
        }
    };

    if let Some(section) = p64_source_section_for_name(name, kind) {
        push(
            section,
            "preserved the directly reviewed P-64 ketone, pseudoketone, or heterone authority on a shared cross-chapter route",
        );
    }

    if crate::english::general::retained_acid_designation(name).is_some() {
        // P-65.1.1: the actual acid-status inventory participates in the
        // public eligibility decision, even when P-34 supplied the graph.
        push(
            "P-65.1.1",
            "applied the retained carboxylic-acid inventory to distinguish retained PINs from general retained names",
        );
    }

    // P-10/P-11: public English naming starts inside the organic-compound rule scope before a
    // parent and modifiers are selected by the downstream rule modules.
    push(
        "P-10",
        "kept the public English result within the organic nomenclature rule-set boundary",
    );
    push(
        "P-11",
        "kept the public English result within the supported organic-compound nomenclature scope",
    );
    // P-12.4: keep the selected preferred/preselected/retained/general category visible in the
    // decision trace instead of returning an unclassified string.
    push(
        "P-12.4",
        "used the current public methodology to select a single canonical English name",
    );
    if is_preferred {
        // P-12.1: a requested PIN path must be distinct from alternative general names.
        push(
            "P-12.1",
            "classified the public English result as a preferred IUPAC name in this supported slice",
        );
        // P-58.1, PDF p. 469: a PIN is assembled only after P-44/P-45
        // selects the one preferred parent and every rendered component has
        // itself passed through a preferred-name route. General-only
        // component spellings are not silently admitted to this branch.
        push(
            "P-58.1",
            "selected the preferred parent by P-44/P-45 and used preferred names for every rendered component",
        );
    }
    if is_retained {
        // P-12.3: retained names remain a category, not a spelling fallback.
        push(
            "P-12.3",
            "classified the public English result as a retained name in this supported slice",
        );
    }
    if designation == Some(crate::english::general::NameDesignation::Preselected) {
        // P-12.2: a selected noncarbon parent is not a complete organic PIN.
        push(
            "P-12.2",
            "classified the selected noncarbon parent as preselected, independently of retained identity",
        );
    }
    // P-59.0/P-59.1, PDF pp. 479-482: every completed public organic name
    // passes through the general formation procedure. These decisions trace
    // the real route after its typed parent, suffix, prefix, and numbering
    // choices have succeeded; they are not substitutes for those choices.
    push(
        "P-59.0",
        "formed the complete organic name through the systematic P-59 procedure",
    );
    push(
        "P-59.1.1",
        "selected the applicable substitutive, functional-class, multiplicative, or replacement operations",
    );
    push(
        "P-59.1.2",
        "determined the compound class and the one principal characteristic-group suffix or functional-class expression, if present",
    );
    push(
        "P-59.1.3",
        "selected the parent hydride or functional parent before introducing bonding-number and isotopic descriptors",
    );
    push(
        "P-59.1.4",
        "named the selected parent together with its principal characteristic group, if present",
    );
    push(
        "P-59.1.5",
        "determined the required suffixes, prefixes, and multiplicative terms",
    );
    push(
        "P-59.1.7",
        "assembled the complete name with P-14 components and P-16 writing conventions",
    );
    push(
        "P-59.1.10",
        "applied the successive lowest-locant priorities to the complete selected parent",
    );
    if is_preferred && contains_p59_characteristic_group(name) {
        // P-59.2.1, PDF p. 482: this parent-selection procedure begins
        // only after a principal characteristic group has been selected.
        // A preferred hydrocarbon name does not activate it merely by being
        // a PIN.
        push(
            "P-59.2.1",
            "selected the preferred parent containing the principal characteristic group by the applicable chain/ring criteria",
        );
    }

    if name
        .chars()
        .next()
        .is_some_and(|character| character.is_ascii_lowercase())
    {
        push(
            "P-16.0",
            "rendered and parsed the English organic name with lower-case initial spelling",
        );
    }
    if name.contains(',') {
        push(
            "P-16.2.1",
            "used comma-separated locants in the public English name",
        );
    }
    if name.contains('.') {
        push(
            "P-16.2.2",
            "used full stops in a supported bridge/spiro descriptor in the public English name",
        );
    }
    if name.contains(' ') {
        push(
            "P-16.2.5",
            "used spaces only at supported component boundaries in the public English name",
        );
    }
    if name.contains('[') && name.contains(']') {
        push(
            "P-16.5.2",
            "used square brackets to enclose a supported bridge or spiro descriptor",
        );
    }
    if contains_parent_hydride_name(name) {
        // P-14.1/P-15.1.1: parent-hydride names are validated as parent components, with standard
        // valence/bonding assumptions owned by the parent-hydride modules.
        push(
            "P-14.1.1",
            "used skeletal bonding equivalents plus hydrogens to validate the parent-hydride graph",
        );
        push(
            "P-14.1.2",
            "used standard bonding numbers for the supported parent-hydride element",
        );
    }
    if name.contains('λ') || name.contains('位') {
        push(
            "P-14.1.3",
            "used a lambda descriptor for a nonstandard bonding number in the public English name",
        );
        push(
            "P-16.6.4",
            "used an italicized descriptor term or symbol position in the public English name",
        );
    }
    if contains_basic_multiplicative_prefix(name) {
        // P-14.2/P-16.3: ordinary multiplicative prefixes describe repeated simple components.
        // P-13.6 is not cited here; that operation is reserved below for repeated parent-structure
        // assemblies linked by a multi-valent structure.
        push(
            "P-14.2.1",
            "used a basic numerical/multiplicative prefix in the public English name",
        );
        push(
            "P-16.3.1",
            "used multiplicative prefixes to express repeated name components",
        );
        push(
            "P-16.3.2",
            "selected the basic multiplicative-prefix methodology for a simple repeated component",
        );
        push(
            "P-16.3.3",
            "used a basic multiplicative prefix such as di, tri, or tetra for a simple repeated component",
        );
    }
    if contains_locant(name) {
        // P-14.3/P-14.4: locants and numbering are cited only when the public spelling contains an
        // actual locant-bearing construction.
        push("P-14.3.1", "used Arabic locants in the public English name");
        push(
            "P-14.4",
            "numbered the parent or substitutable positions to support the public English name",
        );
    }
    if contains_simple_prefix(name) {
        // P-14.5: detachable prefixes are cited from the actual rendered prefix components.
        push(
            "P-14.5.1",
            "cited a simple substituent or functional prefix in the public English name",
        );
        if !contains_grouped_identical_prefixes(name) {
            push(
                "P-16.4.2",
                "omitted mono for a single simple prefix in the public English name",
            );
        }
    }
    if has_systematic_terminal_vowel_elision(name) {
        push(
            "P-16.7.1",
            "elided a terminal parent vowel before a vowel-initial suffix or ending",
        );
    }
    if has_protected_terminal_vowel(name) {
        push(
            "P-16.7.2",
            "retained a terminal parent vowel in a protected no-elision context",
        );
    }
    if name.contains("buta-") || name.contains("hexa-") {
        push(
            "P-16.8.2",
            "used the euphonic a in a polyunsaturated parent name",
        );
    }
    if contains_functional_replacement_affix(name) {
        // P-13.2.2: functional replacement affixes such as thio/seleno/telluro/imido/nitrido are
        // replacement operations, separate from the P-16.8 euphonic-letter spelling rule.
        push(
            "P-13.2",
            "used a supported replacement affix for exchange of oxygen or an oxygen-containing group",
        );
    }
    if contains_functional_replacement_euphonic_o_junction(name) {
        // P-16.8.1: cite euphonic-o only for functional-replacement consonant junctions, not merely
        // because the ordinary oxo prefix contains the letter o.
        push(
            "P-16.8.1",
            "used the euphonic o in a supported replacement/prefix component",
        );
    }
    if name.contains("bicyclo[") || name.contains("tricyclo[") {
        push(
            "P-23.1",
            "used von Baeyer bridge nomenclature for a supported bridged parent hydride",
        );
        push(
            "P-23.2.1",
            "used a bracketed bridge descriptor in the supported von Baeyer parent name",
        );
        push(
            "P-23.2.4",
            "ordered the main bridges in the supported von Baeyer descriptor",
        );
        push(
            "P-23.2.5",
            "used bridgehead numbering semantics in the supported von Baeyer descriptor",
        );
        push(
            "P-23.2.6.1",
            "handled secondary-bridge descriptor scope for the supported von Baeyer parent",
        );
        if contains_secondary_bridge_attachment_marker(name) {
            push(
                "P-23.2.6.2",
                "rendered secondary-bridge attachment locants in the supported von Baeyer descriptor",
            );
            push(
                "P-23.2.6.3",
                "ordered secondary-bridge alternatives through the supported von Baeyer descriptor",
            );
            push(
                "P-23.2.6.4",
                "kept secondary-bridge descriptor positions reversible through the public parser",
            );
        }
    }
    if name.contains("Si-") || name.contains("N-") {
        push(
            "P-16.6.2",
            "used an italicized element-symbol locant in the public English name",
        );
    }
    if name.contains("cyclo") && name.len() > "cycloundecane".len() {
        push(
            "P-22.2.7",
            "accepted a supported large-ring parent hydride through public graph and name APIs",
        );
    }
    if has_suffix_component(name) {
        if has_substitutive_prefix_or_characteristic_suffix(name) {
            // P-30/P-13.1: characteristic suffixes and detachable prefixes
            // specify the molecular structure by replacing parent hydrogens
            // in the supported substitutive path.
            push(
                "P-30",
                "treated the supported prefix or suffix as a structural modification of the selected parent",
            );
            push(
                "P-13.1",
                "expressed replacement of parent hydrogens by an introduced atom or group through a supported prefix or characteristic suffix",
            );
        }
    }
    if has_functional_parent_component(name) {
        // P-30/P-15.1.2: functional parent compounds remain a distinct
        // naming concept from functionalized parent hydrides.
        push(
            "P-30",
            "kept a functional parent compound distinct from a parent hydride modified by a characteristic-group suffix",
        );
    }
    if has_ane_ene_yne_component(name) {
        // P-30/P-15.1.4: carbon-carbon unsaturation is treated in Chapter
        // P-3 as special functionality; ane/ene/yne are ending components,
        // not P-13.1 substituent operations.
        push(
            "P-30",
            "treated carbon-carbon unsaturation as the Chapter P-3 special-functionality route",
        );
        // P-31.0: the public name makes its hydrogenation baseline or
        // subtractive ene/yne modification explicit rather than treating
        // hydrogen count as an implicit parent-selection detail.
        push(
            "P-31.0",
            "represented the parent hydrogenation state through the saturated/unsaturated baseline and its supported ending",
        );
    }
    if contains_simple_prefix(name) || contains_citation_order_pair(name) {
        // P-13.1/P-15.1.5: detachable prefixes in substitutive names express introduced atoms or
        // groups and are then ordered as prefix components.
        push(
            "P-13.1",
            "expressed replacement of parent hydrogens by an introduced atom or group through a supported prefix or characteristic suffix",
        );
        push(
            "P-59.1.6",
            "named nonprincipal characteristic groups and substituent groups as prefixes",
        );
    }
    if contains_p59_characteristic_group(name) {
        // P-59.1.9, PDF pp. 480-481: cite this rule only when the rendered
        // name actually contains a characteristic-group suffix/prefix or a
        // Table 5.1 always-prefix group. Plain alkyl substitution does not
        // activate the characteristic-group role selector.
        push(
            "P-59.1.9",
            "classified represented characteristic groups as principal suffixes, subordinate prefixes, or Table 5.1 always-prefix groups",
        );
    }
    if contains_stereochemical_descriptor(name) {
        push(
            "P-59.1.8",
            "completed the name with the required Chapter P-9 stereochemical descriptors",
        );
    }
    let has_indicated_hydrogen = contains_indicated_hydrogen_notation(name);
    let has_added_indicated_hydrogen = contains_added_indicated_hydrogen_notation(name);
    if has_indicated_hydrogen {
        // P-58.2.1.1-.1.2, PDF pp. 469-471: indicated hydrogen is explicit
        // in every PIN where it is structurally present; its locants are
        // chosen after maximizing the permissible mancude double bonds.
        push(
            "P-58.2.1",
            "cited structurally present indicated hydrogen with the permissible lowest locants after preserving maximum noncumulative unsaturation",
        );
    }
    if has_added_indicated_hydrogen {
        // P-58.2.2.1-.2.3, PDF pp. 471-473: parenthesized H immediately
        // following a suffix/free-valence/ionic locant supplies a hydrogen
        // that the mancude parent did not contain. Pairwise loss of one
        // double bond is handled without this notation by the route that
        // generated the canonical name.
        push(
            "P-58.2.2",
            "inserted parenthesized added indicated hydrogen after the affected structural-feature locant",
        );
    }
    if has_indicated_hydrogen && has_suffix_component(name) {
        // P-58.2.3.1.1-.1.4, PDF pp. 473-477: indicated H first
        // accommodates suffix features, remaining indicated H receives the
        // lower permissible peripheral positions, and added H supplies any
        // remaining demand before hydro locants are finalized.
        push(
            "P-58.2.3",
            "resolved indicated hydrogen, added indicated hydrogen, suffix demand, and hydro locants in the prescribed priority",
        );
    }
    if has_indicated_hydrogen && contains_simple_prefix(name) {
        // P-58.2.4, PDF p. 477: after indicated/added-H accommodation,
        // remaining nonsuffix substituent groups are expressed as prefixes.
        push(
            "P-58.2.4",
            "cited remaining nonsuffix substituent groups as prefixes after hydrogen accommodation",
        );
    }
    if kind == NameKind::Preferred && has_added_indicated_hydrogen {
        // P-58.2.5, PDF pp. 477-478: the parenthesized added-H method is the
        // PIN route; the older nondetachable-hydro parent construction is
        // general nomenclature only.
        push(
            "P-58.2.5",
            "used added indicated hydrogen instead of a general-only nondetachable-hydro parent construction",
        );
    }
    if has_suffix_component(name) && has_ane_ene_yne_component(name) {
        // P-59.2.3.1, PDF p. 489: suffix locants decide before ene/yne
        // locants; only then can detachable prefixes resolve a remaining
        // choice.
        push(
            "P-59.2.3",
            "assigned principal-suffix locants before ene/yne or hydro/dehydro locants",
        );
    }
    if (name.contains("en-") || name.contains("yn-") || name.contains("hydro"))
        && contains_simple_prefix(name)
    {
        // P-59.2.4, PDF pp. 492-493: unsaturation and hydro/dehydro
        // numbering precedes detachable alphabetized substituent prefixes.
        push(
            "P-59.2.4",
            "assigned ene/yne or hydro/dehydro locants before detachable substituent-prefix locants",
        );
    }
    if contains_citation_order_pair(name) || contains_grouped_identical_prefixes(name) {
        // P-59.2.5, PDF pp. 493-494: compare all detachable-prefix
        // locants together, then use the first-cited prefix only to break a
        // remaining tie.
        push(
            "P-59.2.5",
            "minimized the complete detachable-prefix locant set before applying alphanumerical tie-breaking",
        );
    }
}

fn append_p64_source_authority(name: &str, kind: NameKind, decisions: &mut Vec<RuleDecision>) {
    if let Some(section) = p64_source_section_for_name(name, kind)
        && !decisions
            .iter()
            .any(|decision| decision.source_section == section)
    {
        decisions.push(RuleDecision {
            rule_id: rule_id_for_section(section),
            source_section: section.into(),
            summary: "preserved the directly reviewed P-64 ketone, pseudoketone, or heterone authority on a shared cross-chapter route".into(),
        });
    }
}

fn rule_id_for_section(section: &str) -> String {
    if let Some(record) = crate::rules::ENGLISH_HYDROCARBON_RULES
        .iter()
        .find(|record| record.source_section == section)
    {
        return record.rule_id.into();
    }
    format!(
        "en.iupac2013.{}",
        section.to_ascii_lowercase().replace('-', "")
    )
}

fn contains_basic_multiplicative_prefix(name: &str) -> bool {
    ["di", "tri", "tetra", "penta", "hexa"]
        .iter()
        .any(|prefix| {
            name.contains(&format!("-{prefix}"))
                || name.contains(&format!(",{prefix}"))
                || name.contains(&format!(" {prefix}"))
                || name.starts_with(prefix)
        })
}

fn contains_indicated_hydrogen_notation(name: &str) -> bool {
    let bytes = name.as_bytes();
    bytes
        .windows(2)
        .any(|pair| pair[0].is_ascii_digit() && pair[1] == b'H')
}

fn contains_added_indicated_hydrogen_notation(name: &str) -> bool {
    let mut remainder = name;
    while let Some(open) = remainder.find('(') {
        let after_open = &remainder[open + 1..];
        let Some(close) = after_open.find(')') else {
            return false;
        };
        let contents = &after_open[..close];
        if contains_indicated_hydrogen_notation(contents)
            && contents
                .bytes()
                .all(|byte| byte.is_ascii_digit() || matches!(byte, b'H' | b','))
        {
            return true;
        }
        remainder = &after_open[close + 1..];
    }
    false
}

fn contains_stereochemical_descriptor(name: &str) -> bool {
    let Some(close) = name.strip_prefix('(').and_then(|rest| rest.find(')')) else {
        return false;
    };
    name[1..=close]
        .chars()
        .any(|character| matches!(character, 'R' | 'S' | 'E' | 'Z'))
}

fn contains_locant(name: &str) -> bool {
    name.chars().any(|character| character.is_ascii_digit())
}

fn contains_simple_prefix(name: &str) -> bool {
    [
        "methyl", "ethyl", "propyl", "fluoro", "chloro", "bromo", "iodo", "hydroxy", "oxo",
    ]
    .iter()
    .any(|prefix| name.contains(prefix))
}

fn contains_functional_replacement_affix(name: &str) -> bool {
    [
        "thioic acid",
        "dithioic acid",
        "selenoic acid",
        "telluroic acid",
        "thioxo",
        "selenoxo",
        "telluroxo",
        "imido",
        "nitrido",
    ]
    .iter()
    .any(|affix| name.contains(affix))
}

fn contains_functional_replacement_euphonic_o_junction(name: &str) -> bool {
    [
        "sulfonodiimidic",
        "phosphononitridic",
        "phosphonoimid",
        "phosphononitrid",
        "sulfonoimid",
        "sulfononitrid",
    ]
    .iter()
    .any(|junction| name.contains(junction))
}

fn contains_parent_hydride_name(name: &str) -> bool {
    [
        "methane",
        "ethane",
        "propane",
        "butane",
        "pentane",
        "hexane",
        "phosphane",
        "silane",
        "azane",
        "oxane",
        "cyclo",
        "bicyclo",
        "spiro",
    ]
    .iter()
    .any(|token| name.contains(token))
}

fn contains_citation_order_pair(name: &str) -> bool {
    [("bromo", "chloro"), ("ethyl", "methyl"), ("hydroxy", "oxo")]
        .iter()
        .any(|(first, second)| {
            let Some(first_index) = name.find(first) else {
                return false;
            };
            let Some(second_index) = name.find(second) else {
                return false;
            };
            first_index < second_index
        })
}

fn contains_grouped_identical_prefixes(name: &str) -> bool {
    [
        "dimethyl",
        "diethyl",
        "dichloro",
        "dibromo",
        "difluoro",
        "diiodo",
        "diol",
        "dione",
        "dioic acid",
    ]
    .iter()
    .any(|token| name.contains(token))
}

fn has_systematic_terminal_vowel_elision(name: &str) -> bool {
    name.contains("an-") || name.contains("en-") || name.contains("yn-")
}

fn has_protected_terminal_vowel(name: &str) -> bool {
    name.contains("ane-") || name.contains("ene-") || name.contains("yne-")
}

fn has_suffix_component(name: &str) -> bool {
    [
        "ol", "one", "al", "oic acid", "amide", "nitrile", "yl", "ide", "ene", "yne",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix) || name.contains(&format!("{suffix} ")))
}

fn has_functional_parent_component(name: &str) -> bool {
    [
        "ol", "thiol", "selenol", "tellurol", "one", "al", "oic acid", "amide", "nitrile",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix) || name.contains(&format!("{suffix} ")))
}

fn has_substitutive_prefix_or_characteristic_suffix(name: &str) -> bool {
    contains_simple_prefix(name) || has_functional_parent_component(name)
}

fn contains_p59_characteristic_group(name: &str) -> bool {
    has_functional_parent_component(name)
        || [
            "fluoro",
            "chloro",
            "bromo",
            "iodo",
            "hydroxy",
            "oxo",
            "nitro",
            "nitroso",
            "diazo",
            "azido",
            "isocyanato",
            "isothiocyanato",
            "isoselenocyanato",
            "isocyano",
            "peroxy",
            "sulfanyl",
            "selanyl",
            "tellanyl",
            "sulfinyl",
            "sulfonyl",
            "seleninyl",
            "selenonyl",
            "tellurinyl",
            "telluronyl",
        ]
        .iter()
        .any(|component| name.contains(component))
}

fn has_ane_ene_yne_component(name: &str) -> bool {
    name.contains("ane") || name.contains("ene") || name.contains("yne")
}

fn contains_secondary_bridge_attachment_marker(name: &str) -> bool {
    name.contains('^')
        || name.chars().any(|character| {
            matches!(
                character,
                '⁰' | '¹' | '²' | '³' | '⁴' | '⁵' | '⁶' | '⁷' | '⁸' | '⁹'
            )
        })
}

fn select_parse_failure(failures: Vec<NamingFailure>) -> NamingFailure {
    // P-12.4: these legacy attempts do not yet expose grammar ownership.
    // Preserve actual ambiguity; unrelated nonmatches are diagnostics only.
    let important = failures.iter().filter(|f| matches!(f,
        NamingFailure::Ambiguous { .. } | NamingFailure::Unresolved { .. }
        | NamingFailure::ResourceLimit { .. } | NamingFailure::Internal { .. }
    )).cloned().collect::<Vec<_>>();
    if important.len() == 1 { return important.into_iter().next().unwrap(); }
    if !important.is_empty() {
        return NamingFailure::Unresolved { message: "multiple important legacy reports require grammar ownership".into(), rule_area: "P-12.4 legacy parsing applicability".into(), causes: important };
    }
    NamingFailure::Unsupported {
        feature: format!("no supported English interpretation; legacy applicability is not migrated; diagnostics: {failures:?}"),
        rule_area: "P-12.4 legacy parsing applicability".into(),
    }
}

#[cfg(test)]
#[path = "graph_route_selection_tests.rs"]
mod graph_route_selection_tests;
