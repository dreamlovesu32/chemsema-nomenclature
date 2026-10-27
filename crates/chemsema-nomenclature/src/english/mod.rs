pub mod advanced;
pub mod acyl_nitrogen;
pub mod acyl_role;
pub mod functional_acyl;
pub mod ester_owner;
pub mod acyl_class_plan;
mod alkane;
pub mod amine_plan;
pub mod amide_plan;
pub mod functional_link;
pub mod n_parent_link;
mod rooted_residue;
pub mod amine_parser;
mod appendix_reference;
pub mod carbon_ion;
pub mod carbon_radical;
pub mod carbon_radical_ion;
pub mod chalcogen_acid;
mod context;
mod cross_chapter;
mod cyclic;
mod functional;
pub mod fundamentals;
pub mod general;
mod halogen;
pub mod hantzsch_widman;
pub mod heteromonocycles;
pub mod ionic_plan;
mod isotope;
pub mod large_heterocycles;
pub mod organic_parser;
pub mod orthography;
mod p10_biochemical;
mod p25_bridges;
mod p25_fused_parents;
mod p25_phenalene;
mod p25_repeated_components;
mod p25_two_component;
mod p26_phanes;
mod p27_fullerenes;
mod p28_ring_assemblies;
mod p28_source_parents;
mod p29_acyclic_prefixes;
mod p29_compound_prefixes;
mod p29_mancude_prefixes;
mod p29_phane_prefixes;
mod p29_ring_assembly_prefixes;
mod p29_saturated_cyclic_prefixes;
mod p34_functional_parents;
mod p45_multiplicative;
mod p46_attached;
mod p51_conjunctive_examples;
mod p51_functional_class_examples;
mod p51_multiplicative_examples;
mod p51_skeletal_examples;
mod p56_imidamides;
mod p58_selection;
mod p59_examples;
mod p61_aci_nitro;
mod p61_fulminate;
mod p61_hetero_halogen;
mod p61_hetero_isocyanato;
mod p61_hetero_nitro;
mod p61_heterone;
mod p61_hypervalent_iodine;
mod p61_parent_selection;
mod p61_polyfunctional;
mod p61_prefix;
mod p61_standard_halogen;
mod p62_amine;
mod p62_amino_prefix_general;
mod p62_heteroatom_cross;
mod p62_imine_general;
mod p62_multiplicative_general;
mod p62_oxide_general;
mod p62_polyamine_general;
mod p62_primary_general;
mod p62_salt_general;
mod p62_secondary_general;
mod p62_unsaturated_amine_general;
mod p63_chalcogen;
mod p63_chalcogen_ether_source;
mod p63_chalcogen_hydroperoxide_source;
mod p63_chalcogenol_source;
mod p63_cyclic_source;
mod p63_ether_methodology_source;
mod p63_ether_prefix_source;
mod p63_hydroperoxide_source;
mod p63_mixed_chalcogen_peroxide_source;
mod p63_polyfunctional_source;
mod p63_retained_ether_source;
mod p63_retained_hydroxy;
mod p63_salt_source;
mod p63_same_chalcogen_peroxide_source;
mod p63_sulfoxide_source;
mod p63_systematic_ether_source;
mod p63_systematic_hydroxy;
mod p64_carbonyls;
mod p65_acyl_classes;
mod p65_acyl_groups_source;
mod p65_acyl_halides;
mod p65_acyl_pseudohalides;
mod p65_acyl_substituents;
mod p65_acylals;
mod p65_anhydrides_chalcogen;
mod p65_anhydrides_simple;
mod p65_carbonic;
mod p65_carbonic_halides;
mod p65_carboxy_prefixes;
mod p65_carboxylic_acid_source;
mod p65_chalcocarboxylic_source;
mod p65_chalcogen_acids;
mod p65_chalcogen_acyl;
mod p65_cyanic;
mod p65_cyclic_anhydrides;
mod p65_cyclic_esters;
mod p65_ester_seniority;
mod p65_esters_general;
mod p65_formic_source;
mod p65_functional_replacement_esters;
mod p65_halide_substituents;
mod p65_imidic_acids_source;
mod p65_mixed_acids_source;
mod p65_partial_esters;
mod p65_peroxy_acids_source;
mod p65_polyanhydrides;
mod p65_polycarbonic;
mod p65_polyesters_multiple;
mod p65_polyesters_single_acid;
mod p65_polyesters_single_alcohol;
mod p65_polyfunctional;
mod p65_pseudoesters;
mod p65_retained_acids;
mod p65_salts;
mod p66_aldehydes;
mod p66_amide_prefixes_part1;
mod p66_amide_prefixes_part2;
mod p66_amide_substitution;
mod p66_amidines;
mod p66_chalcogen_amides;
mod p66_chalcogen_condensed_ureas;
mod p66_cyanic_polycarbonic_amides;
mod p66_cyclic_amides;
mod p66_hydrazides;
mod p66_imides;
mod p66_nitriles;
pub(crate) use p66_nitriles::complete_chalcogenide_source;
mod p66_polyfunctional_amides;
mod p66_primary_amides;
mod p66_secondary_hidden_amides;
mod p66_substituted_primary_amides;
mod p66_urea_isourea;
mod p67_derivatives;
mod p67_disulfurous;
mod p67_nonfundamental;
mod p67_polyacid_derivatives;
mod p67_polyacids;
mod p67_prefixes;
mod p67_seniority;
mod p68_chalcogen;
mod p68_diazene;
mod p68_group13;
mod p68_group13_functional;
mod p68_group14;
mod p68_halogen;
mod p68_hydrazine;
mod p68_hydroxylamine;
mod p68_lewis_adducts;
mod p68_pnictogen;
mod p68_polyazane;
mod p69_group12;
mod p69_main_group;
mod p69_metallacycle;
mod p69_multicenter;
mod p69_multimetal;
mod p69_ocene;
mod p69_pairwise;
mod p69_seniority;
mod p6_methodology;
pub mod parent_graph;
pub mod parent_hydrides;
mod parser;
pub mod plan;
pub mod polycycles;
pub mod preferred;
pub mod retained_hydrocarbons;
pub mod rule_tables;
pub mod specialized;
mod stereo;

pub use alkane::name_alkane;
pub use appendix_reference::*;
pub(crate) use cross_chapter::{
    name_advanced_parent_modification, name_p24_component_spiro_parent,
    name_p24_nonstandard_spiro_parent, name_p24_simple_heterospiro,
    name_p28_generated_ring_assembly_parent, name_p31_basic_parent_unsaturation,
    name_p31_individual_hydro_mancude, name_p31_mancude_hydro_source,
    name_p31_preferred_saturated_heteromonocycle, name_p31_retained_partially_saturated_mancude,
    name_p31_source_hydrogenated_ring_assembly, name_p31_source_hydrogenated_spiro_or_phane,
    name_p51_source_method_choice, name_p52_1_6_general_spiro_alternative,
    parse_advanced_parent_modification, parse_p24_simple_heterospiro,
    parse_p31_retained_partially_saturated_mancude, parse_p32_fixed_numbering_parent_graph,
    parse_p52_1_6_general_spiro_alternative,
};
pub use cyclic::name_hydrocarbon;
pub use functional::{
    EnglishOxygenNameParseResult, OxygenFunctionClass, P643PseudoketoneRoute, P643PseudoketoneRule,
    P644HeteroneRoute, P644HeteroneRule, P648AcyloinRule, P648AcyloinStatus, P653OxoacidRoute,
    P655AcylHalideRoute, P655HalideOrPseudohalide, P656SaltOrEsterRoute, P657AnhydrideRoute,
    P661AmideRoute, P661AmideRule, P662ImideRoute, P663HydrazideRoute, P664AmidineFamilyRoute,
    P665NitrileNameMethod, P6412CarbonylSubclass, P6412CarbonylSubclassRule,
    P6421RetainedKetoneStatus, P6451CarbonylPrefixKind, P6461ChalcogenAnalogue,
    P6461ChalcogenAnalogueRule, P6471CarbonylAnalogueSeniority, P6511RetainedAcidStatus,
    P6513FunctionalReplacementAcidKind, P6513FunctionalReplacementAcidRule, P6514PeroxyAcidKind,
    P6514PeroxyAcidRule, P6515ChalcogenAcidKind, P6515ChalcogenAcidRule,
    P6515ChalcogenStructureMode, P6516ModifiedDicarboxylicAcidRoute, P6517AcylGroupKind,
    P6517AcylGroupRule, P6518FormicSubstitutionRoute, P6521CarbonicAcidRoute, P6522CyanicAcidRoute,
    P6523PolycarbonicRoute, P6661AldehydeNameMethod, P6662PolycarbonicAldehydeRoute,
    P6663AldehydeChalcogenRoute, P6664PolyfunctionalAldehydePrefixClass, P6665AcetalFamilyRoute,
    P64221AcyclicKetoneMethod, P64222CyclicKetoneMethod, P64222CyclicKetoneRule, P64224KeteneRule,
    P64224KeteneStatus, P65111RetainedAcidSubstitution, P65121CarboxylicAcidSuffixKind,
    P65122CarboxyGroupExpression, P65124SubstitutedAcidPrefixClass, P65171CarboacylDefinition,
    name_organic, name_oxygen_compound, p64_1_2_carbonyl_subclass,
    p64_2_1_retained_ketone_name_status, p64_2_2_1_acyclic_ketone_name_method,
    p64_2_2_2_cyclic_ketone_rule, p64_2_2_4_ketene_name_status, p64_3_pseudoketone_rule,
    p64_4_heterone_rule, p64_5_1_carbonyl_prefix_kind, p64_6_1_chalcogen_analogue_rule,
    p64_7_1_carbonyl_seniority_key, p64_8_acyloin_rule, p65_1_1_1_retained_pin_substitution,
    p65_1_1_retained_carboxylic_acid_status, p65_1_2_1_carboxylic_acid_suffix_kind,
    p65_1_2_2_carboxy_group_expression, p65_1_2_4_substituted_acid_prefix_class,
    p65_1_3_functional_replacement_acid_rule, p65_1_4_peroxy_acid_rule,
    p65_1_5_chalcogen_acid_rule, p65_1_5_chalcogen_structure_mode,
    p65_1_6_modified_dicarboxylic_acid_route, p65_1_7_1_carboacyl_definition,
    p65_1_7_acyl_group_rule, p65_1_8_formic_substitution_route, p65_2_1_carbonic_acid_route,
    p65_2_2_cyanic_acid_route, p65_2_3_polycarbonic_route,
    p65_3_sulfur_selenium_tellurium_oxoacid_route, p65_5_acyl_halide_route,
    p65_5_class_seniority_rank, p65_5_halide_or_pseudohalide_class, p65_6_salt_or_ester_route,
    p65_7_anhydride_route, p66_1_amide_rule, p66_2_imide_rule, p66_3_hydrazide_rule,
    p66_4_amidine_family_rule, p66_5_nitrile_name_method, p66_6_1_aldehyde_name_method,
    p66_6_2_polycarbonic_aldehyde_route, p66_6_3_aldehyde_chalcogen_rule,
    p66_6_4_polyfunctional_aldehyde_prefix_class, p66_6_5_acetal_family_rule, parse_oxygen_name,
};
pub use halogen::{
    EnglishHalogenNameParseResult, name_haloform_retained, name_halogen_compound,
    parse_halogen_name,
};
pub use isotope::{
    IsotopicNameParseResult, P8IsotopeRuleAnalysis, P8IsotopeSectionRule, name_isotopic_compound,
    p8_isotope_rule_analysis, p8_isotope_rule_for_section, parse_isotopic_name,
};
pub use p6_methodology::{
    P601TopicalChapterRoute, P602PresentationLabel, P602PresentationRule, P610PrefixOnlyScope,
    P611GeneralMethodology, P620AmineImineScope, P621AmineImineMethodology,
    P6225AmineMultiplicativeNomenclature, P6226AmineUnsaturationModification,
    P6262IndefiniteSaltAdduct, p60_1_topical_chapter_route, p60_2_classify_presentation_label,
    p60_2_presentation_rules, p61_0_prefix_only_scope, p61_1_general_methodology,
    p62_0_amine_imine_scope, p62_1_amine_imine_methodology, p62_2_5_multiplicative_nomenclature,
    p62_2_6_amine_unsaturation_modification, p62_6_2_indefinite_salt_adduct,
};
pub use p10_biochemical::*;
pub(crate) use p25_fused_parents::{
    name_p25_fused_parent, name_p52_1_7_general_fused_alternative, parse_p25_fused_parent,
    parse_p52_1_7_general_fused_alternative,
};
pub(crate) use p26_phanes::{
    name_p26_cyclic_phane_parent, name_p26_linear_phane_parent, parse_p26_phane_parent,
    validate_p26_preferred_parent,
};
pub(crate) use p27_fullerenes::{
    name_p27_fullerene_parent, name_p27_modified_fullerene, name_p27_nor_fullerene,
    parse_p27_fullerene_parent, parse_p27_modified_fullerene,
};
pub(crate) use p28_ring_assemblies::{
    name_p28_branched_ring_assembly, parse_p28_branched_ring_assembly,
};
pub(crate) use p28_source_parents::{name_p28_source_parent, parse_p28_source_parent};
pub(crate) use p29_acyclic_prefixes::{name_p29_acyclic_prefix, parse_p29_acyclic_prefix};
pub(crate) use p29_compound_prefixes::{name_p29_compound_prefix, parse_p29_compound_prefix};
pub(crate) use p29_mancude_prefixes::{name_p29_mancude_prefix, parse_p29_mancude_prefix};
pub(crate) use p29_phane_prefixes::{name_p29_phane_prefix, parse_p29_phane_prefix};
pub(crate) use p29_ring_assembly_prefixes::{
    name_p29_ring_assembly_prefix, parse_p29_ring_assembly_prefix,
};
pub(crate) use p29_saturated_cyclic_prefixes::{
    name_p29_saturated_cyclic_prefix, parse_p29_saturated_cyclic_prefix,
};
pub(crate) use p34_functional_parents::{
    name_p34_functional_parent_prefix, name_p34_retained_functional_parent,
    parse_p34_functional_parent_prefix, parse_p34_retained_functional_parent,
};
pub(crate) use p45_multiplicative::{
    name_p45_source_multiplicative, parse_p45_source_multiplicative,
};
pub(crate) use p46_attached::{
    name_p46_attached_siline, name_p46_attached_trimethylsilane, parse_p46_attached_siline,
    parse_p46_attached_trimethylsilane,
};
pub(crate) use p51_conjunctive_examples::{
    name_p51_5_source_example, p51_5_source_name, parse_p51_5_source_example,
};
pub(crate) use p51_functional_class_examples::{
    name_p51_2_source_example, p51_2_source_name, parse_p51_2_source_example,
};
pub(crate) use p51_multiplicative_examples::{
    name_p51_3_source_example, p51_3_source_name, parse_p51_3_source_example,
};
pub(crate) use p51_skeletal_examples::{
    name_p51_4_source_example, p51_4_general_source_name, p51_4_source_name,
    parse_p51_4_general_source_name, parse_p51_4_source_example,
};
pub(crate) use p56_imidamides::{name_p56_imidamide, parse_p56_imidamide};
pub(crate) use p58_selection::{name_p58_selection, parse_p58_selection};
pub(crate) use p59_examples::{name_p59_example, parse_p59_example};
pub use p61_aci_nitro::{
    P6153AciNitroParseResult, name_p61_5_3_aci_nitro, name_p67_1_6_general_aci_nitro,
    parse_p61_5_3_aci_nitro, parse_p67_1_6_general_aci_nitro,
};
pub use p61_fulminate::{P6110FulminateParseResult, name_p61_10_fulminate, parse_p61_10_fulminate};
pub use p61_hetero_halogen::{
    P6132HeteroHalogenParseResult, name_p61_3_2_hetero_halogen, parse_p61_3_2_hetero_halogen,
};
pub use p61_hetero_isocyanato::{
    P618HeteroIsocyanatoParseResult, name_p61_8_hetero_isocyanato, parse_p61_8_hetero_isocyanato,
};
pub use p61_hetero_nitro::{
    P6152HeteroNitroParseResult, name_p61_5_2_hetero_nitro, parse_p61_5_2_hetero_nitro,
};
pub use p61_heterone::{P616HeteroneParseResult, name_p61_6_heterone, parse_p61_6_heterone};
pub use p61_hypervalent_iodine::{
    P6133HypervalentIodineParseResult, name_p61_3_3_hypervalent_iodine,
    parse_p61_3_3_hypervalent_iodine,
};
pub use p61_parent_selection::{
    P6121AcyclicParentSelection, P6122CyclicParentSelection, P6123RingChainParentSelection,
    P6124HeterocycleParentSelection, p61_2_1_acyclic_parent_selection,
    p61_2_2_cyclic_parent_selection, p61_2_3_ring_chain_parent_selection,
    p61_2_4_heterocycle_parent_selection,
};
pub(crate) use p61_polyfunctional::{name_p61_11_source, parse_p61_11_source};
pub use p61_prefix::{
    P61PrefixGroup, P61PrefixNameParseResult, name_p61_prefix_compound, parse_p61_prefix_name,
};
pub(crate) use p61_standard_halogen::{
    name_p61_3_1_preferred, name_p61_3_1_systematic, p61_3_1_rejected_source_name,
    parse_p61_3_1_source,
};
pub(crate) use p62_amine::parse_p62_6_2_source;
pub use p62_amine::{P62AmineParseResult, name_p62_amine, parse_p62_amine};
pub(crate) use p62_amino_prefix_general::{
    name_p62_2_3_general, p62_2_3_rejected_general_name, parse_p62_2_3_general,
};
pub(crate) use p62_heteroatom_cross::{
    name_p62_4_cross_preferred, name_p62_4_cross_systematic, parse_p62_4_cross,
};
pub(crate) use p62_imine_general::{
    name_p62_3_1_general, p62_3_1_rejected_general_name, parse_p62_3_1_general,
};
pub(crate) use p62_multiplicative_general::{name_p62_2_5_general, parse_p62_2_5_general};
pub(crate) use p62_oxide_general::{name_p62_5_general, p62_5_rejected_name, parse_p62_5_general};
pub(crate) use p62_polyamine_general::{
    name_p62_2_4_general, p62_2_4_rejected_general_name, parse_p62_2_4_general,
};
pub(crate) use p62_primary_general::{
    name_p62_2_1_general, p62_2_1_rejected_general_name, parse_p62_2_1_general,
};
pub(crate) use p62_salt_general::{name_p62_6_1_general, parse_p62_6_1_general};
pub(crate) use p62_secondary_general::{
    name_p62_2_2_general, p62_2_2_rejected_general_name, parse_p62_2_2_general,
};
pub(crate) use p62_unsaturated_amine_general::{name_p62_2_6_general, parse_p62_2_6_general};
pub use p63_chalcogen::{
    P63ChalcogenParseResult, P6322GenericSubstituentGroupResult, P6322SubstituentChalcogen,
    P6322SubstituentGroupResult, name_p63_1_3_general, name_p63_1_3_heterol,
    name_p63_1_4_hydroxy_prefix_mode, name_p63_1_5_chalcogenol_analogue,
    name_p63_2_2_chalcogen_ether_substituent_from_r_prime,
    name_p63_2_2_chalcogen_ether_substituent_group, name_p63_2_3_retained_ether,
    name_p63_2_4_systematic_ether, name_p63_2_5_chalcogen_ether_analogue,
    name_p63_3_chalcogen_peroxide_analogue, name_p63_4_chalcogen_hydroperoxide_analogue,
    name_p63_5_cyclic_chalcogen, name_p63_6_sulfoxide_sulfone,
    name_p63_7_polyfunctional_chalcogenol, name_p63_8_2_cyclic_salt_heterocycle,
    name_p63_8_chalcogen_salt, p63_1_3_rejected_name, p63_2_1_decision, p63_parse_result,
    parse_p63_1_3_general_name, parse_p63_1_3_heterol_name, parse_p63_1_4_hydroxy_prefix_mode_name,
    parse_p63_1_5_chalcogenol_analogue_name,
    parse_p63_2_2_chalcogen_ether_substituent_from_r_prime,
    parse_p63_2_2_chalcogen_ether_substituent_group, parse_p63_2_3_retained_ether_name,
    parse_p63_2_4_systematic_ether_name, parse_p63_2_5_chalcogen_ether_analogue_name,
    parse_p63_3_chalcogen_peroxide_analogue_name,
    parse_p63_4_chalcogen_hydroperoxide_analogue_name, parse_p63_5_cyclic_chalcogen_name,
    parse_p63_6_sulfoxide_sulfone_name, parse_p63_7_polyfunctional_chalcogenol_name,
    parse_p63_8_2_cyclic_salt_heterocycle_name, parse_p63_8_chalcogen_salt_name,
};
pub(crate) use p63_chalcogen_ether_source::{
    name_p63_2_5_source_preferred, name_p63_2_5_source_systematic, p63_2_5_rejected_name,
    parse_p63_2_5_source,
};
pub(crate) use p63_chalcogen_hydroperoxide_source::{
    name_p63_4_2_source_preferred, name_p63_4_2_source_systematic, p63_4_2_obsolete_acid_name,
    parse_p63_4_2_source,
};
pub(crate) use p63_chalcogenol_source::{
    name_p63_1_5_source_preferred, name_p63_1_5_source_systematic, p63_1_5_rejected_name,
    parse_p63_1_5_source,
};
pub(crate) use p63_cyclic_source::{
    name_p63_5_source_preferred, name_p63_5_source_systematic, parse_p63_5_source,
};
pub(crate) use p63_ether_methodology_source::{name_p63_2_1_source, parse_p63_2_1_source};
pub(crate) use p63_ether_prefix_source::{
    name_p63_2_2_source_preferred, name_p63_2_2_source_systematic, p63_2_2_rejected_name,
    parse_p63_2_2_source,
};
pub(crate) use p63_hydroperoxide_source::{
    name_p63_4_1_source_preferred, name_p63_4_1_source_systematic, parse_p63_4_1_source,
};
pub(crate) use p63_mixed_chalcogen_peroxide_source::{
    name_p63_3_2_source_preferred, name_p63_3_2_source_systematic, p63_3_2_rejected_name,
    parse_p63_3_2_source,
};
pub(crate) use p63_polyfunctional_source::{
    name_p63_7_source_preferred, name_p63_7_source_systematic, p63_7_rejected_name,
    parse_p63_7_source,
};
pub(crate) use p63_retained_ether_source::{
    name_p63_2_3_source_preferred, name_p63_2_3_source_systematic, p63_2_3_rejected_name,
    parse_p63_2_3_source,
};
pub(crate) use p63_retained_hydroxy::{
    name_p63_1_1_preferred, name_p63_1_1_retained, p63_1_1_rejected_name, parse_p63_1_1_source,
};
pub(crate) use p63_salt_source::{
    name_p63_8_source_preferred, name_p63_8_source_systematic, parse_p63_8_source,
};
pub(crate) use p63_same_chalcogen_peroxide_source::{
    name_p63_3_1_source_preferred, name_p63_3_1_source_systematic, p63_3_1_nonrecommended_name,
    parse_p63_3_1_source,
};
pub(crate) use p63_sulfoxide_source::{
    name_p63_6_source_preferred, name_p63_6_source_systematic,
    p63_6_forbidden_acyclic_multiplicative_name, parse_p63_6_source,
};
pub(crate) use p63_systematic_ether_source::{
    name_p63_2_4_source_preferred, name_p63_2_4_source_systematic, p63_2_4_rejected_name,
    parse_p63_2_4_source,
};
pub(crate) use p63_systematic_hydroxy::{
    name_p63_1_2_preferred, name_p63_1_2_systematic, p63_1_2_rejected_name, parse_p63_1_2_source,
};
pub(crate) use p64_carbonyls::{
    fused_carbonyl_source_designation,
    name_p64_preferred, name_p64_systematic, p64_rejected_name, p64_source_section_for_name,
    parse_p64, parse_p64_source_form,
};
pub(crate) use p65_acyl_groups_source::{
    name_p65_1_7_source_preferred, name_p65_1_7_source_systematic, p65_1_7_rejected_source_name,
    parse_p65_1_7_source,
};
pub(crate) use p65_acyl_halides::{
    name_p65_5_1_acyl_halide_preferred, name_p65_5_1_acyl_halide_systematic,
    parse_p65_5_1_acyl_halide,
};
pub(crate) use p65_acyl_pseudohalides::{
    name_p65_5_2_acyl_pseudohalide_preferred, name_p65_5_2_acyl_pseudohalide_systematic,
    parse_p65_5_2_acyl_pseudohalide,
};
pub(crate) use p65_acyl_substituents::{
    name_p65_4_1_acyl_substituent_preferred, name_p65_4_1_acyl_substituent_systematic,
    parse_p65_4_1_acyl_substituent,
};
pub(crate) use p65_acylals::{name_p65_6_3_6_preferred, name_p65_6_3_6_retained, parse_p65_6_3_6};
pub(crate) use p65_anhydrides_chalcogen::{
    name_p65_7_3_5_preferred, name_p65_7_3_5_systematic, p65_7_3_5_rejected_name, parse_p65_7_3_5,
};
pub(crate) use p65_anhydrides_simple::{
    name_p65_7_0_2_preferred, name_p65_7_0_2_systematic, parse_p65_7_0_2,
};
pub(crate) use p65_carbonic::{
    name_p65_2_1_carbonic_acid, name_p65_2_1_carbonic_group_preferred,
    name_p65_2_1_carbonic_group_systematic, p65_2_1_carbonic_group_candidates,
    parse_p65_2_1_carbonic_acid, parse_p65_2_1_carbonic_group,
};
pub(crate) use p65_carbonic_halides::{
    name_p65_5_3_carbonic_halide_preferred, name_p65_5_3_carbonic_halide_systematic,
    parse_p65_5_3_carbonic_halide,
};
pub(crate) use p65_carboxy_prefixes::{name_p65_1_2_2_3_prefix, parse_p65_1_2_2_3_prefix};
pub(crate) use p65_carboxylic_acid_source::{
    name_p65_1_2_source_preferred, name_p65_1_2_source_systematic, p65_1_2_rejected_source_name,
    parse_p65_1_2_source,
};
pub(crate) use p65_chalcocarboxylic_source::{
    name_p65_1_5_source_preferred, name_p65_1_5_source_systematic, p65_1_5_rejected_source_name,
    parse_p65_1_5_source,
};
pub(crate) use p65_chalcogen_acids::{
    name_p65_3_0_simple_prefix, name_p65_3_1_chalcogen_acid, name_p65_3_1_functional_replacement,
    parse_p65_3_0_simple_prefix, parse_p65_3_1_chalcogen_acid,
    parse_p65_3_1_functional_replacement,
};
pub(crate) use p65_chalcogen_acyl::{
    name_p65_3_2_acyl_preferred, name_p65_3_2_acyl_systematic, name_p65_3_2_concatenated_preferred,
    name_p65_3_2_concatenated_systematic, parse_p65_3_2_acyl, parse_p65_3_2_concatenated,
};
pub(crate) use p65_cyanic::{
    name_p65_2_2_cyanic_acid_preferred, name_p65_2_2_cyanic_acid_systematic,
    name_p65_2_2_cyanic_prefix_preferred, name_p65_2_2_cyanic_prefix_systematic,
    name_p65_2_2_source_molecule_preferred, name_p65_2_2_source_molecule_systematic,
    parse_p65_2_2_cyanic_acid, parse_p65_2_2_cyanic_prefix, parse_p65_2_2_source_molecule,
};
pub(crate) use p65_cyclic_anhydrides::{
    name_p65_7_7_preferred, name_p65_7_7_systematic, p65_7_7_rejected_name, parse_p65_7_7,
};
pub(crate) use p65_cyclic_esters::{
    name_p65_6_3_5_preferred, name_p65_6_3_5_systematic, p65_6_3_5_rejected_name, parse_p65_6_3_5,
};
pub(crate) use p65_ester_seniority::{
    name_p65_6_3_3_6_preferred, name_p65_6_3_3_6_systematic, parse_p65_6_3_3_6,
};
pub(crate) use p65_esters_general::{
    name_p65_6_3_2_ester_preferred, name_p65_6_3_2_ester_retained, name_p65_6_3_2_ester_systematic,
    p65_6_3_3_1_rejected_name, parse_p65_6_3_2_ester,
};
pub(crate) use p65_formic_source::{
    name_p65_1_8_source, p65_1_8_rejected_source_name, parse_p65_1_8_source,
};
pub(crate) use p65_functional_replacement_esters::{
    name_p65_6_3_3_7_preferred, name_p65_6_3_3_7_systematic, p65_6_3_3_7_rejected_name,
    parse_p65_6_3_3_7,
};
pub(crate) use p65_halide_substituents::{
    name_p65_5_4_halide_substituent_preferred, name_p65_5_4_halide_substituent_systematic,
    parse_p65_5_4_halide_substituent,
};
pub(crate) use p65_imidic_acids_source::{
    name_p65_1_3_source_preferred, name_p65_1_3_source_systematic, parse_p65_1_3_source,
};
pub(crate) use p65_mixed_acids_source::{
    name_p65_1_6_source_preferred, name_p65_1_6_source_systematic, p65_1_6_rejected_source_name,
    parse_p65_1_6_source,
};
pub(crate) use p65_partial_esters::{
    name_p65_6_3_3_5_preferred, name_p65_6_3_3_5_retained, name_p65_6_3_3_5_systematic,
    parse_p65_6_3_3_5,
};
pub(crate) use p65_peroxy_acids_source::{
    name_p65_1_4_source_preferred, name_p65_1_4_source_systematic, parse_p65_1_4_source,
};
pub(crate) use p65_polyanhydrides::{
    name_p65_7_6_preferred, name_p65_7_6_systematic, parse_p65_7_6,
};
pub(crate) use p65_polycarbonic::{
    name_p65_2_3_derived_group, name_p65_2_3_derived_group_compound,
    name_p65_2_3_derived_group_systematic, name_p65_2_3_polycarbonic_acid,
    parse_p65_2_3_derived_group, parse_p65_2_3_derived_group_compound,
    parse_p65_2_3_derived_group_systematic, parse_p65_2_3_polycarbonic_acid,
};
pub(crate) use p65_polyesters_multiple::{
    name_p65_6_3_3_4_preferred, name_p65_6_3_3_4_systematic, p65_6_3_3_4_rejected_name,
    parse_p65_6_3_3_4,
};
pub(crate) use p65_polyesters_single_acid::{
    name_p65_6_3_3_2_preferred, name_p65_6_3_3_2_retained, name_p65_6_3_3_2_systematic,
    p65_6_3_3_2_rejected_name, parse_p65_6_3_3_2,
};
pub(crate) use p65_polyesters_single_alcohol::{
    name_p65_6_3_3_3_preferred, name_p65_6_3_3_3_systematic, parse_p65_6_3_3_3,
};
pub(crate) use p65_polyfunctional::{
    name_p65_3_3_polyfunctional, name_p65_3_source_systematic, p65_3_rejected_source_name,
    parse_p65_3_3_polyfunctional, parse_p65_3_source_systematic,
};
pub(crate) use p65_pseudoesters::{
    name_p65_6_3_4_preferred, name_p65_6_3_4_systematic, p65_6_3_4_rejected_name, parse_p65_6_3_4,
};
pub(crate) use p65_retained_acids::{
    name_p65_1_1_retained_general, p65_1_1_rejected_retained_acid, parse_p65_1_1_retained_general,
};
pub(crate) use p65_salts::{
    name_p65_6_2_salt_preferred, name_p65_6_2_salt_retained, name_p65_6_2_salt_systematic,
    parse_p65_6_2_salt,
};
pub(crate) use p66_aldehydes::{
    name_p66_6_preferred, name_p66_6_systematic, p66_6_rejected_name, parse_p66_6, parse_mapped_ring_chalcogen_source,
};
pub(crate) use p66_amide_prefixes_part1::{
    name_p66_1_1_4_1_2_preferred, name_p66_1_1_4_1_2_systematic, parse_p66_1_1_4_1_2,
};
pub(crate) use p66_amide_prefixes_part2::{
    name_p66_1_1_4_3_5_preferred, name_p66_1_1_4_3_5_systematic, p66_1_1_4_3_5_rejected_name,
    parse_p66_1_1_4_3_5,
};
pub(crate) use p66_amide_substitution::{
    name_p66_1_1_3_3_5_preferred, name_p66_1_1_3_3_5_systematic, p66_1_1_3_3_5_rejected_name,
    parse_p66_1_1_3_3_5,
};
pub(crate) use p66_amidines::{
    name_p66_4_preferred, name_p66_4_systematic, p66_4_rejected_name, parse_p66_4,
};
pub(crate) use p66_chalcogen_amides::{
    is_p66_1_4_candidate_graph, name_p66_1_4_preferred, name_p66_1_4_systematic,
    p66_1_4_rejected_name, parse_p66_1_4,
};
pub(crate) use p66_chalcogen_condensed_ureas::{
    name_p66_1_6_1_3_4_preferred, name_p66_1_6_1_3_4_systematic, p66_1_6_1_3_4_rejected_name,
    parse_p66_1_6_1_3_4,
};
pub(crate) use p66_cyanic_polycarbonic_amides::{
    name_p66_1_6_2_3_preferred, name_p66_1_6_2_3_systematic, p66_1_6_2_3_rejected_name,
    parse_p66_1_6_2_3,
};
pub(crate) use p66_cyclic_amides::{
    name_p66_1_5_preferred, name_p66_1_5_systematic, parse_p66_1_5,
};
pub(crate) use p66_hydrazides::{
    name_p66_3_preferred, name_p66_3_systematic, p66_3_rejected_name, parse_p66_3,
};
pub(crate) use p66_imides::{
    name_p66_2_preferred, name_p66_2_systematic, p66_2_rejected_name, parse_p66_2,
};
pub(crate) use p66_nitriles::{
    name_p66_5_preferred, name_p66_5_systematic, p66_5_rejected_name, parse_p66_5,
};
pub(crate) use p66_polyfunctional_amides::{name_p66_1_7_preferred, parse_p66_1_7};
pub(crate) use p66_primary_amides::{
    name_p66_1_1_1_2_preferred, name_p66_1_1_1_2_systematic, p66_1_1_1_2_rejected_name,
    parse_p66_1_1_1_2,
};
pub(crate) use p66_secondary_hidden_amides::{
    name_p66_1_2_3_preferred, name_p66_1_2_3_systematic, p66_1_2_3_rejected_name, parse_p66_1_2_3, parse_direct_carbon_amide_public,
};
pub(crate) use p66_substituted_primary_amides::{
    name_p66_1_1_3_preferred, p66_1_1_3_rejected_name, parse_p66_1_1_3,
};
pub(crate) use p66_urea_isourea::{
    name_p66_1_6_1_1_2_preferred, name_p66_1_6_1_1_2_systematic, p66_1_6_1_1_2_rejected_name,
    parse_p66_1_6_1_1_2,
};
pub use p67_derivatives::{
    name_p67_1_3_mixed_anhydride, name_p67_1_3_mononuclear_ester, name_p67_1_3_mononuclear_salt,
    name_p67_1_3_multiplicative_ester, parse_p67_1_3_mixed_anhydride,
    parse_p67_1_3_mononuclear_ester, parse_p67_1_3_mononuclear_salt,
    parse_p67_1_3_multiplicative_ester,
};
pub use p67_disulfurous::{
    P6732DisulfurousParseResult, name_p67_3_2_disulfurous_resolution,
    parse_p67_3_2_disulfurous_resolution,
};
pub use p67_nonfundamental::{
    P6731NonfundamentalParseResult, name_p67_3_1_general, name_p67_3_1_preferred,
    parse_p67_3_1_nonfundamental,
};
pub use p67_polyacid_derivatives::{
    P672DerivativeParseResult, name_p67_2_2_functional_replacement,
    name_p67_2_3_acid_halide_or_pseudohalide, name_p67_2_4_amide_or_hydrazide,
    name_p67_2_5_product_general, name_p67_2_5_product_preferred, name_p67_2_6_prefix_general,
    name_p67_2_6_prefix_preferred, parse_p67_2_2_functional_replacement,
    parse_p67_2_3_acid_halide_or_pseudohalide, parse_p67_2_4_amide_or_hydrazide,
    parse_p67_2_5_product, parse_p67_2_6_prefix,
};
pub use p67_polyacids::{
    P6721PolyacidParseResult, name_p67_2_1_general_polyacid, name_p67_2_1_preselected_polyacid,
    parse_p67_2_1_polyacid,
};
pub use p67_prefixes::{
    name_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid, name_p67_1_4_1_3_compound,
    name_p67_1_4_4_2_compound, name_p67_1_4_5_bromosylbenzene,
    name_p67_1_4_5_halogen_prefix_benzene, name_p67_1_4_acid_prefix,
    name_p67_1_4_general_hydro_prefix, p67_1_4_prefix_source_section,
    parse_p67_1_4_1_1_5_hydroxyphosphoryl_dibenzoic_acid, parse_p67_1_4_1_3_compound,
    parse_p67_1_4_4_2_compound, parse_p67_1_4_5_bromosylbenzene,
    parse_p67_1_4_5_halogen_prefix_benzene, parse_p67_1_4_acid_prefix,
    parse_p67_1_4_general_hydro_prefix,
};
pub use p67_seniority::{
    P6715SourceParseResult, P67151Role, P67152CentralAttachment, P67152DerivativeProfile,
    compare_p67_1_5_2_derivatives, name_p67_1_5_source_example, p67_1_5_1_role,
    parse_p67_1_5_source_example,
};
pub use p68_chalcogen::{
    P684ParseResult, P684Scope, P684Suffix, name_p68_4_preferred, name_p68_4_systematic,
    p68_4_rejected_name, p68_4_scope, p68_4_source_names, p68_4_suffix_seniority, parse_p68_4,
};
pub use p68_diazene::{
    P68313ParseResult, name_p68_3_1_3_preferred, name_p68_3_1_3_systematic,
    p68_3_1_3_ambiguous_name, p68_3_1_3_rejected_name, p68_3_1_3_source_names, parse_p68_3_1_3,
};
pub use p68_group13::{P681Group13ParseResult, name_p68_1_group13, parse_p68_1_group13};
pub use p68_group13_functional::{
    P681FunctionalParseResult, name_p68_1_functional_preferred, name_p68_1_functional_systematic,
    p68_1_functional_rejected_name, parse_p68_1_functional,
};
pub use p68_group14::{
    P682Group14ParseResult, name_p68_2_group14, name_p68_2_group14_systematic, p68_2_rejected_name,
    parse_p68_2_group14,
};
pub use p68_halogen::{
    P685ParseResult, name_p68_5_preferred, name_p68_5_systematic, p68_5_rejected_name,
    p68_5_source_names, parse_p68_5,
};
pub use p68_hydrazine::{
    P68312ParseResult, name_p68_3_1_2_preferred, name_p68_3_1_2_systematic,
    p68_3_1_2_rejected_name, p68_3_1_2_source_names, parse_p68_3_1_2,
};
pub use p68_hydroxylamine::{
    P68311ParseResult, name_p68_3_1_1_preferred, name_p68_3_1_1_systematic,
    p68_3_1_1_rejected_name, p68_3_1_1_source_names, parse_p68_3_1_1,
};
pub use p68_lewis_adducts::{
    P6816AdductParseResult, P6816LewisRepresentation, name_p68_1_6_adduct,
    p68_1_6_lewis_representation, p68_1_6_rejected_name, parse_p68_1_6_adduct,
};
pub use p68_pnictogen::{
    P6832ParseResult, name_p68_3_2_preferred, name_p68_3_2_systematic, p68_3_2_ambiguous_name,
    p68_3_2_prefix_seniority, p68_3_2_rejected_name, p68_3_2_source_names, parse_p68_3_2,
};
pub use p68_polyazane::{
    P68314ParseResult, name_p68_3_1_4_preferred, p68_3_1_4_rejected_name, p68_3_1_4_source_names,
    parse_p68_3_1_4,
};
pub use p69_group12::{
    P69_POLYMER_REPEAT_V1_CODE, P693ParseResultV2, name_p69_3_graph_v2, p69_3_is_polymeric,
    p69_3_source_names, parse_p69_3_name_v2,
};
pub use p69_main_group::{
    P691ParseResult, name_p69_1_preferred, name_p69_1_systematic, p69_1_source_names, parse_p69_1,
};
pub use p69_metallacycle::{
    P694ParseResultV2, name_p69_4_graph_v2, p69_4_source_names, parse_p69_4_name_v2,
};
pub use p69_multicenter::{
    P6924ParseResultV2, P6925ParseResultV2, P6926ParseResultV2, name_p69_2_4_graph_v2,
    name_p69_2_5_graph_v2, name_p69_2_6_graph_v2, p69_2_4_source_names, p69_2_6_source_names,
    parse_p69_2_4_name_v2, parse_p69_2_5_name_v2, parse_p69_2_6_name_v2, render_p69_eta_descriptor,
    render_p69_kappa_descriptor, render_p69_mu_ligand,
};
pub use p69_multimetal::{
    P695ParseResultV2, name_p69_5_graph_v2, p69_5_source_names, parse_p69_5_name_v2,
};
pub(crate) use p69_ocene::supplied_qualification_issue as p69_2_7_supplied_qualification_issue;
pub use p69_ocene::{
    P6927ParseResultV2, name_p69_2_7_graph_v2, p69_2_7_ocene_seniority, p69_2_7_source_names,
    parse_p69_2_7_name_v2,
};
pub use p69_pairwise::{
    P6923LigandName, P6923ParseResult, name_p69_2_3, p69_2_3_source_names, parse_p69_2_3,
    render_p69_2_3_name,
};
pub use p69_seniority::{
    P69MetalClass, p69_5_1_class1_priority, p69_5_1_senior_element, p69_5_2_additive_central_atom,
    p69_5_3_class2_parent_priority, p69_5_3_parent_element, p69_class1_metal_atomic_numbers,
    p69_class1_metal_name, p69_class1_metal_symbol, p69_metal_class,
    p69_transition_metal_atomic_numbers, p69_transition_metal_name,
};
pub use parent_hydrides::{
    AcyclicParentFamily, AcyclicParentHydrideResult, ParentHydrideDesignation, annulene_name,
    annulene_parent_graph, annulene_parent_name, name_acyclic_parent_hydride,
    parse_acyclic_parent_hydride, parse_annulene_name, retained_acyclic_parent_name,
};
pub use parser::{
    BondLocantAst, EnglishHydrocarbonNameAst, EnglishHydrocarbonParentAst,
    EnglishHydrocarbonParseResult, EnglishHydrocarbonNameAnalysis, analyze_hydrocarbon_name, SimpleAlkylSubstituentAst, parse_hydrocarbon_ast,
    parse_hydrocarbon_name,
};
pub use preferred::{name_p32_substituent_graph, parse_p32_substituent_name};
pub use retained_hydrocarbons::{RetainedHydrocarbonParent, retained_hydrocarbon_name};
pub use stereo::{
    P9StereoRuleAnalysis, P9StereoSectionRule, P93SectionSupportPolicy, P93SupportFamily,
    P913DescriptorPlacement, P913DescriptorTarget, P923AtomicMassRulePolicy,
    P924DescriptorComparisonClass, P925DescriptorPairClass, P925PseudoasymmetricDescriptor,
    P925UnitClass, P926EnantiomorphicDescriptor, P9121DescriptorSystem,
    P9121RecommendedStereodescriptor, P9121XiReplacementClass, P9122DoubleBondDescriptorPolicy,
    P9122RingStereoContext, P9211StereogenicUnitDefinition, P9211StereogenicUnitKind,
    P9212ConfigurationAssignmentPolicy, P9213SequenceRuleDefinition, P9213SequenceRuleKind,
    P9214DigraphConstructionPolicy, P9214DigraphDomain, P9215HierarchicalDigraphExplorationPolicy,
    P9216SequenceRuleApplicationPolicy, P9222DuplicateAtomPriorityPolicy, P92211ExplorationScope,
    P92211SaturatedRule1aPolicy, P92212MultipleBondDuplicatePolicy, P92213RingDuplicatePolicy,
    StereochemicalNameParseResult, name_stereochemical_compound,
    p_91_2_1_recommended_stereodescriptors, p_91_2_2_double_bond_descriptor_policy,
    p_91_3_descriptor_placement, p_92_1_1_stereogenic_unit_definitions,
    p_92_1_2_configuration_assignment_policy, p_92_1_3_sequence_rule_definitions,
    p_92_1_4_digraph_construction_policy, p_92_1_5_hierarchical_digraph_exploration_policy,
    p_92_1_6_sequence_rule_application_policy, p_92_2_1_1_saturated_rule_1a_policy,
    p_92_2_1_2_multiple_bond_duplicate_policy, p_92_2_1_3_saturated_ring_duplicate_policy,
    p_92_2_2_duplicate_atom_priority_policy, p_92_3_atomic_mass_rule_policy,
    p_92_4_geometrical_descriptor_priority, p_92_5_1_stereogenic_unit_class_priority,
    p_92_5_2_descriptor_pair_priority, p_92_5_3_pseudoasymmetric_descriptor_priority,
    p_92_6_enantiomorphic_descriptor_priority, p_93_section_support_policy,
    p9_stereo_rule_analysis, p9_stereo_rule_for_section, parse_stereochemical_name,
};

pub(crate) use isotope::has_recognized_leading_isotope_descriptor;

// Executable family ownership, consumed by GraphV2 dispatch.
pub(crate) use p69_multicenter::{attempt_p69_2_4_graph_v2, attempt_p69_2_5_graph_v2, attempt_p69_2_6_graph_v2};
pub(crate) use p69_group12::attempt_p69_3_graph_v2;
pub(crate) use p69_metallacycle::attempt_p69_4_graph_v2;
pub(crate) use p69_ocene::attempt_p69_2_7_graph_v2;
pub(crate) use p69_multimetal::attempt_p69_5_graph_v2;

// Explicit compatibility validator and migrated public structural grammar.
pub(crate) use parser::{parse_preferred_hydrocarbon_name,parse_public_hydrocarbon_name};
