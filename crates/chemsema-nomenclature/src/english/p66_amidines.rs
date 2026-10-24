//! P-66.4 amidines, amidrazones, hydrazidines, and amidoximes.
//!
//! The first implementation block covers P-66.4.1.1-.2: amidine suffixes,
//! guanidine derivatives, and condensed guanidines.

use super::alkane::{ALKANE_ROOTS, MULTIPLIERS};
use crate::graph::{
    AtomV1, BondKind, BondV1, ComponentV1, FreeValenceOrderV1, FreeValenceSiteV1,
    FreeValenceTopologyV1, IndexedGraph, RadicalState,
};
use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};
use std::collections::HashSet;

#[derive(Debug)]
pub(crate) struct P664ParseResult {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
    pub kind: NameKind,
}

#[derive(Clone, Copy)]
struct SourceName {
    name: &'static str,
    kind: NameKind,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
}

const SOURCE_NAMES: &[SourceName] = &[
    // P-66.4.1.1: =O -> =NH functional replacement gives imidamide or
    // carboximidamide. Retained amide-derived forms are general-only.
    pin(
        "hexanimidamide",
        "CCCCCC(=N)N",
        "P-66.4.1.1",
        "imidamide-suffix",
    ),
    pin(
        "cyclohexanecarboximidamide",
        "C1CCCCC1C(=N)N",
        "P-66.4.1.1",
        "carboximidamide-suffix",
    ),
    pin(
        "ethanimidamide",
        "CC(=N)N",
        "P-66.4.1.1",
        "imidamide-suffix",
    ),
    general(
        "acetimidamide",
        "CC(=N)N",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    pin(
        "methanesulfinimidamide",
        "CS(=N)N",
        "P-66.4.1.1",
        "sulfinimidamide-suffix",
    ),
    pin(
        "methanesulfonimidamide",
        "CS(=O)(=N)N",
        "P-66.4.1.1",
        "sulfonimidamide-suffix",
    ),
    pin(
        "methanesulfonodiimidamide",
        "CS(=N)(=N)N",
        "P-66.4.1.1",
        "sulfonodiimidamide-suffix",
    ),
    pin(
        "methaneseleninimidamide",
        "C[Se](=N)N",
        "P-66.4.1.1",
        "seleninimidamide-suffix",
    ),
    pin(
        "methanesulfonimidothioamide",
        "CS(=S)(=N)N",
        "P-66.4.1.1/P-33.2",
        "functional-replacement-sulfonimidamide",
    ),
    pin(
        "methanimidamide",
        "C(=N)N",
        "P-66.4.1.1",
        "imidamide-suffix",
    ),
    general(
        "formimidamide",
        "C(=N)N",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    pin(
        "pentanediimidamide",
        "NC(=N)CCCC(=N)N",
        "P-66.4.1.1/P-16.9",
        "diimidamide-suffix",
    ),
    pin(
        "disilane-1,2-dicarboximidamide",
        "NC(=N)[SiH2][SiH2]C(=N)N",
        "P-66.4.1.1/P-16.9",
        "dicarboximidamide-suffix",
    ),
    pin(
        "butanediimidamide",
        "NC(=N)CCC(=N)N",
        "P-66.4.1.1/P-16.9",
        "diimidamide-suffix",
    ),
    general(
        "succinimidamide",
        "NC(=N)CCC(=N)N",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    pin(
        "ethanediimidamide",
        "NC(=N)C(=N)N",
        "P-66.4.1.1/P-16.9",
        "diimidamide-suffix",
    ),
    general(
        "oxalimidamide",
        "NC(=N)C(=N)N",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    pin(
        "benzene-1,2-dicarboximidamide",
        "NC(=N)c1ccccc1C(=N)N",
        "P-66.4.1.1/P-16.9",
        "dicarboximidamide-suffix",
    ),
    general(
        "phthalimidamide",
        "NC(=N)c1ccccc1C(=N)N",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    pin(
        "benzene-1,4-dicarboximidamide",
        "NC(=N)c1ccc(C(=N)N)cc1",
        "P-66.4.1.1/P-16.9",
        "dicarboximidamide-suffix",
    ),
    general(
        "terephthalimidamide",
        "NC(=N)c1ccc(C(=N)N)cc1",
        "P-66.4.1.1",
        "retained-general-imidamide",
    ),
    // P-66.4.1.2.1: guanidine is the retained PIN parent; N/N′/N′′
    // replace the former numerical locants 1/2/3.
    pin(
        "guanidine",
        "NC(=N)N",
        "P-66.4.1.2.1.1",
        "guanidine-retained-pin",
    ),
    general(
        "carbonimidic diamide",
        "NC(=N)N",
        "P-66.4.1.2.1.1",
        "functional-replacement-general",
    ),
    pin(
        "N,N,N′,N′-tetramethyl-N′′-phenylguanidine",
        "CN(C)C(=Nc1ccccc1)N(C)C",
        "P-66.4.1.2.1.2",
        "substituted-guanidine-pin",
    ),
    general(
        "N,N,N′,N′-tetramethyl-N′′-phenylcarbonimidic diamide",
        "CN(C)C(=Nc1ccccc1)N(C)C",
        "P-66.4.1.2.1.2",
        "functional-replacement-general",
    ),
    pin(
        "N,N,N′-trimethylguanidine",
        "CN(C)C(=N)NC",
        "P-66.4.1.2.1.2",
        "substituted-guanidine-pin",
    ),
    general(
        "N,N,N′-trimethylcarbonimidic diamide",
        "CN(C)C(=N)NC",
        "P-66.4.1.2.1.2",
        "functional-replacement-general",
    ),
    pin(
        "N,N′-dimethylguanidine",
        "CNC(=N)NC",
        "P-66.4.1.2.1.2",
        "minimum-primes-guanidine-pin",
    ),
    general(
        "N,N′-dimethylcarbonimidic diamide",
        "CNC(=N)NC",
        "P-66.4.1.2.1.2",
        "functional-replacement-general",
    ),
    // P-66.4.1.2.2: condensed guanidines n=2..4 use carbonimidic-acid
    // diamide names; n>=5 uses skeletal replacement nomenclature.
    pin(
        "imidodicarbonimidic diamide",
        "NC(=N)NC(=N)N",
        "P-66.4.1.2.2",
        "condensed-guanidine",
    ),
    pin(
        "diimidotricarbonimidic diamide",
        "NC(=N)NC(=N)NC(=N)N",
        "P-66.4.1.2.2",
        "condensed-guanidine",
    ),
    pin(
        "N′′¹-ethyl-N′¹,N¹-diphenylimidodicarbonimidic diamide",
        "CCN=C(N(c1ccccc1)c1ccccc1)NC(=N)N",
        "P-66.4.1.2.2/P-16.9",
        "substituted-condensed-guanidine",
    ),
    pin(
        "3,5,7-triimino-2,4,6,8-tetraazanonane-1,9-diimidamide",
        "NC(=N)NC(=N)NC(=N)NC(=N)NC(=N)N",
        "P-66.4.1.2.2",
        "polyguanidine-skeletal-replacement",
    ),
    // P-66.4.1.2.1.3: a senior characteristic group forces a prefix.
    // The (diaminomethylidene)amino route is preferred when it preserves
    // the parent chain; guanidino is admitted only generally.
    pin(
        "N-(diaminomethylidene)glycine",
        "NC(=NCC(=O)O)N",
        "P-66.4.1.2.1.3/P-41",
        "guanidine-prefix-chain-preserving",
    ),
    general(
        "[(diaminomethylidene)amino]acetic acid",
        "NC(=NCC(=O)O)N",
        "P-66.4.1.2.1.3",
        "guanidine-prefix-general",
    ),
    pin(
        "4-[(diaminomethylidene)amino]butanoic acid",
        "NC(=NCCCC(=O)O)N",
        "P-66.4.1.2.1.3/P-41",
        "guanidine-prefix-chain-preserving",
    ),
    pin(
        "4-[methyl(N-methyl-N′-phenylcarbamimidoyl)amino]benzoic acid",
        "CN(c1ccc(C(=O)O)cc1)C(=NC)c1ccccc1",
        "P-66.4.1.2.1.3",
        "substituted-carbamimidoylamino-prefix",
    ),
    general(
        "4-{(imino[methyl(phenyl)amino]methyl)methylamino}benzoic acid",
        "CN(c1ccc(C(=O)O)cc1)C(=NC)c1ccccc1",
        "P-66.4.1.2.1.3",
        "complex-guanidine-prefix-general",
    ),
    general(
        "4-(N,N′-dimethyl-N′-phenylcarbamimidamido)benzoic acid",
        "CN(c1ccc(C(=O)O)cc1)C(=NC)c1ccccc1",
        "P-66.4.1.2.1.3",
        "carbamimidamido-prefix-general",
    ),
    pin(
        "N-carbamimidoylformamide",
        "NC(=N)NC=O",
        "P-66.4.1.2.1.3",
        "carbamimidoyl-prefix",
    ),
    general(
        "N-[amino(imino)methyl]formamide",
        "NC(=N)NC=O",
        "P-66.4.1.2.1.3",
        "complex-guanidine-prefix-general",
    ),
    pin(
        "N-carbamimidoylurea",
        "NC(=N)NC(=O)N",
        "P-66.4.1.2.1.3",
        "carbamimidoyl-prefix",
    ),
    general(
        "N-[amino(imino)methyl]urea",
        "NC(=N)NC(=O)N",
        "P-66.4.1.2.1.3",
        "complex-guanidine-prefix-general",
    ),
    pin(
        "N-carbamimidoylacetamide",
        "NC(=N)NC(=O)C",
        "P-66.4.1.2.1.3",
        "carbamimidoyl-prefix",
    ),
    general(
        "N-(C-aminocarbonimidoyl)acetamide",
        "NC(=N)NC(=O)C",
        "P-66.4.1.2.1.3",
        "complex-guanidine-prefix-general",
    ),
    general(
        "N-[amino(imino)methyl]acetamide",
        "NC(=N)NC(=O)C",
        "P-66.4.1.2.1.3",
        "complex-guanidine-prefix-general",
    ),
    // P-66.4.1.3: prefixes for amidine characteristic groups.
    pin(
        "4-carbamimidoylbenzoic acid",
        "NC(=N)c1ccc(C(=O)O)cc1",
        "P-66.4.1.3.1",
        "carbamimidoyl-prefix",
    ),
    general(
        "4-[amino(imino)methyl]benzoic acid",
        "NC(=N)c1ccc(C(=O)O)cc1",
        "P-66.4.1.3.1",
        "complex-amidine-prefix-general",
    ),
    pin(
        "4-(N′′-ethyl-N,N-dimethylcarbamimidoyl)benzoic acid",
        "CCN=C(N(C)C)c1ccc(C(=O)O)cc1",
        "P-66.4.1.3.1",
        "substituted-carbamimidoyl-prefix",
    ),
    general(
        "4-[(dimethylamino)(ethylimino)methyl]benzoic acid",
        "CCN=C(N(C)C)c1ccc(C(=O)O)cc1",
        "P-66.4.1.3.1",
        "complex-amidine-prefix-general",
    ),
    pin(
        "methyl 4-(dimethylamino)-4-(ethylimino)butanoate",
        "CN(C)C(=NCC)CCC(=O)OC",
        "P-66.4.1.3.2",
        "chain-terminal-amino-imino-prefixes",
    ),
    pin(
        "4-methanimidamidobenzoic acid",
        "N=CNc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.3",
        "methanimidamido-prefix",
    ),
    general(
        "4-[(iminomethyl)amino]benzoic acid",
        "N=CNc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.3",
        "complex-amidine-prefix-general",
    ),
    general(
        "4-(formimidoylamino)benzoic acid",
        "N=CNc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.3",
        "formimidoylamino-general",
    ),
    pin(
        "3-(S-aminosulfinimidoyl)propanoic acid",
        "NS(=N)CCC(=O)O",
        "P-66.4.1.3.4",
        "s-amino-chalcogen-imidoyl-prefix",
    ),
    pin(
        "4-ethanimidamidobenzoic acid",
        "CC(=N)Nc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.5",
        "imidamido-prefix",
    ),
    general(
        "4-(acetimidoylamino)benzoic acid",
        "CC(=N)Nc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.5",
        "acylamino-general",
    ),
    general(
        "4-acetimidamidobenzoic acid",
        "CC(=N)Nc1ccc(C(=O)O)cc1",
        "P-66.4.1.3.5",
        "retained-imidamido-general",
    ),
    pin(
        "2-(ethanesulfonodiimidamido)benzoic acid",
        "CCS(=N)(=N)Nc1ccccc1C(=O)O",
        "P-66.4.1.3.5",
        "sulfonodiimidamido-prefix",
    ),
    general(
        "2-(ethanesulfonodiimidoylamino)benzoic acid",
        "CCS(=N)(=N)Nc1ccccc1C(=O)O",
        "P-66.4.1.3.5",
        "acylamino-general",
    ),
    // P-66.4.1.4: amidine N-substitution uses N for amino and N′ for
    // imino nitrogen; former N1/N2 locants are displaced.
    pin(
        "N′-methyl-N,N-diphenylbenzenecarboximidamide",
        "CN=C(N(c1ccccc1)c1ccccc1)c1ccccc1",
        "P-66.4.1.4.1",
        "n-substituted-amidine",
    ),
    pin(
        "N′-ethyl-N-methylbenzenecarboximidamide",
        "CCN=C(NC)c1ccccc1",
        "P-66.4.1.4.1",
        "n-substituted-amidine",
    ),
    pin(
        "N-phenylbenzenecarboximidamide",
        "N=C(Nc1ccccc1)c1ccccc1",
        "P-66.4.1.4.1",
        "n-substituted-amidine",
    ),
    pin(
        "N¹,N¹,N′³-triethyl-N′¹,N³,N³-trimethylnaphthalene-1,3-dicarboximidamide",
        "CCN(C(=NC)c1cc(C(=NCC)N(C)C)c2ccccc2c1)CC",
        "P-66.4.1.4.1/P-16.9",
        "multiple-n-substituted-amidines",
    ),
    pin(
        "N′′′¹-ethyl-N¹,N′¹-dimethylcyclohexane-1,1-dicarboximidamide",
        "CCN=C(N)C1(CCCCC1)C(=NC)NC",
        "P-66.4.1.4.2/P-16.9",
        "geminal-amidine-locants",
    ),
    pin(
        "N′′′¹-ethyl-N¹,N′¹,N³,N′³-tetramethylcyclohexane-1,1,3-tricarboximidamide",
        "CCN=C(N)C1(CC(CCC1)C(=NC)NC)C(=NC)NC",
        "P-66.4.1.4.2/P-16.9",
        "geminal-amidine-locants",
    ),
    // P-66.4.1.5: formamidine disulfides are named as dithioperoxy
    // anhydrides because the anhydride class is senior (P-41).
    pin(
        "N-ethylcarbamimidic N-methylcarbamimidic dithioperoxyanhydride",
        "CNC(=N)SSC(=N)NCC",
        "P-66.4.1.5/P-41",
        "dithioperoxyanhydride-pin",
    ),
    // P-66.4.1.6: diamidides are N-imidoylimidamides, not anhydride names.
    pin(
        "N-ethanimidoylethanimidamide",
        "CC(=N)NC(=N)C",
        "P-66.4.1.6",
        "n-imidoylimidamide",
    ),
    general(
        "N-acetimidoylacetimidamide",
        "CC(=N)NC(=N)C",
        "P-66.4.1.6",
        "retained-diamidide-general",
    ),
    general(
        "N-(1-iminoethyl)ethanimidamide",
        "CC(=N)NC(=N)C",
        "P-66.4.1.6",
        "complex-diamidide-general",
    ),
    // P-66.4.2.1: amidrazones use hydrazonamide when the =N-NH2
    // position is known and imidohydrazide for the =NH-NH-NH2 tautomer.
    pin(
        "ethanehydrazonamide",
        "CC(=NN)N",
        "P-66.4.2.1",
        "hydrazonamide-suffix",
    ),
    pin(
        "benzenecarbohydrazonamide",
        "c1ccccc1C(=NN)N",
        "P-66.4.2.1",
        "carbohydrazonamide-suffix",
    ),
    pin(
        "methanimidohydrazide",
        "C(=N)NN",
        "P-66.4.2.1",
        "imidohydrazide-suffix",
    ),
    pin(
        "cyclohexanecarboximidohydrazide",
        "C1CCCCC1C(=N)NN",
        "P-66.4.2.1",
        "carboximidohydrazide-suffix",
    ),
    pin(
        "N,N-dimethyl-N′-(propan-2-ylidene)methanehydrazonamide",
        "CN(C)C=NN=C(C)C",
        "P-66.4.2.1",
        "substituted-hydrazonamide",
    ),
    general(
        "N,N-dimethyl-N′-isopropylideneformohydrazonamide",
        "CN(C)C=NN=C(C)C",
        "P-66.4.2.1",
        "retained-hydrazonamide-general",
    ),
    pin(
        "N′′-ethyl-N-methyl-N′-phenylbenzenecarboximidohydrazide",
        "CCN=C(N(Nc1ccccc1)C)c1ccccc1",
        "P-66.4.2.1",
        "substituted-imidohydrazide",
    ),
    general(
        "N′′-ethyl-N-methyl-N′-phenylbenzimidohydrazide",
        "CCN=C(N(Nc1ccccc1)C)c1ccccc1",
        "P-66.4.2.1",
        "retained-imidohydrazide-general",
    ),
    pin(
        "ethanediimidohydrazide",
        "NNC(=N)C(=N)NN",
        "P-66.4.2.1/P-16.9",
        "diimidohydrazide-suffix",
    ),
    pin(
        "ethanedihydrazonamide",
        "NC(=NN)C(=NN)N",
        "P-66.4.2.1/P-16.9",
        "dihydrazonamide-suffix",
    ),
    pin(
        "2-hydrazinyl-2-iminoethanehydrazonamide",
        "NNC(=N)C(=NN)N",
        "P-66.4.2.1",
        "mixed-amidrazone-suffixes",
    ),
    pin(
        "4-(2-nitrosohydrazine-1-carboximidoyl)tetraaz-3-ene-1-carboximidamide",
        "N(=O)NNC(=N)N=NNNC(=N)N",
        "P-66.4.2.1/P-41",
        "amidine-senior-to-amidrazone",
    ),
    // P-66.4.2.1, displayed multiple-group examples: every hydrazonamide
    // characteristic group remains in the suffix, and the N locant carries
    // the locant of the corresponding suffix group (P-16.9).
    pin(
        "N³,N³-diethyl-N¹,N¹-dimethylnaphthalene-1,3-dicarbohydrazonamide",
        "CN(C)C(=NN)c1cc(C(=NN)N(CC)CC)c2ccccc2c1",
        "P-66.4.2.1/P-16.9",
        "multiple-n-substituted-carbohydrazonamides",
    ),
    pin(
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹-dimethylcyclohexane-1,1-dicarboximidohydrazide",
        "C1(CCCCC1)(C(=N)NN(CC)CC)C(=N)NN(C)C",
        "P-66.4.2.1/P-16.9",
        "geminal-n-substituted-carboximidohydrazides",
    ),
    pin(
        "benzenesulfinohydrazonamide",
        "c1ccccc1S(=NN)N",
        "P-66.4.2.1",
        "chalcogen-hydrazonamide",
    ),
    // P-66.4.2.2: carbonic/polycarbonic amidrazones follow P-65.2.
    pin(
        "hydrazinecarboximidohydrazide",
        "NNC(=N)NN",
        "P-66.4.2.2/P-65.2",
        "carbonic-amidrazone-pin",
    ),
    general(
        "carbonimidic dihydrazide",
        "NNC(=N)NN",
        "P-66.4.2.2/P-65.2",
        "carbonic-amidrazone-general",
    ),
    pin(
        "carbonohydrazonic diamide",
        "NC(=NN)N",
        "P-66.4.2.2/P-65.2",
        "carbonic-hydrazonamide-pin",
    ),
    pin(
        "dicarbonimidic dihydrazide",
        "NNC(=N)OC(=N)NN",
        "P-66.4.2.2/P-65.2.1.3",
        "polycarbonic-amidrazone-pin",
    ),
    pin(
        "dicarbonohydrazonic diamide",
        "NC(=NN)OC(=NN)N",
        "P-66.4.2.2/P-65.2.1.3",
        "polycarbonic-amidrazone-pin",
    ),
    pin(
        "[(hydrazinecarboximidoyl)oxy]methanehydrazonamide",
        "NNC(=N)OC(=NN)N",
        "P-66.4.2.2",
        "mixed-polycarbonic-amidrazone",
    ),
    general(
        "[(carbamohydrazonoyl)oxy]methanimidohydrazide",
        "NNC(=N)OC(=NN)N",
        "P-66.4.2.2",
        "mixed-polycarbonic-amidrazone-general",
    ),
    // P-66.4.2.3: source-selected amidrazone prefixes and the
    // chain-preserving hydrazinyl/imino or amino/hydrazinylidene routes.
    pin(
        "3-hydrazinyl-3-iminopropanoic acid",
        "NNC(=N)CC(=O)O",
        "P-66.4.2.3.1",
        "chain-terminal-hydrazinyl-imino",
    ),
    general(
        "(hydrazinecarboximidoyl)acetic acid",
        "NNC(=N)CC(=O)O",
        "P-66.4.2.3.1",
        "hydrazinecarboximidoyl-general",
    ),
    general(
        "carbonohydrazidimidoylacetic acid",
        "NNC(=N)CC(=O)O",
        "P-66.4.2.3.1",
        "carbonohydrazidimidoyl-general",
    ),
    pin(
        "3-(hydrazinecarboximidoyl)benzoic acid",
        "NNC(=N)c1cccc(C(=O)O)c1",
        "P-66.4.2.3.1",
        "hydrazinecarboximidoyl-prefix",
    ),
    general(
        "3-carbonohydrazidimidoylbenzoic acid",
        "NNC(=N)c1cccc(C(=O)O)c1",
        "P-66.4.2.3.1",
        "carbonohydrazidimidoyl-general",
    ),
    general(
        "3-[hydrazinyl(imino)methyl]benzoic acid",
        "NNC(=N)c1cccc(C(=O)O)c1",
        "P-66.4.2.3.1",
        "complex-amidrazone-prefix-general",
    ),
    pin(
        "3-amino-3-hydrazinylidenepropanoic acid",
        "NC(=NN)CC(=O)O",
        "P-66.4.2.3.2",
        "chain-terminal-amino-hydrazinylidene",
    ),
    general(
        "carbamohydrazonoylacetic acid",
        "NC(=NN)CC(=O)O",
        "P-66.4.2.3.2",
        "carbamohydrazonoyl-general",
    ),
    pin(
        "3-carbamohydrazonoylbenzoic acid",
        "NC(=NN)c1cccc(C(=O)O)c1",
        "P-66.4.2.3.2",
        "carbamohydrazonoyl-prefix",
    ),
    general(
        "3-[amino(hydrazinylidene)methyl]benzoic acid",
        "NC(=NN)c1cccc(C(=O)O)c1",
        "P-66.4.2.3.2",
        "complex-amidrazone-prefix-general",
    ),
    pin(
        "4-[(hydrazinylmethylidene)amino]benzoic acid",
        "NNC=Nc1ccc(C(=O)O)cc1",
        "P-66.4.2.3.3",
        "hydrazinylmethylidene-amino-prefix",
    ),
    pin(
        "N-(2-cyanoethyl)methanehydrazonamide",
        "NNC=NCCC#N",
        "P-66.4.2.3.3",
        "methanehydrazonamido-prefix",
    ),
    pin(
        "3-[2-(aminomethylidene)hydrazin-1-yl]propanoic acid",
        "NC=NNCCC(=O)O",
        "P-66.4.2.3.4",
        "aminomethylidene-hydrazinyl-prefix",
    ),
    pin(
        "3-(ethanehydrazonamido)propanoic acid",
        "CC(=NN)NCCC(=O)O",
        "P-66.4.2.3.5",
        "hydrazonamido-prefix",
    ),
    general(
        "3-[(ethanehydrazonoyl)amino]propanoic acid",
        "CC(=NN)NCCC(=O)O",
        "P-66.4.2.3.5",
        "hydrazonoylamino-general",
    ),
    pin(
        "4-(benzenesulfinohydrazonamido)benzoic acid",
        "c1ccccc1S(=NN)Nc1ccc(C(=O)O)cc1",
        "P-66.4.2.3.5",
        "chalcogen-hydrazonamido-prefix",
    ),
    general(
        "4-[(benzenesulfinohydrazonoyl)amino]benzoic acid",
        "c1ccccc1S(=NN)Nc1ccc(C(=O)O)cc1",
        "P-66.4.2.3.5",
        "hydrazonoylamino-general",
    ),
    pin(
        "3-(methanimidohydrazido)propanoic acid",
        "C(=N)NNCCC(=O)O",
        "P-66.4.2.3.6",
        "imidohydrazido-prefix",
    ),
    general(
        "3-(2-methanimidoylhydrazin-1-yl)propanoic acid",
        "C(=N)NNCCC(=O)O",
        "P-66.4.2.3.6",
        "acylhydrazinyl-general",
    ),
    pin(
        "methyl (ethanimidohydrazido)acetate",
        "CC(=N)NNCC(=O)OC",
        "P-66.4.2.3.6",
        "imidohydrazido-prefix",
    ),
    general(
        "methyl [2-(ethanimidoyl)hydrazin-1-yl]acetate",
        "CC(=N)NNCC(=O)OC",
        "P-66.4.2.3.6",
        "acylhydrazinyl-general",
    ),
    pin(
        "4-(benzenecarboximidohydrazido)benzoic acid",
        "c1ccccc1C(=N)NNc1ccc(C(=O)O)cc1",
        "P-66.4.2.3.6",
        "imidohydrazido-prefix",
    ),
    general(
        "4-[2-(benzenecarboximidoyl)hydrazin-1-yl]benzoic acid",
        "c1ccccc1C(=N)NNc1ccc(C(=O)O)cc1",
        "P-66.4.2.3.6",
        "acylhydrazinyl-general",
    ),
    // P-66.4.3.1-.3: hydrazidines use hydrazonohydrazide suffixes;
    // the former hydrazone-of-hydrazide method is displaced.
    pin(
        "methanehydrazonohydrazide",
        "NNC(=NN)",
        "P-66.4.3.1",
        "hydrazonohydrazide-suffix",
    ),
    pin(
        "butanehydrazonohydrazide",
        "CCCC(=NN)NN",
        "P-66.4.3.1",
        "hydrazonohydrazide-suffix",
    ),
    pin(
        "ethanedihydrazonohydrazide",
        "NNC(=NN)C(=NN)NN",
        "P-66.4.3.1/P-16.9",
        "dihydrazonohydrazide-suffix",
    ),
    pin(
        "N′,N′′-dimethylthiophene-2-carbohydrazonohydrazide",
        "CNNC(=NNC)c1sccc1",
        "P-66.4.3.1",
        "substituted-carbohydrazonohydrazide",
    ),
    pin(
        "N′,N′′-dibenzylidene-1,3-thiazole-4-carbohydrazonohydrazide",
        "c1ccccc1C=NNC(=NN=Cc1ccccc1)c1ncsc1",
        "P-66.4.3.1",
        "substituted-carbohydrazonohydrazide",
    ),
    // P-66.4.3.1, displayed multiple-group examples.  These are not
    // interchangeable with the simpler mono-group examples above: P-16.9
    // assigns the superscript characteristic-group locants, while the prime
    // count distinguishes successive nitrogen atoms within each suffix group.
    pin(
        "N′²,N′²,N⁶,1-tetramethylnaphthalene-2,6-dicarbohydrazonohydrazide",
        "Cc1c(C(=NN)NN(C)C)ccc2cc(C(=NN)N(C)N)ccc12",
        "P-66.4.3.1/P-16.9",
        "multiple-n-substituted-carbohydrazonohydrazides",
    ),
    pin(
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹-dimethylcyclohexane-1,1-dicarbohydrazonohydrazide",
        "C1(CCCCC1)(C(=NN)NN(CC)CC)C(=NN)NN(C)C",
        "P-66.4.3.1/P-16.9",
        "geminal-n-substituted-carbohydrazonohydrazides",
    ),
    pin(
        "N′¹,N′¹-diethyl-N′′′¹,N′′′¹,N³-trimethylcyclohexane-1,1,3-tricarbohydrazonohydrazide",
        "C1(CC(CC1)C(=NN)N(C)N)(C(=NN)NN(CC)CC)C(=NN)NN(C)C",
        "P-66.4.3.1/P-16.9",
        "geminal-and-multiple-n-substituted-carbohydrazonohydrazides",
    ),
    pin(
        "benzenesulfinohydrazonohydrazide",
        "c1ccccc1S(=NN)NN",
        "P-66.4.3.2",
        "chalcogen-hydrazonohydrazide",
    ),
    pin(
        "hydrazinecarbohydrazonohydrazide",
        "NNC(=NN)NN",
        "P-66.4.3.3/P-66.3.5",
        "carbonic-hydrazidine-pin",
    ),
    general(
        "carbonohydrazonic dihydrazide",
        "NNC(=NN)NN",
        "P-66.4.3.3/P-66.3.5",
        "carbonic-hydrazidine-general",
    ),
    pin(
        "dicarbonohydrazonic dihydrazide",
        "NNC(=NN)OC(=NN)NN",
        "P-66.4.3.3/P-65.2.1.3",
        "polycarbonic-hydrazidine-pin",
    ),
    // P-66.4.3.4: preferred prefixes and chain-preserving alternatives.
    pin(
        "3-hydrazinyl-3-hydrazinylidenepropanoic acid",
        "NNC(=NN)CC(=O)O",
        "P-66.4.3.4.1",
        "chain-terminal-hydrazinyl-hydrazinylidene",
    ),
    general(
        "(hydrazinecarbohydrazonoyl)acetic acid",
        "NNC(=NN)CC(=O)O",
        "P-66.4.3.4.1",
        "hydrazinecarbohydrazonoyl-general",
    ),
    general(
        "(C-hydrazinylcarbonohydrazonoyl)acetic acid",
        "NNC(=NN)CC(=O)O",
        "P-66.4.3.4.1",
        "c-hydrazinylcarbonohydrazonoyl-general",
    ),
    pin(
        "3-(hydrazinecarbohydrazonoyl)benzoic acid",
        "NNC(=NN)c1cccc(C(=O)O)c1",
        "P-66.4.3.4.1",
        "hydrazinecarbohydrazonoyl-prefix",
    ),
    general(
        "3-(C-hydrazinylcarbonohydrazonoyl)benzoic acid",
        "NNC(=NN)c1cccc(C(=O)O)c1",
        "P-66.4.3.4.1",
        "c-hydrazinylcarbonohydrazonoyl-general",
    ),
    general(
        "3-[hydrazinyl(hydrazinylidene)methyl]benzoic acid",
        "NNC(=NN)c1cccc(C(=O)O)c1",
        "P-66.4.3.4.1",
        "complex-hydrazidine-prefix-general",
    ),
    pin(
        "4-[C-(carbamimidoyloxy)methanimidohydrazido]benzoic acid",
        "NC(=N)OC(=N)NNc1ccc(C(=O)O)cc1",
        "P-66.4.3.4.1",
        "imidohydrazido-prefix",
    ),
    general(
        "4-{2-[C-(carbamimidoyloxy)methanimidoyl]hydrazin-1-yl}benzoic acid",
        "NC(=N)OC(=N)NNc1ccc(C(=O)O)cc1",
        "P-66.4.3.4.1",
        "acylhydrazinyl-general",
    ),
    pin(
        "[(hydrazinylmethylidene)hydrazinyl]acetic acid",
        "NNC=NNCC(=O)O",
        "P-66.4.3.4.2",
        "hydrazinylmethylidene-hydrazinyl-prefix",
    ),
    // P-66.4.4: amidoximes are N′-hydroxy or N′-alkoxy
    // carboximidamides; former "amide oxime" suffixes are displaced.
    pin(
        "N′-hydroxy-N-methylethanimidamide",
        "CC(=NO)NC",
        "P-66.4.4",
        "amidoxime-as-n-prime-hydroxy-amidine",
    ),
    general(
        "N′-hydroxy-N-methylacetimidamide",
        "CC(=NO)NC",
        "P-66.4.4",
        "retained-amidoxime-general",
    ),
    pin(
        "N′-ethoxy-1H-imidazole-2-carboximidamide",
        "CCON=C(N)c1ncc[nH]1",
        "P-66.4.4",
        "amidoxime-as-n-prime-alkoxy-amidine",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    "hexanamidine",
    "cyclohexanecarboxamidine",
    "acetamidine",
    "methanesulfinamidine",
    "formamidine",
    "pentanediamidine",
    "disilane-1,2-dicarboxamidine",
    "benzene-1,2-dicarboxamidine",
    "benzene-1,4-dicarboxamidine",
    "N,N′′-dimethylguanidine",
    "biguanide",
    "triguanide",
    "amidinobenzoic acid",
    "4-(N′′-ethyl-N,N-dimethylamidino)benzoic acid",
    "methyl 3-[C-(dimethylamino)-N-ethylcarbonimidoyl]propanoate",
    "methyl 3-(N²-ethyl-N¹,N¹-dimethylamidino)propanoate",
    "4-(N′-ethyl-N-methylbenzenecarboxamidine)",
    "N-phenylbenzenecarboxamidine",
    "benzamidine",
    "N-formylguanidine",
    "N-carbamoylguanidine",
    "N-acetylguanidine",
    "N¹-ethyl-N²-methyldisulfanedicarboximidamide",
    "N-ethyl-N′-methyl(dithioperoxy)dicarbonimidic diamide",
    "N¹-ethyl-N³-methyl-α,α′-dithiobisformamidine",
    "N,N-dimethylformamide isopropylidenehydrazone",
    "N¹-methyl-N²-phenylbenzohydrazide ethylimide",
    "1,3-diimidodicarbonic dihydrazide",
    "1,3-dihydrazonodicarbonic diamide",
    "[(hydrazinecarboximidoyl)oxy]formohydrazonamide",
    "methanehydrazone hydrazide",
    "butanehydrazone hydrazide",
    "dihydrazonodicarbonic dihydrazide",
    "N-methylacetamide oxime",
    "imidazole-2-carboxamide O-ethyloxime",
];

const fn pin(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Preferred,
        smiles,
        section,
        method,
    }
}

const fn general(
    name: &'static str,
    smiles: &'static str,
    section: &'static str,
    method: &'static str,
) -> SourceName {
    SourceName {
        name,
        kind: NameKind::Systematic,
        smiles,
        section,
        method,
    }
}

pub(crate) fn p66_4_rejected_name(name: &str) -> bool {
    REJECTED_NAMES.contains(&name)
}

pub(crate) fn name_p66_4_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p66_4_systematic(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    if kind == NameKind::Preferred {
        // P-66.4.1.3.4: concatenative amino + chalcogen acyl prefixes
        // carry their open valence on the chalcogen center. The element
        // locant prevents confusion with substitution on an imido nitrogen.
        if let Some(name) = generated_chalcogen_aminoimidoyl_prefix_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.3.4",
                "generated-chalcogen-aminoimidoyl-prefix",
                "formed the element-locanted amino-chalcogen-imidoyl prefix and stored its open valence on the chalcogen center",
            ));
        }
        // P-66.4.1.1/P-65.3: the sulfonimidamide,
        // sulfonodiimidamide, and sulfinimidamide suffixes, together with
        // their selenium and tellurium analogues, are preselected suffixes.
        // Generate all nine core chalcogen families before the carbon
        // imidamide grammar; remaining-oxo chalcogen replacement is a
        // separate P-33 operation.
        if let Some(name) = generated_chalcogen_imidamide_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.1/P-65.3",
                "generated-chalcogen-imidamide",
                "selected the preselected chalcogen imidamide suffix from the oxo and imido counts at the suffix center",
            ));
        }
        // P-66.4.1.1: =O -> =NH replacement transfers the executable
        // amide parent choice to imidamide/diimidamide; a characteristic
        // carbon outside a ring takes carboximidamide.
        if let Some(name) = generated_imidamide_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.1/P-66.1.1",
                "generated-imidamide",
                "replaced the amide oxo atom by imino nitrogen and selected imidamide, diimidamide, or ring carboximidamide from the parent topology",
            ));
        }
        // P-66.4.1.1, PDF pp. 666-668: when the characteristic carbon is
        // outside an aromatic ring, use `carboximidamide`. This supplies the
        // actual PIN for the graph whose displaced retained name is
        // `benzamidine`; rejecting the old name must not leave the graph
        // without a canonical route.
        if graph
            .is_isomorphic_to(&benzene_carboximidamide_graph()?)
            .map_err(invalid)?
        {
            return Ok(generated_result(
                "benzenecarboximidamide",
                "P-66.4.1.1/P-22/P-66.1.1",
                "benzene-carboximidamide",
                "kept the imidamide carbon outside the benzene parent and selected the carboximidamide suffix",
            ));
        }
        // P-66.4.1.4.1, PDF pp. 671-672/P-29: `N` identifies the amino
        // nitrogen and `N′` the imino nitrogen. The source mixes methyl,
        // ethyl, and phenyl groups, so detach and name the actual P-29
        // fragments rather than restricting the rule to repeated alkyls.
        if let Some(name) = generated_n_organyl_imidamide_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.4.1/P-29/P-16.9",
                "generated-n-organyl-imidamide",
                "named each N-bound branch through P-29, distinguished amino N from imino N-prime, grouped equal prefixes, and retained the imidamide parent",
            ));
        }
        if let Some(name) = generated_n_organyl_dithioperoxyanhydride_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.5/P-41/P-29",
                "generated-n-organyl-dithioperoxyanhydride",
                "named the two unequal N-substituted carbamimidic-acid components through P-29, ordered them alphabetically, and retained the senior dithioperoxyanhydride class",
            ));
        }
        // P-66.4.1.3.5: loss of hydrogen from the amino nitrogen of an
        // imidamide produces the substituent prefix ending `imidamido`.
        if let Some(name) = generated_linear_imidamido_prefix_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.3.5",
                "generated-imidamido-prefix",
                "removed hydrogen from the amino nitrogen and changed the imidamide ending to imidamido",
            ));
        }
        // P-66.4.1.6: a diamidide is named as an N-imidoyl derivative of
        // an imidamide, not by an anhydride-class name. Generate the
        // unbranched homologous family from that construction. For unequal
        // halves, the imidamide derived from the longer (senior) acid parent
        // supplies the suffix and the shorter half supplies N-imidoyl.
        if let Some(name) = generated_linear_diamidide_name(graph)? {
            let mut result = generated_result(
                &name,
                "P-66.4.1.6",
                "generated-n-imidoylimidamide",
                "selected one imidamide as parent and cited the other imidamide-derived half as an N-imidoyl prefix",
            );
            result.decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p66.4.1.6.senior-acid-derived-half".into(),
                source_section: "P-41/P-42/P-44".into(),
                summary: "for unequal unbranched halves, selected the imidamide derived from the senior longer acid parent before forming the N-imidoyl prefix".into(),
            });
            return Ok(result);
        }
        // P-66.4.2.1: the two localized amidrazone tautomers have distinct
        // suffixes and distinct N/N-prime/N-double-prime assignments.
        if let Some(name) = generated_amidrazone_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.2.1",
                "generated-amidrazone",
                "preserved the localized double bond and selected hydrazonamide or imidohydrazide accordingly",
            ));
        }
        // P-66.4.2.1: amidrazones derived from sulfinic/sulfonic acids
        // and the corresponding selenium and tellurium acids follow the
        // same localized hydrazonamide construction.
        if let Some(name) = generated_chalcogen_amidrazone_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.2.1",
                "generated-chalcogen-amidrazone",
                "applied the localized hydrazonamide procedure to the matching sulfur, selenium, or tellurium oxoacid parent",
            ));
        }
        // P-66.4.2.2/P-65.2.3: carbonic and polycarbonic amidrazones
        // retain two terminal hydrazide or amide groups while each carbonic
        // unit receives the same localized imidic/hydrazonic replacement.
        if let Some(name) = generated_polycarbonic_amidrazone_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.2.2/P-65.2.3",
                "generated-polycarbonic-amidrazone",
                "counted the polycarbonic units and selected the homogeneous carbonimidic-dihydrazide or carbonohydrazonic-diamide family",
            ));
        }
        // P-66.4.2.3.5-.6: loss of hydrogen at the suffix-group nitrogen
        // gives the contracted hydrazonamido or imidohydrazido prefix.
        if let Some(name) = generated_linear_amidrazone_prefix_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.2.3.5/P-66.4.2.3.6",
                "generated-amidrazone-prefix",
                "encoded the specified nitrogen free valence and changed the parent suffix to hydrazonamido or imidohydrazido",
            ));
        }
        // P-66.4.3.1: hydrazidines use hydrazonohydrazide rather than the
        // obsolete hydrazone-of-hydrazide construction.
        if let Some(name) = generated_hydrazidine_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.3.1",
                "generated-hydrazidine",
                "selected the systematic hydrazonohydrazide suffix for the hydrazidine connectivity",
            ));
        }
        // P-66.4.3.2: hydrazidines derived from sulfinic/sulfonic acids
        // and the corresponding Se/Te acids follow the same
        // hydrazonohydrazide procedure. One oxo group distinguishes the
        // higher oxidation-state sulfono/selenono/tellurono families.
        if let Some(name) = generated_chalcogen_hydrazidine_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.3.2",
                "generated-chalcogen-hydrazidine",
                "applied the hydrazonohydrazide procedure to the matching sulfur, selenium, or tellurium oxoacid parent",
            ));
        }
        // P-66.4.3.3/P-65.2.3: the hydrazidine analogue has hydrazino
        // termini and a hydrazinylidene nitrogen on every carbonic unit.
        if let Some(name) = generated_polycarbonic_hydrazidine_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.3.3/P-65.2.3",
                "generated-polycarbonic-hydrazidine",
                "counted the polycarbonic units and retained terminal dihydrazide groups in the carbonohydrazonic family",
            ));
        }
        // P-66.4.4/P-29, PDF p. 678: amide oximes are N-prime-hydroxy or
        // N-prime-(alkyloxy) derivatives of the complete carboximidamide
        // name. Restore that imidamide and delegate its parent/N-substituent
        // decisions to P-66.4 before composing the oxygen substituent; the
        // alkyl component itself remains a typed P-29 prefix graph.
        if let Some(name) = generated_amidoxime_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.4/P-29",
                "generated-amidoxime",
                "restored and named the complete carboximidamide parent, then named or parsed the alkyl fragment through P-29 and attached hydroxy or alkyloxy at imino N-prime",
            ));
        }
        // P-66.4.1.2.2: condensed guanidines with two to four units use
        // imidocarbonimidic-diamide functional-class names. Five or more
        // units switch to skeletal-replacement nomenclature; obsolete
        // biguanide/triguanide names are never generated.
        if let Some(name) = generated_condensed_guanidine_name(graph)? {
            return Ok(generated_result(
                &name,
                "P-66.4.1.2.2/P-51.4",
                "generated-condensed-guanidine",
                "counted the condensed guanidine units and switched from carbonimidic-diamide to skeletal-replacement nomenclature at five units",
            ));
        }
    }
    Err(unsupported(
        "graph is outside the implemented P-66.4 source structures",
    ))
}

pub(crate) fn parse_p66_4(name: &str, kind: NameKind) -> Result<P664ParseResult, NamingFailure> {
    if p66_4_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-66.4"),
        });
    }
    if kind == NameKind::Preferred {
        let generated = parse_generated_chalcogen_aminoimidoyl_prefix_name(name)?
            .or(parse_generated_chalcogen_imidamide_name(name)?)
            .or(parse_generated_imidamide_name(name)?)
            .or(parse_benzene_carboximidamide_name(name)?)
            .or(parse_generated_n_organyl_imidamide_name(name)?)
            .or(parse_generated_n_organyl_dithioperoxyanhydride_name(name)?)
            .or(parse_generated_linear_imidamido_prefix_name(name)?)
            .or(parse_generated_linear_diamidide_name(name)?)
            .or(parse_generated_amidrazone_name(name)?)
            .or(parse_generated_chalcogen_amidrazone_name(name)?)
            .or(parse_generated_polycarbonic_amidrazone_name(name)?)
            .or(parse_generated_linear_amidrazone_prefix_name(name)?)
            .or(parse_generated_hydrazidine_name(name)?)
            .or(parse_generated_chalcogen_hydrazidine_name(name)?)
            .or(parse_generated_polycarbonic_hydrazidine_name(name)?)
            .or(parse_generated_amidoxime_name(name)?)
            .or(parse_generated_condensed_guanidine_name(name)?);
        if let Some(graph) = generated {
            let named = name_with_kind(&graph, kind)?;
            return Ok(P664ParseResult {
                graph,
                canonical_name: named.name,
                decisions: named.decisions,
                kind,
            });
        }
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not in the implemented P-66.4 grammar"))?;
    let graph = source_graph(source)?;
    let named = name_with_kind(&graph, kind)?;
    Ok(P664ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        kind,
    })
}

fn linear_imidamide_name(carbon_count: usize) -> String {
    format!("{}animidamide", ALKANE_ROOTS[carbon_count])
}

#[derive(Clone, Copy)]
struct ChalcogenImidamideFamily {
    atomic_number: u8,
    oxo_count: usize,
    imido_count: usize,
    suffix: &'static str,
}

// P-66.4.1.1: each chalcogen has the high-oxidation-state monoimido and
// diimido suffixes plus the lower-oxidation-state monoimido suffix.
const CHALCOGEN_IMIDAMIDE_FAMILIES: [ChalcogenImidamideFamily; 9] = [
    ChalcogenImidamideFamily {
        atomic_number: 16,
        oxo_count: 1,
        imido_count: 1,
        suffix: "sulfonimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 16,
        oxo_count: 0,
        imido_count: 2,
        suffix: "sulfonodiimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 16,
        oxo_count: 0,
        imido_count: 1,
        suffix: "sulfinimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 34,
        oxo_count: 1,
        imido_count: 1,
        suffix: "selenonimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 34,
        oxo_count: 0,
        imido_count: 2,
        suffix: "selenonodiimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 34,
        oxo_count: 0,
        imido_count: 1,
        suffix: "seleninimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 52,
        oxo_count: 1,
        imido_count: 1,
        suffix: "telluronimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 52,
        oxo_count: 0,
        imido_count: 2,
        suffix: "telluronodiimidamide",
    },
    ChalcogenImidamideFamily {
        atomic_number: 52,
        oxo_count: 0,
        imido_count: 1,
        suffix: "tellurinimidamide",
    },
];

fn chalcogen_imidamide_name(carbon_count: usize, family: ChalcogenImidamideFamily) -> String {
    format!("{}ane{}", ALKANE_ROOTS[carbon_count], family.suffix)
}

fn chalcogen_imidamide_graph(
    carbon_count: usize,
    family: ChalcogenImidamideFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match family.atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.4.1.1 unsupported chalcogen")),
    };
    let oxo = "(=O)".repeat(family.oxo_count);
    let imido = "(=N)".repeat(family.imido_count);
    crate::smiles::parse_smiles(&format!(
        "{}{symbol}{oxo}{imido}N",
        "C".repeat(carbon_count)
    ))
    .map_err(invalid)
}

fn generated_chalcogen_imidamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in CHALCOGEN_IMIDAMIDE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&chalcogen_imidamide_graph(carbon_count, family)?)
                .map_err(invalid)?
            {
                return Ok(Some(chalcogen_imidamide_name(carbon_count, family)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_imidamide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in CHALCOGEN_IMIDAMIDE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == chalcogen_imidamide_name(carbon_count, family) {
                return chalcogen_imidamide_graph(carbon_count, family).map(Some);
            }
        }
    }
    Ok(None)
}

fn chalcogen_aminoimidoyl_prefix_name(family: ChalcogenImidamideFamily) -> String {
    let locant = match family.atomic_number {
        16 => "S",
        34 => "Se",
        52 => "Te",
        _ => unreachable!("reviewed P-66.4.1.3.4 chalcogen"),
    };
    let stem = family
        .suffix
        .strip_suffix("amide")
        .expect("P-66.4.1.1 suffix ends in amide");
    format!("{locant}-amino{stem}oyl")
}

fn chalcogen_aminoimidoyl_prefix_graph(
    family: ChalcogenImidamideFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // P-66.4.1.3.4: start from the corresponding methyl suffix only to
    // obtain the reviewed local valence pattern, remove the methyl group,
    // and turn that bond into a typed single free valence at S/Se/Te.
    let mut graph = chalcogen_imidamide_graph(1, family)?;
    let carbon = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == 6)
        .map(|atom| atom.id.clone())
        .ok_or_else(|| invalid("P-66.4.1.3.4 prefix template has no methyl carbon"))?;
    let chalcogen = graph
        .atoms
        .iter()
        .find(|atom| atom.atomic_number == family.atomic_number)
        .map(|atom| atom.id.clone())
        .ok_or_else(|| invalid("P-66.4.1.3.4 prefix template has no chalcogen center"))?;
    graph.atoms.retain(|atom| atom.id != carbon);
    graph.bonds.retain(|bond| !bond.atoms.contains(&carbon));
    graph.components[0].atoms.retain(|atom| atom != &carbon);
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom: chalcogen,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn generated_chalcogen_aminoimidoyl_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in CHALCOGEN_IMIDAMIDE_FAMILIES {
        if graph
            .is_isomorphic_to(&chalcogen_aminoimidoyl_prefix_graph(family)?)
            .map_err(invalid)?
        {
            return Ok(Some(chalcogen_aminoimidoyl_prefix_name(family)));
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_aminoimidoyl_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in CHALCOGEN_IMIDAMIDE_FAMILIES {
        if name == chalcogen_aminoimidoyl_prefix_name(family) {
            return chalcogen_aminoimidoyl_prefix_graph(family).map(Some);
        }
    }
    Ok(None)
}

fn linear_imidamide_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=N)N", "C".repeat(carbon_count))).map_err(invalid)
}

fn linear_diimidamide_name(carbon_count: usize) -> String {
    format!("{}anediimidamide", ALKANE_ROOTS[carbon_count])
}

fn linear_diimidamide_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "NC(=N){}C(=N)N",
        "C".repeat(carbon_count.saturating_sub(2))
    ))
    .map_err(invalid)
}

fn cycloalkane_carboximidamide_name(ring_size: usize) -> String {
    format!("cyclo{}anecarboximidamide", ALKANE_ROOTS[ring_size])
}

fn cycloalkane_carboximidamide_graph(ring_size: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!(
        "C1{}1C(=N)N",
        "C".repeat(ring_size.saturating_sub(1))
    ))
    .map_err(invalid)
}

fn generated_imidamide_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_imidamide_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_imidamide_name(carbon_count)));
        }
    }
    for carbon_count in 2..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_diimidamide_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_diimidamide_name(carbon_count)));
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&cycloalkane_carboximidamide_graph(ring_size)?)
            .map_err(invalid)?
        {
            return Ok(Some(cycloalkane_carboximidamide_name(ring_size)));
        }
    }
    Ok(None)
}

fn parse_generated_imidamide_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if name == linear_imidamide_name(carbon_count) {
            return linear_imidamide_graph(carbon_count).map(Some);
        }
    }
    for carbon_count in 2..ALKANE_ROOTS.len() {
        if name == linear_diimidamide_name(carbon_count) {
            return linear_diimidamide_graph(carbon_count).map(Some);
        }
    }
    for ring_size in 3..ALKANE_ROOTS.len() {
        if name == cycloalkane_carboximidamide_name(ring_size) {
            return cycloalkane_carboximidamide_graph(ring_size).map(Some);
        }
    }
    Ok(None)
}

fn benzene_carboximidamide_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles("c1ccccc1C(=N)N").map_err(invalid)
}

fn parse_benzene_carboximidamide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    if name == "benzenecarboximidamide" {
        return benzene_carboximidamide_graph().map(Some);
    }
    Ok(None)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum ImidamideNLocant {
    N,
    NPrime,
}

impl ImidamideNLocant {
    fn text(self) -> &'static str {
        match self {
            Self::N => "N",
            Self::NPrime => "N′",
        }
    }
}

fn render_n_organyl_imidamide_name(
    parent_carbons: usize,
    substituents: &[(ImidamideNLocant, String)],
) -> Result<String, NamingFailure> {
    let mut groups = std::collections::BTreeMap::<String, Vec<ImidamideNLocant>>::new();
    for (locant, prefix) in substituents {
        groups.entry(prefix.clone()).or_default().push(*locant);
    }
    let mut rendered = Vec::new();
    for (prefix, mut locants) in groups {
        locants.sort();
        let complex = prefix.contains('-') || prefix.contains('(');
        let cited_prefix = match (locants.len(), complex) {
            (1, false) => prefix,
            (1, true) => format!("({prefix})"),
            (2, false) => format!("di{prefix}"),
            (2, true) => format!("bis({prefix})"),
            (3, false) => format!("tri{prefix}"),
            (3, true) => format!("tris({prefix})"),
            _ => {
                return Err(unsupported(
                    "P-66.4.1.4 imidamide N substitution above three sites",
                ));
            }
        };
        rendered.push(format!(
            "{}-{cited_prefix}",
            locants
                .into_iter()
                .map(ImidamideNLocant::text)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    Ok(format!(
        "{}{}",
        rendered.join("-"),
        linear_imidamide_name(parent_carbons)
    ))
}

fn generated_n_organyl_imidamide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    for center in 0..indexed.atoms.len() {
        if indexed.atoms[center].atomic_number != 6 {
            continue;
        }
        let amino = indexed.adjacency[center].iter().copied().find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.bond_kind(center, *nitrogen) == Some(BondKind::Single)
        });
        let imino = indexed.adjacency[center].iter().copied().find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.bond_kind(center, *nitrogen) == Some(BondKind::Double)
        });
        let (Some(amino), Some(imino)) = (amino, imino) else {
            continue;
        };
        let amino_branches = indexed.adjacency[amino]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
            .collect::<Vec<_>>();
        let imino_branches = indexed.adjacency[imino]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != center)
            .collect::<Vec<_>>();
        if amino_branches.len() > 2
            || imino_branches.len() > 1
            || amino_branches.is_empty() && imino_branches.is_empty()
        {
            continue;
        }
        let mut substituents = Vec::new();
        let mut removed = std::collections::HashSet::new();
        for (locant, nitrogen, branches) in [
            (ImidamideNLocant::N, amino, amino_branches),
            (ImidamideNLocant::NPrime, imino, imino_branches),
        ] {
            for branch in branches {
                let (fragment, selected) =
                    super::p66_polyfunctional_amides::detached_n_substituent(
                        graph, &indexed, nitrogen, branch,
                    )?;
                let prefix = match super::p66_polyfunctional_amides::name_detached_prefix(&fragment)
                {
                    Ok(prefix) => prefix,
                    Err(_) => return Ok(None),
                };
                removed.extend(
                    selected
                        .into_iter()
                        .map(|index| graph.atoms[index].id.clone()),
                );
                substituents.push((locant, prefix));
            }
        }
        let amino_id = graph.atoms[amino].id.clone();
        let imino_id = graph.atoms[imino].id.clone();
        let mut core = graph.clone();
        core.atoms.retain(|atom| !removed.contains(&atom.id));
        core.bonds
            .retain(|bond| !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1]));
        core.stereo.clear();
        core.components = vec![ComponentV1 {
            id: "p66414-n-substituted-core".into(),
            atoms: core.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }];
        for (id, count) in [
            (
                amino_id,
                substituents
                    .iter()
                    .filter(|(locant, _)| *locant == ImidamideNLocant::N)
                    .count(),
            ),
            (
                imino_id,
                substituents
                    .iter()
                    .filter(|(locant, _)| *locant == ImidamideNLocant::NPrime)
                    .count(),
            ),
        ] {
            let atom = core
                .atoms
                .iter_mut()
                .find(|atom| atom.id == id)
                .ok_or_else(|| {
                    invalid("P-66.4.1.4 imidamide nitrogen was removed with its substituent")
                })?;
            atom.implicit_hydrogens = atom.implicit_hydrogens.saturating_add(count as u8);
        }
        core.validate().map_err(invalid)?;
        for parent_carbons in 1..ALKANE_ROOTS.len() {
            if core
                .is_isomorphic_to(&linear_imidamide_graph(parent_carbons)?)
                .map_err(invalid)?
            {
                return render_n_organyl_imidamide_name(parent_carbons, &substituents).map(Some);
            }
        }
    }
    Ok(None)
}

fn dithioperoxyanhydride_core_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles("NC(=N)SSC(=N)N").map_err(invalid)
}

fn render_carbamimidic_component(prefix: &str) -> String {
    // P-66.4.1.5/P-29: the terminal amino-N substituent belongs to each
    // carbamimidic-acid component; complex P-29 prefixes are parenthesized.
    if prefix.contains('-') || prefix.contains('(') {
        format!("N-({prefix})carbamimidic")
    } else {
        format!("N-{prefix}carbamimidic")
    }
}

fn generated_n_organyl_dithioperoxyanhydride_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-66.4.1.5/P-41/P-29, PDF p. 672: name the two unequal
    // N-substituted carbamimidic-acid components independently, cite them
    // alphabetically, and retain the senior dithioperoxyanhydride class.
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<std::collections::HashMap<_, _>>();
    let sulfur_pair = graph.bonds.iter().find_map(|bond| {
        if bond.kind != BondKind::Single {
            return None;
        }
        let left = *indices.get(bond.atoms[0].as_str())?;
        let right = *indices.get(bond.atoms[1].as_str())?;
        (indexed.atoms[left].atomic_number == 16 && indexed.atoms[right].atomic_number == 16)
            .then_some([left, right])
    });
    let Some(sulfur_pair) = sulfur_pair else {
        return Ok(None);
    };
    let mut components = Vec::new();
    let mut removed_ids = std::collections::HashSet::new();
    let mut amino_ids = Vec::new();
    for (sulfur, other_sulfur) in [
        (sulfur_pair[0], sulfur_pair[1]),
        (sulfur_pair[1], sulfur_pair[0]),
    ] {
        let carbon = indexed.adjacency[sulfur].iter().copied().find(|neighbor| {
            *neighbor != other_sulfur
                && indexed.atoms[*neighbor].atomic_number == 6
                && indexed.bond_kind(sulfur, *neighbor) == Some(BondKind::Single)
        });
        let Some(carbon) = carbon else {
            return Ok(None);
        };
        let amino = indexed.adjacency[carbon].iter().copied().find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.bond_kind(carbon, *nitrogen) == Some(BondKind::Single)
        });
        let imino = indexed.adjacency[carbon].iter().copied().find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.bond_kind(carbon, *nitrogen) == Some(BondKind::Double)
        });
        let (Some(amino), Some(imino)) = (amino, imino) else {
            return Ok(None);
        };
        if indexed.adjacency[imino].len() != 1 {
            return Ok(None);
        }
        let branches = indexed.adjacency[amino]
            .iter()
            .copied()
            .filter(|neighbor| *neighbor != carbon)
            .collect::<Vec<_>>();
        if branches.len() != 1 {
            return Ok(None);
        }
        let (fragment, selected) = super::p66_polyfunctional_amides::detached_n_substituent(
            graph,
            &indexed,
            amino,
            branches[0],
        )?;
        let Ok(prefix) = super::p66_polyfunctional_amides::name_detached_prefix(&fragment) else {
            return Ok(None);
        };
        components.push(prefix);
        amino_ids.push(graph.atoms[amino].id.clone());
        removed_ids.extend(
            selected
                .into_iter()
                .map(|index| graph.atoms[index].id.clone()),
        );
    }
    if components.len() != 2 || components[0] == components[1] {
        return Ok(None);
    }
    let mut core = graph.clone();
    core.atoms.retain(|atom| !removed_ids.contains(&atom.id));
    core.bonds.retain(|bond| {
        !removed_ids.contains(&bond.atoms[0]) && !removed_ids.contains(&bond.atoms[1])
    });
    core.stereo.clear();
    core.components = vec![ComponentV1 {
        id: "p66415-dithioperoxy-core".into(),
        atoms: core.atoms.iter().map(|atom| atom.id.clone()).collect(),
        count: 1,
    }];
    for amino_id in amino_ids {
        let amino = core
            .atoms
            .iter_mut()
            .find(|atom| atom.id == amino_id)
            .ok_or_else(|| invalid("P-66.4.1.5 amino nitrogen was removed with its branch"))?;
        amino.implicit_hydrogens = amino.implicit_hydrogens.saturating_add(1);
    }
    core.validate().map_err(invalid)?;
    if !core
        .is_isomorphic_to(&dithioperoxyanhydride_core_graph()?)
        .map_err(invalid)?
    {
        return Ok(None);
    }
    components.sort();
    Ok(Some(format!(
        "{} {} dithioperoxyanhydride",
        render_carbamimidic_component(&components[0]),
        render_carbamimidic_component(&components[1]),
    )))
}

fn attach_prefix_to_named_atom(
    graph: &mut ChemicalGraphV1,
    target_id: &str,
    mut prefix: ChemicalGraphV1,
    tag: &str,
) -> Result<(), NamingFailure> {
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid("P-66.4.1.5 N substituent free valence"));
    }
    let target = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == target_id)
        .ok_or_else(|| invalid("P-66.4.1.5 target amino nitrogen is absent"))?;
    target.implicit_hydrogens = target
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66.4.1.5 amino nitrogen has no replaceable hydrogen"))?;
    let proximal = topology.sites[0].atom.clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    prefix
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.4.1.5 prefix attachment atom is absent"))?
        .radical = RadicalState::None;
    let ids = prefix
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut prefix.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut prefix.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(prefix.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(prefix.atoms);
    graph.bonds.extend(prefix.bonds);
    graph.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [target_id.into(), proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn parse_generated_n_organyl_dithioperoxyanhydride_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(components) = name.strip_suffix(" dithioperoxyanhydride") else {
        return Ok(None);
    };
    let Some((first, second)) = components.split_once("carbamimidic N-") else {
        return Ok(None);
    };
    let first = first.strip_prefix("N-").unwrap_or("");
    let second = second.strip_suffix("carbamimidic").unwrap_or("");
    let first = first
        .strip_prefix('(')
        .and_then(|inner| inner.strip_suffix(')'))
        .unwrap_or(first);
    let second = second
        .strip_prefix('(')
        .and_then(|inner| inner.strip_suffix(')'))
        .unwrap_or(second);
    if first.is_empty() || second.is_empty() || first >= second {
        return Ok(None);
    }
    let first = match super::p66_polyfunctional_amides::parse_detached_prefix(first) {
        Ok(graph) => graph,
        Err(_) => return Ok(None),
    };
    let second = match super::p66_polyfunctional_amides::parse_detached_prefix(second) {
        Ok(graph) => graph,
        Err(_) => return Ok(None),
    };
    let mut graph = dithioperoxyanhydride_core_graph()?;
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let mut amino_ids = (0..indexed.atoms.len())
        .filter(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.atoms[*nitrogen].implicit_hydrogens == 2
                && indexed.adjacency[*nitrogen].len() == 1
        })
        .map(|nitrogen| graph.atoms[nitrogen].id.clone())
        .collect::<Vec<_>>();
    amino_ids.sort();
    if amino_ids.len() != 2 {
        return Err(invalid("P-66.4.1.5 core lacks two amino nitrogens"));
    }
    attach_prefix_to_named_atom(&mut graph, &amino_ids[0], first, "p66415-first")?;
    attach_prefix_to_named_atom(&mut graph, &amino_ids[1], second, "p66415-second")?;
    Ok(Some(graph))
}

fn split_imidamide_n_groups(value: &str) -> Vec<&str> {
    let mut starts = vec![0usize];
    for (index, _) in value.match_indices("-N") {
        starts.push(index + 1);
    }
    starts.sort_unstable();
    starts.dedup();
    starts
        .iter()
        .enumerate()
        .map(|(ordinal, start)| {
            let end = starts
                .get(ordinal + 1)
                .map(|next| next - 1)
                .unwrap_or(value.len());
            &value[*start..end]
        })
        .collect()
}

fn attach_prefix_to_imidamide_n(
    graph: &mut ChemicalGraphV1,
    mut prefix: ChemicalGraphV1,
    locant: ImidamideNLocant,
    ordinal: usize,
) -> Result<(), NamingFailure> {
    let topology = prefix.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-66.4.1.4 N substituent requires one single free valence",
        ));
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let center = (0..indexed.atoms.len())
        .find(|carbon| {
            indexed.atoms[*carbon].atomic_number == 6
                && indexed.adjacency[*carbon].iter().any(|nitrogen| {
                    indexed.atoms[*nitrogen].atomic_number == 7
                        && indexed.bond_kind(*carbon, *nitrogen) == Some(BondKind::Single)
                })
                && indexed.adjacency[*carbon].iter().any(|nitrogen| {
                    indexed.atoms[*nitrogen].atomic_number == 7
                        && indexed.bond_kind(*carbon, *nitrogen) == Some(BondKind::Double)
                })
        })
        .ok_or_else(|| invalid("P-66.4.1.4 imidamide center is absent"))?;
    let target = indexed.adjacency[center]
        .iter()
        .copied()
        .find(|nitrogen| {
            indexed.atoms[*nitrogen].atomic_number == 7
                && indexed.bond_kind(center, *nitrogen)
                    == Some(match locant {
                        ImidamideNLocant::N => BondKind::Single,
                        ImidamideNLocant::NPrime => BondKind::Double,
                    })
        })
        .ok_or_else(|| invalid("P-66.4.1.4 selected imidamide nitrogen is absent"))?;
    graph.atoms[target].implicit_hydrogens = graph.atoms[target]
        .implicit_hydrogens
        .checked_sub(1)
        .ok_or_else(|| invalid("P-66.4.1.4 selected nitrogen has no replaceable hydrogen"))?;
    let target_id = graph.atoms[target].id.clone();
    let proximal = topology.sites[0].atom.clone();
    prefix
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    prefix
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.4.1.4 prefix attachment atom is absent"))?
        .radical = RadicalState::None;
    let tag = format!("p66414-n{ordinal}");
    let ids = prefix
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("{tag}-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut prefix.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut prefix.bonds {
        bond.id = format!("{tag}-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(prefix.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(prefix.atoms);
    graph.bonds.extend(prefix.bonds);
    graph.bonds.push(BondV1 {
        id: format!("{tag}-attachment"),
        atoms: [target_id, proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn parse_generated_n_organyl_imidamide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for parent_carbons in 1..ALKANE_ROOTS.len() {
        let parent = linear_imidamide_name(parent_carbons);
        let Some(prefix_part) = name.strip_suffix(&parent) else {
            continue;
        };
        if prefix_part.is_empty() || !prefix_part.starts_with('N') {
            continue;
        }
        let mut attachments = Vec::new();
        let mut valid = true;
        for group in split_imidamide_n_groups(prefix_part) {
            let Some((locants, rendered_prefix)) = group.split_once('-') else {
                valid = false;
                break;
            };
            let locants = locants
                .split(',')
                .map(|locant| match locant {
                    "N" => Some(ImidamideNLocant::N),
                    "N′" => Some(ImidamideNLocant::NPrime),
                    _ => None,
                })
                .collect::<Option<Vec<_>>>();
            let Some(locants) = locants else {
                valid = false;
                break;
            };
            let prefix_name = match locants.len() {
                1 => rendered_prefix
                    .strip_prefix('(')
                    .and_then(|value| value.strip_suffix(')'))
                    .unwrap_or(rendered_prefix),
                2 => rendered_prefix
                    .strip_prefix("bis(")
                    .and_then(|value| value.strip_suffix(')'))
                    .or_else(|| rendered_prefix.strip_prefix("di"))
                    .unwrap_or(""),
                3 => rendered_prefix
                    .strip_prefix("tris(")
                    .and_then(|value| value.strip_suffix(')'))
                    .or_else(|| rendered_prefix.strip_prefix("tri"))
                    .unwrap_or(""),
                _ => "",
            };
            if prefix_name.is_empty() {
                valid = false;
                break;
            }
            let prefix = match super::p66_polyfunctional_amides::parse_detached_prefix(prefix_name)
            {
                Ok(prefix) => prefix,
                Err(_) => {
                    valid = false;
                    break;
                }
            };
            for locant in locants {
                attachments.push((locant, prefix.clone()));
            }
        }
        if !valid || attachments.is_empty() {
            continue;
        }
        let mut graph = linear_imidamide_graph(parent_carbons)?;
        for (ordinal, (locant, prefix)) in attachments.into_iter().enumerate() {
            attach_prefix_to_imidamide_n(&mut graph, prefix, locant, ordinal + 1)?;
        }
        return Ok(Some(graph));
    }
    Ok(None)
}

fn set_last_nitrogen_free_valence(
    mut graph: ChemicalGraphV1,
    section: &str,
) -> Result<ChemicalGraphV1, NamingFailure> {
    // All callers build their suffix group with the attachment nitrogen last
    // in the local SMILES. This helper records the chemically meaningful
    // open valence; the atom-order fact is confined to these constructors.
    let nitrogen = graph
        .atoms
        .last_mut()
        .filter(|atom| atom.atomic_number == 7 && atom.implicit_hydrogens > 0)
        .ok_or_else(|| {
            invalid(format!(
                "{section} prefix has no terminal nitrogen hydrogen"
            ))
        })?;
    nitrogen.implicit_hydrogens -= 1;
    let atom = nitrogen.id.clone();
    graph
        .set_free_valence_topology(FreeValenceTopologyV1 {
            sites: vec![FreeValenceSiteV1 {
                atom,
                order: FreeValenceOrderV1::Single,
            }],
        })
        .map_err(invalid)?;
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn linear_imidamido_prefix_name(carbon_count: usize) -> String {
    linear_imidamide_name(carbon_count)
        .strip_suffix("imidamide")
        .map(|stem| format!("{stem}imidamido"))
        .expect("P-66.4.1.3 linear imidamide has the expected suffix")
}

fn linear_imidamido_prefix_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    set_last_nitrogen_free_valence(linear_imidamide_graph(carbon_count)?, "P-66.4.1.3.5")
}

fn generated_linear_imidamido_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_imidamido_prefix_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_imidamido_prefix_name(carbon_count)));
        }
    }
    Ok(None)
}

fn parse_generated_linear_imidamido_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if name == linear_imidamido_prefix_name(carbon_count) {
            return linear_imidamido_prefix_graph(carbon_count).map(Some);
        }
    }
    Ok(None)
}

fn linear_diamidide_name(imidoyl_carbons: usize, parent_carbons: usize) -> String {
    let parent = linear_imidamide_name(parent_carbons);
    let prefix = linear_imidamide_name(imidoyl_carbons)
        .strip_suffix("imidamide")
        .map(|stem| format!("{stem}imidoyl"))
        .expect("P-66.4.1.6 imidamide parent has the expected suffix");
    format!("N-{prefix}{parent}")
}

fn linear_diamidide_graph(
    imidoyl_carbons: usize,
    parent_carbons: usize,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let imidoyl_alkyl = "C".repeat(imidoyl_carbons.saturating_sub(1));
    let parent_alkyl = "C".repeat(parent_carbons.saturating_sub(1));
    crate::smiles::parse_smiles(&format!("{imidoyl_alkyl}C(=N)NC(=N){parent_alkyl}"))
        .map_err(invalid)
}

fn generated_linear_diamidide_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    let heavy_atoms = graph.atoms.len();
    for imidoyl_carbons in 1..ALKANE_ROOTS.len() {
        for parent_carbons in imidoyl_carbons..ALKANE_ROOTS.len() {
            // Two imine nitrogens and the bridging nitrogen accompany the
            // carbon skeleton. Avoid graph isomorphism for impossible pairs.
            if imidoyl_carbons + parent_carbons + 3 != heavy_atoms {
                continue;
            }
            if graph
                .is_isomorphic_to(&linear_diamidide_graph(imidoyl_carbons, parent_carbons)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_diamidide_name(imidoyl_carbons, parent_carbons)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_diamidide_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for imidoyl_carbons in 1..ALKANE_ROOTS.len() {
        for parent_carbons in imidoyl_carbons..ALKANE_ROOTS.len() {
            if name == linear_diamidide_name(imidoyl_carbons, parent_carbons) {
                return linear_diamidide_graph(imidoyl_carbons, parent_carbons).map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
enum AmidrazoneTautomer {
    Hydrazonamide,
    Imidohydrazide,
}

fn linear_amidrazone_name(carbon_count: usize, tautomer: AmidrazoneTautomer) -> String {
    let suffix = match tautomer {
        AmidrazoneTautomer::Hydrazonamide => "anehydrazonamide",
        AmidrazoneTautomer::Imidohydrazide => "animidohydrazide",
    };
    format!("{}{suffix}", ALKANE_ROOTS[carbon_count])
}

fn linear_amidrazone_graph(
    carbon_count: usize,
    tautomer: AmidrazoneTautomer,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let suffix = match tautomer {
        AmidrazoneTautomer::Hydrazonamide => "(=NN)N",
        AmidrazoneTautomer::Imidohydrazide => "(=N)NN",
    };
    crate::smiles::parse_smiles(&format!("{}{suffix}", "C".repeat(carbon_count))).map_err(invalid)
}

fn generated_amidrazone_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for tautomer in [
        AmidrazoneTautomer::Hydrazonamide,
        AmidrazoneTautomer::Imidohydrazide,
    ] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_amidrazone_graph(carbon_count, tautomer)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_amidrazone_name(carbon_count, tautomer)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_amidrazone_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for tautomer in [
        AmidrazoneTautomer::Hydrazonamide,
        AmidrazoneTautomer::Imidohydrazide,
    ] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_amidrazone_name(carbon_count, tautomer) {
                return linear_amidrazone_graph(carbon_count, tautomer).map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
struct ChalcogenAmidrazoneFamily {
    atomic_number: u8,
    oxo_count: usize,
    stem: &'static str,
}

// P-66.4.2.1: the lower and higher oxidation-state acid parents use the
// same localized =N-NH2 hydrazono replacement and terminal amide nitrogen.
const CHALCOGEN_AMIDRAZONE_FAMILIES: [ChalcogenAmidrazoneFamily; 6] = [
    ChalcogenAmidrazoneFamily {
        atomic_number: 16,
        oxo_count: 0,
        stem: "sulfino",
    },
    ChalcogenAmidrazoneFamily {
        atomic_number: 16,
        oxo_count: 1,
        stem: "sulfono",
    },
    ChalcogenAmidrazoneFamily {
        atomic_number: 34,
        oxo_count: 0,
        stem: "selenino",
    },
    ChalcogenAmidrazoneFamily {
        atomic_number: 34,
        oxo_count: 1,
        stem: "selenono",
    },
    ChalcogenAmidrazoneFamily {
        atomic_number: 52,
        oxo_count: 0,
        stem: "tellurino",
    },
    ChalcogenAmidrazoneFamily {
        atomic_number: 52,
        oxo_count: 1,
        stem: "tellurono",
    },
];

fn linear_chalcogen_amidrazone_name(
    carbon_count: usize,
    family: ChalcogenAmidrazoneFamily,
) -> String {
    format!(
        "{}ane{}hydrazonamide",
        ALKANE_ROOTS[carbon_count], family.stem
    )
}

fn linear_chalcogen_amidrazone_graph(
    carbon_count: usize,
    family: ChalcogenAmidrazoneFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match family.atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.4.2.1 unsupported chalcogen")),
    };
    let oxo = "(=O)".repeat(family.oxo_count);
    crate::smiles::parse_smiles(&format!("{}{symbol}{oxo}(=NN)N", "C".repeat(carbon_count)))
        .map_err(invalid)
}

fn generated_chalcogen_amidrazone_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in CHALCOGEN_AMIDRAZONE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_chalcogen_amidrazone_graph(carbon_count, family)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_chalcogen_amidrazone_name(carbon_count, family)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_amidrazone_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in CHALCOGEN_AMIDRAZONE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_amidrazone_name(carbon_count, family) {
                return linear_chalcogen_amidrazone_graph(carbon_count, family).map(Some);
            }
        }
    }
    Ok(None)
}

fn linear_amidrazone_prefix_name(carbon_count: usize, tautomer: AmidrazoneTautomer) -> String {
    let parent = linear_amidrazone_name(carbon_count, tautomer);
    match tautomer {
        AmidrazoneTautomer::Hydrazonamide => parent
            .strip_suffix("hydrazonamide")
            .map(|stem| format!("{stem}hydrazonamido")),
        AmidrazoneTautomer::Imidohydrazide => parent
            .strip_suffix("imidohydrazide")
            .map(|stem| format!("{stem}imidohydrazido")),
    }
    .expect("P-66.4.2.3 amidrazone parent has the expected suffix")
}

fn linear_amidrazone_prefix_graph(
    carbon_count: usize,
    tautomer: AmidrazoneTautomer,
) -> Result<ChemicalGraphV1, NamingFailure> {
    set_last_nitrogen_free_valence(
        linear_amidrazone_graph(carbon_count, tautomer)?,
        "P-66.4.2.3.5-.6",
    )
}

fn generated_linear_amidrazone_prefix_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for tautomer in [
        AmidrazoneTautomer::Hydrazonamide,
        AmidrazoneTautomer::Imidohydrazide,
    ] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_amidrazone_prefix_graph(carbon_count, tautomer)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_amidrazone_prefix_name(carbon_count, tautomer)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_linear_amidrazone_prefix_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for tautomer in [
        AmidrazoneTautomer::Hydrazonamide,
        AmidrazoneTautomer::Imidohydrazide,
    ] {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_amidrazone_prefix_name(carbon_count, tautomer) {
                return linear_amidrazone_prefix_graph(carbon_count, tautomer).map(Some);
            }
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
enum PolycarbonicAmidrazoneFamily {
    CarbonimidicDihydrazide,
    CarbonohydrazonicDiamide,
}

fn polycarbonic_amidrazone_name(units: usize, family: PolycarbonicAmidrazoneFamily) -> String {
    let suffix = match family {
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide => "carbonimidic dihydrazide",
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide => "carbonohydrazonic diamide",
    };
    format!("{}{suffix}", MULTIPLIERS[units])
}

fn polycarbonic_amidrazone_graph(
    units: usize,
    family: PolycarbonicAmidrazoneFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..MULTIPLIERS.len()).contains(&units) {
        return Err(unsupported(
            "P-66.4.2.2 polycarbonic amidrazone unit count above 20",
        ));
    }
    let mut smiles = match family {
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide => String::from("NNC(=N)"),
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide => String::from("NC(=NN)"),
    };
    let repeated = match family {
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide => "OC(=N)",
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide => "OC(=NN)",
    };
    for _ in 1..units {
        smiles.push_str(repeated);
    }
    smiles.push_str(match family {
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide => "NN",
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide => "N",
    });
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_amidrazone_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in [
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide,
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide,
    ] {
        for units in 2..MULTIPLIERS.len() {
            if graph
                .is_isomorphic_to(&polycarbonic_amidrazone_graph(units, family)?)
                .map_err(invalid)?
            {
                return Ok(Some(polycarbonic_amidrazone_name(units, family)));
            }
        }
    }
    Ok(None)
}

fn parse_generated_polycarbonic_amidrazone_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in [
        PolycarbonicAmidrazoneFamily::CarbonimidicDihydrazide,
        PolycarbonicAmidrazoneFamily::CarbonohydrazonicDiamide,
    ] {
        for units in 2..MULTIPLIERS.len() {
            if name == polycarbonic_amidrazone_name(units, family) {
                return polycarbonic_amidrazone_graph(units, family).map(Some);
            }
        }
    }
    Ok(None)
}

fn linear_hydrazidine_name(carbon_count: usize) -> String {
    format!("{}anehydrazonohydrazide", ALKANE_ROOTS[carbon_count])
}

fn linear_hydrazidine_graph(carbon_count: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(&format!("{}(=NN)NN", "C".repeat(carbon_count))).map_err(invalid)
}

fn generated_hydrazidine_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if graph
            .is_isomorphic_to(&linear_hydrazidine_graph(carbon_count)?)
            .map_err(invalid)?
        {
            return Ok(Some(linear_hydrazidine_name(carbon_count)));
        }
    }
    Ok(None)
}

fn parse_generated_hydrazidine_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for carbon_count in 1..ALKANE_ROOTS.len() {
        if name == linear_hydrazidine_name(carbon_count) {
            return linear_hydrazidine_graph(carbon_count).map(Some);
        }
    }
    Ok(None)
}

#[derive(Clone, Copy)]
struct ChalcogenHydrazidineFamily {
    atomic_number: u8,
    oxo_count: usize,
    stem: &'static str,
}

// P-66.4.3.2: the lower and higher oxidation-state acid parents are
// sulfinic/sulfonic, seleninic/selenonic, and tellurinic/telluronic acids.
const CHALCOGEN_HYDRAZIDINE_FAMILIES: [ChalcogenHydrazidineFamily; 6] = [
    ChalcogenHydrazidineFamily {
        atomic_number: 16,
        oxo_count: 0,
        stem: "sulfino",
    },
    ChalcogenHydrazidineFamily {
        atomic_number: 16,
        oxo_count: 1,
        stem: "sulfono",
    },
    ChalcogenHydrazidineFamily {
        atomic_number: 34,
        oxo_count: 0,
        stem: "selenino",
    },
    ChalcogenHydrazidineFamily {
        atomic_number: 34,
        oxo_count: 1,
        stem: "selenono",
    },
    ChalcogenHydrazidineFamily {
        atomic_number: 52,
        oxo_count: 0,
        stem: "tellurino",
    },
    ChalcogenHydrazidineFamily {
        atomic_number: 52,
        oxo_count: 1,
        stem: "tellurono",
    },
];

fn linear_chalcogen_hydrazidine_name(
    carbon_count: usize,
    family: ChalcogenHydrazidineFamily,
) -> String {
    format!(
        "{}ane{}hydrazonohydrazide",
        ALKANE_ROOTS[carbon_count], family.stem
    )
}

fn linear_chalcogen_hydrazidine_graph(
    carbon_count: usize,
    family: ChalcogenHydrazidineFamily,
) -> Result<ChemicalGraphV1, NamingFailure> {
    let symbol = match family.atomic_number {
        16 => "S",
        34 => "[Se]",
        52 => "[Te]",
        _ => return Err(invalid("P-66.4.3.2 unsupported chalcogen")),
    };
    let oxo = "(=O)".repeat(family.oxo_count);
    crate::smiles::parse_smiles(&format!("{}{symbol}{oxo}(=NN)NN", "C".repeat(carbon_count)))
        .map_err(invalid)
}

fn generated_chalcogen_hydrazidine_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for family in CHALCOGEN_HYDRAZIDINE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if graph
                .is_isomorphic_to(&linear_chalcogen_hydrazidine_graph(carbon_count, family)?)
                .map_err(invalid)?
            {
                return Ok(Some(linear_chalcogen_hydrazidine_name(
                    carbon_count,
                    family,
                )));
            }
        }
    }
    Ok(None)
}

fn parse_generated_chalcogen_hydrazidine_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for family in CHALCOGEN_HYDRAZIDINE_FAMILIES {
        for carbon_count in 1..ALKANE_ROOTS.len() {
            if name == linear_chalcogen_hydrazidine_name(carbon_count, family) {
                return linear_chalcogen_hydrazidine_graph(carbon_count, family).map(Some);
            }
        }
    }
    Ok(None)
}

fn polycarbonic_hydrazidine_name(units: usize) -> String {
    format!("{}carbonohydrazonic dihydrazide", MULTIPLIERS[units])
}

fn polycarbonic_hydrazidine_graph(units: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..MULTIPLIERS.len()).contains(&units) {
        return Err(unsupported(
            "P-66.4.3.3 polycarbonic hydrazidine unit count above 20",
        ));
    }
    let mut smiles = String::from("NNC(=NN)");
    for _ in 1..units {
        smiles.push_str("OC(=NN)");
    }
    smiles.push_str("NN");
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn generated_polycarbonic_hydrazidine_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    for units in 2..MULTIPLIERS.len() {
        if graph
            .is_isomorphic_to(&polycarbonic_hydrazidine_graph(units)?)
            .map_err(invalid)?
        {
            return Ok(Some(polycarbonic_hydrazidine_name(units)));
        }
    }
    Ok(None)
}

fn parse_generated_polycarbonic_hydrazidine_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for units in 2..MULTIPLIERS.len() {
        if name == polycarbonic_hydrazidine_name(units) {
            return polycarbonic_hydrazidine_graph(units).map(Some);
        }
    }
    Ok(None)
}

fn alkyl_prefix_to_alkoxy(prefix: &str) -> Result<String, NamingFailure> {
    if prefix
        .rsplit_once('-')
        .is_some_and(|(_, ending)| ending == "yl")
    {
        return Ok(format!("{prefix}oxy"));
    }
    prefix
        .strip_suffix("yl")
        .map(|stem| format!("{stem}oxy"))
        .ok_or_else(|| unsupported("P-66.4.4 alkoxy branch is not a monovalent alkyl prefix"))
}

fn alkoxy_to_alkyl_prefix(alkoxy: &str) -> Option<String> {
    if let Some(prefix) = alkoxy.strip_suffix("yloxy") {
        return Some(format!("{prefix}yl"));
    }
    alkoxy.strip_suffix("oxy").map(|stem| format!("{stem}yl"))
}

fn generated_amidoxime_name(graph: &ChemicalGraphV1) -> Result<Option<String>, NamingFailure> {
    if graph.components.len() != 1 || !graph.stereo.is_empty() {
        return Ok(None);
    }
    let indexed = IndexedGraph::from_chemical_graph(graph).map_err(invalid)?;
    let mut names = Vec::new();
    for imino_n in 0..indexed.atoms.len() {
        let atom = &indexed.atoms[imino_n];
        if atom.atomic_number != 7
            || atom.formal_charge != 0
            || atom.radical != RadicalState::None
            || atom.implicit_hydrogens != 0
            || indexed.adjacency[imino_n].len() != 2
        {
            continue;
        }
        let Some(center) = indexed.adjacency[imino_n].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 6
                && indexed.bond_kind(imino_n, *neighbor) == Some(BondKind::Double)
        }) else {
            continue;
        };
        let Some(oxygen) = indexed.adjacency[imino_n].iter().copied().find(|neighbor| {
            indexed.atoms[*neighbor].atomic_number == 8
                && indexed.bond_kind(imino_n, *neighbor) == Some(BondKind::Single)
        }) else {
            continue;
        };
        if indexed.atoms[center].formal_charge != 0
            || indexed.atoms[oxygen].formal_charge != 0
            || indexed.atoms[oxygen].radical != RadicalState::None
        {
            continue;
        }
        let (substituent, removed_branch) = match (
            indexed.adjacency[oxygen].len(),
            indexed.atoms[oxygen].implicit_hydrogens,
        ) {
            (1, 1) => ("hydroxy".to_string(), HashSet::new()),
            (2, 0) => {
                let Some(branch) = indexed.adjacency[oxygen]
                    .iter()
                    .copied()
                    .find(|neighbor| *neighbor != imino_n)
                else {
                    continue;
                };
                let (fragment, selected) =
                    super::p66_polyfunctional_amides::detached_n_substituent(
                        graph, &indexed, oxygen, branch,
                    )?;
                let alkyl = match super::p29_acyclic_prefixes::name_p29_acyclic_prefix(&fragment) {
                    Ok(named) => named.name,
                    Err(_) => continue,
                };
                (
                    alkyl_prefix_to_alkoxy(&alkyl)?,
                    selected.into_iter().collect::<HashSet<_>>(),
                )
            }
            _ => continue,
        };
        let mut removed = removed_branch
            .into_iter()
            .map(|index| graph.atoms[index].id.clone())
            .collect::<HashSet<_>>();
        let oxygen_id = graph.atoms[oxygen].id.clone();
        removed.insert(oxygen_id);
        let imino_n_id = graph.atoms[imino_n].id.clone();
        let mut imidamide = graph.clone();
        imidamide.atoms.retain(|atom| !removed.contains(&atom.id));
        imidamide
            .bonds
            .retain(|bond| !removed.contains(&bond.atoms[0]) && !removed.contains(&bond.atoms[1]));
        imidamide.components = vec![ComponentV1 {
            id: "p6644-restored-imidamide".into(),
            atoms: imidamide.atoms.iter().map(|atom| atom.id.clone()).collect(),
            count: 1,
        }];
        let restored_n = imidamide
            .atoms
            .iter_mut()
            .find(|atom| atom.id == imino_n_id)
            .ok_or_else(|| invalid("P-66.4.4 imino nitrogen was removed with its O substituent"))?;
        restored_n.implicit_hydrogens = 1;
        imidamide.validate().map_err(invalid)?;
        let base = match name_with_kind(&imidamide, NameKind::Preferred) {
            Ok(named) => named.name,
            Err(_) => continue,
        };
        let cited = if substituent != "hydroxy" && substituent.contains('-') {
            format!("({substituent})")
        } else {
            substituent
        };
        // P-66.4.4: the N-prime substituent is prefixed to the complete
        // carboximidamide name. A leading locant/N-locant in that complete
        // name remains separated by a hyphen; a bare parent is concatenated.
        let separator = if base.starts_with('N')
            || base
                .chars()
                .next()
                .is_some_and(|character| character.is_ascii_digit())
        {
            "-"
        } else {
            ""
        };
        names.push(format!("N′-{cited}{separator}{base}"));
    }
    names.sort();
    names.dedup();
    Ok((names.len() == 1).then(|| names.remove(0)))
}

fn attach_alkyl_to_amidoxime_oxygen(
    graph: &mut ChemicalGraphV1,
    mut alkyl: ChemicalGraphV1,
) -> Result<(), NamingFailure> {
    let topology = alkyl.free_valence_topology().map_err(invalid)?;
    if topology.sites.len() != 1 || topology.sites[0].order != FreeValenceOrderV1::Single {
        return Err(invalid(
            "P-66.4.4 alkyl branch requires one single free valence",
        ));
    }
    let oxygen = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.atomic_number == 8 && atom.implicit_hydrogens > 0)
        .ok_or_else(|| invalid("P-66.4.4 hydroxy amidoxime oxygen is absent"))?;
    oxygen.implicit_hydrogens -= 1;
    let oxygen_id = oxygen.id.clone();
    let proximal = topology.sites[0].atom.clone();
    alkyl
        .set_free_valence_topology(FreeValenceTopologyV1::default())
        .map_err(invalid)?;
    alkyl
        .atoms
        .iter_mut()
        .find(|atom| atom.id == proximal)
        .ok_or_else(|| invalid("P-66.4.4 alkyl attachment atom is absent"))?
        .radical = RadicalState::None;
    let ids = alkyl
        .atoms
        .iter()
        .map(|atom| (atom.id.clone(), format!("p6644-alkoxy-{}", atom.id)))
        .collect::<std::collections::BTreeMap<_, _>>();
    for atom in &mut alkyl.atoms {
        atom.id = ids[&atom.id].clone();
    }
    for bond in &mut alkyl.bonds {
        bond.id = format!("p6644-alkoxy-{}", bond.id);
        bond.atoms = [ids[&bond.atoms[0]].clone(), ids[&bond.atoms[1]].clone()];
    }
    let proximal = ids[&proximal].clone();
    graph.components[0]
        .atoms
        .extend(alkyl.atoms.iter().map(|atom| atom.id.clone()));
    graph.atoms.extend(alkyl.atoms);
    graph.bonds.extend(alkyl.bonds);
    graph.bonds.push(BondV1 {
        id: "p6644-alkoxy-attachment".into(),
        atoms: [oxygen_id, proximal],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)
}

fn parse_generated_amidoxime_name(name: &str) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let Some(rest) = name.strip_prefix("N′-") else {
        return Ok(None);
    };
    let mut textual_candidates = Vec::<(&str, Option<&str>)>::new();
    if let Some(base) = rest.strip_prefix("hydroxy") {
        textual_candidates.push((base.strip_prefix('-').unwrap_or(base), None));
    } else if let Some(parenthesized) = rest.strip_prefix('(') {
        let mut depth = 1usize;
        let mut closing = None;
        for (index, character) in parenthesized.char_indices() {
            match character {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        closing = Some(index);
                        break;
                    }
                }
                _ => {}
            }
        }
        if let Some(closing) = closing {
            let alkoxy = &parenthesized[..closing];
            let base = &parenthesized[closing + 1..];
            textual_candidates.push((base.strip_prefix('-').unwrap_or(base), Some(alkoxy)));
        }
    } else {
        // P-66.4.4: a simple alkyloxy prefix is concatenated with a bare
        // parent name. Try only lexical boundaries ending in `oxy`; the
        // complete remainder must independently parse as a preferred
        // carboximidamide, so this is not an arbitrary string split.
        for (index, _) in rest.char_indices().skip(1) {
            let alkoxy = &rest[..index];
            if !alkoxy.ends_with("oxy") {
                continue;
            }
            let base = &rest[index..];
            textual_candidates.push((base.strip_prefix('-').unwrap_or(base), Some(alkoxy)));
        }
    }

    let mut graphs = Vec::new();
    for (base_name, alkoxy) in textual_candidates {
        if base_name.is_empty() {
            continue;
        }
        let Ok(base) = parse_p66_4(base_name, NameKind::Preferred) else {
            continue;
        };
        let alkyl = if let Some(alkoxy) = alkoxy {
            let Some(alkyl_name) = alkoxy_to_alkyl_prefix(alkoxy) else {
                continue;
            };
            let Ok(parsed) = super::p29_acyclic_prefixes::parse_p29_acyclic_prefix(&alkyl_name)
            else {
                continue;
            };
            Some(parsed.graph)
        } else {
            None
        };
        let Some(graph) = amidoxime_from_imidamide(base.graph, alkyl)? else {
            continue;
        };
        if generated_amidoxime_name(&graph)?.as_deref() != Some(name) {
            continue;
        }
        if !graphs
            .iter()
            .any(|existing: &ChemicalGraphV1| existing.is_isomorphic_to(&graph).unwrap_or(false))
        {
            graphs.push(graph);
        }
    }
    Ok((graphs.len() == 1).then(|| graphs.remove(0)))
}

fn amidoxime_from_imidamide(
    mut graph: ChemicalGraphV1,
    alkyl: Option<ChemicalGraphV1>,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    let indexed = IndexedGraph::from_chemical_graph(&graph).map_err(invalid)?;
    let imino_nitrogens = (0..indexed.atoms.len())
        .filter(|nitrogen| {
            let atom = &indexed.atoms[*nitrogen];
            atom.atomic_number == 7
                && atom.formal_charge == 0
                && atom.radical == RadicalState::None
                && atom.implicit_hydrogens == 1
                && indexed.adjacency[*nitrogen].len() == 1
                && indexed.atoms[indexed.adjacency[*nitrogen][0]].atomic_number == 6
                && indexed.bond_kind(*nitrogen, indexed.adjacency[*nitrogen][0])
                    == Some(BondKind::Double)
        })
        .collect::<Vec<_>>();
    if imino_nitrogens.len() != 1 {
        return Ok(None);
    }
    let nitrogen = imino_nitrogens[0];
    let nitrogen_id = graph.atoms[nitrogen].id.clone();
    graph.atoms[nitrogen].implicit_hydrogens = 0;
    let mut serial = 1usize;
    let oxygen_id = loop {
        let candidate = format!("p6644-oxygen-{serial}");
        if !graph.atoms.iter().any(|atom| atom.id == candidate) {
            break candidate;
        }
        serial += 1;
    };
    let mut bond_serial = 1usize;
    let bond_id = loop {
        let candidate = format!("p6644-n-o-{bond_serial}");
        if !graph.bonds.iter().any(|bond| bond.id == candidate) {
            break candidate;
        }
        bond_serial += 1;
    };
    let component = graph
        .components
        .iter_mut()
        .find(|component| component.atoms.iter().any(|id| id == &nitrogen_id))
        .ok_or_else(|| invalid("P-66.4.4 imino nitrogen has no graph component"))?;
    component.atoms.push(oxygen_id.clone());
    graph.atoms.push(AtomV1 {
        id: oxygen_id.clone(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 1,
    });
    graph.bonds.push(BondV1 {
        id: bond_id,
        atoms: [nitrogen_id, oxygen_id],
        kind: BondKind::Single,
        dative_direction: None,
    });
    graph.validate().map_err(invalid)?;
    if let Some(alkyl) = alkyl {
        attach_alkyl_to_amidoxime_oxygen(&mut graph, alkyl)?;
    }
    Ok(Some(graph))
}

fn condensed_guanidine_graph(units: usize) -> Result<ChemicalGraphV1, NamingFailure> {
    if !(2..=20).contains(&units) {
        return Err(invalid(
            "P-66.4.1.2.2 condensed guanidine generator supports 2-20 units",
        ));
    }
    let mut smiles = String::from("NC(=N)");
    for _ in 1..units {
        smiles.push_str("NC(=N)");
    }
    smiles.push('N');
    crate::smiles::parse_smiles(&smiles).map_err(invalid)
}

fn condensed_guanidine_name(units: usize) -> Result<String, NamingFailure> {
    if !(2..=20).contains(&units) {
        return Err(unsupported(
            "P-66.4.1.2.2 condensed guanidine unit count above 20",
        ));
    }
    if units <= 4 {
        let imido = if units == 2 {
            "imido".into()
        } else {
            format!("{}imido", MULTIPLIERS[units - 1])
        };
        return Ok(format!("{imido}{}carbonimidic diamide", MULTIPLIERS[units]));
    }
    let imino_locants = (1..units - 1)
        .map(|index| (2 * index + 1).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let aza_locants = (1..units)
        .map(|index| (2 * index).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let parent_length = 2 * units - 1;
    let parent = ALKANE_ROOTS
        .get(parent_length)
        .ok_or_else(|| unsupported("skeletal condensed-guanidine parent above C20"))?;
    Ok(format!(
        "{imino_locants}-{}imino-{aza_locants}-{}aza{parent}ane-1,{parent_length}-diimidamide",
        MULTIPLIERS[units - 2],
        MULTIPLIERS[units - 1],
    ))
}

fn generated_condensed_guanidine_name(
    graph: &ChemicalGraphV1,
) -> Result<Option<String>, NamingFailure> {
    // P-51.4 parent spelling currently reaches the 19-atom chain required
    // for ten condensed units; n=2..4 do not use the alkane parent.
    for units in 2..=10 {
        if graph
            .is_isomorphic_to(&condensed_guanidine_graph(units)?)
            .map_err(invalid)?
        {
            return condensed_guanidine_name(units).map(Some);
        }
    }
    Ok(None)
}

fn parse_generated_condensed_guanidine_name(
    name: &str,
) -> Result<Option<ChemicalGraphV1>, NamingFailure> {
    for units in 2..=10 {
        if name == condensed_guanidine_name(units)? {
            return condensed_guanidine_graph(units).map(Some);
        }
    }
    Ok(None)
}

fn generated_result(name: &str, section: &str, method: &str, summary: &str) -> NamingResult {
    NamingResult {
        name: name.into(),
        language: NamingLanguage::English,
        kind: NameKind::Preferred,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.4.{method}"),
            source_section: section.into(),
            summary: summary.into(),
        }],
        warnings: Vec::new(),
    }
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn result(source: &SourceName) -> NamingResult {
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions: vec![RuleDecision {
            rule_id: format!("en.iupac2013.p66.4.{}", source.method),
            source_section: source.section.into(),
            summary: match source.method {
                "imidamide-suffix" | "carboximidamide-suffix" => {
                    "applied =O to =NH functional replacement and the preferred imidamide suffix"
                }
                "retained-general-imidamide" => {
                    "recognized an amide-derived retained imidamide only in general nomenclature"
                }
                "guanidine-retained-pin" | "substituted-guanidine-pin" => {
                    "selected retained guanidine and its N/N′/N′′ locant system"
                }
                "condensed-guanidine" | "substituted-condensed-guanidine" => {
                    "named the condensed guanidine as an imidocarbonimidic diamide"
                }
                "polyguanidine-skeletal-replacement" => {
                    "used skeletal replacement nomenclature because the condensed chain has at least five guanidine units"
                }
                _ => "applied the source-selected P-66.4 amidine construction",
            }
            .into(),
        }],
        warnings: Vec::new(),
    }
}

fn unsupported(feature: &str) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: feature.into(),
        rule_area: "P-66.4 amidine families".into(),
    }
}

fn invalid(message: impl Into<String>) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p66411_p66412_source_names_reconstruct_reviewed_graphs() {
        for source in SOURCE_NAMES {
            let parsed = parse_p66_4(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{}: {error:?}", source.name));
            assert!(
                parsed
                    .graph
                    .is_isomorphic_to(&source_graph(source).unwrap())
                    .unwrap()
            );
        }
    }
}
