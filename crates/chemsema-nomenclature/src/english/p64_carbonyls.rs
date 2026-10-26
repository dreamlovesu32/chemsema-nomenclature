//! Direct-source P-64 ketone, pseudoketone, and heterone names.
//!
//! This table is deliberately graph-backed.  The descriptive classifiers in
//! `functional.rs` explain the rule families, but they are not a substitute
//! for public graph-to-name and name-to-graph behaviour.

#[path="fused_carbonyl.rs"]
mod fused_carbonyl;

use crate::{
    ChemicalGraphV1, NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId,
};

#[derive(Debug)]
pub(crate) struct P64ParseResult {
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
    // P-64.1.1: a classical ketone carbonyl is bonded to two carbon atoms.
    pin("butan-2-one", "CC(=O)CC", "P-64.1.1", "ketone-definition"),
    // P-64.1.2.1: ring and acyclic heteroatom-attached carbonyl compounds are
    // pseudoketones.  The suffix name is preferred; the acyl construction is
    // only a general alternative where the source displays one.
    pin(
        "piperidin-2-one",
        "N1C(CCCC1)=O",
        "P-64.1.2.1",
        "cyclic-pseudoketone",
    ),
    pin(
        "1,3-dioxan-2-one",
        "O1C(=O)OCCC1",
        "P-64.1.2.1",
        "cyclic-pseudoketone",
    ),
    pin(
        "1-(piperidin-1-yl)ethan-1-one",
        "N1(CCCCC1)C(C)=O",
        "P-64.1.2.1",
        "hidden-amide-pseudoketone",
    ),
    general(
        "1-acetylpiperidine",
        "N1(CCCCC1)C(C)=O",
        "P-64.1.2.1",
        "hidden-amide-acyl-general",
    ),
    pin(
        "1-silylethan-1-one",
        "[SiH3]C(C)=O",
        "P-64.1.2.1",
        "acyclic-pseudoketone",
    ),
    general("acetylsilane", "[SiH3]C(C)=O", "P-64.1.2.1", "acyl-general"),
    pin(
        "1-phosphanylpropan-1-one",
        "PC(CC)=O",
        "P-64.1.2.1",
        "acyclic-pseudoketone",
    ),
    general(
        "propanoylphosphane",
        "PC(CC)=O",
        "P-64.1.2.1",
        "acyl-general",
    ),
    pin(
        "1-(methoxydisulfaneyl)ethan-1-one",
        "COSSC(C)=O",
        "P-64.1.2.1/P-68.4.2",
        "acyclic-pseudoketone",
    ),
    pin(
        "1-[(methoxysulfanyl)oxy]propan-1-one",
        "COSOC(CC)=O",
        "P-64.1.2.1/P-68.4.2",
        "acyclic-pseudoketone",
    ),
    // P-64.1.2.2: heterones are named as ketones unless a compulsory prefix
    // applies.  The displayed parent-structure alternatives are general names.
    pin(
        "methyl-λ5-phosphanedione",
        "CP(=O)=O",
        "P-64.1.2.2",
        "heterone-suffix",
    ),
    general(
        "methylid(oxo)-λ5-phosphane",
        "CP(=O)=O",
        "P-64.1.2.2",
        "heterone-parent-general",
    ),
    pin(
        "methylsilanone",
        "C[SiH]=O",
        "P-64.1.2.2",
        "heterone-suffix",
    ),
    general(
        "methyl(oxo)silane",
        "C[SiH]=O",
        "P-64.1.2.2",
        "heterone-parent-general",
    ),
    pin(
        "phenylphosphanone",
        "c1ccccc1P=O",
        "P-64.1.2.2",
        "heterone-suffix",
    ),
    // P-64.2.1.1: chalcone is the sole retained ketone PIN and is restricted
    // to the trans/(E) parent.  Its systematic alternatives remain valid.
    pin(
        "chalcone",
        "c1ccccc1/C=C/C(=O)c1ccccc1",
        "P-64.2.1.1",
        "retained-chalcone-pin",
    ),
    general(
        "(2E)-1,3-diphenylprop-2-en-1-one",
        "c1ccccc1/C=C/C(=O)c1ccccc1",
        "P-64.2.1.1",
        "systematic-chalcone-general",
    ),
    pin(
        "2′,4′-dihydroxy-3,3′-dimethoxychalcone",
        "Oc1c(C(/C=C/c2cc(OC)ccc2)=O)c(OC)cc(O)c1",
        "P-64.2.1.1",
        "substituted-retained-chalcone-pin",
    ),
    general(
        "(2E)-1-(2,4-dihydroxy-3-methoxyphenyl)-3-(3-methoxyphenyl)prop-2-en-1-one",
        "Oc1c(C(/C=C/c2cc(OC)ccc2)=O)c(OC)cc(O)c1",
        "P-64.2.1.1",
        "systematic-chalcone-general",
    ),
    pin(
        "4-[(1E)-3-(2,4-dihydroxyphenyl)-3-oxoprop-1-en-1-yl]benzamide",
        "Oc1c(C(/C=C/c2ccc(C(=O)N)cc2)=O)ccc(O)c1",
        "P-64.2.1.1/P-41",
        "senior-benzamide-over-chalcone",
    ),
    // P-64.2.1.2: retained general ketone names map to systematic PINs.
    pin(
        "propan-2-one",
        "CC(=O)C",
        "P-64.2.1.2",
        "systematic-ketone-pin",
    ),
    general("acetone", "CC(=O)C", "P-64.2.1.2", "retained-general"),
    pin("ethenone", "C=C=O", "P-64.2.1.2", "systematic-ketene-pin"),
    general("ketene", "C=C=O", "P-64.2.1.2", "retained-general"),
    pin(
        "1-phenylethan-1-one",
        "c1ccccc1C(=O)C",
        "P-64.2.1.2",
        "systematic-ketone-pin",
    ),
    general(
        "acetophenone",
        "c1ccccc1C(=O)C",
        "P-64.2.1.2",
        "retained-general-no-substitution",
    ),
    pin(
        "cyclohexa-2,5-diene-1,4-dione",
        "O=C1C=CC(=O)C=C1",
        "P-64.2.1.2",
        "systematic-quinone-pin",
    ),
    general(
        "1,4-benzoquinone",
        "O=C1C=CC(=O)C=C1",
        "P-64.2.1.2",
        "retained-quinone-general",
    ),
    pin(
        "naphthalene-1,4-dione",
        "O=C1C=CC(=O)c2ccccc12",
        "P-64.2.1.2",
        "systematic-quinone-pin",
    ),
    general(
        "1,4-naphthoquinone",
        "O=C1C=CC(=O)c2ccccc12",
        "P-64.2.1.2",
        "retained-quinone-general",
    ),
    pin(
        "anthracene-9,10-dione",
        "O=C1c2ccccc2C(=O)c2ccccc12",
        "P-64.2.1.2",
        "systematic-quinone-pin",
    ),
    general(
        "9,10-anthraquinone",
        "O=C1c2ccccc2C(=O)c2ccccc12",
        "P-64.2.1.2",
        "retained-quinone-general",
    ),
    pin(
        "diphenylmethanone",
        "O=C(c1ccccc1)c1ccccc1",
        "P-64.2.1.2",
        "systematic-ketone-pin",
    ),
    general(
        "benzophenone",
        "O=C(c1ccccc1)c1ccccc1",
        "P-64.2.1.2",
        "retained-general-no-substitution",
    ),
    // P-64.2.2.1: acyclic ketones prefer the substitutive `one` suffix.
    // Functional-class ketone names are general names and their two groups
    // are cited as separate words in alphanumerical order.
    general(
        "dimethyl ketone",
        "CC(=O)C",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    general(
        "ethyl methyl ketone",
        "CC(=O)CC",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    pin(
        "heptan-3-one",
        "CCC(=O)CCCC",
        "P-64.2.2.1",
        "acyclic-one-suffix",
    ),
    general(
        "butyl ethyl ketone",
        "CCC(=O)CCCC",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    pin(
        "pentacosane-7,9,17,19-tetrone",
        "CCCCCCC(=O)CC(=O)CCCCCCCC(=O)CC(=O)CCCCCC",
        "P-64.2.2.1",
        "acyclic-multiple-one-suffix",
    ),
    pin(
        "5-methylhexan-2-one",
        "CC(=O)CCC(C)C",
        "P-64.2.2.1",
        "branched-acyclic-one-suffix",
    ),
    general(
        "methyl isobutyl ketone",
        "CC(=O)CCC(C)C",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    pin(
        "1-phenylpropan-2-one",
        "CC(=O)Cc1ccccc1",
        "P-64.2.2.1",
        "substituted-acyclic-one-suffix",
    ),
    general(
        "benzyl methyl ketone",
        "CC(=O)Cc1ccccc1",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    pin(
        "1-(3-chlorophenyl)ethan-1-one",
        "CC(=O)c1cccc(Cl)c1",
        "P-64.2.2.1",
        "substituted-acetophenone-systematic-pin",
    ),
    pin(
        "2-bromo-1-(4-chlorophenyl)ethan-1-one",
        "BrCC(=O)c1ccc(Cl)cc1",
        "P-64.2.2.1",
        "substituted-acetophenone-systematic-pin",
    ),
    general(
        "diphenyl ketone",
        "O=C(c1ccccc1)c1ccccc1",
        "P-64.2.2.1",
        "functional-class-ketone-general",
    ),
    pin(
        "di(naphthalen-2-yl)ethanedione",
        "O=C(c1ccc2ccccc2c1)C(=O)c1ccc2ccccc2c1",
        "P-64.2.2.1",
        "acyclic-dione-suffix",
    ),
    general(
        "di(2-naphthyl)ethanedione",
        "O=C(c1ccc2ccccc2c1)C(=O)c1ccc2ccccc2c1",
        "P-64.2.2.1",
        "functional-class-diketone-general",
    ),
    general(
        "di(2-naphthyl) diketone",
        "O=C(c1ccc2ccccc2c1)C(=O)c1ccc2ccccc2c1",
        "P-64.2.2.1",
        "functional-class-diketone-general",
    ),
    pin(
        "1-(furan-2-yl)-3-(1H-pyrrol-2-yl)propane-1,2,3-trione",
        "o1cccc1C(=O)C(=O)C(=O)c1cc[nH]c1",
        "P-64.2.2.1",
        "acyclic-trione-suffix",
    ),
    general(
        "1-(2-furyl)-3-(pyrrol-2-yl)propanetrione",
        "o1cccc1C(=O)C(=O)C(=O)c1cc[nH]c1",
        "P-64.2.2.1",
        "functional-class-triketone-general",
    ),
    general(
        "2-furyl pyrrol-2-yl triketone",
        "o1cccc1C(=O)C(=O)C(=O)c1cc[nH]c1",
        "P-64.2.2.1",
        "functional-class-triketone-general",
    ),
    // P-64.2.2.2.1-.2: cyclic ketones use the `one` suffix.  A mancude
    // parent that lacks a suffix-bearing saturated site receives the
    // indicated-hydrogen operation before the suffix is attached.
    pin(
        "cyclopentanone",
        "O=C1CCCC1",
        "P-64.2.2.2.1",
        "alicyclic-one-suffix",
    ),
    pin(
        "bicyclo[3.2.1]octan-2-one",
        "O=C1C2CCCC1CC2",
        "P-64.2.2.2.1",
        "bicyclic-one-suffix",
    ),
    pin(
        "spiro[4.5]decane-1,7-dione",
        "O=C1CCCC12CCC(=O)CC2",
        "P-64.2.2.2.1",
        "spiro-dione-suffix",
    ),
    pin(
        "piperidin-4-one",
        "N1CCC(=O)CC1",
        "P-64.2.2.2.1",
        "heterocyclic-one-suffix",
    ),
    pin(
        "4H-pyran-4-one",
        "O1C=CC(=O)C=C1",
        "P-64.2.2.2.2",
        "added-indicated-hydrogen",
    ),
    general(
        "pyran-4-one",
        "O1C=CC(=O)C=C1",
        "P-64.2.2.2.2",
        "unindicated-hydrogen-general",
    ),
    pin(
        "1H-inden-1-one",
        "O=C1C=CC2=CC=CC=C12",
        "P-64.2.2.2.2",
        "added-indicated-hydrogen",
    ),
    general(
        "inden-1-one",
        "O=C1C=CC2=CC=CC=C12",
        "P-64.2.2.2.2",
        "unindicated-hydrogen-general",
    ),
    pin(
        "naphthalen-1(2H)-one",
        "O=C1Cc2ccccc2C=C1",
        "P-64.2.2.2.2",
        "added-indicated-hydrogen",
    ),
    general(
        "1,2-dihydronaphthalen-1-one",
        "O=C1Cc2ccccc2C=C1",
        "P-64.2.2.2.2",
        "hydro-prefix-general",
    ),
    pin(
        "pyrene-1,3,6,8(2H,7H)-tetrone",
        "C1(CC(C2=CC=C3C(CC(C4=CC=C1C2=C34)=O)=O)=O)=O",
        "P-64.2.2.2.2/P-58.2",
        "multiple-added-indicated-hydrogen",
    ),
    general(
        "1,2,3,6,7,8-hexahydropyrene-1,3,6,8-tetrone",
        "C1(CC(C2=CC=C3C(CC(C4=CC=C1C2=C34)=O)=O)=O)=O",
        "P-64.2.2.2.2/P-58.2",
        "hydro-prefix-general",
    ),
    // P-64.2.2.2.3: quinones are systematic diones in preferred names.
    pin(
        "cyclohexa-3,5-diene-1,2-dione",
        "O=C1C(=O)C=CC=C1",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    pin(
        "2-chlorocyclohexa-2,5-diene-1,4-dione",
        "O=C1C(Cl)=CC(=O)C=C1",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    general(
        "2-chloro-1,4-benzoquinone",
        "O=C1C(Cl)=CC(=O)C=C1",
        "P-64.2.2.2.3",
        "retained-quinone-general",
    ),
    pin(
        "naphthalene-1,2-dione",
        "O=C1C(=O)C=CC2=CC=CC=C12",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    general(
        "1,2-naphthoquinone",
        "O=C1C(=O)C=CC2=CC=CC=C12",
        "P-64.2.2.2.3",
        "retained-quinone-general",
    ),
    pin(
        "2-chloro-3-(pyrrolidin-1-yl)naphthalene-1,4-dione",
        "O=C1C(Cl)=C(N2CCCC2)C(=O)c2ccccc12",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    general(
        "2-chloro-3-(pyrrolidin-1-yl)-1,4-naphthoquinone",
        "O=C1C(Cl)=C(N2CCCC2)C(=O)c2ccccc12",
        "P-64.2.2.2.3",
        "retained-quinone-general",
    ),
    pin(
        "anthracene-1,2-dione",
        "O=C1C(=O)C=CC2=CC3=CC=CC=C3C=C12",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    general(
        "1,2-anthraquinone",
        "O=C1C(=O)C=CC2=CC3=CC=CC=C3C=C12",
        "P-64.2.2.2.3",
        "retained-quinone-general",
    ),
    pin(
        "2-methylanthracene-9,10-dione",
        "O=C1c2cc(C)ccc2C(=O)c2ccccc12",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    general(
        "2-methyl-9,10-anthraquinone",
        "O=C1c2cc(C)ccc2C(=O)c2ccccc12",
        "P-64.2.2.2.3",
        "retained-quinone-general",
    ),
    pin(
        "quinoline-5,8-dione",
        "O=C1C=CC(=O)c2ncccc12",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    pin(
        "chrysene-6,12-dione",
        "C1=CC=CC=2C3=CC(C4=CC=CC=C4C3=CC(C12)=O)=O",
        "P-64.2.2.2.3",
        "systematic-quinone-pin",
    ),
    // P-64.2.2.3: lowest-locant priorities are applied after the suffix
    // group is fixed, including indicated hydrogen and senior acid suffixes.
    pin(
        "2,3-dihydro-1H-inden-1-one",
        "O=C1CCc2ccccc12",
        "P-64.2.2.3/P-58.2",
        "numbering-and-hydro-operation",
    ),
    general(
        "indan-1-one",
        "O=C1CCc2ccccc12",
        "P-64.2.2.3",
        "traditional-parent-general",
    ),
    pin(
        "1-selenacyclotridecan-3-one",
        "[Se]1CC(=O)CCCCCCCCCC1",
        "P-64.2.2.3",
        "heterocycle-numbering",
    ),
    pin(
        "2,4,6,8-tetrasilaundecan-10-one",
        "C[SiH2]C[SiH2]C[SiH2]C[SiH2]CC(=O)C",
        "P-64.2.2.3",
        "replacement-parent-numbering",
    ),
    pin(
        "but-3-en-2-one",
        "CC(=O)C=C",
        "P-64.2.2.3",
        "one-before-unsaturation-locants",
    ),
    pin(
        "pent-3-yn-2-one",
        "CC(=O)C#CC",
        "P-64.2.2.3",
        "one-before-unsaturation-locants",
    ),
    pin(
        "pent-1-en-4-yn-3-one",
        "C=CC(=O)C#C",
        "P-64.2.2.3",
        "en-before-yn-tie-break",
    ),
    pin(
        "3-methylidenehexan-2-one",
        "CC(=O)C(=C)CCC",
        "P-64.2.2.3",
        "suffix-before-prefix-locants",
    ),
    // P-64.2.2.3, PDF p. 557: the suffix carbonyl receives locant 2 on
    // the P-26 phane parent, and the remaining double bond is cited as
    // (11Z).  This graph is constructed from the implemented P-26 parent
    // because ordinary SMILES cannot preserve the book's phane locants.
    pin(
        "(11Z)-1,4,7,10(2,5)-tetrafuranacyclododecaphan-11-en-2-one",
        "",
        "P-64.2.2.3/P-26/P-9",
        "phane-suffix-and-stereo-numbering",
    ),
    pin(
        "3,4,4a,9,9a,10-hexahydroanthracene-1,2-dione",
        "C1(C(CCC2CC3=CC=CC=C3CC12)=O)=O",
        "P-64.2.2.3/P-58.2",
        "hydro-operation-numbering",
    ),
    general(
        "3,4,4a,9,9a,10-hexahydro-1,2-anthraquinone",
        "C1(C(CCC2CC3=CC=CC=C3CC12)=O)=O",
        "P-64.2.2.3",
        "retained-quinone-general",
    ),
    general(
        "1,2,3,4,4a,9,9a,10-octahydroanthracene-1,2-dione",
        "C1(C(CCC2CC3=CC=CC=C3CC12)=O)=O",
        "P-64.2.2.3/P-58.2",
        "hydro-prefix-general",
    ),
    pin(
        "3,4-dihydronaphthalen-1(2H)-one",
        "O=C1CCCc2ccccc12",
        "P-64.2.2.3/P-58.2",
        "hydro-operation-numbering",
    ),
    general(
        "1,2,3,4-tetrahydronaphthalen-1-one",
        "O=C1CCCc2ccccc12",
        "P-64.2.2.3/P-58.2",
        "hydro-prefix-general",
    ),
    pin(
        "4-oxo-1,2,3,4-tetrahydronaphthalene-1-carboxylic acid",
        "O=C1CCC(C(=O)O)c2ccccc12",
        "P-64.2.2.3/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "5-oxo-1,3,4,5-tetrahydronaphthalene-4a(2H)-carboxylic acid",
        "O=C1C2(CCCCC2=CC=C1)C(=O)O",
        "P-64.2.2.3/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "5-oxo-2,5-dihydrofuran-2-carboxylic acid",
        "O=C1C=CC(O1)C(=O)O",
        "P-64.2.2.3/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "5-oxo-4,5-dihydrofuran-2-carboxylic acid",
        "O=C1CC=C(O1)C(=O)O",
        "P-64.2.2.3/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    // P-64.2.2.4: ketene is a general class name; systematic ketone
    // principles give the preferred names of substituted derivatives.
    pin(
        "2-butylhex-1-en-1-one",
        "CCCCC(CCCC)=C=O",
        "P-64.2.2.4",
        "systematic-ketene-derivative",
    ),
    pin(
        "cyclohexylidenemethanone",
        "O=C=C1CCCCC1",
        "P-64.2.2.4",
        "systematic-ketene-derivative",
    ),
    pin(
        "dibromoethenone",
        "BrC(Br)=C=O",
        "P-64.2.2.4",
        "compulsory-prefix-ketene-derivative",
    ),
    general(
        "dibromoketene",
        "BrC(Br)=C=O",
        "P-64.2.2.4",
        "retained-ketene-general",
    ),
    // P-64.3.1: cyclic anhydrides, esters, and amides are treated as
    // pseudoketones and receive preferred suffix names.
    pin(
        "azepan-2-one",
        "O=C1NCCCCC1",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    general(
        "hexano-6-lactam",
        "O=C1NCCCCC1",
        "P-64.3.1/P-66.1.5.1",
        "lactam-general",
    ),
    pin(
        "imidazolidine-2,4-dione",
        "O=C1NC(=O)NC1",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    pin(
        "1,2-dihydro-3H-indol-3-one",
        "O=C1CNc2ccccc12",
        "P-64.3.1/P-58.2",
        "cyclic-pseudoketone-suffix",
    ),
    pin(
        "1,3-diazinane-2,4,6-trione",
        "O=C1NC(=O)CC(=O)N1",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    general(
        "pyrimidine-2,4,6(1H,3H,5H)-trione",
        "O=C1NC(=O)CC(=O)N1",
        "P-64.3.1",
        "mancude-hydrogen-general",
    ),
    pin(
        "1,3,5-triazinane-2,4,6-trione",
        "O=C1NC(=O)NC(=O)N1",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    general(
        "1,3,5-triazine-2,4,6(1H,3H,5H)-trione",
        "O=C1NC(=O)NC(=O)N1",
        "P-64.3.1",
        "mancude-hydrogen-general",
    ),
    pin(
        "2′H,5H-[2,3′-bifuranylidene]-2′,5-dione",
        "O1C(C=CC1=O)=C1C(OC=C1)=O",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    pin(
        "2′H,4′H-[2,3′-bipyranylidene]-2′,5(6H)-dione",
        "O1C(C=CC(C1)=O)=C1C(OC=CC1)=O",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    pin(
        "2′H,4′H-[2,3′-bipyranylidene]-4′,6(5H)-dione",
        "O1C(C=CCC1=O)=C1COC=CC1=O",
        "P-64.3.1",
        "cyclic-pseudoketone-suffix",
    ),
    // P-64.3.2 and P-64.5.2: acyclic pseudoketones likewise prefer the
    // suffix route; acyl descriptions of hidden amides are general only.
    pin(
        "1-(piperidin-1-yl)propan-1-one",
        "CCC(=O)N1CCCCC1",
        "P-64.3.2",
        "acyclic-pseudoketone-suffix",
    ),
    general(
        "1-propanoylpiperidine",
        "CCC(=O)N1CCCCC1",
        "P-64.3.2/P-64.5.2.1",
        "hidden-amide-acyl-general",
    ),
    general(
        "1-propionylpiperidine",
        "CCC(=O)N1CCCCC1",
        "P-64.5.2.1",
        "retained-hidden-amide-acyl-general",
    ),
    general(
        "1-(1-oxopropyl)piperidine",
        "CCC(=O)N1CCCCC1",
        "P-64.3.2",
        "hidden-amide-acyl-general",
    ),
    pin(
        "1-(3,4-dihydroquinolin-1(2H)-yl)ethan-1-one",
        "CC(=O)N1CCCc2ccccc12",
        "P-64.3.2/P-64.5.2.1",
        "acyclic-hidden-amide-suffix",
    ),
    general(
        "1-acetyl-1,2,3,4-tetrahydroquinoline",
        "CC(=O)N1CCCc2ccccc12",
        "P-64.3.2/P-64.5.2.1",
        "hidden-amide-acyl-general",
    ),
    pin(
        "1-[(methylsulfanyl)peroxy]propan-1-one",
        "CCC(=O)OOSC",
        "P-64.3.2/P-68.4.2.1",
        "acyclic-pseudoketone-suffix",
    ),
    pin(
        "1-(trimethylsilyl)ethan-1-one",
        "CC(=O)[Si](C)(C)C",
        "P-64.3.2",
        "acyclic-pseudoketone-suffix",
    ),
    general(
        "acetyltri(methyl)silane",
        "CC(=O)[Si](C)(C)C",
        "P-64.3.2",
        "acyl-general",
    ),
    pin(
        "3-(2-oxopropyl)piperidin-2-one",
        "O=C(CC1C(NCCC1)=O)C",
        "P-64.5.2.1/P-52.2.8",
        "ring-preferred-with-oxo-prefix",
    ),
    general(
        "3-acetylpiperidin-2-one",
        "O=C(CC1C(NCCC1)=O)C",
        "P-64.5.2.1",
        "acyl-prefix-general",
    ),
    general(
        "1-(2-oxopiperidin-3-yl)propan-2-one",
        "O=C(CC1C(NCCC1)=O)C",
        "P-64.5.2.1",
        "chain-parent-general",
    ),
    pin(
        "3-propanoylphosphepan-2-one",
        "CCC(=O)C1C(=O)PCCCC1",
        "P-64.5.2.1",
        "acyl-prefix-on-cyclic-pseudoketone",
    ),
    general(
        "3-propionylphosphepan-2-one",
        "CCC(=O)C1C(=O)PCCCC1",
        "P-64.5.2.1",
        "retained-acyl-prefix-general",
    ),
    pin(
        "5-oxooxolane-2-carboxylic acid",
        "O=C1CCC(O1)C(=O)O",
        "P-64.5.2.1/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "1-phosphanylbutan-1-one",
        "CCCC(=O)P",
        "P-64.5.2.2",
        "acyclic-pseudoketone-suffix",
    ),
    general(
        "butanoylphosphane",
        "CCCC(=O)P",
        "P-64.5.2.2",
        "acyl-general",
    ),
    pin(
        "4-oxo-4-silylbutanoic acid",
        "[SiH3]C(=O)CCC(=O)O",
        "P-64.5.2.2/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    general(
        "3-(silanecarbonyl)propanoic acid",
        "[SiH3]C(=O)CCC(=O)O",
        "P-64.5.2.2",
        "acyl-prefix-general",
    ),
    general(
        "3-(silylcarbonyl)propanoic acid",
        "[SiH3]C(=O)CCC(=O)O",
        "P-64.5.2.2",
        "acyl-prefix-general",
    ),
    // P-64.4: heterones prefer a ketone-like `one` suffix.  Oxide class
    // names and parent-structure alternatives shown by the source are general.
    pin("phosphanone", "[PH]=O", "P-64.4.1", "heterone-one-suffix"),
    general(
        "phosphane oxide",
        "[PH]=O",
        "P-64.4.1",
        "heterone-oxide-general",
    ),
    general(
        "phosphine oxide",
        "[PH]=O",
        "P-64.4.1",
        "heterone-oxide-general",
    ),
    pin(
        "dimethylsilanone",
        "C[Si](=O)C",
        "P-64.4.1",
        "heterone-one-suffix",
    ),
    pin(
        "triphenyl-λ5-phosphanone",
        "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-64.4.1/P-74.2.1.4",
        "heterone-one-suffix",
    ),
    general(
        "triphenylphosphane oxide",
        "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-64.4.1",
        "heterone-oxide-general",
    ),
    general(
        "triphenylphosphine oxide",
        "O=P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "P-64.4.1",
        "heterone-oxide-general",
    ),
    pin(
        "1-methyl-2-phenyl-1λ6,2λ6-disulfane-1,1,2,2-tetrone",
        "CS(=O)(=O)S(=O)(=O)c1ccccc1",
        "P-64.4.1",
        "heterone-multiple-one-suffix",
    ),
    general(
        "methyl phenyl disulfone",
        "CS(=O)(=O)S(=O)(=O)c1ccccc1",
        "P-64.4.1",
        "heterone-functional-class-general",
    ),
    pin(
        "propylidene-λ4-sulfanone",
        "CCC=S=O",
        "P-64.4.2",
        "lambda-sulfanone-pin",
    ),
    general(
        "propanethial oxide",
        "CCC=S=O",
        "P-64.4.2",
        "thial-oxide-general",
    ),
    general(
        "1-(oxosulfanylidene)propane",
        "CCC=S=O",
        "P-64.4.2",
        "parent-structure-general",
    ),
    pin(
        "1H-1λ4-thiophen-1-one",
        "O=S1C=CC=C1",
        "P-64.4.2",
        "ring-lambda-one-suffix",
    ),
    general(
        "thiophene oxide",
        "O=S1C=CC=C1",
        "P-64.4.2",
        "ring-oxide-general",
    ),
    general(
        "1-oxo-1H-1λ4-thiophene",
        "O=S1C=CC=C1",
        "P-64.4.2",
        "parent-structure-general",
    ),
    pin(
        "5H-λ6-thianthrene-5,5-dione",
        "O=S1(=O)c2ccccc2Sc2ccccc12",
        "P-64.4.2",
        "ring-lambda-dione-suffix",
    ),
    general(
        "thianthrene 5,5-dioxide",
        "O=S1(=O)c2ccccc2Sc2ccccc12",
        "P-64.4.2",
        "ring-oxide-general",
    ),
    general(
        "5,5-dioxo-5H-5λ6-thianthrene",
        "O=S1(=O)c2ccccc2Sc2ccccc12",
        "P-64.4.2",
        "parent-structure-general",
    ),
    // P-64.5.1: when not all carbonyl groups can be suffixes, or a senior
    // characteristic group is present, use `oxo` or the appropriate acyl
    // prefix.  The source's ring/chain preference controls the parent.
    pin(
        "2-(2-oxopropyl)cyclohexan-1-one",
        "O=C(CC1C(=O)CCCC1)C",
        "P-64.5.1/P-52.2.8",
        "ring-parent-with-oxo-prefix",
    ),
    general(
        "2-acetonylcyclohexan-1-one",
        "O=C(CC1C(=O)CCCC1)C",
        "P-64.5.1",
        "retained-acetonyl-general",
    ),
    general(
        "1-(2-oxocyclohexyl)propan-2-one",
        "O=C(CC1C(=O)CCCC1)C",
        "P-64.5.1",
        "chain-parent-general",
    ),
    pin(
        "5-acetylnonane-4,6-dione",
        "CCCC(=O)C(C(=O)C)C(=O)CCC",
        "P-64.5.1",
        "acyl-prefix-for-excess-carbonyl",
    ),
    pin(
        "3-oxobutanoic acid",
        "CC(=O)CC(=O)O",
        "P-64.5.1/P-64.7.1/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "9,10-dioxo-9,10-dihydroanthracene-2-carboxylic acid",
        "O=C1c2ccccc2C(=O)c2ccc(C(=O)O)cc12",
        "P-64.5.1/P-41",
        "senior-acid-with-oxo-prefix",
    ),
    pin(
        "4,4′-carbonyldibenzoic acid",
        "O=C(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1",
        "P-64.5.1",
        "multiplicative-carbonyl-prefix",
    ),
    general(
        "4,4′-(oxomethylene)dibenzoic acid",
        "O=C(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1",
        "P-64.5.1",
        "multiplicative-oxo-general",
    ),
    general(
        "4-(4-carboxybenzoyl)benzoic acid",
        "O=C(c1ccc(C(=O)O)cc1)c1ccc(C(=O)O)cc1",
        "P-64.5.1",
        "substitutive-benzoyl-general",
    ),
    // P-64.6.1: chalcogen analogues use `thione`, `selone`, and `tellone`
    // suffixes.  Preferred prefix forms are sulfanylidene, selanylidene, and
    // tellanylidene; thioxo/selenoxo/telluroxo are general alternatives.
    pin("butane-2-thione", "CC(=S)CC", "P-64.6.1", "thione-suffix"),
    pin(
        "hexane-3-selone",
        "CCC(=[Se])CCC",
        "P-64.6.1",
        "selone-suffix",
    ),
    pin(
        "pentane-2,4-dithione",
        "CC(=S)CC(=S)C",
        "P-64.6.1",
        "multiple-thione-suffix",
    ),
    pin("propane-2-thione", "CC(=S)C", "P-64.6.1", "thione-suffix"),
    pin(
        "3-(ethanethioyl)pentane-2,4-dithione",
        "CC(=S)C(C(=S)C)C(=S)C",
        "P-64.6.1",
        "thioacyl-prefix-for-excess-group",
    ),
    general(
        "3-(thioacetyl)pentane-2,4-dithione",
        "CC(=S)C(C(=S)C)C(=S)C",
        "P-64.6.1",
        "retained-thioacyl-general",
    ),
    general(
        "3-(1-sulfanylideneethyl)pentane-2,4-dithione",
        "CC(=S)C(C(=S)C)C(=S)C",
        "P-64.6.1",
        "sulfanylidene-prefix-general",
    ),
    pin(
        "4-(propaneselenoyl)heptane-2,6-dithione",
        "CC(=S)CC(C(=[Se])CC)CC(=S)C",
        "P-64.6.1",
        "selenoacyl-prefix-for-excess-group",
    ),
    general(
        "4-(1-selanylidenepropyl)heptane-2,6-dithione",
        "CC(=S)CC(C(=[Se])CC)CC(=S)C",
        "P-64.6.1",
        "selanylidene-prefix-general",
    ),
    pin(
        "anthracene-1,9,10(2H)-trithione",
        "C1(CC=CC=2C(C3=CC=CC=C3C(C12)=S)=S)=S",
        "P-64.6.1",
        "cyclic-multiple-thione-suffix",
    ),
    pin(
        "di(1H-imidazol-1-yl)methanethione",
        "N1(C=NC=C1)C(=S)N1C=NC=C1",
        "P-64.6.1",
        "pseudoketone-thione-suffix",
    ),
    pin(
        "1,3-thiazolidine-2,4-dithione",
        "S=C1NC(=S)CS1",
        "P-64.6.1",
        "cyclic-pseudoketone-thione-suffix",
    ),
    pin(
        "azepane-2-thione",
        "S=C1NCCCCC1",
        "P-64.6.1",
        "cyclic-pseudoketone-thione-suffix",
    ),
    pin(
        "3-sulfanylidenebutanoic acid",
        "CC(=S)CC(=O)O",
        "P-64.6.1/P-41",
        "preferred-sulfanylidene-prefix",
    ),
    general(
        "3-thioxobutanoic acid",
        "CC(=S)CC(=O)O",
        "P-64.6.1/P-33.2",
        "functional-replacement-prefix-general",
    ),
    pin(
        "4-(3-selanylidenebutyl)benzoic acid",
        "[Se]=C(C)CCc1ccc(C(=O)O)cc1",
        "P-64.6.1/P-41",
        "preferred-selanylidene-prefix",
    ),
    general(
        "4-(3-selenoxobutyl)benzoic acid",
        "[Se]=C(C)CCc1ccc(C(=O)O)cc1",
        "P-64.6.1/P-33.2",
        "functional-replacement-prefix-general",
    ),
    // P-64.6.2: suffix seniority is O > S > Se > Te.
    pin(
        "4-sulfanylidenepentan-2-one",
        "CC(=O)CC(=S)C",
        "P-64.6.2",
        "oxo-suffix-before-thione",
    ),
    general(
        "4-thioxopentan-2-one",
        "CC(=O)CC(=S)C",
        "P-64.6.2/P-33.2",
        "functional-replacement-prefix-general",
    ),
    pin(
        "2-sulfanylidene-1,3-thiazolidin-4-one",
        "S=C1NCC(=O)S1",
        "P-64.6.2",
        "oxo-suffix-before-thione",
    ),
    general(
        "2-thioxo-1,3-thiazolidin-4-one",
        "S=C1NCC(=O)S1",
        "P-64.6.2/P-33.2",
        "functional-replacement-prefix-general",
    ),
    pin(
        "1,1′-carbonothioyldi(pyridin-2(1H)-one)",
        "C(=S)(N1C(C=CC=C1)=O)N1C(C=CC=C1)=O",
        "P-64.6.2",
        "oxo-suffix-before-carbonothioyl",
    ),
    general(
        "1,1′-thiocarbonyldi(pyridin-2(1H)-one)",
        "C(=S)(N1C(C=CC=C1)=O)N1C(C=CC=C1)=O",
        "P-64.6.2",
        "functional-replacement-prefix-general",
    ),
    // P-64.7.1: ketones, pseudoketones, and heterones (O > S > Se > Te)
    // are senior to hydroxy/chalcogenol, amine, and imine functions.  A
    // still-senior characteristic group instead forces the carbonyl prefix.
    pin(
        "2,6-dihydroxy-3,5-dimethylideneheptan-4-one",
        "CC(O)C(=C)C(=O)C(=C)C(O)C",
        "P-64.7.1/P-41",
        "ketone-senior-to-hydroxy",
    ),
    pin(
        "6-hydroxy-8-methyl-8-azabicyclo[3.2.1]octan-3-one",
        "OC1C2CC(=O)CC(C1)N2C",
        "P-64.7.1",
        "pseudoketone-senior-to-hydroxy",
    ),
    general(
        "6-hydroxy-8-methyltropan-3-one",
        "OC1C2CC(=O)CC(C1)N2C",
        "P-64.7.1",
        "retained-parent-general",
    ),
    pin(
        "1-hydroxy-1H-pyrrole-2,5-dione",
        "ON1C(=O)C=CC1=O",
        "P-64.7.1",
        "pseudoketone-senior-to-hydroxy",
    ),
    pin(
        "3-aminoazepan-2-one",
        "NC1C(=O)NCCCC1",
        "P-64.7.1",
        "pseudoketone-senior-to-amine",
    ),
    pin(
        "3-imino-2,3-dihydro-1H-isoindol-1-one",
        "N=C1NC(=O)c2ccccc12",
        "P-64.7.1",
        "pseudoketone-senior-to-imine",
    ),
    pin(
        "3-methyl-4-(morpholin-4-yl)-2,2-diphenyl-1-(pyrrolidin-1-yl)butan-1-one",
        "CC(CN1CCOCC1)C(C(=O)N1CCCC1)(c1ccccc1)c1ccccc1",
        "P-64.7.1",
        "hidden-amide-pseudoketone-seniority",
    ),
    pin(
        "1-[4-(3,4-dihydroisoquinoline-2(1H)-carbonyl)piperidin-1-yl]-2,2,3,3,4,4,5,5,6,6,7,7,8,8,8-pentadecafluorooctan-1-one",
        "N1(CCCc2ccccc12)C(=O)C1CCN(C(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F)CC1",
        "P-64.7.1/P-14.3.4.5",
        "required-fluoro-locants",
    ),
    pin(
        "2,5-dichloro-3,6-dihydroxycyclohexa-2,5-diene-1,4-dione",
        "O=C1C(Cl)=C(O)C(=O)C(Cl)=C1O",
        "P-64.7.1",
        "quinone-senior-to-hydroxy",
    ),
    general(
        "2,5-dichloro-3,6-dihydroxy-1,4-benzoquinone",
        "O=C1C(Cl)=C(O)C(=O)C(Cl)=C1O",
        "P-64.7.1",
        "retained-quinone-general",
    ),
    pin(
        "1,8-dihydroxy-3-methylanthracene-9,10-dione",
        "O=C1c2c(O)cc(C)cc2C(=O)c2cccc(O)c12",
        "P-64.7.1",
        "quinone-senior-to-hydroxy",
    ),
    general(
        "1,8-dihydroxy-3-methyl-9,10-anthraquinone",
        "O=C1c2c(O)cc(C)cc2C(=O)c2cccc(O)c12",
        "P-64.7.1",
        "retained-quinone-general",
    ),
    // P-64.7.2: ketones and pseudoketones have equal class seniority; the
    // maximum number of carbonyls and chain/ring or heterocycle seniority
    // break the tie.
    pin(
        "1,2-bis(4-oxocyclohexyl)-1λ6,2λ6-disulfane-1,1,2,2-tetrone",
        "O=C1CCC(S(=O)(=O)S(=O)(=O)C2CCC(=O)CC2)CC1",
        "P-64.7.2/P-44.1.1",
        "maximum-carbonyl-count-seniority",
    ),
    pin(
        "4-(4-oxocyclohexyl)oxolan-2-one",
        "O=C1OCCC1C1CCC(=O)CC1",
        "P-64.7.2/P-44.2.1",
        "heterocycle-seniority",
    ),
    // P-64.7.3: when one carbonyl oxygen is replaced by a heavier chalcogen,
    // the suffix order is O > S > Se > Te.
    pin(
        "1-[3-(2-sulfanylidenebutyl)cyclohexyl]butan-2-one",
        "S=C(CC)CC1CC(CCC1)CC(=O)CC",
        "P-64.7.3",
        "oxo-suffix-before-thione",
    ),
    general(
        "1-[3-(2-thioxobutyl)cyclohexyl]butan-2-one",
        "S=C(CC)CC1CC(CCC1)CC(=O)CC",
        "P-64.7.3/P-33.2",
        "functional-replacement-prefix-general",
    ),
    // P-64.8: acyloins are alpha-hydroxy ketones; preferred names are
    // ordinary substituted ketone names, not names ending in `oin`.
    pin(
        "3-hydroxybutan-2-one",
        "CC(=O)C(O)C",
        "P-64.8/P-41",
        "acyloin-as-hydroxyketone",
    ),
    pin(
        "2-hydroxy-1,2-diphenylethan-1-one",
        "O=C(c1ccccc1)C(O)c1ccccc1",
        "P-64.8/P-41",
        "acyloin-as-hydroxyketone",
    ),
    pin(
        "1,2-di(furan-2-yl)-2-hydroxyethan-1-one",
        "O=C(c1ccco1)C(O)c1ccco1",
        "P-64.8/P-41",
        "acyloin-as-hydroxyketone",
    ),
    general(
        "1,2-di(2-furyl)-2-hydroxyethan-1-one",
        "O=C(c1ccco1)C(O)c1ccco1",
        "P-64.8/P-41",
        "retained-furyl-substituent-general",
    ),
    // P-64.2.1.3: the source supplies systematic replacements for the old
    // trivial names; those replacements are themselves public PIN examples.
    pin(
        "acenaphthylene-1,2-dione",
        "O=C1C(=O)c2cccc3cccc1c23",
        "P-64.2.1.3",
        "obsolete-trivial-name-replacement",
    ),
    pin(
        "pyrrolidin-2-one",
        "O=C1NCCC1",
        "P-64.2.1.3/P-64.3.1",
        "obsolete-trivial-name-replacement-and-cyclic-pseudoketone-suffix",
    ),
    pin(
        "diphenylethanedione",
        "O=C(c1ccccc1)C(=O)c1ccccc1",
        "P-64.2.1.3",
        "obsolete-trivial-name-replacement",
    ),
    pin(
        "butane-2,3-dione",
        "CC(=O)C(=O)C",
        "P-64.2.1.3",
        "obsolete-trivial-name-replacement",
    ),
    pin(
        "1-phenylpropan-1-one",
        "CCC(=O)c1ccccc1",
        "P-64.2.1.3",
        "obsolete-trivial-name-replacement",
    ),
];

const REJECTED_NAMES: &[&str] = &[
    // P-64.1.2.2 prints this as an unqualified parent-structure alternative,
    // but the later, element-specific P-68.3.2.3.1 example explicitly marks
    // it `[not oxo(phenyl)phosphane]`.  The specific later rule controls.
    "oxo(phenyl)phosphane",
    "phosphomethane",
    "phosphorosobenzene",
    "2′,4′-dihydroxychalcone-4-carboxamide",
    "benzoquinone",
    "naphthoquinone",
    "anthraquinone",
    "1,1′-carbonyldibenzene",
    "methyl ethyl ketone",
    "isopentyl methyl ketone",
    "3′-chloroacetophenone",
    "2-bromo-4′-chloroacetophenone",
    "2-bromo-4-chloroacetophenone",
    "1,2-benzoquinone",
    "o-benzoquinone",
    "2-chloro-p-benzoquinone",
    "quinoline-5,8-quinone",
    "chrysene-6,12-quinone",
    "dibutylketene",
    "2-pyrrolidone",
    "1,2-dihydroquinolin-2-one",
    "1,2-dihydroisoquinolin-1-one",
    "1H-indol-3(2H)-one",
    "5-(1-oxoethyl)nonane-4,6-dione",
    "acetylacetic acid",
    "9,10-anthraquinone-2-carboxylic acid",
    "acetonylidene",
    "acetonylidyne",
    // P-64.6.1: retained-name functional replacement is not used for the PIN.
    "thioacetone",
    "4-(2-oxooxolan-4-yl)cyclohexanone",
    "acetoin",
    "acenaphthoquinone",
    "isoquinolone",
    "quinolone",
    "pyrrolidone",
    "benzil",
    "biacetyl",
    "propiophenone",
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

pub(crate) fn p64_rejected_name(name: &str) -> bool {
    // P-64.8: class names ending in `oin` are not recommended for
    // alpha-hydroxy ketones; require the substitutive ketone name instead.
    name.ends_with("oin") || REJECTED_NAMES.contains(&name)
}

// P-12.4/P-14.3/P-64.3.1: source spelling and selected output
// properties stay independent on the retained-parent operation path.
pub(crate) fn fused_carbonyl_source_designation(name:&str)->Option<Option<super::general::NameDesignation>> {fused_carbonyl::designation(name)}

pub(crate) fn p64_source_section_for_name(name: &str, kind: NameKind) -> Option<&'static str> {
    if kind!=NameKind::Retained {if let Some(section)=fused_carbonyl::source_section(name){return Some(section);}}
    SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .map(|source| source.section)
}

pub(crate) fn name_p64_preferred(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Preferred)
}

pub(crate) fn name_p64_systematic(graph: &ChemicalGraphV1) -> Result<NamingResult, NamingFailure> {
    name_with_kind(graph, NameKind::Systematic)
}

fn name_with_kind(graph: &ChemicalGraphV1, kind: NameKind) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(result)=fused_carbonyl::name(graph)? {return Ok(result);}
    // P-64.3.1/P-65.7.7.1: actual cyclic suffix/child ownership is
    // shared with the public plan, including historical direct consumers.
    if let Some(plan)=super::ester_owner::plan_cyclic(graph)? {return plan.render(kind);}
    for source in SOURCE_NAMES.iter().filter(|source| source.kind == kind) {
        if graph
            .is_isomorphic_to(&source_graph(source)?)
            .map_err(invalid)?
        {
            return Ok(result(source));
        }
    }
    Err(unsupported(
        "graph is outside the implemented direct-source P-64 table",
    ))
}

// P-12.4/P-64.2: this source vocabulary provides real structure and
// exact-form metadata without asking the graph-to-name selector for admission.
pub(crate) fn parse_p64_source_form(
    name: &str,
    kind: NameKind,
) -> Result<(ChemicalGraphV1, NamingResult), NamingFailure> {
    if p64_rejected_name(name) {
        return Err(NamingFailure::InvalidInput {
            message: format!("{name} is explicitly displaced by P-64"),
        });
    }
    if kind!=NameKind::Retained {if let Some(parsed)=fused_carbonyl::parse(name)? {return Ok(parsed);}}
    // P-12.4/P-64.3.1: interpret source positions once in the owner
    // grammar; exact source permission is independent of its selected output.
    if let Some(source)=super::ester_owner::analyze_source(name)?
        &&matches!(source.construction,Some(super::ester_owner::EsterOwnerConstruction::Cyclic(_))) {
        if !source.designation.is_some_and(|d|d.satisfies(kind)) {
            return Err(unsupported("cyclic pseudoketone source lacks requested qualification"));
        }
        let mut named=source.selected?;
        named.name=name.into();
        named.kind=if source.designation.is_some_and(|d|d.satisfies(NameKind::Preferred)) {NameKind::Preferred}else{NameKind::Systematic};
        return Ok((source.graph,named));
    }
    let source = SOURCE_NAMES
        .iter()
        .find(|source| source.name == name && source.kind == kind)
        .ok_or_else(|| unsupported("name is not in the implemented direct-source P-64 table"))?;
    let graph = source_graph(source)?;
    Ok((graph, result(source)))
}

pub(crate) fn parse_p64(name: &str, kind: NameKind) -> Result<P64ParseResult, NamingFailure> {
    let (graph, _) = parse_p64_source_form(name, kind)?;
    // The remaining legacy canonical selector is still separate migration work.
    let named = name_with_kind(&graph, kind)?;
    Ok(P64ParseResult {
        graph,
        canonical_name: named.name,
        decisions: named.decisions,
        // P-12.1/.4: an accepted General request does not relabel a
        // selected preferred pseudoketone as a General-only canonical name.
        kind: named.kind,
    })
}

fn source_graph(source: &SourceName) -> Result<ChemicalGraphV1, NamingFailure> {
    if source.method == "phane-suffix-and-stereo-numbering" {
        return p64_phane_enone_graph();
    }
    crate::smiles::parse_smiles(source.smiles).map_err(invalid)
}

fn p64_phane_enone_graph() -> Result<ChemicalGraphV1, NamingFailure> {
    use crate::graph::{
        AtomV1, BondKind, BondV1, DoubleBondRelationV1, RadicalState, StereoElementV1,
    };

    let mut graph =
        super::p26_phanes::parse_p26_phane_parent("1,4,7,10(2,5)-tetrafuranacyclododecaphane")?
            .graph;

    // P-64.2.2.3, PDF p. 557: replace the locant-2 methylene by >C=O.
    let carbonyl_carbon = graph
        .atoms
        .iter_mut()
        .find(|atom| atom.id == "a2")
        .ok_or_else(|| invalid("P-26 phane parent lost skeleton locant 2"))?;
    carbonyl_carbon.implicit_hydrogens = 0;
    graph.atoms.push(AtomV1 {
        id: "p64-o2".into(),
        atomic_number: 8,
        isotope: None,
        formal_charge: 0,
        radical: RadicalState::None,
        implicit_hydrogens: 0,
    });
    let component = graph
        .components
        .iter_mut()
        .find(|component| component.atoms.iter().any(|atom| atom == "a2"))
        .ok_or_else(|| invalid("P-26 phane parent lost the locant-2 component"))?;
    component.atoms.push("p64-o2".into());
    graph.bonds.push(BondV1 {
        id: "p64-carbonyl-2".into(),
        atoms: ["a2".into(), "p64-o2".into()],
        kind: BondKind::Double,
        dative_direction: None,
    });

    // P-64.2.2.3/P-9, PDF p. 557: introduce the 11-ene bond and retain the
    // explicitly printed Z configuration.  In the P-26 expanded graph the
    // two cited ring continuations are amp4-a5 and amp1-a5.
    let en_bond = graph
        .bonds
        .iter_mut()
        .find(|bond| bond.atoms == ["a11", "a12"] || bond.atoms == ["a12", "a11"])
        .ok_or_else(|| invalid("P-26 phane parent lost skeleton bond 11-12"))?;
    en_bond.kind = BondKind::Double;
    let en_bond_id = en_bond.id.clone();
    for locant in ["a11", "a12"] {
        let atom = graph
            .atoms
            .iter_mut()
            .find(|atom| atom.id == locant)
            .ok_or_else(|| invalid(format!("P-26 phane parent lost skeleton locant {locant}")))?;
        atom.implicit_hydrogens = 1;
    }
    graph.stereo.push(StereoElementV1::DoubleBond {
        id: "p64-11z".into(),
        bond: en_bond_id,
        left_reference: "amp4-a5".into(),
        right_reference: "amp1-a5".into(),
        relation: DoubleBondRelationV1::Together,
    });
    graph.validate().map_err(invalid)?;
    Ok(graph)
}

fn result(source: &SourceName) -> NamingResult {
    let mut decisions = vec![RuleDecision {
        rule_id: format!("en.iupac2013.p64.{}", source.method),
        source_section: source.section.into(),
        summary:
            "applied the directly reviewed P-64 ketone, pseudoketone, or heterone construction"
                .into(),
    }];
    if source.name == "1,3-dioxan-2-one" {
        // P-65.6.3.5.4 classifies this P-64 pseudoketone construction as the
        // preferred heterocyclic name of a cyclic ester formed from a
        // polybasic acid and a polyhydroxy component. Preserve both chapters'
        // rule provenance when the earlier P-64 route wins engine selection.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p65.6.3.5.other-cyclic-ester".into(),
            source_section: "P-65.6.3.5.4/P-64.1.2.1".into(),
            summary: "classified the cyclic carbonate constitution as an other cyclic ester and retained its preferred heterocyclic pseudoketone name".into(),
        });
    }
    if source.name == "pyrrolidin-2-one" {
        // P-66.1.5.1 classifies this intramolecular amide as a lactam and
        // selects the P-64.3.1 heterocyclic pseudoketone method for its PIN.
        // Keep a separate decision so both chapters retain their own source
        // identity when the earlier P-64 engine route wins.
        decisions.push(RuleDecision {
            rule_id: "en.iupac2013.p66.1.5.1.lactam-pseudoketone".into(),
            source_section: "P-66.1.5.1/P-64.3.1".into(),
            summary: "classified the intramolecular amide as a lactam and selected the heterocyclic pseudoketone method for its preferred name".into(),
        });
    }
    NamingResult {
        name: source.name.into(),
        language: NamingLanguage::English,
        kind: source.kind,
        rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
        decisions,
        warnings: Vec::new(),
    }
}

fn invalid(message: impl ToString) -> NamingFailure {
    NamingFailure::InvalidInput {
        message: message.to_string(),
    }
}

fn unsupported(message: impl ToString) -> NamingFailure {
    NamingFailure::Unsupported {
        feature: message.to_string(),
        rule_area: "P-64 ketones, pseudoketones, and heterones".into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{EnglishIupac2013Engine, NameInput, NamingOptions, NomenclatureEngine};

    #[test]
    fn every_direct_source_name_reconstructs_its_graph() {
        for source in SOURCE_NAMES {
            let expected = source_graph(source)
                .unwrap_or_else(|error| panic!("{} source graph: {error:?}", source.name));
            let parsed = parse_p64(source.name, source.kind)
                .unwrap_or_else(|error| panic!("{} parse: {error:?}", source.name));
            assert!(
                expected.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
        }
    }

    #[test]
    fn migrated_cyclic_owners_share_real_graphs_and_source_permission() {
        for (smiles,name) in [
            ("O=C1OC(=O)CC1","oxolane-2,5-dione"),
            ("O=C1OC(=O)C(Cl)C1","3-chlorooxolane-2,5-dione"),
            ("O=C1OC(=O)C(O)C1","3-hydroxyoxolane-2,5-dione"),
            ("O=C1OCCC1Cl","3-chlorooxolan-2-one"),
        ] {
            let target=crate::smiles::parse_smiles(smiles).unwrap();
            let a=parse_p64(name,NameKind::Preferred).unwrap();
            let b=super::super::p65_cyclic_esters::parse_p65_6_3_5(name,NameKind::Preferred).unwrap();
            assert!(a.graph.is_isomorphic_to(&target).unwrap());
            assert!(b.graph.is_isomorphic_to(&target).unwrap());
            assert_eq!(name_p64_preferred(&target).unwrap().name,name);
            if name.ends_with("dione") {
                let c=super::super::p65_cyclic_anhydrides::parse_p65_7_7(name,NameKind::Preferred).unwrap();
                assert!(c.graph.is_isomorphic_to(&target).unwrap());
            }
        }
        let selected=parse_p64("3-chlorooxolane-2,5-dione",NameKind::Systematic).unwrap();
        assert_eq!(selected.kind,NameKind::Preferred);
        assert_eq!(selected.canonical_name,"3-chlorooxolane-2,5-dione");
        let target=crate::smiles::parse_smiles("O=C1OC(=O)CC1").unwrap();
        let (graph,source)=parse_p64_source_form("succinic anhydride",NameKind::Systematic).unwrap();
        assert!(graph.is_isomorphic_to(&target).unwrap());
        assert_eq!(source.name,"succinic anhydride");assert_eq!(source.kind,NameKind::Systematic);
        assert!(parse_p64_source_form("succinic anhydride",NameKind::Preferred).is_err());
        for source in ["4-chlorooxolane-2,5-dione","oxolane-02,5-dione"] {
            assert!(parse_p64(source,NameKind::Preferred).is_err());
            assert!(super::super::p65_cyclic_anhydrides::parse_p65_7_7(source,NameKind::Preferred).is_err());
        }
    }

    #[test]
    fn p64_8_rejects_oin_class_names_generically() {
        assert!(p64_rejected_name("acetoin"));
        assert!(p64_rejected_name("benzoin"));
        assert!(!p64_rejected_name("3-hydroxybutan-2-one"));
    }

    #[test]
    fn every_direct_source_name_is_reached_through_the_public_engine() {
        let engine = EnglishIupac2013Engine;
        // A developer may resume an interrupted diagnostic run at a named
        // source entry.  With no environment override (the normal test path)
        // every P-64 entry is still exercised from the beginning.
        let resume_at = std::env::var("CHEMSEMA_P64_RESUME_AT").ok();
        let mut reached_resume = resume_at.is_none();
        for source in SOURCE_NAMES {
            if !reached_resume {
                reached_resume = resume_at.as_deref() == Some(source.name);
                if !reached_resume {
                    continue;
                }
            }
            let expected = source_graph(source)
                .unwrap_or_else(|error| panic!("{} source graph: {error:?}", source.name));
            let parsed = engine
                .parse_name(&NameInput {
                    name: source.name.into(),
                    language: NamingLanguage::English,
                    kind: Some(source.kind),
                })
                .unwrap_or_else(|error| panic!("{} public parse: {error:?}", source.name));
            assert!(
                expected.is_isomorphic_to(&parsed.graph).unwrap(),
                "{}",
                source.name
            );
            assert!(
                parsed
                    .decisions
                    .iter()
                    .any(|decision| decision.source_section.starts_with("P-64")),
                "{} public parse lost its P-64 authority: {:?}",
                source.name,
                parsed.decisions
            );
            if source.kind == NameKind::Preferred {
                let named = engine
                    .name_graph(
                        &expected,
                        &NamingOptions {
                            language: NamingLanguage::English,
                            kind: NameKind::Preferred,
                        },
                    )
                    .unwrap_or_else(|error| panic!("{} public name: {error:?}", source.name));
                assert_eq!(named.name, source.name);
                assert!(
                    named
                        .decisions
                        .iter()
                        .any(|decision| decision.source_section.starts_with("P-64")),
                    "{} public name lost its P-64 authority: {:?}",
                    source.name,
                    named.decisions
                );
            }
        }
    }
}
