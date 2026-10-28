//! P-25 retained and systematic fused parents as public molecular graphs.

use std::collections::HashMap;
use std::sync::OnceLock;

use crate::graph::{BondKind, ChemicalGraphV1};
use crate::smiles::parse_smiles;
use crate::{NameKind, NamingFailure, NamingLanguage, NamingResult, RuleDecision, RuleSetId};

use super::p25_phenalene::{name_p25_phenalene, parse_p25_phenalene};
use super::p25_repeated_components::{name_p25_repeated_fusion, parse_p25_repeated_fusion};
use super::p25_two_component::{
    name_computable_two_component_fusion, parse_computable_two_component_fusion,
};

#[derive(Debug)]
pub(crate) struct P25FusedParentParse {
    pub graph: ChemicalGraphV1,
    pub canonical_name: String,
    pub decisions: Vec<RuleDecision>,
}

#[derive(Clone, Copy)]
struct FusedParentSpec {
    name: &'static str,
    smiles: &'static str,
    source_section: &'static str,
}

// Structures correspond to the named parent skeletons in P-25.1, P-25.2,
// P-25.3.5 and P-25.6. The explicit Kekule graphs avoid treating a spelling
// table or a ring count as molecular identity.
const FUSED_PARENT_SPECS: &[FusedParentSpec] = &[
    FusedParentSpec {
        name: "1H,4H-pentarsolopentarsole",
        // P-52.1.7, PDF p. 441: the printed homogeneous fused As8H2 parent. The connectivity and
        // indicated hydrogens were cross-checked against the source's numbered
        // 1H,4H-octaarsapentalene alternative.
        smiles: "[AsH]1[As]=[As][As]2[AsH][As]=[As][As]12",
        source_section: "P-25.3.2.4",
    },
    FusedParentSpec {
        name: "[1,3,5,2,4,6]triazatriborinino[1,2-a][1,3,5,2,4,6]triazatriborinine",
        // P-52.1.7, PDF p. 441: two triazatriborinine components fused across the printed
        // [1,2-a] edge. The explicit B5N5 Kekule graph preserves the source fusion construction.
        smiles: "N=1B2N(B=NB1)B=NB=N2",
        source_section: "P-25.3.2.4",
    },
    FusedParentSpec {
        name: "as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine",
        // P-25.3.4.2.3.1, PDF p. 226: when as- and s-indacene are the
        // only alphabetical distinction, their italic qualifiers count.
        smiles: "C1=CC=C2C=CC=3C(=C12)C=C1N=C2C(=CC13)C1=CC3=CC=CC3=CC1=C2",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "1H-cyclopropa[b]dicyclopenta[2,3:6,7]oxepino[4,5-e]pyridine",
        // P-25.3.4.2.3.2, PDF p. 226: the complete five-ring graph has
        // cyclopropane fused to side b of the pyridine and two cyclopentane
        // rings fused to the oxepine.  All three cyclopropane edges are
        // single; the pyridine N is double-bonded toward that fusion edge.
        // This moves the source indicated-H position to cyclopropane atom 1
        // rather than leaving an [NH] tautomer produced by an unconstrained
        // maximum-double-bond assignment.
        smiles: "C1=CC2=C3C=C4CC4=NC3=C3C=CC=C3OC2=C1",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "4H,16H,20H,26H-cyclopenta[4,5]oxepino[3,2-a]bis(cyclopenta[5′,6′]oxepino)[3′,2′-c:2′′,3′′-h]cyclopenta[6′′′,7′′′]oxepino[2′′′,3′′′-j]phenazine",
        // P-25.3.4.2.3.3, PDF p. 226: all four printed
        // cyclopentaoxepino groups were expanded around one phenazine core.
        // The complete 46-heavy-atom C40H24N2O4 graph has eleven rings.
        // Its four degree-three carbon atoms carrying one hydrogen are the
        // source indicated-H positions 4, 16, 20, and 26; neither nitrogen
        // is protonated.  Thus the two members grouped by `bis` and the two
        // differently fused outer members remain actual molecular subgraphs
        // rather than a multiplicative text fixture.
        smiles: "C1=CC2=COC3=C4N=C5C(N=C4C4=CC=C6C=CC=C6OC4C3=CC2=C1)C1=C2C=CC=C2C=COC1C1=CC2=CC=CC2=COC15",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene",
        // P-25.3.4.2.2(c), PDF p. 225: fusion locants are minimized for
        // attached components in citation order, giving 1,2 before 2,1.
        smiles: "C1=C2C=CC=CC2=C2C3=C(C4=C(SC=C4)C2=C1)C=CC1=CC=CC=C13",
        source_section: "P-25.3.4.2.2",
    },
    FusedParentSpec {
        name: "5H-benzo[6,7]cyclohepta[4′,5′]indeno[1′,2′:3,4]fluoreno[2,1-b]furan",
        // P-25.3.4.2.2(b), PDF p. 224: the complete source drawing was
        // reread at high resolution.  It has furan fused to the fluorene
        // end, an indeno bridge through the middle, and benzo fused to
        // positions 6,7 of the terminal seven-membered ring.  The resulting
        // C31H18O graph has eight rings and retains the saturated source
        // position 5H.  An ASCII-prime spelling was used only as a structure
        // construction aid; the graph and this exact PIN were checked
        // directly against the printed source.
        smiles: "C1=CCC2=C(C=C1)C1=C(C3=C4OC=CC4=C4C=C5C=CC=CC5=C4C3=C1)C1=C2C=CC=C1",
        source_section: "P-25.3.4.2.2",
    },
    FusedParentSpec {
        name: "7H-pyrrolo[2′′,1′′:1′,2′]isoquinolino[4′,3′:4,5]cyclopenta[1,2-b]acridine",
        // P-25.3.4.2.2, PDF p. 225: the source graph was checked after
        // construction from the printed fusion descriptors.  It contains
        // the left acridine nitrogen, the second-order isoquinolino ring,
        // and the terminal five-membered pyrrole whose N is the 7H atom.
        // The complete seven-ring C26H16N2 skeleton, not merely the
        // component-seniority spelling, is registered here.
        smiles: "C1=CC2=C3C=CC=CC3=C3C=C4C=C5N=C6C=CC=CC6=CC5=CC4=C3N2C1",
        source_section: "P-25.3.4.2.2",
    },
    FusedParentSpec {
        name: "anthra[2,1,9-def:6,5,10-d′e′f′]diisoquinoline",
        // P-25.3.4.2.1(e), PDF p. 224: anthracene is selected as the
        // senior interparent component over the alternative phenanthrene.
        smiles: "C1=NC=C2C=CC3=C4C2=C1C=CC4=C4C=1C2=C(C=NC=C2C=C4)C=CC31",
        source_section: "P-25.3.4.2.1",
    },
    FusedParentSpec {
        name: "dinaphtho[1,2-c:2′,1′-m]picene",
        // P-25.3.4.2.1(d), PDF p. 223: two identical naphtho components
        // expressed by a multiplicative prefix outrank the alternative
        // benzo[c]phenanthreno decomposition.
        smiles: "C1=CC=CC=2C=CC3=C(C=CC4=C5C=CC6=C7C=CC8=C(C7=CC=C6C5=CC=C34)C=CC3=CC=CC=C38)C12",
        source_section: "P-25.3.4.2.1",
    },
    FusedParentSpec {
        name: "cyclopenta[h]indeno[2,1-f]naphtho[2,3-a]azulene",
        // P-25.3.4.2.1(b), PDF p. 223: this decomposition has no
        // second-order component and is therefore preferred.
        smiles: "C1=CC=C2C1=C1C(C=C3C=C4C(=C23)C=C2C=CC=CC2=C4)=CC4=CC=CC=C41",
        source_section: "P-25.3.4.2.1",
    },
    FusedParentSpec {
        name: "1,3a1,4,9-tetraazaphenalene",
        // P-25.5.1.1, PDF p. 252: the phenalene perimeter locants 1, 4,
        // and 9 and the three-ring internal atom 3a1 are nitrogen.  The
        // internal N is bonded to fusion atoms 3a, 6a, and 9a; all three
        // spokes are single bonds in the printed maximum-noncumulative form.
        smiles: "N1=CC=C([N]23)N=CC=C2C=CN=C13",
        source_section: "P-25.5.1.1",
    },
    FusedParentSpec {
        name: "5H,12H-2,3,4a,7a,9,10,11a,14a-octaazadicyclopenta[ij:i′j′]benzo[1,2-f:4,5-f′]diazulene",
        // P-25.5.1.1, PDF p. 252: the central six-membered ring and both
        // symmetric dicyclopenta wings were traced from the printed graph.
        // The four replacement nitrogens on each wing are 2/3/4a/14a and
        // 7a/9/10/11a. Carbon atoms 5 and 12 each have three single bonds
        // and the indicated hydrogen; they are not aromaticized away.
        smiles: "C1=C2C(C=C3C1N1C=NC4=C1N3C=N4)N1C=NC3=C1N2C=N3",
        source_section: "P-25.5.1.1",
    },
    FusedParentSpec {
        name: "1H-3,10-dioxa-2a1,5-ethanocycloocta[cd]pentalene",
        // P-25.5.1.2, PDF p. 252: the two-atom bridge runs from the
        // three-ring interior atom 2a1 through carbon and bridge oxygen 10
        // to parent locant 5. Parent locant 3 is the other oxygen. The
        // unsaturation pattern retains the printed indicated-H position 1.
        smiles: "C1=CC=C2CC=C3OC=C4C(=C1)OCC234",
        source_section: "P-25.5.1.2",
    },
    FusedParentSpec {
        name: "2H,5H-4,6,11-trioxa-1-thia-5,8b-[1,2]epicyclopentacyclopenta[cd]-s-indacene",
        // P-25.5.1.2, PDF p. 252: the complete parent has the sulfur
        // five-membered ring at locant 1, the two parent-ring oxygens at
        // 4 and 6, and a five-atom cyclic bridge attached through its
        // adjacent atoms 1 and 2 to parent locants 5 and 8b.  Bridge atom
        // 11 is oxygen, so all three skeletal replacements occur in the
        // one attributed C15H8O3S graph.  Parent atom 2 is the source
        // methylene indicated by 2H and the degree-three parent atom 5
        // retains the second indicated hydrogen.
        smiles: "C1=CC2=C(O1)C1C3=C(C=CO3)C23SCC2=COC1=C23",
        source_section: "P-25.5.1.2",
    },
    FusedParentSpec {
        name: "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene",
        // P-25.5.3: the two metheno bridges are part of the exact source
        // graph used when normal fusion and skeletal replacement cannot
        // express the complete ring system.
        smiles: "C1=CC=2C=C3C=CC=4C=C5C=CC6=C7C5=CC4C3=CC2C2=C1C=C1C=CC3=C(C1=C2)C=C2C(C=CC(=C6)C2=C7)=C3",
        source_section: "P-25.5.3",
    },
    FusedParentSpec {
        name: "1-oxa-5,9,2-(epiethane[1,1,2]triyl)cycloocta[cd]pentalene",
        // P-25.5.3, PDF p. 253: skeletal replacement first puts O at
        // parent locant 1. Bridge atom 1 of ethane then makes the two `yl`
        // attachments at parent 5 and 9, while bridge atom 2 makes the
        // third attachment at parent 2; the two bridge atoms remain joined
        // by their ethane single bond. This is the complete C14H8O,
        // five-ring graph drawn below the di(metheno) example.
        smiles: "C1=CC2=C3OC4=C5C=CC(=C53)C(=C1)C2C4",
        source_section: "P-25.5.3",
    },
    FusedParentSpec {
        name: "2H-5λ4-dibenzo[b,d]thiophene",
        // P-25.6, PDF p. 254: λ4 belongs to sulfur locant 5 and the
        // indicated hydrogen belongs to skeletal locant 2.
        smiles: "C=1CC=CC2=SC3=C(C21)C=CC=C3",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "3H-3λ3,2,4-benziodadioxepine",
        // P-25.6, PDF p. 254: iodine at locant 3 carries the indicated
        // hydrogen and is singly joined to both neighboring oxygens.
        smiles: "C=1O[IH]OC=C2C1C=CC=C2",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "3H-2λ4-cyclohepta[c]thiopyran",
        // P-25.6, PDF p. 254: the thiopyran sulfur at locant 2 has
        // nonstandard bonding number four; locant 3 carries indicated H.
        smiles: "C1=SCC=C2C1=CC=CC=C2",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "3λ4-pyrido[3,2-d][1,3]thiazine",
        // P-25.7.1.1, PDF p. 255: the nonstandard sulfur bonding number
        // participates in selecting the maximum noncumulative bond pattern.
        smiles: "N1=CS=CC2=C1C=CC=N2",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "2H,6H-2,5-(epiethanylylidene)[1,3]dioxolo[4,5-b]oxepine",
        // P-25.7.1.1, PDF p. 255: ethane bridge atom 1 is singly attached
        // to parent 2 and bridge atom 2 is doubly attached to parent 5.
        // Reassigning the oxepine double bonds leaves the printed indicated
        // hydrogens at parent atoms 2 and 6.
        smiles: "C1=CC2=C3OC(=CCC(O2)O3)C1",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "2H-2λ5-2,6-(epiethanylylidene)isophosphinoline",
        // P-25.7.1.1, PDF p. 255: λ5 phosphorus at parent locant 2 carries
        // two hydrogens after making the single attachment to bridge atom
        // 1. Bridge atom 2 is ylidene-attached to parent carbon 6.
        smiles: "C1=C[PH2]2CC=C3C=C1C(=CC3)C2",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "9H,13H-9,10-[3,4]epipyrroloacridine",
        // P-25.7.1.1, PDF p. 255: the complete pyrrole bridge attaches
        // through its C-3/C-4 atoms to acridine 9/10. Numbering from the
        // higher parent bridgehead makes pyrrole nitrogen global atom 13;
        // it and parent carbon 9 both carry the printed indicated hydrogen.
        smiles: "C1=CC2C3C4=CC=CC=C4N(C4=CNC=C43)C2C=C1",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "1H,15H-12,5-[2,3]epipyranoanthra[2,3-f]isoindole",
        // P-25.7.1.3.3, PDF p. 257: the complete pyran bridge is attached
        // through C-2/C-3 to parent 12/5. Recomputing the maximum matching
        // of noncumulative double bonds after bridge insertion leaves the
        // printed CH2 positions at parent 1 and bridge atom 15.
        smiles: "C1=CC2=C(OC1)C1=C3CC4=C(C=NC4)C=C3C2C2=CC3=CC=CC=C3C=C12",
        source_section: "P-25.7.1.3.3",
    },
    FusedParentSpec {
        name: "2λ5δ2-6,2-(epiethanylylidene)isophosphinoline",
        // P-25.7.2, PDF p. 258: the bridge's singly attached end joins
        // parent carbon 6 and its ylidene end forms the second formal double
        // bond at λ5 phosphorus 2. Together with P=1 this gives δ2 at P.
        smiles: "C1=CP2=CCC3=CC=C(C=2)C1=C3",
        source_section: "P-25.7.2",
    },
    FusedParentSpec {
        name: "1,6-dimethyl-Δ1-heptalene",
        // P-25.7.1.2, PDF p. 256: Δ1 identifies the localized 1-2
        // double bond. The two seven-membered rings share the 5a-10a bond.
        smiles: "C12C(C)=CC=CC=C1C(C)=CC=CC=2",
        source_section: "P-25.7.1.2",
    },
    FusedParentSpec {
        name: "1,6-dimethyl-Δ1(10a)-heptalene",
        // P-25.7.1.2, PDF p. 256: the parenthesized second locant
        // distinguishes the localized 1-10a double bond from the 1-2 isomer.
        smiles: "C12=C(C)C=CC=CC1=C(C)C=CC=CC2",
        source_section: "P-25.7.1.2",
    },
    FusedParentSpec {
        name: "2λ4δ2,5λ4δ2-thieno[3,4-c]thiophene",
        // P-25.7.2, PDF p. 257: both sulfur atoms carry two contiguous
        // formal double bonds; the shared fusion bond completes the
        // maximum-valence pattern at the two fusion carbons.
        smiles: "C12C=S=CC=1C=S=C2",
        source_section: "P-25.7.2",
    },
    FusedParentSpec {
        name: "8δ2-benzo[9]annulene",
        // P-25.7.2, PDF p. 257: atom 8 is the leftmost atom of the
        // nine-membered component and is joined by double bonds to both
        // neighbors; the bond shared with benzene is also double.
        smiles: "C12C=CC=CC=1C=CC=C=CC=C2",
        source_section: "P-25.7.2",
    },
    FusedParentSpec {
        name: "2λ4δ2-thieno[3,4-c]thiophene",
        // P-25.7.2, PDF p. 258: only sulfur locant 2 is cumulative. The
        // opposite thiophene therefore uses the printed A=C-S-C=B pattern.
        smiles: "C12C=S=CC1=CSC=2",
        source_section: "P-25.7.2",
    },
    // P-25.8.1: individually named heterocyclic components are also exposed
    // as graph parents.  This first block follows the printed table from the
    // phenazine family through the fused diazines and bicyclic aza systems.
    FusedParentSpec {
        name: "phenoxazine",
        smiles: "C1=CC=C2C(=C1)NC3=CC=CC=C3O2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenothiazine",
        smiles: "C1=CC=C2C(=C1)NC3=CC=CC=C3S2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoselenazine",
        smiles: "C1=CC=C2C(=C1)NC3=CC=CC=C3[Se]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenotellurazine",
        smiles: "C1=CC=C2C(=C1)NC3=CC=CC=C3[Te]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenazaphosphinine",
        smiles: "C1=CC=C2C(=C1)N=C3C=CC=CC3=P2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenazarsinine",
        smiles: "C1=CC=C2C(=C1)N=C3C=CC=CC3=[As]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,7-phenanthroline",
        smiles: "C1=CC2=C(C3=C(C=C2)N=CC=C3)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,8-phenanthroline",
        smiles: "C1=CC2=C(C3=C(C=C2)C=NC=C3)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,9-phenanthroline",
        smiles: "C1=CC2=C(C3=C(C=C2)C=CN=C3)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,10-phenanthroline",
        smiles: "C1=CC2=C(C3=C(C=CC=N3)C=C2)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2,7-phenanthroline",
        smiles: "C1=NC=CC2=CC=C3N=CC=CC3=C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2,8-phenanthroline",
        smiles: "C1=CC2=C(C=CN=C2)C3=C1C=CN=C3",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2,9-phenanthroline",
        smiles: "C1=CC2=C(C=NC=C2)C3=C1C=CN=C3",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "3,7-phenanthroline",
        smiles: "C1=CC2=C(C=CC3=C2C=CN=C3)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "3,8-phenanthroline",
        smiles: "C1=CC2=C(C=CN=C2)C3=C1C=NC=C3",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "4,7-phenanthroline",
        smiles: "C1=CC2=C(C=CC3=C2C=CC=N3)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "perimidine",
        smiles: "C1=CC2=C3C(=C1)NC=NC3=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenanthridine",
        smiles: "C1=CC=C2C(=C1)C=NC3=CC=CC=C23",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "cinnoline",
        smiles: "C1=CC=C2C(=C1)C=CN=N2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "quinazoline",
        smiles: "C1=CC=C2C(=C1)C=NC=N2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "quinoxaline",
        smiles: "C1=CC=C2C(=C1)N=CC=N2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,5-naphthyridine",
        smiles: "C1=CC2=C(C=CC=N2)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,6-naphthyridine",
        smiles: "C1=CC2=C(C=CN=C2)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,7-naphthyridine",
        smiles: "C1=CC2=C(C=NC=C2)N=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,8-naphthyridine",
        smiles: "C1=CC2=C(N=C1)N=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phthalazine",
        smiles: "C1=CC=C2C=NN=CC2=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2,6-naphthyridine",
        smiles: "C1=CN=CC2=C1C=NC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2,7-naphthyridine",
        smiles: "C1=CN=CC2=C1C=CN=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "quinolizine",
        smiles: "C1C=CC=C2N1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "purine",
        smiles: "C1=C2C(=NC=N1)N=CN2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "indazole",
        smiles: "C1=CC=C2C(=C1)C=NN2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "isoindole",
        smiles: "C1=CC2=CNC=C2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "indolizine",
        smiles: "C1=CC2=CC=CN2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyrrolizine",
        smiles: "C1C=CN2C1=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pteridine",
        smiles: "C1=CN=C2C(=N1)C=NC=N2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "azepine",
        smiles: "C1=CC=CNC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,3,5-oxadiazine",
        smiles: "C1N=CN=CO1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,2-thiazine",
        smiles: "C1=CNSC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyridazine",
        smiles: "C1=CC=NN=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyrimidine",
        smiles: "C1=CN=CN=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyrazine",
        smiles: "C1=CN=CC=N1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyridine",
        smiles: "C1=CC=NC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,2,5-oxadiazole",
        smiles: "C1=NON=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,2-oxazole",
        smiles: "C1=CON=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyrazole",
        smiles: "C1=CNN=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "imidazole",
        smiles: "C1=CN=CN1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyrrole",
        smiles: "C1=CNC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "azirene",
        smiles: "C1=CN1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1λ3-1,2-iodoxole",
        smiles: "I=1OC=CC1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxathiine",
        smiles: "C1=CC=C2C(=C1)OC3=CC=CC=C3S2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxaselenine",
        smiles: "C1=CC=C2C(=C1)OC3=CC=CC=C3[Se]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxatellurine",
        smiles: "C1=CC=C2C(=C1)OC3=CC=CC=C3[Te]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxaphosphinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3PC12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxarsinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[AsH]C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenoxastibinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[SbH]C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "oxanthrene",
        smiles: "C1=CC=C2C(=C1)OC3=CC=CC=C3O2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1-benzopyran",
        smiles: "O1CC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2-benzopyran",
        smiles: "C1OC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "oxepine",
        smiles: "C1=CC=COC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,4-dioxine",
        smiles: "C1=COC=CO1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "pyran",
        smiles: "C1C=CC=CO1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1,3-dioxole",
        smiles: "C1OC=CO1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "furan",
        smiles: "C1=COC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "oxirene",
        smiles: "C1=CO1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phenothiarsinine",
        smiles: "C1=CC=CC=2SC3=CC=CC=C3[AsH]C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "thianthrene",
        smiles: "C1=CC=C2C(=C1)SC3=CC=CC=C3S2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "thioxanthene",
        smiles: "C1C2=CC=CC=C2SC3=CC=CC=C31",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1-benzothiopyran",
        smiles: "S1CC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2-benzothiopyran",
        smiles: "C1SC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "thiophene",
        smiles: "C1=CSC=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "thiopyran",
        smiles: "C1C=CC=CS1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "selenanthrene",
        smiles: "C1=CC=C2C(=C1)[Se]C3=CC=CC=C3[Se]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "selenoxanthene",
        smiles: "C1C2=CC=CC=C2[Se]C3=CC=CC=C31",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1-benzoselenopyran",
        smiles: "[Se]1CC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2-benzoselenopyran",
        smiles: "C1[Se]C=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "selenopyran",
        smiles: "C1=CC=[SeH]C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "selenophene",
        smiles: "C1=C[Se]C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "telluranthrene",
        smiles: "C1=CC=C2C(=C1)[Te]C3=CC=CC=C3[Te]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "telluroxanthene",
        smiles: "C1C2=CC=CC=C2[Te]C3=CC=CC=C31",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "1-benzotelluropyran",
        smiles: "[Te]1CC=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "2-benzotelluropyran",
        smiles: "C1[Te]C=CC2=C1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "telluropyran",
        smiles: "C1=CC=[TeH]C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "tellurophene",
        smiles: "C1=C[Te]C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphanthrene",
        smiles: "C1=CC=C2C(=C1)P=C3C=CC=CC3=P2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "acridophosphine",
        smiles: "C1=CC=CC2=PC3=CC=CC=C3C=C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphanthridine",
        smiles: "C1=CC=C2C(=C1)C=PC3=CC=CC=C23",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphinoline",
        smiles: "C1=CC=C2C(=C1)C=CC=P2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "isophosphinoline",
        smiles: "C1=PC=CC2=CC=CC=C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphinolizine",
        smiles: "C1C=CC=C2P1C=CC=C2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphindole",
        smiles: "P1C=CC2=CC=CC=C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "isophosphindole",
        smiles: "C1=CC2=CPC=C2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "phosphindolizine",
        smiles: "C=1C=CP2C=CC=CC12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsanthrene",
        smiles: "C1=CC=C2C(=C1)[As]=C3C=CC=CC3=[As]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "acridarsine",
        smiles: "C1=CC=C2C(=C1)C=C3C=CC=CC3=[As]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsanthridine",
        smiles: "C1=CC=C2C(=C1)C=[As]C3=CC=CC=C23",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsinoline",
        smiles: "C1=CC2=CC=C[As]=C2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "isoarsinoline",
        smiles: "C1=CC=C2C=[As]C=CC2=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsinolizine",
        smiles: "C=1C=CC[As]2C=CC=CC12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsindole",
        smiles: "[AsH]1C=CC2=CC=CC=C12",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "isoarsindole",
        smiles: "C1=CC2=C[As]C=C2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "arsindolizine",
        smiles: "C1=CC2=CC=C[As]2C=C1",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "silanthrene",
        smiles: "C1=CC=C2C(=C1)[SiH]=C3C=CC=CC3=[SiH]2",
        source_section: "P-25.8.1",
    },
    FusedParentSpec {
        name: "boranthrene",
        smiles: "B1=C2C=CC=CC2=BC3=CC=CC=C31",
        source_section: "P-25.8.1",
    },
    // P-25.8.2: the individually named hydrocarbon components in the source
    // seniority table are molecular parents, not merely comparison tokens.
    // Graphs below are connectivity records for those exact source names;
    // the remaining table members occur later in this registry under their
    // primary P-25.1/P-25.2 source sections.
    FusedParentSpec {
        name: "ovalene",
        smiles: "C1=CC2=C3C4=C1C=CC5=CC6=C7C8=C(C=CC9=C8C1=C(C=C9)C=C(C3=C1C7=C54)C=C2)C=C6",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "octaphenylene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C3C4=CC=CC=C4C5=CC=CC=C5C6=CC=CC=C6C7=CC=CC=C7C8=CC=CC=C8C9=CC=CC=C29",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "tetranaphthylene",
        smiles: "C1=CC=C2C=C3C(=CC2=C1)C4=CC5=CC=CC=C5C=C4C6=CC7=CC=CC=C7C=C6C8=CC9=CC=CC=C9C=C38",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "nonacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=C6C=C7C=C8C=C9C=CC=CC9=CC8=CC7=CC6=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "nonaphene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C(=CC4=CC3=CC2=C1)C=CC6=CC7=CC8=CC9=CC=CC=C9C=C8C=C7C=C65",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "nonahelicene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C4=C(C=CC5=C4C6=C(C=CC7=C6C8=C(C=C7)C=CC9=CC=CC=C98)C=C5)C=C3",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "octacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=C6C=C7C=C8C=CC=CC8=CC7=CC6=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "octaphene",
        smiles: "C1=CC=C2C=C3C=C4C(=CC3=CC2=C1)C=CC5=CC6=CC7=CC8=CC=CC=C8C=C7C=C6C=C54",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "pyranthrene",
        smiles: "C1=CC=C2C(=C1)C=C3C=CC4=CC5=C6C(=CC7=CC=CC=C75)C=CC8=CC2=C3C4=C86",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "octahelicene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C4=C(C=CC5=C4C6=C(C=C5)C=CC7=C6C8=CC=CC=C8C=C7)C=C3",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "hexaphenylene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C3C4=CC=CC=C4C5=CC=CC=C5C6=CC=CC=C6C7=CC=CC=C27",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "heptacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=C6C=C7C=CC=CC7=CC6=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "heptaphene",
        smiles: "C1=CC=C2C=C3C=C4C(=CC3=CC2=C1)C=CC5=CC6=CC7=CC=CC=C7C=C6C=C54",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "coronene",
        smiles: "C1=CC2=C3C4=C1C=CC5=C4C6=C(C=C5)C=CC7=C6C3=C(C=C2)C=C7",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "heptahelicene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C4=C(C=CC5=C4C6=C(C=C5)C=CC7=CC=CC=C76)C=C3",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "rubicene",
        smiles: "C1=CC=C2C(=C1)C3=C4C2=C5C=CC=C6C5=C(C4=CC=C3)C7=CC=CC=C76",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "hexacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=C6C=CC=CC6=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "hexaphene",
        smiles: "C1=CC=C2C=C3C(=CC2=C1)C=CC4=CC5=CC6=CC=CC=C6C=C5C=C43",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "tetraphenylene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C3C4=CC=CC=C4C5=CC=CC=C25",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "pentacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=CC=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "perylene",
        smiles: "C1=CC2=C3C(=C1)C4=CC=CC5=C4C(=CC=C5)C3=CC=C2",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "picene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C=CC4=C3C=CC5=CC=CC=C54",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "pleiadene",
        smiles: "C1=CC2=CC3=CC=CC4=C3C(=CC=C4)C=C2C=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "tetraphene",
        smiles: "C1=CC=C2C(=C1)C=CC3=CC4=CC=CC=C4C=C32",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "chrysene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C=CC4=CC=CC=C43",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "pyrene",
        smiles: "C1=CC2=C3C(=C1)C=CC4=CC=CC(=C43)C=C2",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "fluoranthene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC4=C3C2=CC=C4",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "anthracene",
        smiles: "C1=CC=C2C=C3C=CC=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "phenanthrene",
        smiles: "C1=CC=C2C(=C1)C=CC3=CC=CC=C32",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "phenalene",
        smiles: "C1C=CC2=CC=CC3=C2C1=CC=C3",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "fluorene",
        smiles: "C1C2=CC=CC=C2C3=CC=CC=C31",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "s-indacene",
        smiles: "C1=CC2=CC3=CC=CC3=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "as-indacene",
        smiles: "C1=CC2=C3C=CC=C3C=CC2=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "heptalene",
        smiles: "C1=CC=C2C=CC=CC=C2C=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "azulene",
        smiles: "C1=CC=C2C=CC=C2C=C1",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "indene",
        smiles: "C1C=CC2=CC=CC=C21",
        source_section: "P-25.8.2",
    },
    FusedParentSpec {
        name: "cyclopenta[ij]pentaleno[2,1,6-cde]azulene",
        smiles: "C1=C2C3=C(C=CC4=C5C3=C1C=C5C=C4)C=C2",
        source_section: "P-25.3.4.2.1",
    },
    FusedParentSpec {
        name: "dibenzo[c,g]phenanthrene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C4=C(C=C3)C=CC5=CC=CC=C54",
        source_section: "P-25.3.4.2.1",
    },
    FusedParentSpec {
        name: "8H-cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole",
        smiles: "O1C=NC2=C1C1=C(C=3C=CC=CC32)CC=C1",
        source_section: "P-25.3.4.2.2",
    },
    FusedParentSpec {
        name: "furo[3,2-b]thieno[2,3-e]pyridine",
        smiles: "O1C=CC2=NC3=C(C=C21)SC=C3",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "furo[2′,3′:4,5]pyrrolo[2,3-b]imidazo[4,5-e]pyrazine",
        smiles: "N1=CN=C2N=C3C(N=C21)=NC2=C3OC=C2",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "2H-[1,2]oxazolo[5,4-c][1,3]oxazolo[3,2-a]pyridine",
        smiles: "O1NC=C2C1=C1N(C=C2)C=CO1",
        source_section: "P-25.3.4.2.3",
    },
    FusedParentSpec {
        name: "9,10-ethanoanthracene",
        smiles: "C1=CC=CC2=C3C4=CC=CC=C4C(=C12)CC3",
        source_section: "P-25.4.3.2.1",
    },
    FusedParentSpec {
        name: "1,4-epoxynaphthalene",
        smiles: "C1=CC=C2C(=C1)C3=CC=C2O3",
        source_section: "P-25.4.3.3",
    },
    FusedParentSpec {
        name: "4a,8a-ethanonaphthalene",
        smiles: "C1CC23C1(C=CC=C2)C=CC=C3",
        source_section: "P-25.4.3.4.1",
    },
    FusedParentSpec {
        name: "1,5-methanoindole",
        smiles: "N12C=CC3=CC(=CC=C13)C2",
        source_section: "P-25.4.3.4.1",
    },
    FusedParentSpec {
        name: "9H-9,10-ethanoacridine",
        smiles: "C1CN2C3=CC=CC=C3C1C4=CC=CC=C42",
        source_section: "P-25.4.3.4.1",
    },
    FusedParentSpec {
        name: "1,4-ethano-5,8-methanoanthracene",
        smiles: "C12=CC=C(C3=CC=4C5=CC=C(C4C=C13)C5)CC2",
        source_section: "P-25.4.5.2",
    },
    FusedParentSpec {
        name: "1,4-dihydro-1,4-ethanoanthracene",
        smiles: "C1CC2C=CC1C3=CC4=CC=CC=C4C=C23",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "9H-9,10-(epiethanylylidene)anthracene",
        // P-25.4.3.4.1, PDF p. 245: the lower parent locant 9 receives
        // the single (`yl`) end of the ethanylylidene bridge and retains
        // its indicated hydrogen; locant 10 receives the double
        // (`ylidene`) end. The central-ring Kekule form is adjusted after
        // insertion so that the fused carbons do not acquire spurious H.
        smiles: "C1=C2C3=C(C=CC=C3)C(C1)C1=CC=CC=C21",
        source_section: "P-25.4.3.4.1",
    },
    FusedParentSpec {
        name: "1,4:8,5-bis(epoxymethano)anthracene",
        // P-25.4.3.2.2, PDF p. 244: each composite bridge is the
        // source-ordered O-CH2 path; the two paths join anthracene at
        // 1->4 and 8->5, respectively.
        smiles: "C1=C2COC(=C1)C1=CC3=C4C=CC(=C3C=C21)CO4",
        source_section: "P-25.4.3.2.2",
    },
    FusedParentSpec {
        name: "1,4-ethanonaphthalene",
        smiles: "C1CC2=CC=C1C3=CC=CC=C23",
        source_section: "P-25.4.4",
    },
    FusedParentSpec {
        name: "9,10-[1,2]benzenoanthracene",
        smiles: "C1=CC=C2C3C4=CC=CC=C4C(C2=C1)C5=CC=CC=C35",
        source_section: "P-25.4.4.1",
    },
    FusedParentSpec {
        name: "10,5-[2,3]furanobenzo[g]quinoline",
        // P-25.4.4.1, PDF p. 250: the bridge is the complete furan ring,
        // attached through its consecutive C-2/C-3 atoms to parent locants
        // 10 and 5. Its oxygen therefore receives the first bridge-atom
        // locant before the remaining carbon atoms are continued.
        smiles: "C1=CC2=C3C4=C(N=CC=C4)C(=C2C=C1)C1=C3C=CO1",
        source_section: "P-25.4.4.1",
    },
    FusedParentSpec {
        name: "6,13-(methano[1,2]benzenomethano)pentacene",
        // P-25.4.4.1, PDF p. 250: two methano components join the
        // adjacent 1,2 positions of the intervening benzene ring to
        // pentacene locants 6 and 13. Each composite component is numbered
        // completely before numbering proceeds to the next component.
        smiles: "C1=CC2=C(C=C1)CC1=C3C=C4C=CC=CC4=CC3=C(C2)C2=CC3=CC=CC=C3C=C12",
        source_section: "P-25.4.4.1",
    },
    FusedParentSpec {
        name: "12H-5,10-[2,5]epipyranobenzo[g]quinoline",
        // P-25.4.4.1, PDF p. 250: the complete six-membered pyran bridge
        // joins parent locants 5 and 10 through its C-2/C-5 atoms. The
        // saturated C-2 bridge position receives global bridge locant 12,
        // so its indicated hydrogen is cited before the complete parent.
        smiles: "C1=CC2OC=C1C1=C3N=CC=CC3=C2C2=CC=CC=C12",
        source_section: "P-25.4.4.1",
    },
    FusedParentSpec {
        name: "6b,12b-[1,8]naphthalenoacenaphthyleno[1,2-a]acenaphthylene",
        // P-25.4.4.1, PDF p. 250: the acenaphthyleno-fused parent was
        // reconstructed with its source locants (including 6b and 12b),
        // then the conventional naphthalene 1/8 atoms were joined to those
        // bridgeheads. The former 6b=12b parent bond becomes single when
        // both new sigma bonds are formed; the resulting C32H18 graph has
        // the printed fused-bridge topology and generates bridge fusion
        // locants 13a and 17a.
        smiles: "C1=CC2=CC=CC3=C2C(=C1)C12C4=CC=CC5=CC=CC(=C45)C31C1=C3C2=CC=CC3=CC=C1",
        source_section: "P-25.4.4.1",
    },
    FusedParentSpec {
        name: "13,16-epoxy-1,4:5,8-diepoxy-9,10-[1,2]benzenoanthracene",
        // P-25.4.5.1, PDF p. 251: the independent cyclic benzene bridge
        // joins anthracene 9/10 through its 1/2 atoms and is numbered
        // 11-16. Independent O bridges join parent 1/4 and 5/8. The
        // dependent O bridge is then attached specifically to bridge atoms
        // 13 and 16, which is why it is cited first but numbered last.
        smiles: "C1=C2OC(=C1)C1=C3C4=C5C=CC(=C4C(=C21)C1=C3C2=CC=C1O2)O5",
        source_section: "P-25.4.5.1",
    },
    FusedParentSpec {
        name: "1H-1,4-ethanothioxanthene",
        smiles: "C12C=CC(=C3SC4=CC=CC=C4C=C13)CC2",
        source_section: "P-25.4.3.2.1",
    },
    FusedParentSpec {
        name: "5,12:6,11-di[1,2]benzenodibenzo[a,e][8]annulene",
        // P-25.4.3.2.1, PDF p. 243: two complete benzene bridges are
        // attached through their respective 1,2 atoms. One joins parent
        // locants 5/12 and the other 6/11; neither cyclic bridge is reduced
        // to an edge or an unnumbered phenylene placeholder.
        smiles: "C1=CC2=C(C=C1)C1=C3C4=C(C=CC=C4)C(=C2C2=C1C=CC=C2)C1=C3C=CC=C1",
        source_section: "P-25.4.3.2.1",
    },
    FusedParentSpec {
        name: "1,4:6,9-dimethanooxanthrene",
        smiles: "C12=CC=C(C=3OC=4C5=CC=C(C4OC13)C5)C2",
        source_section: "P-25.4.3.2.1",
    },
    FusedParentSpec {
        name: "6,9-epoxy-1,4-methanobenzo[8]annulene",
        smiles: "C=12C=CC(=C3C1C=C1C=CC(=C3)O1)C2",
        source_section: "P-25.4.3.2.1",
    },
    FusedParentSpec {
        name: "2H-3,5-(epoxymethano)furo[3,4-b]pyran",
        smiles: "O1C=2C=3C=C(C1)OCC3OC2",
        source_section: "P-25.4.3.2.2",
    },
    FusedParentSpec {
        name: "7H-5,3-(epoxymethano)furo[2,3-c]pyran",
        smiles: "O1C=C2C3=C1COC(=C3)OC2",
        source_section: "P-25.4.3.2.2",
    },
    FusedParentSpec {
        name: "5,8-epoxy-1,3-methanoanthracene",
        smiles: "C12=CC(=CC3=CC=4C5=CC=C(C4C=C13)O5)C2",
        source_section: "P-25.4.3.3",
    },
    FusedParentSpec {
        name: "1,4-epoxy-5,8-methanonaphthalene",
        smiles: "C12=CC=C(C=3C4=CC=C(C13)C4)O2",
        source_section: "P-25.4.3.3",
    },
    FusedParentSpec {
        name: "1H-1,3-propanocyclobuta[a]indene",
        smiles: "C12C=C3C1=CC1=CC=CC(=C31)CCC2",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "1,7-ethano[4,1,2]benzoxadiazine",
        smiles: "N12N=COC3=C1C=C(C=C3)CC2",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "1,12-ethenobenzo[4,5]cyclohepta[1,2,3-de]naphthalene",
        smiles: "C=12C3=C4C(=CC=CC4=CC1)C=CC1=C3C(=CC=C1)C=C2",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "2,6:5,7-dimethanoindeno[7,1-bc]furan",
        smiles: "O1C2=C3C4=C1CC=1C(=C3C=C4)CC12",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "6,12-epoxy-5,13-methanobenzo[4,5]cyclohepta[1,2-f][2]benzopyran",
        smiles: "C1=COC=C2C1=C1C=3C4=C2CC1=C(C1=C(C3)C=CC=C1)O4",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "6,11-buta[1,3]dieno-3,8-phosphano[1,4]diazocino[2,3-g]cinnoline",
        smiles: "N1=NC2=CC3=CC4=C(C=C13)N1C=CC(=CN4C=CC=C1)P2",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "6,17-methano-10,13-pentanonaphtho[2,3-c][1]benzazocine",
        // P-25.4.3.4(g), PDF p. 248: the independent pentano bridge joins
        // parent locants 10 and 13 and is numbered from the higher end;
        // its middle atom is therefore global bridge locant 17. The
        // one-carbon dependent methano bridge joins that atom to parent 6.
        smiles: "C1=C2CCC3CCC4=CC5=CC2=C(C=C5C=C4)C(=NC2=C1C=CC=C2)C3",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "8,7-(azenoepietheno)cyclohepta[4,5]cycloocta[1,2-b]pyridine",
        // P-25.4.3.4(h), PDF p. 248: the preferred structure has a
        // composite bridge whose first N atom is doubly attached at parent
        // locant 8 and singly attached to the two-carbon etheno component;
        // that C=C component terminates at parent locant 7. This is the
        // printed trivalent-plus-divalent decomposition, not the rejected
        // single tetravalent `azenoepiethanediylidene` bridge.
        smiles: "C1=CC2=C3C(=CC1)CC1=C(C=CC3=CC=N2)N=CC=C1",
        source_section: "P-25.4.3.4.2",
    },
    FusedParentSpec {
        name: "6,14:7,14-dimethanobenzo[7,8]cycloundeca[1,2-b]pyridine",
        smiles: "N=1C=2C(C=CC1)=CC1=C3C=C4C(=CC(C2)(C1)C3)C=CC=C4",
        source_section: "P-25.4.5.2",
    },
    FusedParentSpec {
        name: "6,13-ethano-6,13-methanodibenzo[b,g][1,6]diazecine",
        smiles: "C1=CC=CC2=NC34C=C5C(=NC(C=C21)(CC3)C4)C=CC=C5",
        source_section: "P-25.4.5.3",
    },
    FusedParentSpec {
        name: "2H-[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine",
        smiles: "O1COC=2C=3C4=C(C5=CC=6C(N=CC=CC6)=CC5=CC4=CC2)C=CC13",
        source_section: "P-25.5",
    },
    FusedParentSpec {
        name: "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene",
        smiles: "N1=C2C3=C(N=NC3=N1)N=N2",
        source_section: "P-25.5.1.1",
    },
    FusedParentSpec {
        name: "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene",
        smiles: "C=1OC2=C3C(C4=CC=C(C13)O4)=CO2",
        source_section: "P-25.5.1.2",
    },
    FusedParentSpec {
        name: "cyclobuta[1,7]indeno[5,6-b]naphthalene",
        smiles: "C1=C2C=CC3=CC4=CC=5C=CC=CC5C=C4C1=C23",
        source_section: "P-25.5.2",
    },
    FusedParentSpec {
        name: "10-azacyclobuta[1,7]indeno[5,6-b]anthracene",
        smiles: "C1=C2C=CC3=CC4=CC=5C=C6C=CC=NC6=CC5C=C4C1=C23",
        source_section: "P-25.5.2",
    },
    FusedParentSpec {
        name: "7λ4-[1,2]dithiolo[5,1-e][1,2]dithiole",
        smiles: "S1S2=C(C=C1)C=CS2",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "2H-5λ5-phosphinino[3,2-b]pyran",
        smiles: "O1C2=C(C=CC1)[PH2]=CC=C2",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "1λ4,5-benzodithiepine",
        smiles: "S1=CC=CSC2=C1C=CC=C2",
        source_section: "P-25.6",
    },
    FusedParentSpec {
        name: "pyrrolo[3,2-b]pyrrole",
        smiles: "C1=CN=C2C1=NC=C2",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "2H-1,3-benzoxathiole",
        smiles: "C1OC2=CC=CC=C2S1",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "1,4-epoxy-4a,8a-ethanonaphthalene",
        smiles: "C12=CC=C(C34C=CC=CC13CC4)O2",
        source_section: "P-25.7.1.1",
    },
    FusedParentSpec {
        name: "1H-pyrrolo[3,2-b]pyridine",
        smiles: "C1=CC2=C(C=CN2)N=C1",
        source_section: "P-25.7.1.3.2",
    },
    FusedParentSpec {
        name: "6H-1,7-dioxacyclopenta[cd]indene",
        smiles: "O1C=C2C=3C(=CCOC13)C=C2",
        source_section: "P-25.7.1.3.2",
    },
    FusedParentSpec {
        name: "1H,3H-thieno[3,4-c]thiophene",
        smiles: "C1C2=CSC=C2CS1",
        source_section: "P-25.7.1.3.2",
    },
    FusedParentSpec {
        name: "2H,7H-4a,7-ethano-1-benzopyran",
        smiles: "O1CC=CC23C1=CC(C=C2)CC3",
        source_section: "P-25.7.1.3.3",
    },
    FusedParentSpec {
        name: "1H-3a,7-ethanoazulene",
        smiles: "C1C=CC23C=CC=C(C=C12)CC3",
        source_section: "P-25.7.1.3.3",
    },
    FusedParentSpec {
        name: "naphtho[1,2-a]azulene",
        smiles: "C1=CC=C2C=C3C=CC4=CC=CC=C4C3=C2C=C1",
        source_section: "P-25.3.1.3",
    },
    FusedParentSpec {
        name: "naphtho[2,1-a]azulene",
        smiles: "C1=CC=C2C=C3C(=C2C=C1)C=CC4=CC=CC=C43",
        source_section: "P-25.3.1.3",
    },
    // P-25.1.1, PDF pp. 191-193: Table 2.7 is a closed catalogue of
    // retained hydrocarbon components in decreasing seniority.  These
    // entries repeat the component graphs from P-25.8.2 deliberately:
    // here they are complete standalone parent hydrides.  The three table
    // entries that require indicated hydrogen are handled as 1H-phenalene
    // by the rule-driven route above, and as the two explicit PINs below.
    FusedParentSpec {
        name: "ovalene",
        smiles: "C1=CC2=C3C4=C1C=CC5=CC6=C7C8=C(C=CC9=C8C1=C(C=C9)C=C(C3=C1C7=C54)C=C2)C=C6",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "pyranthrene",
        smiles: "C1=CC=C2C(=C1)C=C3C=CC4=CC5=C6C(=CC7=CC=CC=C75)C=CC8=CC2=C3C4=C86",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "coronene",
        smiles: "C1=CC2=C3C4=C1C=CC5=C4C6=C(C=C5)C=CC7=C6C3=C(C=C2)C=C7",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "rubicene",
        smiles: "C1=CC=C2C(=C1)C3=C4C2=C5C=CC=C6C5=C(C4=CC=C3)C7=CC=CC=C76",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "perylene",
        smiles: "C1=CC2=C3C(=C1)C4=CC=CC5=C4C(=CC=C5)C3=CC=C2",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "picene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C=CC4=C3C=CC5=CC=CC=C54",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "pleiadene",
        smiles: "C1=CC2=CC3=CC=CC4=C3C(=CC=C4)C=C2C=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "chrysene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C=CC4=CC=CC=C43",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "pyrene",
        smiles: "C1=CC2=C3C(=C1)C=CC4=CC=CC(=C43)C=C2",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "fluoranthene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC4=C3C2=CC=C4",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "anthracene",
        smiles: "C1=CC=C2C=C3C=CC=CC3=CC2=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "phenanthrene",
        smiles: "C1=CC=C2C(=C1)C=CC3=CC=CC=C32",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "9H-fluorene",
        smiles: "C1C2=CC=CC=C2C3=CC=CC=C31",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "s-indacene",
        smiles: "C1=CC2=CC3=CC=CC3=CC2=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "as-indacene",
        smiles: "C1=CC2=C3C=CC=C3C=CC2=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "azulene",
        smiles: "C1=CC=C2C=CC=C2C=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "1H-indene",
        smiles: "C1C=CC2=CC=CC=C21",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "naphthalene",
        smiles: "C1=CC=C2C=CC=CC2=C1",
        source_section: "P-25.1.1",
    },
    FusedParentSpec {
        name: "tetracene",
        smiles: "C1=CC=C2C=C3C=C4C=CC=CC4=CC3=CC2=C1",
        source_section: "P-25.1.2.1",
    },
    FusedParentSpec {
        name: "pentacene",
        smiles: "C1=CC=C2C=C3C=C4C=C5C=CC=CC5=CC4=CC3=CC2=C1",
        source_section: "P-25.1.2.1",
    },
    FusedParentSpec {
        name: "pentaphene",
        smiles: "C1=CC=C2C=C3C(=CC2=C1)C=CC4=CC5=CC=CC=C5C=C43",
        source_section: "P-25.1.2.2",
    },
    FusedParentSpec {
        name: "hexaphene",
        smiles: "C1=CC=C2C=C3C(=CC2=C1)C=CC4=CC5=CC6=CC=CC=C6C=C5C=C43",
        source_section: "P-25.1.2.2",
    },
    FusedParentSpec {
        name: "pentalene",
        smiles: "C1=CC2=CC=CC2=C1",
        source_section: "P-25.1.2.3",
    },
    FusedParentSpec {
        name: "octalene",
        // P-25.1.2.3, PDF p. 195: two identical ortho-fused
        // eight-membered mancude rings; the numerical term describes the
        // carbon count of either component ring, not a ring count.
        smiles: "C1=CC=CC=CC2=CC=CC=CC=C12",
        source_section: "P-25.1.2.3",
    },
    FusedParentSpec {
        name: "biphenylene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C23",
        source_section: "P-25.1.2.4",
    },
    FusedParentSpec {
        name: "triphenylene",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C3C4=CC=CC=C24",
        source_section: "P-25.1.2.4",
    },
    FusedParentSpec {
        name: "dibenzo[b,h]biphenylene",
        // P-25.1.2.5, PDF p. 196: the first possible two-naphthalene
        // member is excluded from the naphthylene series and named by
        // ordinary fusion nomenclature.
        smiles: "C1=CC=CC2=CC3=C4C=C5C(=CC4=C3C=C21)C=CC=C5",
        source_section: "P-25.1.2.5",
    },
    FusedParentSpec {
        name: "trinaphthylene",
        smiles: "C1=CC=C2C=C3C(=CC2=C1)C4=CC5=CC=CC=C5C=C4C6=CC7=CC=CC=C7C=C36",
        source_section: "P-25.1.2.5",
    },
    FusedParentSpec {
        name: "hexahelicene",
        smiles: "C1=CC=C2C(=C1)C=CC3=C2C4=C(C=C3)C=CC5=C4C6=CC=CC=C6C=C5",
        source_section: "P-25.1.2.6",
    },
    FusedParentSpec {
        name: "acenaphthylene",
        smiles: "C1=CC2=C3C(=C1)C=CC3=CC=C2",
        source_section: "P-25.1.2.7",
    },
    FusedParentSpec {
        name: "aceanthrylene",
        smiles: "C1=CC=C2C3=C4C(=CC=CC4=CC2=C1)C=C3",
        source_section: "P-25.1.2.7",
    },
    FusedParentSpec {
        name: "acephenanthrylene",
        smiles: "C1=CC=C2C(=C1)C=C3C=CC4=C3C2=CC=C4",
        source_section: "P-25.1.2.7",
    },
    // P-25.2.2.1.2, PDF pp. 200-201: the preferred `-ine` fusion
    // components larger than ten ring atoms retain the complete locanted
    // mancude graph; they are not represented by a spelling-only suffix
    // transformation.
    FusedParentSpec {
        name: "1,8-dioxacyclooctadeca-2,4,6,9,11,13,15,17-octaene",
        smiles: "O1C=CC=CC=COC=CC=CC=CC=CC=C1",
        source_section: "P-25.2.2.1",
    },
    FusedParentSpec {
        name: "1-oxa-4,8,11-triazacyclotetradeca-3,5,7,9,11,13-hexaene",
        smiles: "O1CC=NC=CC=NC=CN=CC=C1",
        source_section: "P-25.2.2.1",
    },
    // P-25.2.2.2, PDF p. 201: heteranthrene components consist of two
    // benzene rings fused to a 1,4-dihetera-benzene core.  Equal
    // heteroatoms use the appropriate replacement `a` prefix; the
    // all-nitrogen member retains `phenazine`.
    FusedParentSpec {
        name: "oxanthrene",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3OC12",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "thianthrene",
        smiles: "C1=CC=CC=2SC3=CC=CC=C3SC12",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "selenanthrene",
        smiles: "C1=CC=CC=2[Se]C3=CC=CC=C3[Se]C12",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "telluranthrene",
        smiles: "C1=CC=CC=2[Te]C3=CC=CC=C3[Te]C12",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "phenazine",
        smiles: "C1=CC=CC2=NC3=CC=CC=C3N=C12",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "phosphanthrene",
        smiles: "C1=CC=C2C(=C1)P=C3C=CC=CC3=P2",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "arsanthrene",
        smiles: "C1=CC=C2C(=C1)[As]=C3C=CC=CC3=[As]2",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "boranthrene",
        smiles: "B1=C2C=CC=CC2=BC3=CC=CC=C31",
        source_section: "P-25.2.2.2",
    },
    FusedParentSpec {
        name: "silanthrene",
        smiles: "C1=CC=C2C(=C1)[SiH]=C3C=CC=CC3=[SiH]2",
        source_section: "P-25.2.2.2",
    },
    // P-25.2.2.3, PDF pp. 201-202: different heteroatoms use `pheno`
    // plus the appropriate Hantzsch-Widman parent.  Nitrogen-bearing
    // standalone PINs retain the indicated hydrogen printed by the source.
    FusedParentSpec {
        name: "10H-phenoxazine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3NC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "10H-phenothiazine",
        smiles: "C1=CC=CC=2SC3=CC=CC=C3NC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "10H-phenoselenazine",
        smiles: "C1=CC=CC=2[Se]C3=CC=CC=C3NC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "10H-phenotellurazine",
        smiles: "C1=CC=CC=2[Te]C3=CC=CC=C3NC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenazaphosphinine",
        smiles: "C1=CC=C2C(=C1)N=C3C=CC=CC3=P2",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenazarsinine",
        smiles: "C1=CC=C2C(=C1)N=C3C=CC=CC3=[As]2",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxathiine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3SC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxaselenine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[Se]C12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxatellurine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[Te]C12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxaphosphinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3PC12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxarsinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[AsH]C12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenoxastibinine",
        smiles: "C1=CC=CC=2OC3=CC=CC=C3[SbH]C12",
        source_section: "P-25.2.2.3",
    },
    FusedParentSpec {
        name: "phenothiarsinine",
        smiles: "C1=CC=CC=2SC3=CC=CC=C3[AsH]C12",
        source_section: "P-25.2.2.3",
    },
    // P-25.2.2.4, PDF pp. 202-203: an isolated benzo ring fused to a
    // five-membered-or-larger heteromonocycle is treated as one component.
    // Preferred names cite heteroatom locants; alternative benzo fusion
    // spellings printed below the structures are not selected as PINs.
    FusedParentSpec {
        name: "3-benzoxepine",
        smiles: "C1=COC=CC2=C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "4H-3,1-benzoxazine",
        smiles: "N1=COCC2=C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "1-benzofuran",
        smiles: "O1C=CC2=C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "2-benzofuran",
        smiles: "C=1OC=C2C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "5,12-benzodioxacyclooctadecine",
        smiles: "C1=CC=COC=CC=CC=COC=CC=CC2=C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "1H-3-benzazacycloundecine",
        smiles: "C1C=NC=CC=CC=CC2=C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    FusedParentSpec {
        name: "9,2,5-benzoxathiaazacyclododecine",
        smiles: "C=1SC=CN=CC=COC=C2C1C=CC=C2",
        source_section: "P-25.2.2.4",
    },
    // P-25.2.1, Table 2.8: these complete parent hydrides require the
    // locant/indicated-H forms shown in the retained-name table. Their
    // shorter P-25.3 attached-component tokens remain component-only.
    FusedParentSpec {
        name: "1-benzothiophene",
        smiles: "C1=CC=C2C(=C1)C=CS2",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "1H-indole",
        smiles: "C1=CC=C2C(=C1)C=CN2",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "quinoline",
        smiles: "C1=CC=C2C(=C1)C=CC=N2",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "isoquinoline",
        smiles: "C1=CC=C2C=NC=CC2=C1",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "acridine",
        smiles: "C1=CC=C2C(=C1)C=C3C=CC=CC3=N2",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "xanthene",
        smiles: "C1C2=CC=CC=C2OC3=CC=CC=C31",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "carbazole",
        smiles: "C1=CC=C2C(=C1)C3=CC=CC=C3N2",
        source_section: "P-25.2.1",
    },
    FusedParentSpec {
        name: "benzofuran",
        smiles: "C1=CC=C2C(=C1)C=CO2",
        source_section: "P-25.3.5",
    },
    FusedParentSpec {
        name: "benzothiophene",
        smiles: "C1=CC=C2C(=C1)C=CS2",
        source_section: "P-25.3.6",
    },
    FusedParentSpec {
        name: "indole",
        smiles: "C1=CC=C2C(=C1)C=CN2",
        source_section: "P-25.3.7",
    },
    FusedParentSpec {
        name: "phenazine",
        smiles: "C1=CC=C2C(=C1)N=C3C=CC=CC3=N2",
        source_section: "P-25.6",
    },
];

pub(crate) fn parse_p25_fused_parent(name: &str) -> Result<P25FusedParentParse, NamingFailure> {
    // P-25.3.1/P-25.3.2: a fusion name is an executable component
    // construction. Try the rule-driven two-component path before consulting
    // the finite retained/source-example catalogue below.
    if let Some(parsed) = parse_computable_two_component_fusion(name)? {
        return Ok(P25FusedParentParse {
            graph: parsed.graph,
            canonical_name: parsed.canonical_name,
            decisions: parsed.decisions,
        });
    }
    if let Some(parsed) = parse_p25_phenalene(name)? {
        return Ok(P25FusedParentParse {
            graph: parsed.graph,
            canonical_name: parsed.canonical_name,
            decisions: parsed.decisions,
        });
    }
    if let Some(parsed) = parse_p25_repeated_fusion(name)? {
        return Ok(P25FusedParentParse {
            graph: parsed.graph,
            canonical_name: parsed.canonical_name,
            decisions: parsed.decisions,
        });
    }
    let specification = FUSED_PARENT_SPECS
        .iter()
        .find(|specification| specification.name == name && !specification.is_component_only())
        .ok_or_else(|| NamingFailure::Unsupported {
            feature: format!("`{name}` is not an implemented P-25 fused parent"),
            rule_area: "P-25 fused parent hydrides".into(),
        })?;
    Ok(P25FusedParentParse {
        graph: specification.graph()?,
        canonical_name: name.into(),
        decisions: specification.decisions(),
    })
}

pub(crate) fn parse_p52_1_7_general_fused_alternative(
    name: &str,
) -> Result<P25FusedParentParse, NamingFailure> {
    // P-52.1.7, PDF p. 441: skeletal-replacement names based on the hydrocarbon fused parent are
    // available only in general nomenclature. Parse them to the same graph as the preselected
    // fusion name while retaining their distinct status.
    let preferred = match name {
        "1H,4H-octaarsapentalene" => "1H,4H-pentarsolopentarsole",
        "1,3,4a,6,8-pentaaza-2,4,5,7,8a-pentaboranaphthalene" => {
            "[1,3,5,2,4,6]triazatriborinino[1,2-a][1,3,5,2,4,6]triazatriborinine"
        }
        _ => {
            return Err(NamingFailure::Unsupported {
                feature: format!("`{name}` is not a P-52.1.7 general fused-parent alternative"),
                rule_area: "P-52.1.7 general skeletal-replacement alternatives".into(),
            });
        }
    };
    let specification = FUSED_PARENT_SPECS
        .iter()
        .find(|specification| specification.name == preferred)
        .expect("P-52.1.7 preferred fused parent is registered");
    Ok(P25FusedParentParse {
        graph: specification.graph()?,
        canonical_name: name.into(),
        decisions: vec![
            RuleDecision {
                rule_id: "en.iupac2013.p-25.skeletal-replacement-fused-parent".into(),
                source_section: "P-25.3.2.4".into(),
                summary: "parsed the hydrocarbon-fused-parent skeletal-replacement spelling".into(),
            },
            RuleDecision {
                rule_id: "en.iupac2013.p-52.1.7.general-alternative".into(),
                source_section: "P-52.1.7".into(),
                summary: "classified the skeletal-replacement fused-parent spelling as a general-nomenclature alternative".into(),
            },
        ],
    })
}

pub(crate) fn name_p52_1_7_general_fused_alternative(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    for (preferred, alternative) in [
        ("1H,4H-pentarsolopentarsole", "1H,4H-octaarsapentalene"),
        (
            "[1,3,5,2,4,6]triazatriborinino[1,2-a][1,3,5,2,4,6]triazatriborinine",
            "1,3,4a,6,8-pentaaza-2,4,5,7,8a-pentaboranaphthalene",
        ),
    ] {
        let specification = FUSED_PARENT_SPECS
            .iter()
            .find(|specification| specification.name == preferred)
            .expect("P-52.1.7 preferred fused parent is registered");
        if graph
            .is_isomorphic_to(&specification.graph()?)
            .map_err(invalid)?
        {
            return Ok(NamingResult {
                name: alternative.into(),
                language: NamingLanguage::English,
                kind: NameKind::Systematic,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: vec![
                    RuleDecision {
                        rule_id: "en.iupac2013.p-25.skeletal-replacement-fused-parent".into(),
                        source_section: "P-25.3.2.4".into(),
                        summary: "constructed the hydrocarbon-fused-parent skeletal-replacement spelling".into(),
                    },
                    RuleDecision {
                        rule_id: "en.iupac2013.p-52.1.7.general-alternative".into(),
                        source_section: "P-52.1.7".into(),
                        summary: "selected the general-nomenclature skeletal-replacement alternative on explicit request".into(),
                    },
                ],
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph has no implemented P-52.1.7 general fused-parent alternative".into(),
        rule_area: "P-52.1.7 general skeletal-replacement alternatives".into(),
    })
}

pub(crate) fn name_p25_fused_parent(
    graph: &ChemicalGraphV1,
) -> Result<NamingResult, NamingFailure> {
    graph.validate().map_err(invalid)?;
    if let Some(result) = name_p25_phenalene(graph)? {
        return Ok(result);
    }
    if let Some(result) = name_p25_repeated_fusion(graph)? {
        return Ok(result);
    }
    // P-25.3.2.5.2-.3: exact source parents carrying lambda or indicated-H
    // decoration take precedence over the undecorated two-component family.
    if let Some(specification) = p25_labeled_parent_index().get(&p25_labeled_graph_key(graph)) {
        return Ok(NamingResult {
            name: specification.name.into(),
            language: NamingLanguage::English,
            kind: NameKind::Preferred,
            rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
            decisions: specification.decisions(),
            warnings: Vec::new(),
        });
    }
    // P-25.3.1/P-25.3.2: discover supported two-component fused systems from
    // their molecular graph. The ordinary source examples removed from the
    // finite catalogue and unprinted members of the family both reach here.
    if let Some(result) = name_computable_two_component_fusion(graph)? {
        return Ok(result);
    }
    for specification in FUSED_PARENT_SPECS
        .iter()
        .filter(|specification| !specification.is_component_only())
    {
        let candidate = specification.graph()?;
        if same_fused_parent_inventory(graph, &candidate)
            && (same_labeled_fused_parent(graph, &candidate)
                || graph.is_isomorphic_to(&candidate).map_err(invalid)?)
        {
            return Ok(NamingResult {
                name: specification.name.into(),
                language: NamingLanguage::English,
                kind: NameKind::Preferred,
                rule_set: RuleSetId::IUPAC_BLUE_BOOK_2013_EN,
                decisions: specification.decisions(),
                warnings: Vec::new(),
            });
        }
    }
    Err(NamingFailure::Unsupported {
        feature: "graph is not an implemented P-25 fused parent".into(),
        rule_area: "P-25 fused parent hydrides".into(),
    })
}

fn p25_labeled_parent_index() -> &'static HashMap<String, FusedParentSpec> {
    static INDEX: OnceLock<HashMap<String, FusedParentSpec>> = OnceLock::new();
    INDEX.get_or_init(|| {
        FUSED_PARENT_SPECS
            .iter()
            .copied()
            .filter(|specification| !specification.is_component_only())
            .filter_map(|specification| {
                specification
                    .graph()
                    .ok()
                    .map(|graph| (p25_labeled_graph_key(&graph), specification))
            })
            .collect()
    })
}

fn p25_labeled_graph_key(graph: &ChemicalGraphV1) -> String {
    let mut atoms = graph
        .atoms
        .iter()
        .map(|atom| {
            format!(
                "{}:{}:{}:{}:{:?}:{}",
                atom.id,
                atom.atomic_number,
                atom.isotope.unwrap_or(0),
                atom.formal_charge,
                atom.radical,
                atom.implicit_hydrogens
            )
        })
        .collect::<Vec<_>>();
    atoms.sort();
    let mut bonds = graph
        .bonds
        .iter()
        .map(|bond| {
            let mut endpoints = bond.atoms.clone();
            endpoints.sort();
            format!(
                "{}:{}:{:?}:{:?}",
                endpoints[0], endpoints[1], bond.kind, bond.dative_direction
            )
        })
        .collect::<Vec<_>>();
    bonds.sort();
    format!("{}|{}", atoms.join(";"), bonds.join(";"))
}

fn same_fused_parent_inventory(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> bool {
    if left.atoms.len() != right.atoms.len() || left.bonds.len() != right.bonds.len() {
        return false;
    }
    let signature = |graph: &ChemicalGraphV1| {
        let mut atoms = graph
            .atoms
            .iter()
            .map(|atom| {
                let incident = graph
                    .bonds
                    .iter()
                    .filter(|bond| bond.atoms.contains(&atom.id))
                    .collect::<Vec<_>>();
                let order_sum = incident
                    .iter()
                    .map(|bond| match bond.kind {
                        BondKind::Single => 1u8,
                        BondKind::Double => 2,
                        BondKind::Triple => 3,
                        BondKind::Quadruple => 4,
                        BondKind::Aromatic => 2,
                        BondKind::Dative => 1,
                    })
                    .sum::<u8>();
                (
                    atom.atomic_number,
                    atom.formal_charge,
                    atom.implicit_hydrogens,
                    incident.len(),
                    order_sum,
                )
            })
            .collect::<Vec<_>>();
        atoms.sort_unstable();
        atoms
    };
    signature(left) == signature(right) && fused_wl_fingerprint(left) == fused_wl_fingerprint(right)
}

fn fused_wl_fingerprint(graph: &ChemicalGraphV1) -> Vec<String> {
    let indices = graph
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| (atom.id.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut colors = graph
        .atoms
        .iter()
        .map(|atom| {
            format!(
                "{}:{}:{}:{}:{:?}",
                atom.atomic_number,
                atom.isotope.unwrap_or(0),
                atom.formal_charge,
                atom.implicit_hydrogens,
                atom.radical
            )
        })
        .collect::<Vec<_>>();
    for _ in 0..4 {
        colors = graph
            .atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                let mut neighbors = graph
                    .bonds
                    .iter()
                    .filter_map(|bond| {
                        let other = if bond.atoms[0] == atom.id {
                            Some(bond.atoms[1].as_str())
                        } else if bond.atoms[1] == atom.id {
                            Some(bond.atoms[0].as_str())
                        } else {
                            None
                        }?;
                        Some(format!("{:?}:{}", bond.kind, colors[*indices.get(other)?]))
                    })
                    .collect::<Vec<_>>();
                neighbors.sort();
                format!(
                    "{}|{}|{}",
                    colors[index],
                    neighbors.len(),
                    neighbors.join(",")
                )
            })
            .collect();
    }
    colors.sort();
    colors
}

fn same_labeled_fused_parent(left: &ChemicalGraphV1, right: &ChemicalGraphV1) -> bool {
    let right_atoms = right
        .atoms
        .iter()
        .map(|atom| (atom.id.as_str(), atom))
        .collect::<HashMap<_, _>>();
    if left.atoms.iter().any(|atom| {
        right_atoms.get(atom.id.as_str()).is_none_or(|other| {
            atom.atomic_number != other.atomic_number
                || atom.isotope != other.isotope
                || atom.formal_charge != other.formal_charge
                || atom.radical != other.radical
                || atom.implicit_hydrogens != other.implicit_hydrogens
        })
    }) {
        return false;
    }
    let bond_key = |bond: &crate::graph::BondV1| {
        let mut atoms = bond.atoms.clone();
        atoms.sort();
        (atoms, bond.kind, bond.dative_direction.clone())
    };
    let mut left_bonds = left.bonds.iter().map(bond_key).collect::<Vec<_>>();
    let mut right_bonds = right.bonds.iter().map(bond_key).collect::<Vec<_>>();
    left_bonds.sort_unstable_by(|a, b| format!("{a:?}").cmp(&format!("{b:?}")));
    right_bonds.sort_unstable_by(|a, b| format!("{a:?}").cmp(&format!("{b:?}")));
    left_bonds == right_bonds
}

pub(crate) fn p25_component_graph(name: &str) -> Result<ChemicalGraphV1, String> {
    FUSED_PARENT_SPECS
        .iter()
        .find(|specification| specification.name == name)
        .ok_or_else(|| format!("P-25.8 has no named component `{name}`"))?
        .graph()
        .map_err(|error| format!("{error:?}"))
}

pub(crate) fn p25_component_names() -> Vec<&'static str> {
    // P-25.8/P-26.2.2 join: P-26 may use every executable retained fused
    // parent as an amplificant. Expose the canonical component identities so
    // its inverse does not maintain a second, drifting name registry.
    FUSED_PARENT_SPECS
        .iter()
        .map(|specification| specification.name)
        .collect()
}

impl FusedParentSpec {
    fn is_component_only(self) -> bool {
        // P-25.8 note 1: indicated hydrogen is deliberately omitted from
        // this component-seniority listing.  Its tokens are therefore valid
        // fusion components, but are not automatically complete standalone
        // parent-hydride PINs.
        // P-25.3.5-.7 likewise define attached component treatment; the
        // unlocanted component tokens `benzofuran`, `benzothiophene`, and
        // `indole` must not outrank their complete P-25.2 parent PINs.
        matches!(
            self.source_section,
            "P-25.3.5" | "P-25.3.6" | "P-25.3.7" | "P-25.8.1" | "P-25.8.2"
        )
    }

    fn graph(self) -> Result<ChemicalGraphV1, NamingFailure> {
        parse_smiles(self.smiles).map_err(|message| NamingFailure::InvalidInput {
            message: format!("{} graph fixture: {message}", self.name),
        })
    }

    fn decisions(self) -> Vec<RuleDecision> {
        let mut decisions = vec![RuleDecision {
            rule_id: format!("en.iupac2013.{}", self.source_section.to_ascii_lowercase()),
            source_section: self.source_section.into(),
            summary: format!(
                "recognized the complete fused skeleton of the P-25 parent `{}`",
                self.name
            ),
        }];
        if matches!(
            self.name,
            "1H,4H-pentarsolopentarsole"
                | "[1,3,5,2,4,6]triazatriborinino[1,2-a][1,3,5,2,4,6]triazatriborinine"
        ) {
            // P-52.1.7, PDF p. 441: fusion nomenclature supplies the preselected names for
            // homogeneous and heterogeneous all-hetero fused systems.
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-52.1.7.fusion-preselected".into(),
                source_section: "P-52.1.7".into(),
                summary: "selected the fusion-nomenclature name as the preselected all-hetero fused parent".into(),
            });
        }
        if self.source_section.starts_with("P-25.5")
            || self.name == "8,7-(azenoepietheno)cyclohepta[4,5]cycloocta[1,2-b]pyridine"
            || self.name == "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene"
        {
            // P-52.2.4.4, PDF pp. 444-446: when ordinary pairwise fusion
            // cannot express the full graph, select in order a less-senior
            // parent component, a permitted skeletal-replacement fused
            // hydrocarbon, or a properly formed bridged fused system.
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-52.2.4.4".into(),
                source_section: "P-52.2.4.4".into(),
                summary:
                    "selected the source-authorized limited-fusion, skeletal-replacement, or bridged-fusion PIN construction"
                        .into(),
            });
        }
        if self.source_section == "P-25.1.1" {
            // P-25.1.1, Table 2.7: retained hydrocarbon components keep
            // their printed identity and table seniority; they are not
            // regenerated by analogy with a systematic fusion series.
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-25.1.1.table-2.7".into(),
                source_section: "P-25.1.1".into(),
                summary: "selected a retained hydrocarbon parent from Table 2.7".into(),
            });
        } else if self.source_section.starts_with("P-25.1.2") {
            // P-25.1.2.1-.7: each closed structural family has its own
            // formation rule, minimum size, and exceptions.
            decisions.push(RuleDecision {
                rule_id: format!(
                    "en.iupac2013.{}.family",
                    self.source_section.to_ascii_lowercase()
                ),
                source_section: self.source_section.into(),
                summary: "applied the section-specific systematic hydrocarbon family rule".into(),
            });
        } else {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-25.3.2.4".into(),
                source_section: "P-25.3.2.4".into(),
                summary:
                    "selected the source parent identity before attached-component construction"
                        .into(),
            });
        }
        if self.source_section == "P-25.1.1" {
            // P-53, PDF p. 455, referring to P-25.1: every retained cyclic
            // mancude parent in Table 2.7—not merely the four shortest
            // examples—serves as a fusion component and as an unrestricted
            // preferred parent for derivatives.
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-53".into(),
                source_section: "P-53".into(),
                summary: format!(
                    "selected retained cyclic mancude parent `{}` as a fusion component and unrestricted preferred parent hydride",
                    self.name
                ),
            });
        }
        // P-25.3.3, PDF p. 216: these named fused systems are explicit
        // exceptions to systematic fused-system renumbering. Their
        // traditional locants remain authoritative when the retained parent
        // graph is selected or used as a fusion component.
        if matches!(
            self.name,
            "anthracene"
                | "phenanthrene"
                | "acridine"
                | "carbazole"
                | "xanthene"
                | "thioxanthene"
                | "selenoxanthene"
                | "telluroxanthene"
                | "purine"
                | "cyclopenta[a]phenanthrene"
        ) {
            decisions.push(RuleDecision {
                rule_id: "en.iupac2013.p-25.3.3.traditional-numbering-exception".into(),
                source_section: "P-25.3.3".into(),
                summary: format!(
                    "retained the traditional fused-system numbering of `{}` instead of systematic perimeter renumbering",
                    self.name
                ),
            });
        }
        decisions
    }
}

fn invalid(message: String) -> NamingFailure {
    NamingFailure::InvalidInput { message }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_registered_p25_parent_or_component_builds_the_intended_graph() {
        for specification in FUSED_PARENT_SPECS {
            let graph = specification.graph().unwrap();
            if specification.is_component_only() {
                assert_eq!(
                    p25_component_graph(specification.name).unwrap(),
                    graph,
                    "{}",
                    specification.name
                );
            } else {
                assert_eq!(
                    name_p25_fused_parent(&graph).unwrap().name,
                    specification.name
                );
            }
        }
    }

    #[test]
    fn source_named_numbering_exceptions_keep_their_traditional_locants() {
        let acridine = parse_p25_fused_parent("acridine").unwrap();
        assert!(acridine.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-25.3.3.traditional-numbering-exception"
        }));
        let isoquinoline = parse_p25_fused_parent("isoquinoline").unwrap();
        assert!(!isoquinoline.decisions.iter().any(|decision| {
            decision.rule_id == "en.iupac2013.p-25.3.3.traditional-numbering-exception"
        }));
    }
}
