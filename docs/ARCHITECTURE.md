# Architecture draft

The stable bidirectional structure boundary is specified in
[`CHEMICAL_GRAPH_V1.zh-CN.md`](CHEMICAL_GRAPH_V1.zh-CN.md). SMILES and editor documents are
adapters to that graph contract, not the internal naming model.

Structures with haptic coordination, bridging multicenter bonds, or other non-pairwise
interactions use the versioned extension in
[`CHEMICAL_GRAPH_V2.zh-CN.md`](CHEMICAL_GRAPH_V2.zh-CN.md). V1 remains the normal organic graph;
interaction-bearing V2 graphs cannot be silently downgraded.

Executable rule boundaries and the implementation sequence are specified in
[`RULE_ENGINE_SPEC.zh-CN.md`](RULE_ENGINE_SPEC.zh-CN.md) and
[`ROADMAP.zh-CN.md`](ROADMAP.zh-CN.md).

## Pipeline

```text
SMILES input
  -> syntax and dialect validation
  -> owned molecule graph
  -> chemistry perception and explicit assumptions
  -> language-neutral chemistry facts
       paths, rings, characteristic-group occurrences, symmetry and stereo facts
       -> English candidate construction, policy and ranking (IUPAC rule set)
            -> English naming plan and realizer
       -> Chinese candidate construction, policy and ranking (CCS 2017 rule set)
            -> Chinese naming plan and realizer
  -> structured result + trace + coverage status
```

## Why the shared layer matters

Most of the computational difficulty is not vocabulary translation. It is constructing, selecting,
and ranking chemical objects. English and Chinese share graph primitives, chemistry perception,
symmetry analysis, and language-neutral chemical facts. Candidate eligibility and construction are
language-specific by default, as are parent selection, characteristic-group seniority, numbering,
retained-name selection, and name construction. A shared candidate generator is permitted only when
both authorities independently support the same candidate domain. Candidate collections are
semantically unordered; traversal or container order never breaks a tie.

## Proposed modules

- `input`: SMILES dialect contract and graph conversion boundary.
- `graph`: stable atom, bond, component, isotope, charge, radical, aromaticity, and stereo model.
- `perception`: rings, functional features, parent candidates, and stereochemical facts.
- `rules`: versioned rule records and decision predicates.
- `planner`: unordered candidate-domain support and language-specific decision execution.
- `language::en`: English morphology, punctuation, elision, and retained forms.
- `language::zh`: Chinese morphology, ordering, punctuation, and retained forms.
- `trace`: source sections, assumptions, rejected candidates, and unsupported reasons.
- `oracle`: optional research-only adapters; never linked into the production core by default.

## API boundary

`ChemicalGraphV1` is the stable public naming boundary. `NomenclatureEngine::name_graph` and
`NomenclatureEngine::parse_name` are the two authoritative directions; the free functions
`structure_to_name` and `name_to_structure` provide the same contract without requiring callers to
construct an engine. `name_smiles` is only an adapter that parses SMILES into the graph first.

The engine never depends on RDKit or editor-native types. A ChemSema document, SMILES, Molfile, or
another exchange format must be converted to the versioned graph contract before naming. Reverse
parsing returns a graph, not a format-specific serialization. English and Chinese select independent
rule sets through `NamingOptions`; unsupported languages or structures fail explicitly.

## Determinism

For a fixed rule-set version and fully specified molecular graph, output and trace must be
deterministic. Input atom order and equivalent SMILES traversal order must not affect the result.

## Unsupported is a first-class result

Coverage is introduced rule family by rule family. If any required choice depends on an uncovered
rule, the engine returns `unsupported` with the blocking feature and rule area. It must not emit a
partial-looking final name unless the caller explicitly requests a diagnostic partial plan.

Appendix and P-10 source-topic catalogs are reference metadata, not molecular
naming implementations. Their legacy `canonical_name` strings identify historical
representatives only. The graph constructors and name/graph conversion helpers
for those representatives return `unsupported`; a source-section tag cannot turn
an ordinary molecule into a chapter title. Real structural retained-name
inventories remain distinct from these nonchemical topic catalogs.

## Executable mapped organic migration

`chemistry::functional_occurrences` records overlapping C/O/halogen connectivity
facts without assigning a language, parent or suffix. The English
`plan::plan_organic_graph` assigns roles, accounts for all atoms, generates the
complete two-direction numbering set for its bounded parent family and compares
P-14.4 locant keys. Equal keys require an equivalent atom-role pattern; otherwise
selection is unresolved. The caller's tie-break sequence never acquires an
implicit extra spelling criterion.

The existing `preferred::NameConstructionPlan` now has an optional immutable
`MappedNamePlan`. Its parent numbering, functional occurrences, group roles and
substituent attachment trees reference original graph atom IDs. When present,
this structure is authoritative and rendering ignores the legacy lexical hints.
Existing lexical-only construction/parsing remains available with `structure:
None`; callers constructing the Rust struct must supply that field.

The migrated domain is neutral, single-component, isotope-free and stereo-free:
an unbranched saturated C1-C20 carbon parent with optional monovalent halogens,
one alcohol on such a chain, or one acid/acyclic monoester
with an unbranched saturated carbon-chain or benzoic parent. Acid/ester parents
may also carry hydroxy prefixes and monovalent F/Cl/Br/I; an ester's O-bound
residue is an unsubstituted endpoint-attached saturated C1-C20 alkyl chain.
Benzoic parents accept an actual aromatic C6 cycle or its alternating Kekule
form. Prefix multiplicity is bounded by the existing renderer vocabulary.
Charged, isotopic, stereochemical, branched, unsaturated, multiple-acid/ester and
more complex ring/residue domains are not silently admitted to this planner.
Their existing routes remain separate and are not claimed migrated.

The public preferred path and organic helper consume this same plan; the oxygen
helper consumes it for oxygen-containing inputs. The mapped authority precedes
legacy whole-molecule routes. A retained PIN also serves a retained
request; a general retained alternative may require its own route. Recognition
is distinct from failure: outside-domain returns `None`; invalid recognized
chemistry, unresolved candidates and construction failures propagate as errors.

`organic_parser::parse_organic_name` tokenizes the migrated parent/suffix/prefix
grammar into an AST and constructs real atoms and bonds without invoking the
generator. `analyze_organic_name` is a separate optional preferred-form step
whose generator failure is retained as analysis data. Public parsing uses the
direct grammar; an explicit preferred request validates the supplied form after
parsing. The direct AST grammar also applies P-14.4 numbering constraints without calling
the generator, so 5-chlorohexane is rejected independently of spelling comparison.
P-14.3.3's general `2-chloroethanol` therefore parses to the same structure
as PIN `2-chloroethan-1-ol` without itself being labeled a PIN. Legacy inverse
domains still using graph enumeration or generator agreement remain unmigrated.

### Mapped ether extension and remaining repeat boundary (2026-10-23)

The same mapped plan also covers a bounded neutral saturated acyclic C/O ether
domain: one or two isolated O atoms, unbranched topology, a longest carbon-run
parent, and directly attached endpoint C1–C4 alkoxy residues accounting for all
atoms. It preserves the oxygen and residue atom IDs until realization. The
direct AST grammar interprets these simple alkoxy words into real O–C bonds.
This is not recursive substituent completion or general method competition.

GraphV2 adds multicenter interactions, not repeat units. The former P-69.3
`chemsema.polymer-repeat.v1` assumption cannot establish indefinite association.
The old finite-unit-plus-marker constructors are removed. Public V1 and V2
engines reject that marker before finite naming routes, and the four source
polymer spellings explicitly remain Unsupported. A future typed repeat model
is required to restore this capability; this boundary is not final-scope
acceptance. The shared assumption validator also keeps V2 from bypassing the
existing unsupported isotope/stereochemical-composition markers.


### Private naming purpose and descriptor parser ownership (2026-10-23)

`english::context::NamingPurpose` separates a complete public name from the
private isotope/stereo parent-selection pass. Public alkane, hydrocarbon and
oxygen entry points always enter Complete mode and remove caller-supplied
P8/P9 selection flags. The real descriptor wrappers choose the private purpose
explicitly for hydrocarbon, oxygen and acyclic-prefix base analysis. Real
isotopes and stereo elements stay on the graph. The current context prepares a
private compatibility view for old validators; it does not yet replace all
legacy internal flags or provide complete candidate arbitration. Five main
family helpers share the unrepresented-composition rejection used by V1/V2.
Other helper surfaces still need verification before A04 can be accepted.

The public inverse path recognizes an existing, valid leading isotope
nuclide descriptor before generic parent grammars. This is a grammar ownership
boundary: `(2R)` and `[10]annulene` are not isotope tokens. Host or unsupported
representation failures propagate from the isotope parser instead of being
replaced by unrelated parser errors. Embedded descriptors and the remaining
legacy dispatch are not claimed migrated by this change.


### Primary amino occurrences in the shared plan (2026-10-23)

The shared fact layer now records local neutral NH2 connectivity, including
its actual nitrogen and attached atom. That is not a mutually exclusive amine
classification: it can overlap an amide, and it can be attached to silicon.
The mapped planner still requires complete graph accounting and its declared
parent/valence domain before assigning a suffix or prefix role.

Within the existing neutral descriptor-free C1–C20 unbranched domain, one
carbon-bound NH2 may be the principal amine suffix. Subordinate NH2 groups
compose with alcohol, acid, ester and benzoic parents and the existing
halo/hydroxy prefixes. The existing P41 table supplies the senior class;
roles, parent numbering and N attachment IDs remain structured until final
rendering. Aromatic amino acids use the actual benzoic cycle directions.
Open free-valence graphs are declined without deleting their typed topology.
N-substituted amines, multiple amine suffixes, recursive branches, silicon
parents and descriptor combinations are not claimed migrated.

The direct organic AST constructs actual N–C bonds for amino prefixes and
primary amine suffixes. Optional preferred-form analysis consumes the already
parsed graph; the oxygen inverse helper no longer reparses it or mislabels an
amine suffix as an acid class. The public preferred path and amine/organic/
oxygen forward helpers consume this same mapped authority when applicable.
Independent atom/bond targets and offline ChemDraw transfer evidence are in
EN-PLAN-1 runs/20261023-mapped-amino. This is partial B04/C04/E03/E05 work,
not chapter or phase acceptance.


### 2026-10-23: compulsory halogen/chalcogen prefix joins

`FunctionalOccurrence::HalogenChalcogen` records the real carbon attachment,
halogen center and terminal neutral doubly bonded O/S/Se/Te atoms. It is a local
connectivity fact, not a whole-molecule answer or a naming-language classification.
The existing mapped organic plan consumes that occurrence on its saturated-chain
and benzoic acid/ester parents. Center and ligand IDs remain in the substituent
structure through parent selection and P-14.4 numbering. The same P-67.1.4.5 word
operation supplies realization and the separately qualified open-prefix helper.

The P-67 benzene helper now extracts the actual group after verifying the whole
six-carbon cycle, its attachment and all graph attributes. It no longer enumerates
complete candidate molecules. The two P-61 benzene example builders and dispatch
rows, and the separate bromosyl template recognizer, have been retired in favor of
that operation. Three other P-61 source-example dispatches still need migration.

The direct organic AST constructs actual X=Ch bonds from parsed prefix tokens.
Internal replacement counts and outer group multiplicity are separate grammar
fields; framed groups such as `bis(thiochloryl)` and `di(dithiochloryl)` preserve
this distinction even when C1 locants are omitted. Shared final prefix rendering
uses P-16.3.4 for simple numerical/dec units and P-16.3.5 for substituted components.
The inherited mixed-modifier order was corrected under P-67.1.2.3.5: alphabetical
seleno/telluro/thio citation, not the element-seniority iteration order.

Independent tests construct the molecular atoms/edges without either naming
direction. Optional offline reference hooks export those exact targets and compare
provider SMILES using the existing graph adapter and full attributed isomorphism;
they do not add ChemDraw or RDKit to the product runtime. Seven ChemDraw names
agree in the current probe, but five neutral high-valence Cl/Br representations
are outside RDKit's strict valence table and two provider cases have warnings.
Those qualifications remain explicit; graph transfer agreement is not PIN proof.
The migrated plan remains neutral and free of isotope/stereo descriptors, with
bounded simple parents and residues. Full candidate-method competition, recursive
parents and charge-separated resonance equivalence are not completed by this join.


### 2026-10-23: mononuclear parent and residue migration

The existing `MappedNamePlan` now represents a standard mononuclear hydride
parent by its actual element and numbered atom. `Hydrocarbyl` replaces the old
single-only `Alkyl` variant: it preserves ordered child atoms, mapped halo
branches and a typed single/double/triple attachment. Ester alcohol residues
retain the same single attachment. A retained `Phenyl` group carries the full
six-carbon ring; it is a substituent vocabulary structure, not an entire
compound answer. Parent capacity and full atom accounting qualify the domain.
Lambda bonding-number parents decline this standard-parent generator.

Parent-specific candidate generation reuses the shared plan and final writing
rules. P-14.5 orders complete child units before outer multiplication;
P-16.5.1.3.1 determines first/later and compound-group enclosures from those
structures, keeping di/tri outside the enclosed unit. The P-61 scalar methyl
counter and all three remaining whole-example dispatch rows were removed.
Two examples now follow the general residue join; the polynuclear phosphane
algorithm is still an explicit missing capability, with its independent test
retained. The P-67 borane/silane inverse's three whole-name rows are likewise
replaced by the shared direct AST, and its orphan constructors were removed.

The inverse grammar separates organic lexical AST reading from chemical
interpretation under complete-parent vs endpoint-substituent numbering. Child
numbering starts at its free valence; a valid 2-bromoethyl group must not be
reversed as though it were complete bromoethane. Actual bonds and hydrogen
removal construct the joined graph. Selected-form analysis occurs after that
construction. Ambiguous group boundaries and source-invalid citation order
are rejected by grammar/semantic rules rather than a generator equality gate.
An unavailable selected-name analysis does not discard an interpreted graph;
PIN/retained requests still need affirmative status evidence.

This qualified family consumes the existing P-12 domain semantics in public
naming and parse-result properties: carbon-free selected names are preselected,
and organic Al/Ga/In/Tl derivatives remain general-only. The compatibility
result-property bridge reuses the real grammar/typed plan for those names;
this is not a full public category redesign. The current general-systematic
request policy and other families remain separate open C01 work. Descriptor,
charged, recursively branched and polynuclear parent domains are not completed
by this join. The canonical child/parent naming never depends on atom IDs,
storage order, fixture tags or a stored whole-molecule answer.


### Homogeneous parent/halide join (2026-10-23, partial)

`MappedNamePlan::HomogeneousHydride` now uses connected chemical adjacency to
extract a true uniform standard-valence chain, compare both endpoint numberings
by P-14.4 whole-locant and cited-prefix keys, and retain each attached halogen
atom. The inverse `HomogeneousHalideAst` interprets parent/prefix tokens directly,
sharing only lossless atom/bond assembly primitives with other AST interpreters.
Public APIs and P61 helpers consume the same mapped generator. Preselected
carbon-free status cannot fall through a legacy route and become an organic PIN.
A selected-analysis resource limit preserves parsed structure plus a warning.

Current eligibility is carbon-free Si/Ge/Sn/Pb/Bi/P/As/Sb all-single-bond chains
with standard F/Cl/Br/I leaves; N/chalcogen acid-class cases and mixed, lambda,
charged, isotope/stereo or carbon-residue chains remain separate obligations.
This is an actual parent-family algorithm, not an inventory keyed by names or
source examples. The former independent required P2 test remains present and
passes. Broader parent families, complete recursive residues and class/method
competition still require implementation.


### Ionic components composed with mapped organic parents (2026-10-23, partial)

`english::ionic_plan` retains the original charged ChemicalGraphV1 and an
IonicComponentPlan for every original stored component, including each explicit
copy. Each organic component owns its mapped precursor, actual ionic site,
numbering, functional roles and N-substituent attachments. Full attributed
isomorphism groups identical species for count rendering without losing the
original-instance maps. The P72 hydron
restoration is a formal naming operation; it never mutates the input. Shared
MappedNamePlan chooses parent numbering/functional roles; the ionic context
lets the charged-site suffix precede remaining neutral hydroxy prefixes.
No standalone neutral naming result is exposed for that internal precursor.

The mixed atomic-cation profile now accepts each species' independent actual
coefficient, rather than requiring one copy of each. It cites the base cation
names in P65.6.2.1 order and multiplies each complete component independently.
The inverse uses the existing P14 numerical-term grammar through9999 before a
known cation word. Charge balance and the primitive one-anion-species boundary
remain explicit; scaled units keep their interpreted graph when selected naming
is unavailable. Mixed organic-cation and multiple-anion ordering remain open.

`carbon_ion::CarbonIonPlan` supplies actual C hydron/hydride-removal operations
through the same component interface. It retains all signed C atom sites,
including net-zero zwitterionic parents. The shared mapped neutral reference
keeps atom IDs; actual negative then positive sites decide numbering before
halo prefixes. Written cumulative suffixes cite cationic before anionic units.
The direct AST interpreter has an IonicParent domain: neutral halo numbering
cannot reject a reference before its actual ion sites are applied. Missing
generic charge positions are not assigned to C1; the specific terminal cation
method remains distinct. Complete parent roots and AST carbon counts must agree.
The covered two-carbon zwitterion answer row and builder are retired. General
radical/ionic suffix joins and radical-vs-free-valence public contracts remain
open; the observed en052 radical trace failures are not erased by this work.

Direct ionic grammar builds real charged components from an organic AST. The
public IonicNameAnalysis stores every supplied IonicComponentAst, including
both organic sides of a salt, and the input designation separately from the
preferred Result. Identifier remapping updates the component/site bindings
when graphs are joined. Standalone organic anions retain their own P12/P72
properties; retention of one component does not transfer to a binary salt.
A chemically interpreted
structure survives unavailable selected analysis; only explicit PIN requests
need exact selected-spelling evidence. Common legacy parse output still reports
canonical properties, with input-form evidence/warnings; cross-family typed
input properties remain C01 work. Systematically constructed ionic PINs can
satisfy a systematic construction request while retaining Preferred status;
the ionic plan proves that construction before common final writing validation.
No global old-route category bypass is introduced.

Anion multiplication consumes mapped substitution facts and the existing P16
MultipliedComponent operation. Locanted/numerical/dec simple components use basic
prefixes with parentheses; substituted parent units use complex prefixes.
Inverse outer counts are separated from complete internal anion words; an
unframed tetradecanoate/dichloroacetate overlap is not resolved by cation charge.
P14.3.4.6 single-position omission applies to retained acetic acid and its
functionalized anion/ester basis; the separate general ethanoate construction
keeps explicit prefix locants. Both rules have independent source-counterexample
red/green evidence, discovered after a previous broad green test run.

Covered full-salt answer rows and ordinary P63/P65 candidate-molecule generation
were removed. Current ionic scope is one actual cation instance from the reviewed
vocabulary plus identical singly charged O-anions, with compressed or explicit
anion multiplicities preserved. Multiple cations, mixed anions, polyacids,
multiple deprotonation, branch/ring/chalcogen/peroxy expansion and formula-unit
normalization are remaining obligations. In particular tert-butoxide is outside
this mapped unbranched domain; its source-mandated retained preference cannot be
waived by accepting an ordinary systematic PIN.


### Primary-aminium composition migration (2026-10-23)

The existing IonicNamePlan now distinguishes actual oxygen-anion and primary-aminium sites. Primary organic N(+1)/H3 on a saturated carbon chain, standalone or with one atomic halide(-1), retains the original graph and all atom mappings. Only a private neutral NH2 reference enters the common organic parent/numbering/prefix plan. The designated nitrogen selects the suffix; remaining NH2 groups become amino prefixes, including partial polyamine salts (P73.1.2.1/P77.1.1-.2). The direct inverse interprets aminium and optional halide syntax through the organic AST before independent canonical analysis. The old whole-example diamine chloride row and orphan graph builder are retired.

N-substitution, oxygen-bearing joins, polycations and mixed/count-normalized salts are still required full-product work; this unit does not close their domain or the whole A04/H02/H03 steps. Neutral polyamine selection remains unchanged outside the private ionic reference.


The same ionic site now admits2–4 actual unbranched all-carbon N-C residues. Carbon-chain seniority uses source skeletal-atom count; tied identical plain chains are interchangeable graph branches. Each other residue retains its N attachment and full ordered atom set until N-prefix realization. H=4-degree includes zero-H quaternary N. The internal NH2 primary-parent reference is formed after removing mapped substituent residues, not by pretending a quaternary N can be deprotonated.

The N-locant AST supports simple alkyl prefix groups and source-framed numerical roots. General azanium and quaternary ammonium are directly interpreted as component/branch ASTs; canonical aminium selection is subsequent and their GeneralSystematic identity is retained. Five covered general-name salt rows and four preferred P62 salt rows are retired along with the N-methyl engine row. Complex N-prefix grammar declines before basic-multiplier count validation; it is not called chemically invalid merely for using bis/tris. The dedicated legacy preferred P62 parser retains rejection of printed general forms, while the public general parser accepts them.

Twenty independent current aminium structures are specified as atoms/edges/charge/H; general-form variants map to the same independently constructed graphs. No generator builds the target structures. Ring/branched/unsaturated/functionalized multi-residue comparison, polyvalent mixed ions and stereo/isotope composition remain full English obligations.


### Carbon radical-ion components and whole-salt qualification (partial)

P75.2 radical/charge operations now enter the existing IonicComponentPlan and
IonicComponentAst. Every original component retains its full graph, count,
parent numbering, charged sites and molecular radical sites. Joining ASTs
remaps both roles independently, including their coincidence on one atom.
Only a recognized radical-ion operation admits a spin-bearing component;
closed-shell atomic/aminium/oxygen recognizers cannot consume it.
Standalone graph naming uses this same ionic plan, while direct standalone
parsing retains its explicit Molecular/Substituent/Legacy context contract.

P77.1.1 organic-base salts, P77.2.1 alcohol-derived salts and P77.3.1 organic
acid salts provide outer applicability predicates. Each component must also
satisfy the requested qualification. A named carbanion plus sodium, or a
carbocation plus halide, does not acquire a proved whole-salt PIN merely from
component PINs. Direct structural interpretation remains available without
certifying a whole-name designation. Component general_form properties stay
in their own AST and do not independently certify the complete salt.
Component warnings survive composition; known general C2+ radical cations
can participate in explicitly requested general acid-salt names without a PIN
claim. Unreviewed outer rules are unavailable even for an explicit general
request, rather than silently being called valid general nomenclature.

Carbon component outer multiplication, arbitrary/mixed organic species,
other parents, stereochemistry/isotopes and full NameKind migration remain
required work. Existing exact graph isomorphism preserves stored counts;
formula-unit comparison of compressed versus explicit repeated components
expands test copies only, preserving authoritative inputs and all attributes.


For recognized ionic names, the optional qualification now also reaches
NamingResult and V1/V2 NameParseResult iupac_designation accessors via
qualified_public_name_designation. Unknown is not refilled from the legacy
Systematic tag. Request eligibility and category trace decisions use the same
optional interface. The infallible public_name_designation is retained only
as documented compatibility; broader route-declared fallback and inconsistent
legacy input/request policies remain C01 migration work. No new designation
enum is introduced.


### Exact supplied-name analysis (2026-10-23, C01 partial)

`analyze_name` and `analyze_name_v2` interpret the structure without a name-kind
admission requirement. They return the actual graph, separately stored supplied
and canonical `NameProperties`, the original input requirement Result, and an
optional independently requested graph-to-name Result. Failure of a PIN/retained
check or output selection does not erase the interpreted graph. Defaults require
an explicit unambiguous semantic role, not legacy radical/substituent inference.

The existing public parsing paths consume the same grammar-carried evidence for
the migrated organic/ionic/carbon-radical domains and graph-checked retained
vocabularies. A different canonical spelling cannot qualify the supplied spelling.
`NameKind::Systematic` is the compatibility policy for generally permitted IUPAC
use, including preferred, retained and preselected names. It does not force a
nonpreferred alternative or relabel an actual PIN. Input requests do not rewrite
the canonical spelling or its decision trace.

An unknown property remains None with an explicit qualification issue. Retention
and general-use permission are independent positive facts, so a retained ocene
parent need not acquire a guessed PIN/general-only designation. Owning V2 grammars
preserve full interaction graphs and perform outer canonical selection optionally.
Some source parsers still internally compare generated candidates; no claim of
complete inverse-grammar migration is made. Unmigrated legacy paths retain their
old compatibility behavior, while the new analysis explicitly reports missing
supplied-name evidence. Full result-construction metadata, uniform ownership of
legacy failures and the richer error taxonomy remain C01 obligations.


### Executable family ownership and failure outcomes (C01/C02 partial)

`FamilyAttempt` distinguishes NotApplicable from an owned Result, using existing
whole-graph matching or generated structural recognition. GraphV2 gathers its
seven P69 families before qualification and selection. Ineligible general-only
constructions cannot gain a PIN through V1 fallback. Different surviving names
without a rule comparator yield Unresolved; duplicate named candidates may merge
traces. Same-family general request alternatives use the documented request
policy, not an inter-family chemical priority. Internal source/example ordering
and inverse grammar dependencies are not claimed fully migrated.

Public NamingFailure additionally distinguishes Unresolved with structured
causes, ResourceLimit with actual/limit, and Internal for a violated promised
construction invariant. Parsed graphs survive failed optional analysis. Legacy
parser nonmatches have diagnostic provenance only; they do not establish the
chemical family of an unknown input. Comparison tools report these outcomes
separately. Full legacy ownership, typed candidate comparison, rich-result
metadata and source conflict adjudication remain required work.


### Unsaturated mono/dinitrile parent composition (2026-10-25, partial)

The existing mapped organic plan now assigns one or two actual terminal CN
occurrences to an incorporated acyclic suffix parent. A distinct
UnsaturatedCarbonChain family keeps original C=C/C#C edges and atom mapping;
other saturated family projections retain their eligibility. Parent numbering
compares suffix sites, all multiple bonds, double bonds, detachable prefix
sets, then citation-order positions (P14.4/P31/P66). Retained benzene/Kekule
edges do not enter that ene/yne comparison. Existing hydroxy/amino/halo and
rooted chalcogen prefixes compose through the same mapped attachments.

OrganicNameAst retains explicit parent multiple-bond orders/locants and a
mono/dinitrile suffix operation. Its interpreter builds every real carbon,
nitrogen and bond, independently of preferred naming. Conflicting bond
positions and overvalence are rejected before optional selected-form analysis.
The straight-chain dinitrile enumeration and its old inverse constructors,
plus three migrated whole-compound answer rows, have been removed. Genuine
retained parent vocabulary and nonmigrated ring/branched/class routes remain.
Full branching, isotopes/stereo, budget generalization and complete method
competition are still open; no new whole-step acceptance is claimed.


### Carbonyl prefix roles under senior suffixes (2026-10-25, partial)

Existing overlapping Carbonyl facts now become mapped OxoPrefix assignments
under nitrile/acid/ester suffix parents, keeping actual C=O connectivity.
Principal acid/ester oxygen is already consumed and never counted twice.
Actual CN-adjacent carbonyl retains P41/P66 acyl-cyanide class priority;
heteroatom-bound carbonyls with possible senior derivative ownership decline
this nitrile suffix slice rather than receiving a false PIN. The separate
SubordinateNitrileGroup fallback now retains only its unmigrated imino branch.

The shared direct AST makes an oxo C=O bond independently of generation.
Source-permitted alpha-oxo nitrile spellings retain GeneralSystematic status;
subsequent class analysis can select the corresponding acyl cyanide. A generic
oxygen inverse helper may not classify an amine/nitrile suffix as an acid
merely because an alkoxy prefix is present. These changes do not implement
all amides, chalcogen carbonyl analogues, arbitrary rings or full source-name
qualification; those obligations remain in the full English plan.

## Primary amide join, 2026-10-25

PrimaryCarboxamide is a local actual C/O/N occurrence, not a molecule-wide family tag. PrincipalAmide keeps actual suffix atoms and N-H accounting in MappedNamePlan; cyano and existing subordinate groups retain their own mappings. The direct Amide AST constructs actual atoms before preferred analysis. Primary-amide composition is bounded; functionalized N children still require a rooted recursive plan. Retiring a wrong whole-compound answer exposes Unsupported and preserves the corrected source-positive failure until that composition is implemented.

## Rooted functional N children, 2026-10-25

A rooted carbon child represents its actual atoms, chain numbering, attachment carbon and typed hydroxy/halo/amino branches. Closed-molecule seniority does not replace the attachment role with an alcohol suffix. Each carbon component is accounted completely; N-separated child components must be disjoint and may not reconnect to the enclosing parent. Nested subordinate amino groups use the same child classifier.

MappedAmidePlan retains the original full graph separately from its primary-amide reference. The existing parent planner selects the corresponding acid-derived parent and ordinary prefix roles; final rendering adds actual N children with single-amide N locants. Direct Amide AST construction supplies actual N-C links and hydrogen counts before optional preferred analysis. Public V1/V2 paths and the owning section wrappers consume this same operation.

Derived enclosing depth is shared between rendering and supplied-word qualification in the bounded acyclic/phenyl N family. Round/square/curly cycles and outer multiplicity preserve nesting. Intrinsic fused/spiro/added-H punctuation is outside this family and must not be counted as ordinary derived marks. Parent and child bond maps retain their identities; unknown child functions, reconnecting rings, isotope/stereo/charge domains and larger graphs are not silently projected into this family. Branched/unsaturated rooted children, multiple amide N sites and remaining complex amide families still require migration; this is not full P-66 implementation.

## Actual ene/yne bonds in rooted N children, 2026-10-25

Mapped Hydrocarbyl and inverse N/mononuclear carbon-residue AST nodes retain parent_multiple_bonds in their own atom-path numbering. Saturated constructors explicitly use an empty map. Word realization reuses the existing unsaturated stem algorithm; free-valence numbering precedes actual multiple bonds and detachable prefixes. The inverse constructs those bonds and checks actual H capacity before N attachment; unlocanted exhaustive modifiers reserve both external and internal bond order. Fixed senior mother composition uses these nodes recursively. The child-only checkpoint originally left mixed principal-amine selection unresolved; the following migration supersedes that limitation for the declared linear domain.

## Actual principal-amine decision program, 2026-10-25

Every eligible N-separated residue is classified before selection. Unknown residues cannot silently lose to a known parent. The existing run_decision_program applies registered family-specific ring/chain and carbon-only chain criteria, retains every equal survivor and records actual reductions. Residual non-equivalent candidates stay unresolved; a lexical fallback is not a criterion. The selected parent and losing N children retain actual bond maps and attachment atoms. Neutral and aminium consumers carry the comparison steps into returned decisions.

Direct P62 and public V1/V2 parsing consume the same actual Amine AST and plan; General parent methods remain separate from preferred selection. C2 parent and substituent omission contexts differ: locanted ethenyl modifiers retain free-valence1, while full-uniform replacement has its own source rule. Trace IDs for bounded mapped operations are registered Partial and validated; this does not certify full chapters or all legacy traces. Branched/other ring families and further parent criteria remain explicit next work.

2026-10-25 branched N-child checkpoint (partial): actual root-containing carbon-tree paths and recursive off-path atom maps now compose through the shared residue plan and direct CarbonChild inverse AST. Four independent native inputs previously Unsupported now name correctly; nested carbon branches,16 ID/storage permutations, exact atom coverage, and the real tert-butyl retained/General distinction are checked. Two discovered applicability regressions were repaired without weakening assertions. Final23-module regression passes183 checks; all-target compilation and seven rebuilt native complete inputs pass on the same code identity. Whole branched mother migration, full candidate protocol/step traces and full English scope remain open; EN-PLAN-1 stays3/60,15/500(3%).

2026-10-25 functional carbon-tree parent checkpoint (partial): actual suffix anchors now constrain shared P44/P45 parent candidates, off-path carbon groups remain recursive mapped children, and real survivor steps reach public results. Two former native Unsupported amide/nitrile combinations now name correctly; three prior acid/alcohol selection controls and a separate N-ethyl join remain correct. Direct CarbonChild inverse grammar qualifies the written parent mapping independently of regenerated strings. A common-amino retained-parent counterexample remains PIN-Unresolved while verified General construction and parsing remain available. The inherited P103 strict card claim was corrected; full retained/configuration rules remain open. Branched dinitrile and unsaturated diamine joins preserve all suffix sites and actual double bonds in both directions. Final26-module regression passes208 checks, all-target compilation passes, and14 rebuilt native full-input targets match expected behavior (13 names,1 expected Unresolved) on one code identity. Whole English scope remains incomplete; EN-PLAN-1 stays3/60,15/500(3%).

### Classical principal carbonyl composition (2026-10-25, partial)

`plan_organic_graph` now classifies real Carbonyl occurrences as aldehydes or classical ketones only after inspecting their carbon attachments, bond orders and hydrogen counts (P41/P64.1.1/P66.6.1). Every principal C/O pair survives as a GroupAssignment; lower ketones become Oxo attachments below aldehyde or existing senior functions. The common carbon-tree candidate protocol preserves all suffix sites and actual parent unsaturation. The final functional realizer consumes selected locant vectors; prefixes and recursive carbon children retain the existing common realization.

`OrganicPrincipalAst::{Ketone,Aldehyde}` and `OrganicPrincipalGroupAtoms::Carbonyl` construct oxygen bonds directly. Suffix/parent token parsing reuses the hydrocarbon grammar without naming a candidate graph. Ordinary carbonyl inputs enter this path before the legacy oxygen enumeration. Prefix construction cannot replace CHO hydrogen or change the declared classical carbonyl into an acyl heterone. Inferior numbering retains its graph with unknown qualification; optional PIN analysis remains separate. Retained formaldehyde/acetaldehyde PIN and general methanal/ethanal/acetone properties remain distinct.

This migrates neutral ordinary acyclic C1-C20 parent slices only. General aryl/ring/external aldehydes, pseudoketones, stereo/isotope, method competition and resource-generalized parents remain full-plan obligations. Existing separately owned families decline this AST without being flattened into its chain model. Independent target tests and offline RDKit comparison cover actual ordinary chemical graphs, not full-book PIN correctness.

### Retained carbonyl source policy (2026-10-25, partial)

The existing organic AST now stores CarbonylParentSpelling separately from structural suffix roles. Acetone is a substitutable retained General parent under P64.2.1.2. Source qualification consumes the same actual-occurrence P41 class selector as parent planning, without requesting preferred-parent selection or renderer agreement. A written retained General parent may therefore differ from the PIN parent. Senior nitrile/acid/aldehyde roles are not hidden by a retained ketone word. Other carbonyl source variants keep their existing policies.

For one complete modifier on acetone, P14.3.4.3 terminal symmetry proves the omitted site. The limited unlocanted two-to-four simple-halogen case reports Ambiguous because both same-end and opposite-end allocations exist. This is not a general omitted-locant allocator. Prefix citation order and repeated carbonyl suffix citation order are checked independently of sorted structural numbering keys; an unknown source spelling can still yield a real graph. Broader General grammars, retained parents, mixed partial omissions and full source qualification remain required.
