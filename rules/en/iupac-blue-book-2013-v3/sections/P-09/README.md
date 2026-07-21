# P-09 stereochemistry implementation contract

This directory contains the working rule cards for Blue Book Chapter P-9
(`P-90` through `P-94`). The generated per-section cards are not sufficient
evidence by themselves while their status is `draft-from-raw` or
`draft-heading-only`.

## Whole-chapter completion standard

Chapter P-9 may be called implemented only when every strict leaf in the
chapter has all of the following:

- an executable rule summary distilled from the reviewed source pages, not
  only a heading;
- a stable `en.iupac2013.*` rule id registered in the public rule registry;
- public `structure_to_name` and `name_to_structure` coverage where the section
  is bidirectional;
- at least one reviewer-generated positive case, negative case, boundary case,
  and atom/bond/stereo relabeling invariant when the rule touches graph
  structure;
- evidence-v2, section-audit, rule-card, and priority/conflict ledger entries
  that cite the implementation symbols and tests;
- no reliance on fixed fixture-string lookup for a promoted whole leaf.

## Runtime layers required for P-9

The implementation must be layered in this order:

1. `ChemicalGraphV1` typed stereo validation: tetrahedral, double-bond, and
   enhanced stereo storage without treating `R/S`, `E/Z`, `r/s`, `M/P`, or
   `seqCis/seqTrans` as raw graph identity.
2. CIP perception and ranking:
   - stereogenic-unit eligibility;
   - Sequence Rule 1a atomic-number comparison;
   - Sequence Rule 1b duplicate-atom expansion for multiple bonds;
   - Sequence Rule 2 isotope mass comparison;
   - Sequence Rules 3, 4a, 4b, 4c, and 5 where descriptor priority or
     numbering depends on stereochemical units.
3. Descriptor assignment:
   - `R/S` for supported tetrahedral units;
   - `E/Z` and `seqCis/seqTrans` for supported double-bond units;
   - `r/s`, `M/P`, relative/rac/ambo, and conformational descriptors only after
     their graph semantics are represented.
4. Descriptor placement and canonicalization:
   - correct descriptor locants;
   - omission rules for unambiguous single units;
   - multi-unit ordering that remains stable under atom, bond, component, and
     stereo-array relabeling.
5. Name parsing:
   - accepted descriptors must construct the corresponding typed stereo graph;
   - malformed or adjacent-section descriptors must be rejected or routed to the
     exact section that owns them;
   - parsing must canonicalize non-preferred but valid descriptor placement.

## Current implementation boundary

The current public P-9 runtime has a graph-semantic partial implementation for
simple organic host names:

- tetrahedral `R/S` descriptor prefixes over supported saturated carbon centers;
- carbon double-bond `E/Z` descriptor prefixes over supported acyclic alkene
  hosts;
- canonical omission of the E/Z locant for a single unambiguous double bond;
- locant retention and stereo-aware numbering direction for multiple double
  bonds;
- a bounded CIP comparator used by descriptor assignment for supported
  tetrahedral and alkene stereo units;
- `rac-` parsing/rendering as a graph-level stereochemical assumption for the
  currently supported host names.

This is implementation progress, not Chapter P-9 completion. It must remain
`partial` until the whole-chapter standard above is met.
