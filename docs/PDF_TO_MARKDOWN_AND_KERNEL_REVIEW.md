# PDF-to-Markdown and kernel-review workflow

This is a source-verification technique for the rule passages needed by the active work package, not a separate chapter-by-chapter development schedule. Scheduling and agent use follow AGENTS.md and DEVELOPMENT_WORKFLOW.zh-CN.md.
Its purpose is to make the reviewed Markdown the durable implementation basis,
so a resolved PDF page is not repeatedly reopened for ordinary rule work.

## One-way source flow

1. Read the sections needed by the active public-behavior change; follow necessary cross-references and reuse dated verified source records. Do not restart full-book transcription for each package.
2. Start from local text extraction only as a transcription aid.
3. Visually inspect every page in the batch, including headings, continuation
   paragraphs, tables, notes, formulae, structures, captions, and footnotes.
4. Immediately repair the corresponding section Markdown. Record rules in our
   own words and preserve exact section and page references.
5. Record the necessary minimal examples and rule references in our own words, respecting source copyright. Link independent full-structure targets for the applicable changed behavior; do not copy all printed examples as a prerequisite to a bounded code change.
6. Use the printed systematic name to obtain a PubChem structure only when a
   complex drawing is inefficient or ambiguous to reconstruct. PubChem is a
   structure aid; the PDF remains authoritative for the rule and name status.
7. Reopen a reviewed page only when its Markdown carries an explicit unresolved
   visual question or a later cross-reference exposes a conflict.

## Required section content

Each leaf-section Markdown record must contain:

- the exact PDF page span and current visual-review status;
- paraphrased normative instructions, priorities, exceptions, notes, and
  cross-references;
- the applicable behavior and necessary independent structure targets, with exact source references; full-step acceptance must still account for all normative obligations;
- the distinction between preferred, preselected, retained, general, rejected,
  and merely illustrative names;
- the real public Rust path that consumes the rule, or an explicit statement
  that no such path exists;
- one of these code-review conclusions: `general-rule`, `partial-general-rule`,
  `example-only`, `fake-roundtrip`, `wrong-priority`, `missing`, or
  `explicit-unsupported`;
- any architecture pattern that recurs across multiple reviewed rules.

Page tracking prevents omissions but is not implementation evidence. Tests,
section counts, and audit labels likewise do not replace the source-to-kernel
mapping above.

## Strict prohibition on special cases

Do not add a branch, registry entry, exact-name parser, exact-graph matcher, or
whole-name fixture merely to reproduce one printed example. A code change is
allowed only when it implements or corrects a general operation, candidate
predicate, ordered rule criterion, name-grammar production, graph invariant,
or explicit unsupported boundary stated in the reviewed Markdown.

Printed examples verify a general rule; they do not define the implementation.
At least one nonprinted graph must exercise every new general code path.

## Architecture extraction

While reviewing, record repeated semantics rather than preserving current file
boundaries. Refactoring candidates include:

- graph transformations and fragment/free-valence operations;
- unordered candidate construction;
- ordered, short-circuiting decision criteria;
- typed naming operations and a language-specific name AST;
- shared grammar productions for realization and parsing;
- source-linked decisions and explicit unsupported results.

An abstraction is justified by repeated reviewed rules, not by the size or
shape of the legacy Rust module that happens to contain them.
