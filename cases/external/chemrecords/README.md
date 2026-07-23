# ChemRecords comparison fixtures

This directory contains small, committed, comparison-only samples exported from the shared local ChemRecords project.

These records are useful as real-structure probes for Chapter P-6 rule work, but they are not normative authority:

- ChemRecords names are never accepted as Blue Book or CCS gold names by themselves.
- A record may become a gold or original-reviewed test only after the matching rule section has been reviewed and implemented independently.
- The full ChemRecords database and management system live outside this repository as the sibling
  project `D:\Projects\chemrecords` (`/mnt/d/Projects/chemrecords` from WSL). This directory stores
  only deterministic sample anchors plus a manifest hash.

Regenerate the committed sample set from Windows with:

```powershell
python tools/research/export_chemrecords_fixtures.py --limit 8
```

The exporter calls WSL read-only, runs `tools/research/query_chemrecords.py`, prefers
`/mnt/d/Projects/chemrecords`, and writes:

- `p6-comparison-samples.jsonl`
- `manifest.json`
