# ChemRecords shared local source

ChemRecords is maintained as a sibling project, not as vendored data inside
`chemsema-nomenclature`.

- Windows project: `D:\Projects\chemrecords`
- WSL path: `/mnt/d/Projects/chemrecords`
- Legacy upstream fallback: `/home/jiajun/chemrecords`
- Importer project: `D:\Projects\chemrecords-importer`

The nomenclature project consumes ChemRecords through read-only research tools:

- `tools/research/query_chemrecords.py`
- `tools/research/export_chemrecords_fixtures.py`
- `tools/research/export_chemrecords_tsv.py`

Those tools prefer `/mnt/d/Projects/chemrecords` when called through WSL and
fall back to `/home/jiajun/chemrecords` only if the shared Windows project is
missing.

ChemRecords names are comparison candidates only. They are excellent for
finding unsupported structure families, mismatches, parser holes, and regression
clusters, but they are not normative expected names. Promote a ChemRecords case
to a gold test only after the relevant Blue Book or CCS rule section is reviewed
and the expected name is justified from the rule database.

The full database, dumps, vendor catalogs, UI, and database-management code stay
in the sibling ChemRecords project. This repository commits only deterministic
small samples and manifests under `cases/external/chemrecords/`.
