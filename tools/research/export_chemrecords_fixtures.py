"""Export small, committed comparison-only fixtures from WSL ChemRecords.

The exported records are deliberately not gold names. They are real-structure
sample anchors used to discover edge cases and stress the public APIs after a
normative rule has been implemented from the reviewed rule documents.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any


FAMILIES = ("p61-prefixes", "p62-amines", "p63-hydroxy", "p63-ethers")


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def run_query(family: str, limit: int) -> dict[str, Any]:
    root = repo_root()
    rel_script = "tools/research/query_chemrecords.py"
    if platform.system() == "Windows":
        windows_root = str(root).replace("\\", "/")
        wsl_repo = subprocess.check_output(
            ["wsl.exe", "wslpath", "-a", windows_root], text=True
        ).strip()
        command = [
            "wsl.exe",
            "bash",
            "-lc",
            f"cd {json.dumps(wsl_repo)} && python3 {rel_script} --family {family} --limit {limit}",
        ]
    else:
        command = [
            "python3",
            str(root / rel_script),
            "--family",
            family,
            "--limit",
            str(limit),
        ]
    raw = subprocess.check_output(command, text=True)
    return json.loads(raw)


def stable_case_id(family: str, bucket: str, row: dict[str, Any]) -> str:
    source_id = row.get("id", "")
    inchikey = row.get("inchikey") or ""
    basis = f"{family}:{bucket}:{source_id}:{inchikey}"
    digest = hashlib.sha256(basis.encode("utf-8")).hexdigest()[:16]
    return f"chemrecords-{family}-{bucket}-{digest}"


def normalize_rows(family: str, payload: dict[str, Any]) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for bucket, rows in payload.get("samples", {}).items():
        for row in rows:
            record = {
                "schema": "chemsema-nomenclature/external-comparison-fixture/1",
                "id": stable_case_id(family, bucket, row),
                "assertion": "comparison-only",
                "source": {
                    "system": "local-wsl-chemrecords",
                    "family": family,
                    "bucket": bucket,
                    "sourceId": row.get("id"),
                    "chemicalCountAtExport": payload.get("chemicalCount"),
                },
                "compound": {
                    "name": row.get("name"),
                    "smiles": row.get("smiles"),
                    "formula": row.get("formula"),
                    "inchikey": row.get("inchikey"),
                },
                "policy": {
                    "normativeAuthority": False,
                    "mayBecomeGoldOnlyAfterRuleReview": True,
                    "notes": "ChemRecords samples are fixture-discovery inputs only; Blue Book/CCS rule documents decide expected preferred names.",
                },
            }
            records.append(record)
    return records


def write_jsonl(path: Path, records: list[dict[str, Any]]) -> str:
    text = "".join(json.dumps(record, ensure_ascii=False, sort_keys=True) + "\n" for record in records)
    path.write_text(text, encoding="utf-8")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=8)
    parser.add_argument("--output-dir", default="cases/external/chemrecords")
    args = parser.parse_args()

    root = repo_root()
    output_dir = root / args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    all_records: list[dict[str, Any]] = []
    family_counts: dict[str, int] = {}
    for family in FAMILIES:
        payload = run_query(family, args.limit)
        records = normalize_rows(family, payload)
        family_counts[family] = len(records)
        all_records.extend(records)

    jsonl_path = output_dir / "p6-comparison-samples.jsonl"
    digest = write_jsonl(jsonl_path, all_records)
    manifest = {
        "schema": "chemsema-nomenclature/external-fixture-manifest/1",
        "source": "local-wsl-chemrecords",
        "mode": "comparison-only-fixture-discovery",
        "generatedAtUtc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "families": list(FAMILIES),
        "limitPerBucket": args.limit,
        "recordCount": len(all_records),
        "familyRecordCounts": family_counts,
        "files": [
            {
                "path": "cases/external/chemrecords/p6-comparison-samples.jsonl",
                "sha256": digest,
                "recordCount": len(all_records),
            }
        ],
        "policy": "Do not use ChemRecords names as normative expected names. Promote an item only after the corresponding rule section is reviewed and independently tested.",
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
