"""Export a Windows-local TSV cache from the local WSL ChemRecords database.

The exported `name` column is a comparison candidate, not a normative expected
IUPAC name. Normative decisions still come from the reviewed IUPAC/CCS rules.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import os
import sys
from pathlib import Path
from typing import TextIO


def default_chemrecords_root() -> Path:
    for candidate in (
        Path("/mnt/d/Projects/chemrecords"),
        Path("/home/jiajun/chemrecords"),
    ):
        if candidate.exists():
            return candidate
    return Path("/mnt/d/Projects/chemrecords")


def load_chemrecords():
    root = Path(os.environ.get("CHEMRECORDS_ROOT", default_chemrecords_root()))
    sys.path.insert(0, str(root))
    os.chdir(root)
    from sqlalchemy import text
    from backend.database import engine

    return engine, text


def open_text(path: Path) -> TextIO:
    path.parent.mkdir(parents=True, exist_ok=True)
    return path.open("w", encoding="utf-8", newline="")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True, help="TSV path to write")
    parser.add_argument("--manifest", help="optional JSON manifest path")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument(
        "--require-name",
        action="store_true",
        help="export only rows with a non-empty ChemRecords name",
    )
    parser.add_argument(
        "--order-by",
        choices=("id", "random"),
        default="id",
        help="stable id order by default; random uses the database random() function",
    )
    args = parser.parse_args()

    output = Path(args.output)
    manifest = Path(args.manifest) if args.manifest else output.with_suffix(output.suffix + ".manifest.json")
    engine, text = load_chemrecords()

    where = ["smiles is not null", "smiles <> ''"]
    if args.require_name:
        where.extend(["name is not null", "name <> ''"])
    where_sql = " and ".join(where)
    order_sql = "id" if args.order_by == "id" else "random()"
    limit_sql = "limit :limit" if args.limit is not None else ""

    query = text(
        f"""
        select id, smiles, coalesce(name, '') as name
        from chemical
        where {where_sql}
        order by {order_sql}
        offset :offset
        {limit_sql}
        """
    )
    count_query = text(f"select count(*) from chemical where {where_sql}")

    digest = hashlib.sha256()
    exported = 0
    with engine.connect() as conn:
        available = int(conn.execute(count_query).scalar() or 0)
        params = {"offset": args.offset}
        if args.limit is not None:
            params["limit"] = args.limit
        result = conn.execution_options(stream_results=True).execute(query, params)
        with open_text(output) as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for row in result:
                values = [str(row.id), row.smiles or "", row.name or ""]
                line = "\t".join(values) + "\n"
                digest.update(line.encode("utf-8"))
                writer.writerow(values)
                exported += 1

    payload = {
        "schema": "chemsema-nomenclature/chemrecords-tsv-cache/1",
        "source": "local-wsl-chemrecords",
        "generatedAtUtc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "output": str(output),
        "availableRows": available,
        "exportedRows": exported,
        "offset": args.offset,
        "limit": args.limit,
        "requireName": args.require_name,
        "orderBy": args.order_by,
        "columns": ["id", "smiles", "chemrecords_name_candidate"],
        "sha256": digest.hexdigest(),
        "policy": "ChemRecords names are external comparison candidates only; promote to gold only after rule-document review.",
    }
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
