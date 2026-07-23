#!/usr/bin/env python3
"""Build and audit the Chinese CCS 2017 rule-atom ledger.

This is deliberately independent from the English Blue Book ledger.  The
English rule set is `en-iupac-blue-book-2013-v3`; the Chinese rule set here is
`zh-ccs-organic-nomenclature-2017`.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[2]
RULE_SET = "zh-ccs-organic-nomenclature-2017"
PDF = ROOT / "reference" / "normative" / "zh" / "CCS_Organic_Nomenclature_2017.pdf"
RAW_ROOT = ROOT / "research" / "raw" / RULE_SET
SECTIONS = ROOT / "coverage" / "ccs-organic-nomenclature-2017-sections.json"
LEDGER = ROOT / "coverage" / "rule-atoms" / f"{RULE_SET}.json"

BODY_START_PDF_PAGE = 28

SECTION_HEADING = re.compile(r"^([1-9](?:\.\d+){0,7})\s+(.{1,120})$")
CHAPTER_HEADING = re.compile(r"^第\s*([1-9])\s*章\s+(.+)$")
DOT_LEADER = re.compile(r"[·\.]{4,}")
PRINTED_PAGE_HEADER = re.compile(r"^·?\d+·?\s*有机化合物命名原则\s*$|^第\s*\d+\s*章.*·\d+·$")
RULE_HINT = re.compile(
    r"(应|须|必须|需|需要|可|可以|采用|使用|用于|构成|命名|称为|表示|省略|排列|顺序|"
    r"优先|选择|确定|加|置于|写作|见|参见|参考|当|若|如果|如|除|但|不得|不能|不宜|不|仅)"
)
ENUM_HINT = re.compile(r"(包括|分为|有|为|即|下列|如下|如|等|以及|和|或|表|六个|几个|一类|类型)")
EXCEPTION_HINT = re.compile(r"(除|但|不得|不能|不宜|不|仅|少见|例外)")
CROSS_REF_HINT = re.compile(r"(见|参见|参考|第\s*\d+\s*章|\b[1-9](?:\.\d+){1,7}\b)")
EXAMPLE_HINT = re.compile(r"^例[:：]|例[:：]")


@dataclass
class SourceUnit:
    id: str
    kind: str
    digest: str
    preview: str


@dataclass
class Finding:
    section: str
    severity: str
    message: str


@dataclass
class Report:
    schema: str = "chemsema-nomenclature/zh-ccs-rule-atom-accounting-audit/1"
    rule_set: str = RULE_SET
    checked_sections: int = 0
    estimated_source_units: int = 0
    accounted_atoms: int = 0
    findings: list[Finding] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.findings


def digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def load_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def normalize_text(text: str) -> str:
    text = text.replace("\u00a0", " ")
    text = re.sub(r"[ \t]+", " ", text)
    return text


def extract_pdf_pages() -> list[dict[str, Any]]:
    reader = PdfReader(str(PDF))
    pages: list[dict[str, Any]] = []
    for index, page in enumerate(reader.pages, start=1):
        if index < BODY_START_PDF_PAGE:
            continue
        text = normalize_text(page.extract_text() or "")
        if not text.strip():
            continue
        pages.append(
            {
                "pdfPage": index,
                "printedPage": index - BODY_START_PDF_PAGE + 1,
                "text": text,
            }
        )
    return pages


def clean_lines(text: str) -> list[str]:
    lines: list[str] = []
    for raw_line in text.splitlines():
        line = normalize_text(raw_line).strip()
        if not line:
            continue
        if PRINTED_PAGE_HEADER.match(line):
            continue
        if line in {"目录", "有机化合物命名原则"}:
            continue
        lines.append(line)
    return lines


def is_section_heading(line: str) -> re.Match[str] | None:
    match = SECTION_HEADING.match(line)
    if not match:
        return None
    section_id = match.group(1)
    # Bare "1", "2", "3" lines are overwhelmingly atom/ring labels in
    # extracted structures.  Chapter headings are captured separately.
    if "." not in section_id:
        return None
    title = match.group(2).strip()
    if DOT_LEADER.search(title):
        return None
    if "：" in title or ":" in title:
        return None
    if len(title) > 80:
        return None
    if len(re.findall(r"[\u4e00-\u9fff]", title)) < 2:
        return None
    # Avoid ordinary locant/name lines in examples.
    if re.search(r"[A-Za-z][A-Za-z0-9,()\\[\\]′' -]{6,}", title) and not re.search(r"[\u4e00-\u9fff]", title):
        return None
    return match


def source_file_for(section_id: str) -> Path:
    chapter = section_id.split(".", 1)[0]
    safe = section_id.replace(".", "_")
    return RAW_ROOT / f"chapter-{int(chapter):02d}" / f"{safe}.source.md"


def build_sections_and_raw() -> list[dict[str, Any]]:
    pages = extract_pdf_pages()
    sections: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    current_chapter_title = ""
    seen_section_ids: set[str] = set()
    order = 0
    for page in pages:
        page_lines = clean_lines(page["text"])
        for line in page_lines:
            chapter_match = CHAPTER_HEADING.match(line)
            if chapter_match:
                current_chapter_title = chapter_match.group(2).strip()
                continue
            section_match = is_section_heading(line)
            if section_match:
                section_id = section_match.group(1)
                if section_id in seen_section_ids:
                    if current is not None:
                        current["lines"].append(line)
                    continue
                if current is not None and current["lines"]:
                    sections.append(current)
                order += 1
                seen_section_ids.add(section_id)
                title = section_match.group(2).strip()
                current = {
                    "id": section_id,
                    "title": title,
                    "chapter": int(section_id.split(".", 1)[0]),
                    "chapterTitle": current_chapter_title,
                    "order": order,
                    "leaf": True,
                    "pdfPages": [page["pdfPage"]],
                    "printedPages": [page["printedPage"]],
                    "lines": [],
                }
                continue
            if current is None:
                continue
            if current["pdfPages"][-1] != page["pdfPage"]:
                current["pdfPages"].append(page["pdfPage"])
                current["printedPages"].append(page["printedPage"])
            current["lines"].append(line)
    if current is not None:
        sections.append(current)

    if RAW_ROOT.exists():
        resolved = RAW_ROOT.resolve()
        if ROOT.resolve() not in resolved.parents:
            raise RuntimeError(f"refusing to clean generated raw directory outside repository: {resolved}")
        shutil.rmtree(RAW_ROOT)
    RAW_ROOT.mkdir(parents=True, exist_ok=True)
    for section in sections:
        text = "\n".join(section.pop("lines")).strip()
        source_path = source_file_for(section["id"])
        source_path.parent.mkdir(parents=True, exist_ok=True)
        source_hash = hashlib.sha256(text.encode("utf-8")).hexdigest()
        source_path.write_text(
            "\n".join(
                [
                    f"# CCS 2017 {section['id']} {section['title']}",
                    "",
                    f"Rule set: `{RULE_SET}`",
                    f"PDF pages: {', '.join(str(p) for p in section['pdfPages'])}",
                    f"Printed pages: {', '.join(str(p) for p in section['printedPages'])}",
                    f"Source text SHA-256: `{source_hash}`",
                    "",
                    "Status: `machine-extracted`",
                    "",
                    "```text",
                    text,
                    "```",
                    "",
                ]
            ),
            encoding="utf-8",
        )
        section["sourceFile"] = str(source_path.relative_to(ROOT))
        section["sourceSha256"] = source_hash
    return sections


def load_sections() -> list[dict[str, Any]]:
    if not SECTIONS.exists():
        return []
    data = load_json(SECTIONS)
    return data.get("sections", data if isinstance(data, list) else [])


def source_body(path: Path) -> str:
    if not path.exists():
        return ""
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"```text\s*(.*?)```", text, flags=re.DOTALL)
    return match.group(1).strip() if match else text.strip()


def split_units(text: str) -> list[str]:
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return []
    parts = re.split(r"(?<=[。；;！？])\s+|(?=例[:：])", text)
    return [part.strip() for part in parts if part.strip()]


def estimate_source_units(section_id: str, text: str) -> list[SourceUnit]:
    units: list[SourceUnit] = []
    stem = "zh_ccs_2017_" + section_id.replace(".", "_")
    for index, unit in enumerate(split_units(text), start=1):
        if not RULE_HINT.search(unit) and len(unit) < 40:
            continue
        kind = "rule-sentence"
        if EXAMPLE_HINT.search(unit):
            kind = "example-role" if RULE_HINT.search(unit) else "example-case"
        elif EXCEPTION_HINT.search(unit):
            kind = "exception"
        elif CROSS_REF_HINT.search(unit):
            kind = "cross-reference"
        units.append(SourceUnit(f"{stem}_u{index:03d}", kind, digest(unit), unit[:160]))
        if ENUM_HINT.search(unit) and ("、" in unit or "，" in unit or "," in unit or "；" in unit):
            units.append(SourceUnit(f"{stem}_u{index:03d}_enum", "enumeration-family", digest("enumeration:" + unit), unit[:160]))
    return units


def bootstrap_ledger() -> dict[str, Any]:
    records: list[dict[str, Any]] = []
    for section in load_sections():
        path = ROOT / section["sourceFile"]
        text = source_body(path)
        atoms: list[dict[str, Any]] = []
        for unit in estimate_source_units(section["id"], text):
            genericity = "enumeration-family" if unit.kind == "enumeration-family" else "singleton"
            if unit.kind == "cross-reference":
                genericity = "algorithmic"
            generalization = None
            if genericity == "enumeration-family":
                generalization = "机器识别的中文枚举族；实现时必须复核枚举域、中文构词规则和代表/边界案例。"
            elif genericity == "algorithmic":
                generalization = "机器识别的中文跨节/算法依赖；实现时必须复核依赖节、优先级和冲突处理。"
            atoms.append(
                {
                    "id": unit.id,
                    "kind": unit.kind,
                    "sourceUnitDigests": [unit.digest],
                    "sourceRefs": [
                        {
                            "ruleSet": RULE_SET,
                            "section": section["id"],
                            "pdfPages": section.get("pdfPages", []),
                            "printedPages": section.get("printedPages", []),
                            "sourceFile": section["sourceFile"],
                        }
                    ],
                    "paraphrase": unit.preview,
                    "genericity": genericity,
                    "generalization": generalization,
                    "implementationStatus": "unimplemented",
                    "blocker": "中文 CCS 2017 machine-bootstrap rule atom；实现时需要局部强复核、中文规则分类、实现符号和 public API 正/负/边界/双向激活。",
                }
            )
        records.append(
            {
                "ruleSet": RULE_SET,
                "section": section["id"],
                "title": section.get("title", ""),
                "chapter": section.get("chapter"),
                "chapterTitle": section.get("chapterTitle", ""),
                "sourceFile": section.get("sourceFile"),
                "sourceSha256": section.get("sourceSha256"),
                "atomizationStatus": "machine-bootstrap",
                "ruleAtoms": atoms,
            }
        )
    return {
        "schema": "chemsema-nomenclature/rule-atom-ledger/1",
        "ruleSet": RULE_SET,
        "source": "Chinese Chemical Society organic compound nomenclature rules, 2017 local PDF",
        "language": "zh",
        "policy": "Chinese CCS 2017 is an independent rule authority. Do not merge these atoms into the English Blue Book ledger.",
        "records": records,
    }


def load_ledger() -> dict[str, dict[str, Any]]:
    if not LEDGER.exists():
        return {}
    data = load_json(LEDGER)
    return {record.get("section"): record for record in data.get("records", [])}


def increment(mapping: dict[str, int], key: Any, amount: int = 1) -> None:
    label = str(key if key not in (None, "") else "<missing>")
    mapping[label] = mapping.get(label, 0) + amount


def ledger_summary() -> dict[str, Any]:
    if not LEDGER.exists():
        return {"ok": False, "error": f"missing ledger: {LEDGER.relative_to(ROOT)}"}
    data = load_json(LEDGER)
    records = data.get("records", [])
    by_chapter: dict[str, int] = {}
    sections_by_chapter: dict[str, int] = {}
    by_kind: dict[str, int] = {}
    by_genericity: dict[str, int] = {}
    by_implementation_status: dict[str, int] = {}
    total_atoms = 0
    sections_with_atoms = 0
    for record in records:
        chapter = record.get("chapter")
        atoms = record.get("ruleAtoms") or []
        total_atoms += len(atoms)
        if atoms:
            sections_with_atoms += 1
        increment(sections_by_chapter, chapter)
        increment(by_chapter, chapter, len(atoms))
        for atom in atoms:
            increment(by_kind, atom.get("kind"))
            increment(by_genericity, atom.get("genericity"))
            increment(by_implementation_status, atom.get("implementationStatus"))
    return {
        "ok": True,
        "schema": "chemsema-nomenclature/rule-atom-ledger-summary/1",
        "ruleSet": RULE_SET,
        "ledger": str(LEDGER.relative_to(ROOT)),
        "records": len(records),
        "sectionsWithAtoms": sections_with_atoms,
        "sectionsWithoutAtoms": len(records) - sections_with_atoms,
        "ruleAtoms": total_atoms,
        "sectionsByChapter": dict(sorted(sections_by_chapter.items(), key=lambda x: int(x[0]))),
        "byChapter": dict(sorted(by_chapter.items(), key=lambda x: int(x[0]))),
        "byKind": dict(sorted(by_kind.items())),
        "byGenericity": dict(sorted(by_genericity.items())),
        "byImplementationStatus": dict(sorted(by_implementation_status.items())),
        "warning": "中文 machine-bootstrap atoms 只是候选分母；实现时必须局部强复核，且不能与英文账本混用。",
    }


def audit() -> Report:
    report = Report()
    ledger = load_ledger()
    for section in load_sections():
        section_id = section["id"]
        report.checked_sections += 1
        path = ROOT / section["sourceFile"]
        text = source_body(path)
        if not text:
            report.findings.append(Finding(section_id, "fatal", f"missing source text: {section['sourceFile']}"))
            continue
        units = estimate_source_units(section_id, text)
        report.estimated_source_units += len(units)
        record = ledger.get(section_id)
        if not record:
            report.findings.append(Finding(section_id, "fatal", "missing ledger record"))
            continue
        atoms = record.get("ruleAtoms") or []
        report.accounted_atoms += len(atoms)
        if len(atoms) < len(units):
            report.findings.append(Finding(section_id, "fatal", f"atom count {len(atoms)} below estimated units {len(units)}"))
        accounted = {digest_value for atom in atoms for digest_value in atom.get("sourceUnitDigests", [])}
        missing = [unit.digest for unit in units if unit.digest not in accounted]
        if missing:
            report.findings.append(Finding(section_id, "fatal", f"unaccounted source digests: {', '.join(missing[:5])}"))
        seen: set[str] = set()
        for atom in atoms:
            atom_id = atom.get("id")
            if not atom_id:
                report.findings.append(Finding(section_id, "fatal", "atom missing id"))
            elif atom_id in seen:
                report.findings.append(Finding(section_id, "fatal", f"duplicate atom id: {atom_id}"))
            seen.add(atom_id)
            for field_name in ("kind", "sourceUnitDigests", "sourceRefs", "paraphrase", "genericity", "implementationStatus"):
                if not atom.get(field_name):
                    report.findings.append(Finding(section_id, "fatal", f"{atom_id}: missing {field_name}"))
            if atom.get("implementationStatus") in {"unimplemented", "blocked"} and not atom.get("blocker"):
                report.findings.append(Finding(section_id, "fatal", f"{atom_id}: missing blocker"))
    return report


def build() -> None:
    sections = build_sections_and_raw()
    SECTIONS.parent.mkdir(parents=True, exist_ok=True)
    SECTIONS.write_text(
        json.dumps(
            {
                "schema": "chemsema-nomenclature/ccs-organic-nomenclature-2017-sections/1",
                "ruleSet": RULE_SET,
                "sourcePdf": str(PDF.relative_to(ROOT)),
                "bodyStartPdfPage": BODY_START_PDF_PAGE,
                "sections": sections,
            },
            ensure_ascii=False,
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    LEDGER.parent.mkdir(parents=True, exist_ok=True)
    LEDGER.write_text(json.dumps(bootstrap_ledger(), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--build", action="store_true", help="Extract Chinese CCS sections and rebuild the independent zh ledger.")
    parser.add_argument("--summary", action="store_true", help="Print the Chinese CCS rule-atom summary.")
    parser.add_argument("--write", type=Path)
    parser.add_argument("--max-findings", type=int, default=40)
    args = parser.parse_args()

    if args.build:
        build()
    if args.summary:
        print(json.dumps(ledger_summary(), ensure_ascii=False, indent=2))
        return 0
    report = audit()
    payload = asdict(report)
    payload["ok"] = report.ok
    if args.write:
        args.write.parent.mkdir(parents=True, exist_ok=True)
        args.write.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "ok": report.ok,
                "ruleSet": RULE_SET,
                "checkedSections": report.checked_sections,
                "estimatedSourceUnits": report.estimated_source_units,
                "accountedAtoms": report.accounted_atoms,
                "findings": len(report.findings),
            },
            ensure_ascii=False,
        )
    )
    for finding in report.findings[: args.max_findings]:
        print(f"{finding.severity}\t{finding.section}\t{finding.message}")
    if len(report.findings) > args.max_findings:
        print(f"... {len(report.findings) - args.max_findings} more findings omitted")
    return 0 if report.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
