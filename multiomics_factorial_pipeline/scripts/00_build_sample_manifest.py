#!/usr/bin/env python3
"""Validate sample metadata and build a cross-omics sample manifest."""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any


REQUIRED_COLUMNS = [
    "assay_sample_id", "assay", "group", "sex", "organ", "replicate_id",
    "source_unit_id", "pool_id", "aliquot_id", "batch", "status", "note",
]
OUTPUT_COLUMNS = [
    "individual_id", "source_unit_id", "pool_id", "aliquot_id",
    "assay_sample_id", "assay", "group", "sex", "organ", "replicate_id",
    "batch", "pairing_level", "status", "note",
]
ASSAYS = {"metabolome", "rnaseq", "16s"}
UNKNOWN = {"", "unknown", "na", "n/a", "none", "null"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", "-c", default="config/project_config.json")
    return parser.parse_args()


def resolve(root: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def detect_delimiter(path: Path) -> str:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(4096)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;").delimiter
    except csv.Error:
        return "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","


def read_rows(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    delimiter = detect_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None:
            raise ValueError(f"Empty table: {path}")
        rows = [{k: (v or "").strip() for k, v in row.items()} for row in reader]
        return list(reader.fieldnames), rows


def primary_matrix_paths(config: dict[str, Any], root: Path) -> dict[str, Path]:
    files = config.get("input_files", {})
    mapping = {
        "metabolome": files.get("metabolome_abundance"),
        "rnaseq": files.get("rnaseq_counts"),
        "16s": files.get("asv_table"),
    }
    return {assay: resolve(root, value) for assay, value in mapping.items() if value}


def matrix_samples(path: Path) -> set[str]:
    delimiter = detect_delimiter(path)
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle, delimiter=delimiter), [])
    return {cell.strip() for cell in header[1:] if cell.strip()}


def meaningful(value: str) -> bool:
    return value.strip().lower() not in UNKNOWN


def build_manifest(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    manifest: list[dict[str, str]] = []
    for row in rows:
        source = row["source_unit_id"]
        pool = row["pool_id"]
        if meaningful(pool):
            pairing = "pooled_group"
            individual = ""
        elif meaningful(source):
            pairing = "exact_individual"
            individual = source
        elif row["group"]:
            pairing = "same_group"
            individual = ""
        else:
            pairing = "unknown"
            individual = ""
        record = {key: row.get(key, "") for key in OUTPUT_COLUMNS}
        record["individual_id"] = individual
        record["pairing_level"] = pairing
        manifest.append(record)
    return manifest


def validate(
    rows: list[dict[str, str]], config: dict[str, Any], matrix_paths: dict[str, Path]
) -> tuple[list[str], list[str], dict[str, Any]]:
    errors: list[str] = []
    warnings: list[str] = []
    allowed_groups = set(config.get("group_levels", {}).get("group", []))
    allowed_sex = set(config.get("group_levels", {}).get("sex", []))
    allowed_organ = set(config.get("group_levels", {}).get("organ", []))

    keys = [(r["assay"].lower(), r["assay_sample_id"]) for r in rows]
    duplicated = [f"{a}:{s}" for (a, s), n in Counter(keys).items() if n > 1]
    if duplicated:
        errors.append("Duplicate assay/sample key(s): " + ", ".join(sorted(duplicated)))

    global_dups = [s for s, n in Counter(r["assay_sample_id"] for r in rows).items() if n > 1]
    if global_dups:
        warnings.append("Sample IDs reused across assays: " + ", ".join(sorted(global_dups)))

    excluded = []
    for line, row in enumerate(rows, start=2):
        prefix = f"row {line} ({row['assay_sample_id'] or 'blank ID'})"
        assay = row["assay"].lower()
        row["assay"] = assay
        row["sex"] = row["sex"].upper()
        row["organ"] = row["organ"].upper()
        row["status"] = row["status"].lower() or "include"
        if not row["assay_sample_id"]:
            errors.append(f"{prefix}: assay_sample_id is empty")
        if assay not in ASSAYS:
            errors.append(f"{prefix}: invalid assay '{assay}'")
        if row["group"] not in allowed_groups:
            errors.append(f"{prefix}: invalid group '{row['group']}'")
        if row["sex"] not in allowed_sex:
            errors.append(f"{prefix}: invalid sex '{row['sex']}'")
        if row["organ"] not in allowed_organ:
            errors.append(f"{prefix}: invalid organ '{row['organ']}'")
        expected = f"{row['sex']}M-{row['organ']}"
        if row["sex"] in allowed_sex and row["organ"] in allowed_organ and row["group"] != expected:
            errors.append(f"{prefix}: group is '{row['group']}', expected '{expected}'")
        if row["status"] not in {"include", "exclude"}:
            errors.append(f"{prefix}: status must be include or exclude")
        if row["status"] != "include":
            excluded.append((row["assay_sample_id"], row["note"] or "no reason recorded"))

    matrix_summary: dict[str, dict[str, Any]] = {}
    for assay, path in matrix_paths.items():
        assay_rows = [r for r in rows if r["assay"] == assay]
        if not path.exists():
            matrix_summary[assay] = {"status": "not found; check skipped", "path": str(path)}
            warnings.append(f"{assay} matrix not found; sample-name check skipped: {path}")
            continue
        samples = matrix_samples(path)
        missing = sorted(r["assay_sample_id"] for r in assay_rows if r["assay_sample_id"] not in samples)
        extras = sorted(samples - {r["assay_sample_id"] for r in assay_rows})
        matrix_summary[assay] = {
            "status": "checked", "path": str(path), "matrix_samples": len(samples),
            "metadata_samples": len(assay_rows), "missing_from_matrix": missing,
            "unlisted_matrix_samples": extras,
        }
        if missing:
            errors.append(f"{assay} samples absent from matrix: {', '.join(missing)}")
        if extras:
            warnings.append(f"{assay} matrix samples absent from metadata: {', '.join(extras)}")

    summary = {
        "n_rows": len(rows),
        "by_assay": dict(sorted(Counter(r["assay"] for r in rows).items())),
        "by_group": dict(sorted(Counter(r["group"] for r in rows).items())),
        "by_status": dict(sorted(Counter(r["status"] for r in rows).items())),
        "excluded": excluded,
        "matrices": matrix_summary,
    }
    return errors, warnings, summary


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)


def write_json(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def report_lines(config: dict[str, Any], errors: list[str], warnings: list[str], summary: dict[str, Any]) -> list[str]:
    lines = [
        "# 00 Sample manifest QC report", "",
        f"- Project: `{config.get('project_name', 'unnamed')}`",
        f"- Overall status: **{'FAIL' if errors else 'PASS'}**",
        f"- Metadata rows: {summary['n_rows']}",
        f"- Errors: {len(errors)}", f"- Warnings: {len(warnings)}", "",
        "## Sample counts", "",
        "| Category | Level | N |", "|---|---|---:|",
    ]
    for category in ("by_assay", "by_group", "by_status"):
        for level, count in summary[category].items():
            lines.append(f"| {category.removeprefix('by_')} | {level} | {count} |")
    lines.extend(["", "## Errors", ""])
    lines.extend([f"- {item}" for item in errors] or ["- None"])
    lines.extend(["", "## Warnings", ""])
    lines.extend([f"- {item}" for item in warnings] or ["- None"])
    lines.extend(["", "## Excluded samples", ""])
    lines.extend([f"- `{sample}`: {reason}" for sample, reason in summary["excluded"]] or ["- None"])
    lines.extend(["", "## Matrix checks", ""])
    for assay, details in summary["matrices"].items():
        lines.append(f"- **{assay}**: {details['status']} (`{details['path']}`)")
    lines.extend(["", "Pairing levels are inferred conservatively: pool ID → `pooled_group`; "
                  "known source unit → `exact_individual`; otherwise valid group → `same_group`."])
    return lines


def main() -> int:
    args = parse_args()
    config_path = Path(args.config).resolve()
    if not config_path.exists():
        print(f"ERROR: Config file not found: {config_path}", file=sys.stderr)
        return 2
    config = json.loads(config_path.read_text(encoding="utf-8-sig"))
    root = config_path.parent.parent
    raw_path = resolve(root, config["input_files"]["sample_raw_table"])
    if not raw_path.exists():
        print(f"ERROR: Metadata file not found: {raw_path}", file=sys.stderr)
        return 2
    fields, rows = read_rows(raw_path)
    missing_columns = [column for column in REQUIRED_COLUMNS if column not in fields]
    if missing_columns:
        print("ERROR: Missing metadata columns: " + ", ".join(missing_columns), file=sys.stderr)
        return 2
    errors, warnings, summary = validate(rows, config, primary_matrix_paths(config, root))
    manifest = build_manifest(rows)
    csv_path = root / "data_intermediate/manifest/sample_manifest.csv"
    json_path = root / "data_intermediate/manifest/sample_manifest.json"
    report_path = resolve(root, config.get("output_dir", "results")) / "reports/00_manifest_qc_report.md"
    write_csv(csv_path, manifest)
    write_json(json_path, manifest)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(report_lines(config, errors, warnings, summary)) + "\n", encoding="utf-8")
    print(f"Wrote {csv_path}")
    print(f"Wrote {json_path}")
    print(f"Wrote {report_path}")
    if errors:
        print(f"Manifest QC failed with {len(errors)} error(s); see report.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
