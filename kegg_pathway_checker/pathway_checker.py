#!/usr/bin/env python3
"""Check target KEGG pathways in enrichment result tables.

The checker focuses on pathway-level evidence. It automatically recognizes
common KEGG enrichment headers, classifies evidence strength, extracts
metabolites from Up_meta/Down_meta, and summarizes hits by KEGG level1/level2.
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Iterable


def normalize_text(value: Any) -> str:
    text = "" if value is None else str(value)
    text = text.strip().lower()
    text = re.sub(r"\s+", " ", text)
    return text


def normalize_column_name(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", normalize_text(value))


def parse_float(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        if isinstance(value, float) and math.isnan(value):
            return None
        return float(value)
    text = str(value).strip()
    if not text or text.lower() in {"na", "nan", "none", "-"}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def parse_int(value: Any) -> int | None:
    number = parse_float(value)
    if number is None:
        return None
    return int(number)


def extract_pathway_id(value: Any) -> str:
    text = "" if value is None else str(value)
    match = re.search(r"\b(?:path:)?(map|ko)(\d{5})\b", text, flags=re.IGNORECASE)
    if not match:
        return ""
    return f"map{match.group(2)}"


def clean_pathway_name(name: Any, pathway_id: str = "") -> str:
    text = "" if name is None else str(name).strip()
    if pathway_id:
        text = re.sub(rf"^(?:path:)?(?:{re.escape(pathway_id)}|ko{pathway_id[3:]})\s+", "", text, flags=re.IGNORECASE)
    return text.strip()


def classify_evidence(
    matched: bool,
    pvalue: float | None,
    fdr: float | None,
    pvalue_cutoff: float,
    fdr_cutoff: float | None,
) -> str:
    if not matched:
        return "none"
    if fdr_cutoff is not None and fdr is not None and fdr < fdr_cutoff:
        return "strong"
    if pvalue is not None and pvalue < pvalue_cutoff:
        return "moderate"
    return "weak"


def direction_summary(up_count: int, down_count: int) -> str:
    if up_count > down_count:
        return "Up > Down"
    if down_count > up_count:
        return "Down > Up"
    if up_count or down_count:
        return "mixed"
    return "none"


COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "pathway_name": (
        "Pathway", "PathwayName", "pathway_name", "Description", "Term",
        "Name", "Pathway description",
    ),
    "pathway_id": (
        "PathwayID", "Pathway ID", "pathway_id", "ID", "KEGG ID",
        "KEGG_Pathway_ID", "MapID", "map_id", "ko_id",
    ),
    "level1": ("level1", "Level1", "KEGG level1", "Class1", "Category"),
    "level2": ("level2", "Level2", "KEGG level2", "Class2", "Subcategory"),
    "pvalue": (
        "Pvalue", "pvalue", "P.Value", "P Value", "P_value", "p.val",
        "pval", "P", "raw_pvalue",
    ),
    "fdr": (
        "FDR", "fdr", "Qvalue", "qvalue", "Q.Value", "q_value",
        "padj", "p.adjust", "adjusted_pvalue", "adjusted P value",
    ),
    "up_count": ("Up", "up", "Up_count", "up_count", "NumUp"),
    "down_count": ("Down", "down", "Down_count", "down_count", "NumDown"),
    "dem": ("DEM", "dem", "Diff metabolites", "Differential metabolites"),
    "total": ("Total", "total", "Background", "BgCount"),
    "up_meta": ("Up_meta", "Up meta", "up_meta", "UpMetabolites", "Up metabolites"),
    "down_meta": ("Down_meta", "Down meta", "down_meta", "DownMetabolites", "Down metabolites"),
    "url": ("URL", "url", "Link", "Pathway URL"),
}


@dataclass(frozen=True)
class ColumnSpec:
    pathway_name: str | int | None = None
    pathway_id: str | int | None = None
    level1: str | int | None = None
    level2: str | int | None = None
    pvalue: str | int | None = None
    fdr: str | int | None = None
    up_count: str | int | None = None
    down_count: str | int | None = None
    dem: str | int | None = None
    total: str | int | None = None
    up_meta: str | int | None = None
    down_meta: str | int | None = None
    url: str | int | None = None

    @classmethod
    def from_dict(cls, data: dict[str, Any] | None) -> "ColumnSpec":
        data = data or {}
        return cls(
            pathway_name=data.get("pathway_name"),
            pathway_id=data.get("pathway_id"),
            level1=data.get("level1"),
            level2=data.get("level2"),
            pvalue=data.get("pvalue"),
            fdr=data.get("fdr"),
            up_count=data.get("up_count"),
            down_count=data.get("down_count"),
            dem=data.get("dem"),
            total=data.get("total"),
            up_meta=data.get("up_meta"),
            down_meta=data.get("down_meta"),
            url=data.get("url"),
        )


@dataclass(frozen=True)
class EnrichmentFileConfig:
    label: str
    path: Path
    columns: ColumnSpec
    pvalue_cutoff: float
    fdr_cutoff: float | None

    @classmethod
    def from_dict(cls, data: dict[str, Any], default_columns: ColumnSpec) -> "EnrichmentFileConfig":
        return cls(
            label=data["label"],
            path=Path(data["path"]),
            columns=ColumnSpec.from_dict(data.get("columns")) if data.get("columns") else default_columns,
            pvalue_cutoff=float(data.get("pvalue_cutoff", 0.05)),
            fdr_cutoff=float(data["fdr_cutoff"]) if data.get("fdr_cutoff") is not None else 0.05,
        )


@dataclass(frozen=True)
class TargetPathway:
    label: str
    ids: tuple[str, ...]
    names: tuple[str, ...]
    enabled: bool = True

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "TargetPathway":
        return cls(
            label=data["label"],
            ids=tuple(str(x).strip() for x in data.get("ids", []) if str(x).strip()),
            names=tuple(str(x).strip() for x in data.get("names", []) if str(x).strip()),
            enabled=bool(data.get("enabled", True)),
        )


@dataclass(frozen=True)
class MetaboliteHit:
    file_label: str
    target_label: str
    pathway_id: str
    pathway_name: str
    level1: str
    level2: str
    evidence_level: str
    direction: str
    metabolite_name: str
    compound_id: str
    raw_token: str


@dataclass
class MatchResult:
    file_label: str
    target_label: str
    matched: bool
    significant: bool
    evidence_level: str
    direction_summary: str
    pathway_name: str = ""
    pathway_id: str = ""
    level1: str = ""
    level2: str = ""
    pvalue: float | None = None
    fdr: float | None = None
    up_count: int = 0
    down_count: int = 0
    metabolite_count: int = 0
    reason: str = ""


class Config:
    def __init__(self, path: Path) -> None:
        self.path = path
        data = json.loads(path.read_text(encoding="utf-8"))
        self.output_dir = Path(data.get("output_dir", "checker_output"))
        self.enable_kegg_rest = bool(data.get("enable_kegg_rest", False))
        self.expand_categories = bool(data.get("expand_categories", True))
        self.match_mode = data.get("match_mode", "id_or_name_contains")
        self.default_columns = ColumnSpec.from_dict(data.get("default_columns"))
        self.files = [
            EnrichmentFileConfig.from_dict(item, self.default_columns)
            for item in data["enrichment_files"]
        ]
        self.targets = [TargetPathway.from_dict(item) for item in data["target_pathways"]]


class PathwayCatalog:
    """Small offline catalog for important KEGG pathways/classes."""

    BUILTIN_ALIASES: dict[str, tuple[str, tuple[str, ...]]] = {
        "glycosaminoglycan degradation": ("map00531", ("glycosaminoglycan degradation",)),
        "other glycan degradation": ("map00511", ("other glycan degradation",)),
        "steroid hormone biosynthesis": ("map00140", ("steroid hormone biosynthesis",)),
        "carotenoid biosynthesis": ("map00906", ("carotenoid biosynthesis",)),
        "oxidative phosphorylation": ("map00190", ("oxidative phosphorylation",)),
        "sphingolipid metabolism": ("map00600", ("sphingolipid metabolism",)),
        "beta-lactam resistance": ("map01501", ("beta-lactam resistance", "β-lactam resistance")),
    }

    BUILTIN_CATEGORIES: dict[str, tuple[str, ...]] = {
        "amino acid metabolism": (
            "map00250", "map00260", "map00270", "map00280", "map00290",
            "map00300", "map00310", "map00330", "map00340", "map00350",
            "map00360", "map00380", "map00400", "map00410", "map00430",
            "map00440", "map00450", "map00460", "map00470", "map00472",
        ),
        "carbohydrate metabolism": (
            "map00010", "map00020", "map00030", "map00040", "map00051",
            "map00052", "map00500", "map00520", "map00620", "map00630",
            "map00640", "map00650", "map00660",
        ),
        "lipid metabolism": (
            "map00061", "map00062", "map00071", "map00100", "map00120",
            "map00140", "map00561", "map00564", "map00565", "map00600",
        ),
        "energy metabolism": (
            "map00190", "map00195", "map00196", "map00710", "map00720",
            "map00680", "map00910", "map00920",
        ),
    }

    def __init__(self, enable_kegg_rest: bool = False) -> None:
        self.enable_kegg_rest = enable_kegg_rest

    def expand(self, target: TargetPathway, expand_categories: bool) -> TargetPathway:
        ids = {extract_pathway_id(x) or str(x).strip() for x in target.ids}
        ids = {x for x in ids if x}
        names = set(target.names)
        lower_label = normalize_text(target.label)

        alias = self.BUILTIN_ALIASES.get(lower_label)
        if alias:
            ids.add(alias[0])
            names.update(alias[1])

        if expand_categories and lower_label in self.BUILTIN_CATEGORIES:
            ids.update(self.BUILTIN_CATEGORIES[lower_label])

        if self.enable_kegg_rest and not ids and target.names:
            ids.update(self.lookup_kegg_ids(target.names[0]))

        return TargetPathway(
            label=target.label,
            ids=tuple(sorted(ids)),
            names=tuple(sorted(names)),
            enabled=target.enabled,
        )

    def lookup_kegg_ids(self, name: str) -> tuple[str, ...]:
        query = urllib.parse.quote(name)
        url = f"https://rest.kegg.jp/find/pathway/{query}"
        try:
            with urllib.request.urlopen(url, timeout=15) as response:
                text = response.read().decode("utf-8", errors="replace")
        except Exception:
            return ()
        ids: list[str] = []
        for line in text.splitlines():
            left = line.split("\t", 1)[0].removeprefix("path:")
            pathway_id = extract_pathway_id(left)
            if pathway_id:
                ids.append(pathway_id)
        return tuple(ids)


class TableReader:
    @staticmethod
    def read(path: Path) -> list[dict[str, Any]]:
        if not path.exists():
            raise FileNotFoundError(path)
        suffix = path.suffix.lower()
        if suffix in {".xlsx", ".xls"}:
            rows = TableReader._read_excel_or_table(path)
        else:
            rows = TableReader._read_delimited(path)
        return rows

    @staticmethod
    def _read_excel_or_table(path: Path) -> list[dict[str, Any]]:
        try:
            import pandas as pd  # type: ignore

            frame = pd.read_excel(path)
            return frame.to_dict(orient="records")
        except Exception:
            return TableReader._read_delimited(path)

    @staticmethod
    def _read_delimited(path: Path) -> list[dict[str, Any]]:
        raw = path.read_text(encoding="utf-8-sig", errors="replace")
        sample = raw[:4096]
        delimiter = "\t" if sample.count("\t") >= sample.count(",") else ","
        reader = csv.DictReader(raw.splitlines(), delimiter=delimiter)
        return [dict(row) for row in reader]


def parse_metabolite_list(value: Any, direction: str) -> list[dict[str, str]]:
    text = "" if value is None else str(value).strip()
    if not text or text.lower() in {"-", "na", "nan", "none"}:
        return []
    metabolites: list[dict[str, str]] = []
    for raw_token in re.split(r"[;；]\s*", text):
        token = raw_token.strip()
        if not token or token == "-":
            continue
        feature_id = ""
        content = token
        match = re.search(r"^(?P<feature>.*?)\((?P<body>[^()]*)\)\s*$", token)
        if match:
            feature_id = match.group("feature").strip()
            content = match.group("body").strip()
        compound_id = ""
        name = content
        parts = [part.strip() for part in content.split("|")]
        if len(parts) >= 2 and re.fullmatch(r"C\d{5}", parts[-1], flags=re.IGNORECASE):
            compound_id = parts[-1].upper()
            name = "|".join(parts[:-1]).strip()
        else:
            cid_match = re.search(r"\bC\d{5}\b", content, flags=re.IGNORECASE)
            if cid_match:
                compound_id = cid_match.group(0).upper()
                name = content.replace(cid_match.group(0), "").replace("|", " ").strip()
        metabolites.append({
            "feature_id": feature_id,
            "name": name.strip(),
            "compound_id": compound_id,
            "direction": direction,
            "raw_token": token,
        })
    return metabolites


class EnrichmentTable:
    def __init__(self, config: EnrichmentFileConfig) -> None:
        self.config = config
        self.rows = TableReader.read(config.path)
        self.headers = list(self.rows[0].keys()) if self.rows else []
        self.columns = self._resolve_columns(config.columns)
        self._standard_rows: list[dict[str, Any]] | None = None

    def _resolve_columns(self, configured: ColumnSpec) -> ColumnSpec:
        values: dict[str, str | int | None] = {}
        for field_name in ColumnSpec.__dataclass_fields__:
            spec = getattr(configured, field_name)
            values[field_name] = self._resolve_spec(field_name, spec)
        return ColumnSpec(**values)

    def _resolve_spec(self, logical_name: str, spec: str | int | None) -> str | int | None:
        if isinstance(spec, int):
            return spec
        normalized_headers = {normalize_column_name(header): header for header in self.headers}
        if isinstance(spec, str) and spec.strip() and normalize_text(spec) != "auto":
            if spec in self.headers:
                return spec
            configured = normalize_column_name(spec)
            if configured in normalized_headers:
                return normalized_headers[configured]
        for alias in COLUMN_ALIASES.get(logical_name, ()):
            normalized = normalize_column_name(alias)
            if normalized in normalized_headers:
                return normalized_headers[normalized]
        return spec if isinstance(spec, str) and spec.strip() else None

    def get_value(self, row: dict[str, Any], spec: str | int | None) -> Any:
        if spec is None:
            return None
        if isinstance(spec, int):
            keys = list(row.keys())
            idx = spec - 1
            if idx < 0 or idx >= len(keys):
                return None
            return row.get(keys[idx])
        return row.get(spec)

    def standard_rows(self) -> list[dict[str, Any]]:
        if self._standard_rows is None:
            self._standard_rows = list(self.iter_standard_rows())
        return self._standard_rows

    def iter_standard_rows(self) -> Iterable[dict[str, Any]]:
        columns = self.columns
        for row in self.rows:
            raw_pathway_name = self.get_value(row, columns.pathway_name)
            raw_pathway_id = self.get_value(row, columns.pathway_id)
            url = self.get_value(row, columns.url)
            pathway_id = (
                extract_pathway_id(raw_pathway_id)
                or extract_pathway_id(raw_pathway_name)
                or extract_pathway_id(url)
            )
            pathway_name = clean_pathway_name(raw_pathway_name, pathway_id)
            up_metabolites = parse_metabolite_list(self.get_value(row, columns.up_meta), "Up")
            down_metabolites = parse_metabolite_list(self.get_value(row, columns.down_meta), "Down")
            up_count = parse_int(self.get_value(row, columns.up_count))
            down_count = parse_int(self.get_value(row, columns.down_count))
            if up_count is None:
                up_count = len(up_metabolites)
            if down_count is None:
                down_count = len(down_metabolites)
            pvalue = parse_float(self.get_value(row, columns.pvalue))
            fdr = parse_float(self.get_value(row, columns.fdr))
            evidence = classify_evidence(True, pvalue, fdr, self.config.pvalue_cutoff, self.config.fdr_cutoff)
            yield {
                "pathway_name": pathway_name,
                "pathway_id": pathway_id,
                "level1": str(self.get_value(row, columns.level1) or ""),
                "level2": str(self.get_value(row, columns.level2) or ""),
                "pvalue": pvalue,
                "fdr": fdr,
                "up_count": up_count,
                "down_count": down_count,
                "dem": parse_int(self.get_value(row, columns.dem)),
                "total": parse_int(self.get_value(row, columns.total)),
                "metabolites": up_metabolites + down_metabolites,
                "evidence_level": evidence,
                "direction_summary": direction_summary(up_count, down_count),
                "raw": row,
            }


class PathwayMatcher:
    def __init__(self, match_mode: str) -> None:
        self.match_mode = match_mode

    def find_candidates(self, table: EnrichmentTable, target: TargetPathway) -> list[dict[str, Any]]:
        candidates = []
        target_ids = {extract_pathway_id(x) or normalize_text(x).replace("ko", "map") for x in target.ids}
        target_names = {normalize_text(x) for x in target.names}

        for row in table.standard_rows():
            pathway_id = extract_pathway_id(row["pathway_id"]) or normalize_text(row["pathway_id"]).replace("ko", "map")
            pathway_name = normalize_text(row["pathway_name"])
            id_hit = bool(pathway_id and pathway_id in target_ids)
            name_hit = any(name and name in pathway_name for name in target_names)
            if self.match_mode == "id_only":
                matched = id_hit
            elif self.match_mode == "name_only":
                matched = name_hit
            else:
                matched = id_hit or name_hit
            if matched:
                candidates.append(row)
        return candidates

    def find_best(self, table: EnrichmentTable, target: TargetPathway) -> tuple[MatchResult, list[dict[str, Any]]]:
        candidates = self.find_candidates(table, target)
        if not candidates:
            return (
                MatchResult(
                    file_label=table.config.label,
                    target_label=target.label,
                    matched=False,
                    significant=False,
                    evidence_level="none",
                    direction_summary="none",
                    reason="not_found",
                ),
                [],
            )

        rank = {"strong": 0, "moderate": 1, "weak": 2, "none": 3}
        candidates.sort(key=lambda x: (
            rank.get(x["evidence_level"], 9),
            float("inf") if x["pvalue"] is None else x["pvalue"],
            float("inf") if x["fdr"] is None else x["fdr"],
        ))
        best = candidates[0]
        result = MatchResult(
            file_label=table.config.label,
            target_label=target.label,
            matched=True,
            significant=best["evidence_level"] == "strong",
            evidence_level=best["evidence_level"],
            direction_summary=best["direction_summary"],
            pathway_name=str(best["pathway_name"] or ""),
            pathway_id=str(best["pathway_id"] or ""),
            level1=str(best["level1"] or ""),
            level2=str(best["level2"] or ""),
            pvalue=best["pvalue"],
            fdr=best["fdr"],
            up_count=best["up_count"],
            down_count=best["down_count"],
            metabolite_count=best["up_count"] + best["down_count"],
            reason=best["evidence_level"],
        )
        return result, candidates


def make_metabolite_hits(file_label: str, target_label: str, row: dict[str, Any]) -> list[MetaboliteHit]:
    hits: list[MetaboliteHit] = []
    for metabolite in row["metabolites"]:
        hits.append(MetaboliteHit(
            file_label=file_label,
            target_label=target_label,
            pathway_id=str(row["pathway_id"] or ""),
            pathway_name=str(row["pathway_name"] or ""),
            level1=str(row["level1"] or ""),
            level2=str(row["level2"] or ""),
            evidence_level=str(row["evidence_level"] or ""),
            direction=str(metabolite["direction"] or ""),
            metabolite_name=str(metabolite["name"] or ""),
            compound_id=str(metabolite["compound_id"] or ""),
            raw_token=str(metabolite["raw_token"] or ""),
        ))
    return hits


def build_category_summaries(rows: list[tuple[str, str, dict[str, Any]]]) -> list[dict[str, Any]]:
    groups: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    for file_label, target_label, row in rows:
        level1 = str(row["level1"] or "Unclassified")
        level2 = str(row["level2"] or "Unclassified")
        key = (file_label, target_label, level1, level2)
        group = groups.setdefault(key, {
            "file_label": file_label,
            "target_label": target_label,
            "level1": level1,
            "level2": level2,
            "pathway_keys": set(),
            "strong": 0,
            "moderate": 0,
            "weak": 0,
            "up_metabolites": 0,
            "down_metabolites": 0,
            "pathway_ids": set(),
            "pathway_names": set(),
        })
        pathway_key = (str(row["pathway_id"] or ""), str(row["pathway_name"] or ""))
        group["pathway_keys"].add(pathway_key)
        evidence = str(row["evidence_level"] or "weak")
        if evidence in {"strong", "moderate", "weak"}:
            group[evidence] += 1
        group["up_metabolites"] += int(row["up_count"] or 0)
        group["down_metabolites"] += int(row["down_count"] or 0)
        if row["pathway_id"]:
            group["pathway_ids"].add(str(row["pathway_id"]))
        if row["pathway_name"]:
            group["pathway_names"].add(str(row["pathway_name"]))

    summaries: list[dict[str, Any]] = []
    for group in groups.values():
        up_count = group["up_metabolites"]
        down_count = group["down_metabolites"]
        summaries.append({
            "file_label": group["file_label"],
            "target_label": group["target_label"],
            "level1": group["level1"],
            "level2": group["level2"],
            "pathway_count": len(group["pathway_keys"]),
            "strong": group["strong"],
            "moderate": group["moderate"],
            "weak": group["weak"],
            "up_metabolites": up_count,
            "down_metabolites": down_count,
            "direction_summary": direction_summary(up_count, down_count),
            "pathway_ids": ";".join(sorted(group["pathway_ids"])),
            "pathway_names": ";".join(sorted(group["pathway_names"])),
        })
    summaries.sort(key=lambda x: (x["file_label"], x["target_label"], x["level1"], x["level2"]))
    return summaries


class ReportWriter:
    def __init__(self, output_dir: Path) -> None:
        self.output_dir = output_dir
        self.output_dir.mkdir(parents=True, exist_ok=True)

    def write(
        self,
        results: list[MatchResult],
        metabolites: list[MetaboliteHit],
        category_summaries: list[dict[str, Any]],
        config_path: Path,
    ) -> None:
        self._write_results_csv(results)
        self._write_metabolites_csv(metabolites)
        self._write_category_summary_csv(category_summaries)
        self._write_json(results, metabolites, category_summaries)
        self._write_markdown(results, category_summaries, config_path)

    def _write_results_csv(self, results: list[MatchResult]) -> None:
        path = self.output_dir / "pathway_check_results.csv"
        fieldnames = [
            "file_label", "target_label", "matched", "significant", "evidence_level",
            "direction_summary", "pathway_id", "pathway_name", "level1", "level2",
            "pvalue", "fdr", "up_count", "down_count", "metabolite_count", "reason",
        ]
        with path.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for item in results:
                writer.writerow(asdict(item))

    def _write_metabolites_csv(self, metabolites: list[MetaboliteHit]) -> None:
        path = self.output_dir / "pathway_metabolites.csv"
        fieldnames = [
            "file_label", "target_label", "pathway_id", "pathway_name", "level1", "level2",
            "evidence_level", "direction", "metabolite_name", "compound_id", "raw_token",
        ]
        with path.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for item in metabolites:
                writer.writerow(asdict(item))

    def _write_category_summary_csv(self, summaries: list[dict[str, Any]]) -> None:
        path = self.output_dir / "pathway_class_summary.csv"
        fieldnames = [
            "file_label", "target_label", "level1", "level2", "pathway_count",
            "strong", "moderate", "weak", "up_metabolites", "down_metabolites",
            "direction_summary", "pathway_ids", "pathway_names",
        ]
        with path.open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for item in summaries:
                writer.writerow(item)

    def _write_json(
        self,
        results: list[MatchResult],
        metabolites: list[MetaboliteHit],
        category_summaries: list[dict[str, Any]],
    ) -> None:
        path = self.output_dir / "pathway_check_results.json"
        payload = {
            "results": [asdict(item) for item in results],
            "metabolites": [asdict(item) for item in metabolites],
            "category_summaries": category_summaries,
        }
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    def _write_markdown(
        self,
        results: list[MatchResult],
        category_summaries: list[dict[str, Any]],
        config_path: Path,
    ) -> None:
        path = self.output_dir / "pathway_check_report.md"
        evidence_counts = {level: sum(1 for x in results if x.evidence_level == level) for level in ("strong", "moderate", "weak", "none")}
        lines = [
            "# KEGG pathway check report",
            "",
            f"- Config: `{config_path}`",
            f"- Total checks: {len(results)}",
            f"- strong: {evidence_counts['strong']}",
            f"- moderate: {evidence_counts['moderate']}",
            f"- weak: {evidence_counts['weak']}",
            f"- none: {evidence_counts['none']}",
            "",
            "## Target pathway results",
            "",
            "| File | Target | Evidence | Direction | KEGG ID | Pathway | P value | FDR | Up | Down |",
            "|---|---|---|---|---|---|---:|---:|---:|---:|",
        ]
        for item in results:
            lines.append(
                f"| {item.file_label} | {item.target_label} | {item.evidence_level} | "
                f"{item.direction_summary} | {item.pathway_id} | {item.pathway_name} | "
                f"{'' if item.pvalue is None else item.pvalue} | "
                f"{'' if item.fdr is None else item.fdr} | {item.up_count} | {item.down_count} |"
            )
        if category_summaries:
            lines.extend([
                "",
                "## level1 / level2 summary",
                "",
                "| File | Target | level1 | level2 | Pathways | strong | moderate | weak | Direction |",
                "|---|---|---|---|---:|---:|---:|---:|---|",
            ])
            for item in category_summaries:
                lines.append(
                    f"| {item['file_label']} | {item['target_label']} | {item['level1']} | {item['level2']} | "
                    f"{item['pathway_count']} | {item['strong']} | {item['moderate']} | "
                    f"{item['weak']} | {item['direction_summary']} |"
                )
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class PathwayCheckApp:
    def __init__(self, config_path: Path) -> None:
        self.config_path = config_path
        self.config = Config(config_path)
        self.catalog = PathwayCatalog(self.config.enable_kegg_rest)
        self.matcher = PathwayMatcher(self.config.match_mode)

    def run(self) -> int:
        targets = [
            self.catalog.expand(target, self.config.expand_categories)
            for target in self.config.targets
            if target.enabled
        ]
        results: list[MatchResult] = []
        metabolites: list[MetaboliteHit] = []
        summary_rows: list[tuple[str, str, dict[str, Any]]] = []

        for file_config in self.config.files:
            try:
                table = EnrichmentTable(file_config)
            except Exception as exc:
                for target in targets:
                    results.append(MatchResult(
                        file_label=file_config.label,
                        target_label=target.label,
                        matched=False,
                        significant=False,
                        evidence_level="none",
                        direction_summary="none",
                        reason=f"file_error: {exc}",
                    ))
                continue
            for target in targets:
                result, candidates = self.matcher.find_best(table, target)
                results.append(result)
                for row in candidates:
                    summary_rows.append((file_config.label, target.label, row))
                    metabolites.extend(make_metabolite_hits(file_config.label, target.label, row))

        category_summaries = build_category_summaries(summary_rows)
        ReportWriter(self.config.output_dir).write(results, metabolites, category_summaries, self.config_path)
        print(f"Done. Results written to: {self.config.output_dir}")
        return 0


def main(argv: list[str]) -> int:
    config_path = Path(argv[1]) if len(argv) > 1 else Path("config.json")
    if not config_path.exists():
        print(f"Config file not found: {config_path}", file=sys.stderr)
        return 2
    return PathwayCheckApp(config_path).run()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
