#!/usr/bin/env python3
"""Extract metabolite-level details from selected KEGG enrichment pathways."""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


def normalize_text(value: Any) -> str:
    text = "" if value is None else str(value)
    text = text.strip().lower()
    text = re.sub(r"\s+", " ", text)
    return text


def normalize_column_name(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", normalize_text(value))


def normalize_key(value: Any) -> str:
    return normalize_text(value)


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


def text_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    return str(value).strip()


def extract_pathway_id(value: Any) -> str:
    text = text_value(value)
    match = re.search(r"\b(?:path:)?(map|ko)(\d{5})\b", text, flags=re.IGNORECASE)
    if not match:
        return ""
    return f"map{match.group(2)}"


def clean_pathway_name(name: Any, pathway_id: str = "") -> str:
    text = text_value(name)
    if pathway_id:
        text = re.sub(rf"^(?:path:)?(?:{re.escape(pathway_id)}|ko{pathway_id[3:]})\s+", "", text, flags=re.IGNORECASE)
    return text.strip()


def classify_evidence(pvalue: float | None, fdr: float | None, pvalue_cutoff: float, fdr_cutoff: float) -> str:
    if fdr is not None and fdr < fdr_cutoff:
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


ENRICHMENT_ALIASES: dict[str, tuple[str, ...]] = {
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

METABOLITE_ALIASES: dict[str, tuple[str, ...]] = {
    "feature_id": (
        "FeatureID", "Feature ID", "feature_id", "ID", "MetaboliteID",
        "metabolite_id", "PeakID", "IonID", "CompoundID",
    ),
    "metabolite_name": (
        "Metabolite", "Metabolite name", "metabolite_name", "Name",
        "Compound", "Compound name", "Annotation",
    ),
    "compound_id": (
        "KEGG Compound ID", "KEGG_Compound_ID", "KEGGID", "KEGG ID",
        "KEGG", "CompoundID", "compound_id", "CID", "kegg_compound",
    ),
    "log2fc": (
        "log2FC", "log2_fc", "logFC", "log2FoldChange",
        "Log2 Fold Change", "log2.FoldChange",
    ),
    "mean_control": ("meanControl", "mean_control", "MeanControl", "Control mean"),
    "mean_treat": ("meanTreat", "mean_treat", "MeanTreat", "Treat mean", "Treatment mean"),
    "fold_change": ("foldChange", "fold_change", "FoldChange", "FC"),
    "vip": ("vip", "VIP"),
    "direction": ("Up/Down", "UpDown", "Direction", "Regulation", "Trend", "regulated", "change"),
    "pvalue": ("Pvalue", "pvalue", "P.Value", "P Value", "P_value", "p.val", "pval"),
    "fdr": ("FDR", "fdr", "Qvalue", "qvalue", "padj", "p.adjust", "adjusted_pvalue"),
    "annotation_level": (
        "AnnotationLevel", "Annotation Level", "annotation_level", "Level",
        "MSI level", "Confidence", "Identification level",
    ),
    "mz": ("m/z", "mz", "MZ", "Mass", "precursor_mz"),
    "rt": ("RT", "rt", "Retention time", "RetentionTime", "RT(min)", "rt_min"),
}

NON_SAMPLE_ALIASES: tuple[str, ...] = (
    "INCHIKEY", "SMILES", "Superclass", "Class", "Subclass",
)


@dataclass(frozen=True)
class InputFileConfig:
    label: str
    path: Path
    columns: dict[str, Any] = field(default_factory=dict)
    sample_columns: Any = "auto"

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "InputFileConfig":
        return cls(
            label=data.get("label", Path(data["path"]).stem),
            path=Path(data["path"]),
            columns=dict(data.get("columns", {})),
            sample_columns=data.get("sample_columns", "auto"),
        )


@dataclass(frozen=True)
class TargetPathway:
    label: str
    ids: tuple[str, ...]
    names: tuple[str, ...]

    @classmethod
    def from_any(cls, value: Any) -> "TargetPathway":
        if isinstance(value, str):
            pathway_id = extract_pathway_id(value)
            name = clean_pathway_name(value, pathway_id)
            return cls(label=value.strip(), ids=tuple([pathway_id] if pathway_id else []), names=tuple([name] if name else []))
        data = dict(value)
        label = data.get("label") or data.get("name") or data.get("pathway") or ""
        ids = tuple(extract_pathway_id(x) or str(x).strip() for x in data.get("ids", []) if str(x).strip())
        names = tuple(str(x).strip() for x in data.get("names", []) if str(x).strip())
        if not label:
            label = ids[0] if ids else (names[0] if names else "target")
        return cls(label=label, ids=ids, names=names)


@dataclass
class ParsedMetabolite:
    feature_id: str
    metabolite_name: str
    compound_id: str
    direction: str
    raw_token: str


@dataclass
class PathwayRow:
    source_file: str
    pathway_id: str
    pathway: str
    level1: str
    level2: str
    pvalue: float | None
    fdr: float | None
    evidence_level: str
    up_count: int
    down_count: int
    direction_summary: str
    metabolites: list[ParsedMetabolite]
    raw: dict[str, Any]


@dataclass
class MetaboliteDetail:
    source_file: str
    feature_id: str
    metabolite_name: str
    compound_id: str
    mean_control: str
    mean_treat: str
    fold_change: str
    log2fc: str
    vip: str
    direction: str
    pvalue: str
    fdr: str
    annotation_level: str
    mz: str
    rt: str
    abundances: dict[str, str]
    raw: dict[str, Any]


class Config:
    def __init__(self, path: Path) -> None:
        data = json.loads(path.read_text(encoding="utf-8"))
        self.path = path
        self.mode = normalize_text(data.get("mode", "manual"))
        if self.mode not in {"manual", "significant", "both"}:
            raise ValueError("mode must be one of: manual, significant, both")
        self.output_dir = Path(data.get("output_dir", "extractor_output"))
        self.pvalue_cutoff = float(data.get("pvalue_cutoff", 0.05))
        self.fdr_cutoff = float(data.get("fdr_cutoff", 0.05))
        self.enrichment_files = [InputFileConfig.from_dict(item) for item in data["enrichment_files"]]
        self.metabolite_files = [InputFileConfig.from_dict(item) for item in data.get("metabolite_files", [])]
        self.targets = [TargetPathway.from_any(item) for item in data.get("target_pathways", [])]


class TableReader:
    @staticmethod
    def read(path: Path) -> list[dict[str, Any]]:
        if not path.exists():
            raise FileNotFoundError(path)
        suffix = path.suffix.lower()
        if suffix in {".xlsx", ".xls"}:
            return TableReader._read_excel_or_table(path)
        return TableReader._read_delimited(path)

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


class ColumnResolver:
    def __init__(self, headers: list[str], aliases: dict[str, tuple[str, ...]], configured: dict[str, Any] | None = None) -> None:
        self.headers = headers
        self.aliases = aliases
        self.configured = configured or {}
        self.resolved = {name: self.resolve(name) for name in aliases}

    def resolve(self, logical_name: str) -> str | int | None:
        spec = self.configured.get(logical_name)
        if isinstance(spec, int):
            return spec
        normalized_headers = {normalize_column_name(header): header for header in self.headers}
        if isinstance(spec, str) and spec.strip() and normalize_text(spec) != "auto":
            if spec in self.headers:
                return spec
            normalized = normalize_column_name(spec)
            if normalized in normalized_headers:
                return normalized_headers[normalized]
        for alias in self.aliases.get(logical_name, ()):
            normalized = normalize_column_name(alias)
            if normalized in normalized_headers:
                return normalized_headers[normalized]
        return spec if isinstance(spec, str) and spec.strip() else None

    def get(self, row: dict[str, Any], logical_name: str) -> Any:
        return self.get_by_spec(row, self.resolved.get(logical_name))

    def get_by_spec(self, row: dict[str, Any], spec: str | int | None) -> Any:
        if spec is None:
            return None
        if isinstance(spec, int):
            keys = list(row.keys())
            idx = spec - 1
            if idx < 0 or idx >= len(keys):
                return None
            return row.get(keys[idx])
        return row.get(spec)

    def resolved_header_set(self) -> set[str]:
        return {value for value in self.resolved.values() if isinstance(value, str)}

    def resolve_any(self, aliases: tuple[str, ...]) -> set[str]:
        normalized_headers = {normalize_column_name(header): header for header in self.headers}
        resolved: set[str] = set()
        for alias in aliases:
            header = normalized_headers.get(normalize_column_name(alias))
            if header:
                resolved.add(header)
        return resolved


def parse_metabolite_list(value: Any, direction: str) -> list[ParsedMetabolite]:
    text = text_value(value)
    if not text or text.lower() in {"-", "na", "nan", "none"}:
        return []
    metabolites: list[ParsedMetabolite] = []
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
        metabolites.append(ParsedMetabolite(feature_id, name, compound_id, direction, token))
    return metabolites


def read_pathways(config: Config) -> list[PathwayRow]:
    pathways: list[PathwayRow] = []
    for file_config in config.enrichment_files:
        rows = TableReader.read(file_config.path)
        headers = list(rows[0].keys()) if rows else []
        resolver = ColumnResolver(headers, ENRICHMENT_ALIASES, file_config.columns)
        if rows and not (resolver.resolved.get("pathway_id") or resolver.resolved.get("pathway_name")):
            raise ValueError(
                f"{file_config.path} does not look like a KEGG enrichment table. "
                "Put differential metabolite detail tables under metabolite_files, "
                "and keep enrichment_files for tables with PathwayID/Pathway/Up_meta/Down_meta."
            )
        for row in rows:
            raw_pathway = resolver.get(row, "pathway_name")
            raw_id = resolver.get(row, "pathway_id")
            url = resolver.get(row, "url")
            pathway_id = extract_pathway_id(raw_id) or extract_pathway_id(raw_pathway) or extract_pathway_id(url)
            pathway = clean_pathway_name(raw_pathway, pathway_id)
            up_metabolites = parse_metabolite_list(resolver.get(row, "up_meta"), "Up")
            down_metabolites = parse_metabolite_list(resolver.get(row, "down_meta"), "Down")
            up_count = parse_int(resolver.get(row, "up_count"))
            down_count = parse_int(resolver.get(row, "down_count"))
            if up_count is None:
                up_count = len(up_metabolites)
            if down_count is None:
                down_count = len(down_metabolites)
            pvalue = parse_float(resolver.get(row, "pvalue"))
            fdr = parse_float(resolver.get(row, "fdr"))
            pathways.append(PathwayRow(
                source_file=file_config.label,
                pathway_id=pathway_id,
                pathway=pathway,
                level1=text_value(resolver.get(row, "level1")),
                level2=text_value(resolver.get(row, "level2")),
                pvalue=pvalue,
                fdr=fdr,
                evidence_level=classify_evidence(pvalue, fdr, config.pvalue_cutoff, config.fdr_cutoff),
                up_count=up_count,
                down_count=down_count,
                direction_summary=direction_summary(up_count, down_count),
                metabolites=up_metabolites + down_metabolites,
                raw=row,
            ))
    return pathways


class MetaboliteIndex:
    def __init__(self) -> None:
        self.by_feature_id: dict[str, MetaboliteDetail] = {}
        self.by_compound_id: dict[str, MetaboliteDetail] = {}
        self.by_name: dict[str, MetaboliteDetail] = {}
        self.by_source: dict[str, dict[str, dict[str, MetaboliteDetail]]] = {}
        self.sample_columns: list[str] = []

    def add_file(self, file_config: InputFileConfig) -> None:
        rows = TableReader.read(file_config.path)
        headers = list(rows[0].keys()) if rows else []
        resolver = ColumnResolver(headers, METABOLITE_ALIASES, file_config.columns)
        sample_columns = self._sample_columns(headers, resolver, file_config.sample_columns)
        for sample in sample_columns:
            if sample not in self.sample_columns:
                self.sample_columns.append(sample)
        for row in rows:
            detail = MetaboliteDetail(
                source_file=file_config.label,
                feature_id=text_value(resolver.get(row, "feature_id")),
                metabolite_name=text_value(resolver.get(row, "metabolite_name")),
                compound_id=text_value(resolver.get(row, "compound_id")).upper(),
                mean_control=text_value(resolver.get(row, "mean_control")),
                mean_treat=text_value(resolver.get(row, "mean_treat")),
                fold_change=text_value(resolver.get(row, "fold_change")),
                log2fc=text_value(resolver.get(row, "log2fc")),
                vip=text_value(resolver.get(row, "vip")),
                direction=text_value(resolver.get(row, "direction")),
                pvalue=text_value(resolver.get(row, "pvalue")),
                fdr=text_value(resolver.get(row, "fdr")),
                annotation_level=text_value(resolver.get(row, "annotation_level")),
                mz=text_value(resolver.get(row, "mz")),
                rt=text_value(resolver.get(row, "rt")),
                abundances={sample: text_value(row.get(sample)) for sample in sample_columns},
                raw=row,
            )
            self._add(detail)

    def _sample_columns(self, headers: list[str], resolver: ColumnResolver, configured: Any) -> list[str]:
        if isinstance(configured, list):
            requested = []
            normalized_headers = {normalize_column_name(header): header for header in headers}
            for item in configured:
                if item in headers:
                    requested.append(item)
                else:
                    requested.append(normalized_headers.get(normalize_column_name(item), item))
            return requested
        if normalize_text(configured) != "auto":
            return []
        excluded = resolver.resolved_header_set() | resolver.resolve_any(NON_SAMPLE_ALIASES)
        return [header for header in headers if header not in excluded]

    def _add(self, detail: MetaboliteDetail) -> None:
        source_indexes = self.by_source.setdefault(detail.source_file, {
            "feature_id": {},
            "compound_id": {},
            "name": {},
        })
        if detail.feature_id:
            self.by_feature_id.setdefault(normalize_key(detail.feature_id), detail)
            source_indexes["feature_id"].setdefault(normalize_key(detail.feature_id), detail)
        if detail.compound_id:
            self.by_compound_id.setdefault(detail.compound_id.upper(), detail)
            source_indexes["compound_id"].setdefault(detail.compound_id.upper(), detail)
        if detail.metabolite_name:
            self.by_name.setdefault(normalize_key(detail.metabolite_name), detail)
            source_indexes["name"].setdefault(normalize_key(detail.metabolite_name), detail)

    def find(self, metabolite: ParsedMetabolite, source_file: str | None = None) -> MetaboliteDetail | None:
        if source_file and source_file in self.by_source:
            hit = self._find_in_indexes(metabolite, self.by_source[source_file])
            if hit:
                return hit
        return self._find_in_indexes(metabolite, {
            "feature_id": self.by_feature_id,
            "compound_id": self.by_compound_id,
            "name": self.by_name,
        })

    def _find_in_indexes(
        self,
        metabolite: ParsedMetabolite,
        indexes: dict[str, dict[str, MetaboliteDetail]],
    ) -> MetaboliteDetail | None:
        if metabolite.feature_id:
            hit = indexes["feature_id"].get(normalize_key(metabolite.feature_id))
            if hit:
                return hit
        if metabolite.compound_id:
            hit = indexes["compound_id"].get(metabolite.compound_id.upper())
            if hit:
                return hit
        if metabolite.metabolite_name:
            return indexes["name"].get(normalize_key(metabolite.metabolite_name))
        return None


def is_globally_significant(pathway: PathwayRow, config: Config) -> bool:
    if pathway.fdr is not None:
        return pathway.fdr < config.fdr_cutoff
    return pathway.pvalue is not None and pathway.pvalue < config.pvalue_cutoff


def matching_targets(pathway: PathwayRow, targets: list[TargetPathway]) -> list[str]:
    pathway_id = extract_pathway_id(pathway.pathway_id)
    pathway_name = normalize_text(pathway.pathway)
    labels: list[str] = []
    for target in targets:
        target_ids = {extract_pathway_id(x) or normalize_text(x).replace("ko", "map") for x in target.ids}
        target_names = {normalize_text(x) for x in target.names}
        if (pathway_id and pathway_id in target_ids) or any(name and name in pathway_name for name in target_names):
            labels.append(target.label)
    return labels


def select_pathways(pathways: list[PathwayRow], config: Config) -> list[tuple[PathwayRow, str, str]]:
    selected: list[tuple[PathwayRow, str, str]] = []
    for pathway in pathways:
        reasons: list[str] = []
        target_labels: list[str] = []
        if config.mode in {"significant", "both"} and is_globally_significant(pathway, config):
            reasons.append("significant")
        if config.mode in {"manual", "both"}:
            target_labels = matching_targets(pathway, config.targets)
            if target_labels:
                reasons.append("manual")
        if reasons:
            selected.append((pathway, "+".join(reasons), ";".join(target_labels)))
    return selected


def build_records(
    selected: list[tuple[PathwayRow, str, str]],
    metabolite_index: MetaboliteIndex,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    metabolite_records: list[dict[str, Any]] = []
    pathway_records: list[dict[str, Any]] = []
    summary_records: list[dict[str, Any]] = []

    for pathway, selection_mode, target_label in selected:
        pathway_records.append({
            "source_file": pathway.source_file,
            "selection_mode": selection_mode,
            "target_label": target_label,
            "pathway_id": pathway.pathway_id,
            "pathway": pathway.pathway,
            "level1": pathway.level1,
            "level2": pathway.level2,
            "pathway_pvalue": pathway.pvalue,
            "pathway_fdr": pathway.fdr,
            "pathway_evidence": pathway.evidence_level,
            "up_count": pathway.up_count,
            "down_count": pathway.down_count,
            "direction_summary": pathway.direction_summary,
            "metabolite_count": len(pathway.metabolites),
        })

        up_seen = 0
        down_seen = 0
        for metabolite in pathway.metabolites:
            detail = metabolite_index.find(metabolite, pathway.source_file)
            if metabolite.direction == "Up":
                up_seen += 1
            elif metabolite.direction == "Down":
                down_seen += 1
            record = {
                "source_file": pathway.source_file,
                "selection_mode": selection_mode,
                "target_label": target_label,
                "pathway_id": pathway.pathway_id,
                "pathway": pathway.pathway,
                "level1": pathway.level1,
                "level2": pathway.level2,
                "metabolite_name": detail.metabolite_name if detail and detail.metabolite_name else metabolite.metabolite_name,
                "kegg_compound_id": detail.compound_id if detail and detail.compound_id else metabolite.compound_id,
                "feature_id": detail.feature_id if detail and detail.feature_id else metabolite.feature_id,
                "meanControl": detail.mean_control if detail else "",
                "meanTreat": detail.mean_treat if detail else "",
                "foldChange": detail.fold_change if detail else "",
                "log2FC": detail.log2fc if detail else "",
                "log2FC_formula": "log2(meanTreat/meanControl)" if detail and detail.mean_control and detail.mean_treat else "",
                "vip": detail.vip if detail else "",
                "Up/Down": detail.direction if detail and detail.direction else metabolite.direction,
                "P value": detail.pvalue if detail else "",
                "FDR": detail.fdr if detail else "",
                "annotation_level": detail.annotation_level if detail else "",
                "m/z": detail.mz if detail else "",
                "RT": detail.rt if detail else "",
                "pathway_pvalue": pathway.pvalue,
                "pathway_fdr": pathway.fdr,
                "pathway_evidence": pathway.evidence_level,
                "raw_pathway_token": metabolite.raw_token,
            }
            for sample in metabolite_index.sample_columns:
                record[f"abundance:{sample}"] = detail.abundances.get(sample, "") if detail else ""
            metabolite_records.append(record)

        summary_records.append({
            "source_file": pathway.source_file,
            "selection_mode": selection_mode,
            "target_label": target_label,
            "pathway_id": pathway.pathway_id,
            "pathway": pathway.pathway,
            "level1": pathway.level1,
            "level2": pathway.level2,
            "up_metabolites_extracted": up_seen,
            "down_metabolites_extracted": down_seen,
            "direction_summary": direction_summary(up_seen, down_seen),
        })

    return pathway_records, metabolite_records, summary_records


class OutputWriter:
    def __init__(self, output_dir: Path) -> None:
        self.output_dir = output_dir
        self.output_dir.mkdir(parents=True, exist_ok=True)

    def write(
        self,
        pathway_records: list[dict[str, Any]],
        metabolite_records: list[dict[str, Any]],
        summary_records: list[dict[str, Any]],
    ) -> None:
        self._write_csv("selected_pathways.csv", pathway_records)
        self._write_csv("kegg_pathway_metabolites.csv", metabolite_records)
        self._write_csv("pathway_metabolite_summary.csv", summary_records)
        payload = {
            "selected_pathways": pathway_records,
            "metabolites": metabolite_records,
            "summary": summary_records,
        }
        (self.output_dir / "kegg_pathway_metabolites.json").write_text(
            json.dumps(payload, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    def _write_csv(self, filename: str, records: list[dict[str, Any]]) -> None:
        path = self.output_dir / filename
        fieldnames: list[str] = []
        for record in records:
            for key in record:
                if key not in fieldnames:
                    fieldnames.append(key)
        with path.open("w", encoding="utf-8-sig", newline="") as handle:
            if not fieldnames:
                handle.write("")
                return
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(records)


class KeggMetaboliteExtractor:
    def __init__(self, config_path: Path) -> None:
        self.config = Config(config_path)

    def run(self) -> int:
        pathways = read_pathways(self.config)
        selected = select_pathways(pathways, self.config)
        metabolite_index = MetaboliteIndex()
        for file_config in self.config.metabolite_files:
            metabolite_index.add_file(file_config)
        records = build_records(selected, metabolite_index)
        OutputWriter(self.config.output_dir).write(*records)
        print(f"Done. Selected pathways: {len(selected)}")
        print(f"Results written to: {self.config.output_dir}")
        return 0


def main(argv: list[str]) -> int:
    config_path = Path(argv[1]) if len(argv) > 1 else Path("config.json")
    if not config_path.exists():
        print(f"Config file not found: {config_path}", file=sys.stderr)
        return 2
    return KeggMetaboliteExtractor(config_path).run()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
