from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import os
import tomllib


@dataclass(frozen=True)
class ProjectConfig:
    name: str
    description: str


@dataclass(frozen=True)
class PathConfig:
    metadata_dir: Path
    data_dir: Path
    log_dir: Path
    state_dir: Path


@dataclass(frozen=True)
class NCBIConfig:
    email: str
    tool: str
    api_key: str
    api_key_env: str

    @property
    def resolved_api_key(self) -> str:
        if self.api_key:
            return self.api_key
        if self.api_key_env:
            return os.environ.get(self.api_key_env, "")
        return ""


@dataclass(frozen=True)
class RateLimitConfig:
    without_api_key_requests_per_second: float
    with_api_key_requests_per_second: float
    safety_factor: float


@dataclass(frozen=True)
class SearchConfig:
    db: str
    term: str
    retmax: int
    sort: str


@dataclass(frozen=True)
class BioProjectConfig:
    accessions: tuple[str, ...]
    retmax: int


@dataclass(frozen=True)
class SummaryConfig:
    enabled: bool


@dataclass(frozen=True)
class DownloadConfig:
    db: str
    rettype: str
    retmode: str
    mode: str
    batch_size: int
    file_extension: str
    overwrite: bool
    ids: tuple[str, ...]
    runs: tuple[str, ...]
    max_runs: int


@dataclass(frozen=True)
class FastqConfig:
    enabled: bool
    fasterq_dump_path: str
    prefetch_path: str
    prefetch_first: bool
    prefetch_subdir: str
    output_subdir: str
    temp_subdir: str
    threads: int
    split_files: bool
    overwrite: bool
    fallback_to_accession: bool


@dataclass(frozen=True)
class ToolConfig:
    root_dir: Path
    project: ProjectConfig
    paths: PathConfig
    ncbi: NCBIConfig
    rate_limit: RateLimitConfig
    search: SearchConfig
    bioproject: BioProjectConfig
    summary: SummaryConfig
    download: DownloadConfig
    fastq: FastqConfig


def _path(root_dir: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root_dir / path


def load_config(config_path: str | Path) -> ToolConfig:
    config_file = Path(config_path).resolve()
    root_dir = config_file.parent
    with config_file.open("rb") as handle:
        raw = tomllib.load(handle)

    project = raw.get("project", {})
    paths = raw.get("paths", {})
    ncbi = raw.get("ncbi", {})
    rate = raw.get("rate_limit", {})
    search = raw.get("search", {})
    bioproject = raw.get("bioproject", {})
    summary = raw.get("summary", {})
    download = raw.get("download", {})
    fastq = raw.get("fastq", {})
    accessions = bioproject.get("accessions", [])
    accession = str(bioproject.get("accession", "")).strip()
    if accession and not accessions:
        accessions = [accession]

    return ToolConfig(
        root_dir=root_dir,
        project=ProjectConfig(
            name=str(project.get("name", "ncbi_project")),
            description=str(project.get("description", "")),
        ),
        paths=PathConfig(
            metadata_dir=_path(root_dir, str(paths.get("metadata_dir", "metadata"))),
            data_dir=_path(root_dir, str(paths.get("data_dir", "data"))),
            log_dir=_path(root_dir, str(paths.get("log_dir", "logs"))),
            state_dir=_path(root_dir, str(paths.get("state_dir", ".state"))),
        ),
        ncbi=NCBIConfig(
            email=str(ncbi.get("email", "")),
            tool=str(ncbi.get("tool", "bioinfo_toolkit")),
            api_key=str(ncbi.get("api_key", "")),
            api_key_env=str(ncbi.get("api_key_env", "NCBI_API_KEY")),
        ),
        rate_limit=RateLimitConfig(
            without_api_key_requests_per_second=float(
                rate.get("without_api_key_requests_per_second", 3.0)
            ),
            with_api_key_requests_per_second=float(
                rate.get("with_api_key_requests_per_second", 10.0)
            ),
            safety_factor=float(rate.get("safety_factor", 0.85)),
        ),
        search=SearchConfig(
            db=str(search.get("db", "sra")),
            term=str(search.get("term", "")),
            retmax=int(search.get("retmax", 20)),
            sort=str(search.get("sort", "relevance")),
        ),
        bioproject=BioProjectConfig(
            accessions=tuple(str(item).strip() for item in accessions if str(item).strip()),
            retmax=int(bioproject.get("retmax", search.get("retmax", 1000))),
        ),
        summary=SummaryConfig(enabled=bool(summary.get("enabled", True))),
        download=DownloadConfig(
            db=str(download.get("db", search.get("db", "sra"))),
            rettype=str(download.get("rettype", "runinfo")),
            retmode=str(download.get("retmode", "text")),
            mode=str(download.get("mode", "runinfo")).lower(),
            batch_size=max(1, int(download.get("batch_size", 100))),
            file_extension=str(download.get("file_extension", "txt")).lstrip("."),
            overwrite=bool(download.get("overwrite", False)),
            ids=tuple(str(item) for item in download.get("ids", [])),
            runs=tuple(str(item).strip() for item in download.get("runs", []) if str(item).strip()),
            max_runs=max(0, int(download.get("max_runs", 0))),
        ),
        fastq=FastqConfig(
            enabled=bool(fastq.get("enabled", False)),
            fasterq_dump_path=str(fastq.get("fasterq_dump_path", "")),
            prefetch_path=str(fastq.get("prefetch_path", "")),
            prefetch_first=bool(fastq.get("prefetch_first", True)),
            prefetch_subdir=str(fastq.get("prefetch_subdir", "prefetch")),
            output_subdir=str(fastq.get("output_subdir", "fastq")),
            temp_subdir=str(fastq.get("temp_subdir", "fastq_tmp")),
            threads=max(1, int(fastq.get("threads", 4))),
            split_files=bool(fastq.get("split_files", True)),
            overwrite=bool(fastq.get("overwrite", False)),
            fallback_to_accession=bool(fastq.get("fallback_to_accession", True)),
        ),
    )
