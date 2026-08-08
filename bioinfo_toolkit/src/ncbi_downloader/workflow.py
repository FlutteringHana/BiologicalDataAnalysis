from __future__ import annotations

import csv
import io
import logging
from pathlib import Path
import shutil
import subprocess
from urllib.parse import urlparse

from .client import NCBIClient
from .config import ToolConfig
from .storage import ProjectStorage

LOGGER = logging.getLogger(__name__)


def _chunks(items: list[str], size: int) -> list[list[str]]:
    return [items[index : index + size] for index in range(0, len(items), size)]


def _extract_sra_ids(elink_result: list[dict]) -> list[str]:
    ids: list[str] = []
    for link_set in elink_result:
        for db_block in link_set.get("LinkSetDb", []):
            for link in db_block.get("Link", []):
                sra_id = str(link.get("Id", "")).strip()
                if sra_id:
                    ids.append(sra_id)
    return sorted(set(ids), key=ids.index)


def _parse_runinfo(text: str) -> list[dict[str, str]]:
    reader = csv.DictReader(io.StringIO(text))
    return [{str(key): value for key, value in row.items()} for row in reader if row]


def _csv_from_rows(rows: list[dict[str, str]]) -> str:
    if not rows:
        return ""
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return output.getvalue()


def _first_value(row: dict[str, str], *names: str) -> str:
    lower_map = {key.lower(): value for key, value in row.items()}
    for name in names:
        value = lower_map.get(name.lower(), "")
        if value:
            return value
    return ""


class MetadataWorkflow:
    def __init__(self, config: ToolConfig, client: NCBIClient, storage: ProjectStorage) -> None:
        self.config = config
        self.client = client
        self.storage = storage

    def run(self) -> list[str]:
        if self.config.bioproject.accessions:
            return self._run_bioproject()
        if not self.config.search.term:
            raise RuntimeError("Set [bioproject].accessions or [search].term in config.toml.")

        LOGGER.info("Searching NCBI db=%s term=%s", self.config.search.db, self.config.search.term)
        result = self.client.esearch(
            db=self.config.search.db,
            term=self.config.search.term,
            retmax=self.config.search.retmax,
            sort=self.config.search.sort,
        )
        ids = result.get("esearchresult", {}).get("idlist", [])
        self.storage.write_json("metadata", "esearch.json", result)
        self.storage.path("metadata", "ids.txt").write_text("\n".join(ids), encoding="utf-8")
        LOGGER.info("Collected %s IDs", len(ids))

        if ids and self.config.summary.enabled:
            LOGGER.info("Fetching summary metadata for %s IDs", len(ids))
            summary = self.client.esummary(self.config.search.db, ids)
            self.storage.write_json("metadata", "esummary.json", summary)
        return ids

    def _run_bioproject(self) -> list[str]:
        accessions = list(self.config.bioproject.accessions)
        LOGGER.info("Resolving BioProject accessions: %s", ", ".join(accessions))
        bioproject_ids: list[str] = []
        searches: dict[str, dict] = {}

        for accession in accessions:
            result = self.client.esearch(
                db="bioproject",
                term=accession,
                retmax=self.config.bioproject.retmax,
                sort="relevance",
            )
            searches[accession] = result
            ids = result.get("esearchresult", {}).get("idlist", [])
            bioproject_ids.extend(str(item) for item in ids)

        bioproject_ids = sorted(set(bioproject_ids), key=bioproject_ids.index)
        self.storage.write_json("metadata", "bioproject_esearch.json", searches)
        self.storage.path("metadata", "bioproject_ids.txt").write_text(
            "\n".join(bioproject_ids),
            encoding="utf-8",
        )
        if not bioproject_ids:
            raise RuntimeError(f"No BioProject IDs found for: {', '.join(accessions)}")

        LOGGER.info("Linking %s BioProject IDs to SRA", len(bioproject_ids))
        elink_result = self.client.elink("bioproject", "sra", bioproject_ids)
        sra_ids = _extract_sra_ids(elink_result)
        self.storage.write_json("metadata", "bioproject_to_sra_elink.json", elink_result)
        self.storage.path("metadata", "sra_ids.txt").write_text(
            "\n".join(sra_ids),
            encoding="utf-8",
        )
        LOGGER.info("Collected %s SRA records", len(sra_ids))
        if not sra_ids:
            raise RuntimeError(f"No linked SRA records found for: {', '.join(accessions)}")

        if self.config.summary.enabled:
            summary: dict[str, dict] = {}
            for batch in _chunks(sra_ids, self.config.download.batch_size):
                summary[",".join(batch)] = self.client.esummary("sra", batch)
            self.storage.write_json("metadata", "sra_esummary.json", summary)

        rows: list[dict[str, str]] = []
        for batch in _chunks(sra_ids, self.config.download.batch_size):
            rows.extend(
                _parse_runinfo(
                    self.client.efetch(
                        db="sra",
                        ids=batch,
                        rettype="runinfo",
                        retmode="text",
                    )
                )
            )
        runinfo_text = _csv_from_rows(rows)
        self.storage.path("metadata", "runinfo.csv").write_text(runinfo_text, encoding="utf-8")

        runs = [
            _first_value(row, "Run")
            for row in rows
            if _first_value(row, "Run").upper().startswith("SRR")
        ]
        runs = sorted(set(runs), key=runs.index)
        self.storage.path("metadata", "runs.txt").write_text("\n".join(runs), encoding="utf-8")
        self.storage.write_json("metadata", "runs.json", rows)
        LOGGER.info("Collected %s SRR runs", len(runs))
        return runs


class PlanWorkflow:
    def __init__(self, config: ToolConfig, storage: ProjectStorage) -> None:
        self.config = config
        self.storage = storage

    def run(self) -> list[str]:
        if self.config.download.runs:
            runs = list(self.config.download.runs)
            source = "config.download.runs"
        else:
            runs_file = self.storage.path("metadata", "runs.txt")
            if runs_file.exists():
                runs = [
                    line.strip()
                    for line in runs_file.read_text(encoding="utf-8").splitlines()
                    if line.strip()
                ]
                source = str(runs_file)
            else:
                runs = []
                source = ""

        if self.config.download.max_runs:
            runs = runs[: self.config.download.max_runs]

        rows_by_run = {}
        runinfo_file = self.storage.path("metadata", "runinfo.csv")
        if runinfo_file.exists():
            for row in _parse_runinfo(runinfo_file.read_text(encoding="utf-8")):
                run = _first_value(row, "Run")
                if run:
                    rows_by_run[run] = row

        run_plan = []
        for run in runs:
            row = rows_by_run.get(run, {})
            run_plan.append(
                {
                    "run": run,
                    "download_url": _first_value(row, "download_path", "Download_Path"),
                    "sample": _first_value(row, "Sample", "BioSample", "SampleName"),
                    "experiment": _first_value(row, "Experiment"),
                    "library_layout": _first_value(row, "LibraryLayout"),
                    "platform": _first_value(row, "Platform"),
                    "size_mb": _first_value(row, "size_MB", "Size_MB"),
                }
            )

        configured_ids = list(self.config.download.ids)
        if configured_ids:
            ids = configured_ids
            id_source = "config.download.ids"
        else:
            ids_file = self.storage.path("metadata", "sra_ids.txt")
            if not ids_file.exists():
                ids_file = self.storage.path("metadata", "ids.txt")
            ids = (
                [
                    line.strip()
                    for line in ids_file.read_text(encoding="utf-8").splitlines()
                    if line.strip()
                ]
                if ids_file.exists()
                else []
            )
            id_source = str(ids_file)

        plan = {
            "project": self.config.project.name,
            "source": source,
            "id_source": id_source,
            "created_at": self.storage.timestamp(),
            "download": {
                "mode": self.config.download.mode,
                "db": self.config.download.db,
                "rettype": self.config.download.rettype,
                "retmode": self.config.download.retmode,
                "batch_size": self.config.download.batch_size,
                "file_extension": self.config.download.file_extension,
            },
            "ids": ids,
            "runs": run_plan,
        }
        self.storage.write_json("metadata", "download_plan.json", plan)
        LOGGER.info("Download plan created with %s runs and %s IDs", len(run_plan), len(ids))
        return runs or ids


class DownloadWorkflow:
    def __init__(self, config: ToolConfig, client: NCBIClient, storage: ProjectStorage) -> None:
        self.config = config
        self.client = client
        self.storage = storage

    def _batches(self, ids: list[str]) -> list[list[str]]:
        size = self.config.download.batch_size
        return [ids[index : index + size] for index in range(0, len(ids), size)]

    def _output_path(self, batch: list[str]) -> Path:
        if len(batch) == 1:
            stem = batch[0]
        else:
            stem = f"{batch[0]}_to_{batch[-1]}"
        return self.storage.path("data", f"{stem}.{self.config.download.file_extension}")

    def run(self) -> None:
        plan = self.storage.read_json("metadata", "download_plan.json", default={})
        if self.config.download.mode == "sra":
            self._download_sra_files(plan)
            return

        ids = list(plan.get("ids", [])) or list(self.config.download.ids)
        if not ids:
            raise RuntimeError("No IDs found. Run metadata and plan first, or set download.ids.")

        state = self.storage.read_json(
            "state",
            "download_state.json",
            default={"completed": [], "failed": []},
        )
        completed = set(state.get("completed", []))
        failed = list(state.get("failed", []))

        for batch in self._batches(ids):
            batch_key = ",".join(batch)
            out_path = self._output_path(batch)
            if batch_key in completed and out_path.exists() and not self.config.download.overwrite:
                LOGGER.info("Skip completed batch: %s", batch_key)
                continue
            if out_path.exists() and not self.config.download.overwrite:
                LOGGER.info("Skip existing file: %s", out_path)
                completed.add(batch_key)
                self._save_state(completed, failed)
                continue

            LOGGER.info("Downloading batch: %s", batch_key)
            try:
                text = self.client.efetch(
                    db=self.config.download.db,
                    ids=batch,
                    rettype=self.config.download.rettype,
                    retmode=self.config.download.retmode,
                )
                self.storage.write_text_atomic(out_path, text)
                completed.add(batch_key)
                self._save_state(completed, failed)
            except Exception as exc:
                LOGGER.exception("Download failed for %s: %s", batch_key, exc)
                failed.append({"batch": batch, "error": str(exc), "time": self.storage.timestamp()})
                self._save_state(completed, failed)

    def _download_sra_files(self, plan: dict) -> None:
        runs = list(plan.get("runs", []))
        if not runs:
            raise RuntimeError("No SRR runs found. Run metadata and plan first, or set download.runs.")

        state = self.storage.read_json(
            "state",
            "download_state.json",
            default={"completed": [], "failed": []},
        )
        completed = set(state.get("completed", []))
        failed = list(state.get("failed", []))

        for item in runs:
            run = str(item.get("run", "")).strip()
            url = str(item.get("download_url", "")).strip()
            if not run:
                continue
            if not url:
                failed.append({"run": run, "error": "Missing download_path", "time": self.storage.timestamp()})
                self._save_state(completed, failed)
                continue
            file_name = Path(urlparse(url).path).name or f"{run}.sra"
            if not file_name.lower().endswith(".sra"):
                file_name = f"{run}.sra"
            out_path = self.storage.path("data", file_name)
            part_path = out_path.with_suffix(out_path.suffix + ".part")
            if run in completed and out_path.exists() and not self.config.download.overwrite:
                LOGGER.info("Skip completed run: %s", run)
                continue
            if out_path.exists() and not self.config.download.overwrite:
                LOGGER.info("Skip existing file: %s", out_path)
                completed.add(run)
                self._save_state(completed, failed)
                continue

            LOGGER.info("Downloading %s from %s", run, url)
            try:
                self.client.download_url(url, str(part_path))
                part_path.replace(out_path)
                completed.add(run)
                self._save_state(completed, failed)
            except Exception as exc:
                LOGGER.exception("Download failed for %s: %s", run, exc)
                failed.append({"run": run, "url": url, "error": str(exc), "time": self.storage.timestamp()})
                self._save_state(completed, failed)

    def _save_state(self, completed: set[str], failed: list[dict[str, str]]) -> None:
        self.storage.write_json(
            "state",
            "download_state.json",
            {
                "updated_at": self.storage.timestamp(),
                "completed": sorted(completed),
                "failed": failed,
            },
        )


class FastqWorkflow:
    def __init__(self, config: ToolConfig, storage: ProjectStorage) -> None:
        self.config = config
        self.storage = storage

    def run(self) -> None:
        fasterq_dump = self._resolve_fasterq_dump()
        prefetch = self._resolve_prefetch() if self.config.fastq.prefetch_first else ""
        runs = self._planned_runs()
        if not runs:
            runs = self._runs_from_sra_files()
        if not runs:
            raise RuntimeError("No SRR runs found. Run metadata/plan first or place SRR*.sra files in data.")

        output_dir = self.storage.path("data", self.config.fastq.output_subdir)
        temp_dir = self.storage.path("data", self.config.fastq.temp_subdir)
        output_dir.mkdir(parents=True, exist_ok=True)
        temp_dir.mkdir(parents=True, exist_ok=True)

        state = self.storage.read_json(
            "state",
            "fastq_state.json",
            default={"completed": [], "failed": []},
        )
        completed = set(state.get("completed", []))
        failed = list(state.get("failed", []))

        for run in runs:
            if run in completed and self._fastq_exists(output_dir, run) and not self.config.fastq.overwrite:
                LOGGER.info("Skip completed FASTQ conversion: %s", run)
                continue
            if self._fastq_exists(output_dir, run) and not self.config.fastq.overwrite:
                LOGGER.info("Skip existing FASTQ: %s", run)
                completed.add(run)
                self._save_fastq_state(completed, failed)
                continue

            local_sra = self.storage.path("data", f"{run}.sra")
            run_temp_dir = temp_dir / run
            run_temp_dir.mkdir(parents=True, exist_ok=True)
            if prefetch and self.config.fastq.prefetch_first:
                LOGGER.info("Prefetching %s before FASTQ conversion", run)
                prefetch_result = self._run_prefetch(prefetch, run)
                if prefetch_result.returncode == 0:
                    prefetched_source = self._prefetched_source(run)
                    result = self._run_fasterq_dump(
                        fasterq_dump,
                        str(prefetched_source if prefetched_source.exists() else run),
                        output_dir,
                        run_temp_dir,
                    )
                else:
                    result = prefetch_result
                    if local_sra.exists():
                        LOGGER.warning("Prefetch failed for %s; retrying local SRA", run)
                        result = self._run_fasterq_dump(
                            fasterq_dump,
                            str(local_sra),
                            output_dir,
                            run_temp_dir,
                        )
            else:
                first_input = str(local_sra if local_sra.exists() else run)
                LOGGER.info("Converting %s to FASTQ", first_input)
                result = self._run_fasterq_dump(fasterq_dump, first_input, output_dir, run_temp_dir)
                if result.returncode != 0 and prefetch:
                    LOGGER.warning("Local SRA conversion failed for %s; retrying after prefetch", run)
                    prefetch_result = self._run_prefetch(prefetch, run)
                    if prefetch_result.returncode == 0:
                        prefetched_source = self._prefetched_source(run)
                        result = self._run_fasterq_dump(
                            fasterq_dump,
                            str(prefetched_source if prefetched_source.exists() else run),
                            output_dir,
                            run_temp_dir,
                        )
                    else:
                        result = prefetch_result
            if result.returncode != 0 and local_sra.exists() and self.config.fastq.fallback_to_accession:
                LOGGER.warning("Prefetch/local conversion failed for %s; retrying by accession", run)
                result = self._run_fasterq_dump(fasterq_dump, run, output_dir, run_temp_dir)

            if result.returncode == 0:
                completed.add(run)
            else:
                failed.append(
                    {
                        "run": run,
                        "returncode": str(result.returncode),
                        "stdout": result.stdout[-4000:],
                        "stderr": result.stderr[-4000:],
                        "time": self.storage.timestamp(),
                    }
                )
            self._save_fastq_state(completed, failed)

    def _planned_runs(self) -> list[str]:
        if self.config.download.runs:
            runs = list(self.config.download.runs)
        else:
            plan = self.storage.read_json("metadata", "download_plan.json", default={})
            runs = [str(item.get("run", "")).strip() for item in plan.get("runs", [])]
        if self.config.download.max_runs:
            runs = runs[: self.config.download.max_runs]
        return [run for run in runs if run]

    def _runs_from_sra_files(self) -> list[str]:
        return sorted(path.stem for path in self.storage.data_project_dir.glob("SRR*.sra"))

    def _resolve_tool(self, configured: str, executable_name: str) -> str:
        candidates: list[Path] = []
        if configured:
            path = Path(configured)
            candidates.append(path if path.is_absolute() else self.config.root_dir / path)
        candidates.extend(self.config.root_dir.glob(f".tools/**/{executable_name}.exe"))
        candidates.extend(self.config.root_dir.glob(f".tools/**/{executable_name}"))
        path_from_env = shutil.which(executable_name)
        if path_from_env:
            candidates.append(Path(path_from_env))
        for candidate in candidates:
            if candidate.exists():
                return str(candidate)
        option_name = "fasterq_dump_path" if executable_name == "fasterq-dump" else f"{executable_name}_path"
        raise RuntimeError(f"{executable_name} not found. Install SRA Toolkit or set [fastq].{option_name}.")

    def _resolve_fasterq_dump(self) -> str:
        try:
            return self._resolve_tool(self.config.fastq.fasterq_dump_path.strip(), "fasterq-dump")
        except RuntimeError as exc:
            raise RuntimeError(
                "fasterq-dump not found. Install SRA Toolkit or set [fastq].fasterq_dump_path."
            ) from exc

    def _resolve_prefetch(self) -> str:
        return self._resolve_tool(self.config.fastq.prefetch_path.strip(), "prefetch")

    def _run_fasterq_dump(
        self,
        fasterq_dump: str,
        source: str,
        output_dir: Path,
        temp_dir: Path,
    ) -> subprocess.CompletedProcess[str]:
        command = [
            fasterq_dump,
            source,
            "-O",
            str(output_dir),
            "-t",
            str(temp_dir),
            "-e",
            str(self.config.fastq.threads),
        ]
        if self.config.fastq.split_files:
            command.append("--split-files")
        if self.config.fastq.overwrite:
            command.append("--force")
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.stdout:
            LOGGER.info("fasterq-dump stdout for %s: %s", source, result.stdout[-1000:])
        if result.stderr:
            LOGGER.warning("fasterq-dump stderr for %s: %s", source, result.stderr[-1000:])
        return result

    def _run_prefetch(self, prefetch: str, run: str) -> subprocess.CompletedProcess[str]:
        output_dir = self.storage.path("data", self.config.fastq.prefetch_subdir)
        output_dir.mkdir(parents=True, exist_ok=True)
        command = [prefetch, run, "-O", str(output_dir)]
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.stdout:
            LOGGER.info("prefetch stdout for %s: %s", run, result.stdout[-1000:])
        if result.stderr:
            LOGGER.warning("prefetch stderr for %s: %s", run, result.stderr[-1000:])
        return result

    def _prefetched_source(self, run: str) -> Path:
        return self.storage.path("data", self.config.fastq.prefetch_subdir) / run

    def _fastq_exists(self, output_dir: Path, run: str) -> bool:
        return any(output_dir.glob(f"{run}*.fastq")) or any(output_dir.glob(f"{run}*.fq"))

    def _save_fastq_state(self, completed: set[str], failed: list[dict[str, str]]) -> None:
        self.storage.write_json(
            "state",
            "fastq_state.json",
            {
                "updated_at": self.storage.timestamp(),
                "completed": sorted(completed),
                "failed": failed,
            },
        )
