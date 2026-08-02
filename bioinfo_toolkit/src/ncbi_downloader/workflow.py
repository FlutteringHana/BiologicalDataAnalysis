from __future__ import annotations

import logging
from pathlib import Path

from .client import NCBIClient
from .config import ToolConfig
from .storage import ProjectStorage

LOGGER = logging.getLogger(__name__)


class MetadataWorkflow:
    def __init__(self, config: ToolConfig, client: NCBIClient, storage: ProjectStorage) -> None:
        self.config = config
        self.client = client
        self.storage = storage

    def run(self) -> list[str]:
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


class PlanWorkflow:
    def __init__(self, config: ToolConfig, storage: ProjectStorage) -> None:
        self.config = config
        self.storage = storage

    def run(self) -> list[str]:
        configured_ids = list(self.config.download.ids)
        if configured_ids:
            ids = configured_ids
            source = "config.download.ids"
        else:
            ids_file = self.storage.path("metadata", "ids.txt")
            ids = [
                line.strip()
                for line in ids_file.read_text(encoding="utf-8").splitlines()
                if line.strip()
            ]
            source = str(ids_file)

        plan = {
            "project": self.config.project.name,
            "source": source,
            "created_at": self.storage.timestamp(),
            "download": {
                "db": self.config.download.db,
                "rettype": self.config.download.rettype,
                "retmode": self.config.download.retmode,
                "batch_size": self.config.download.batch_size,
                "file_extension": self.config.download.file_extension,
            },
            "ids": ids,
        }
        self.storage.write_json("metadata", "download_plan.json", plan)
        LOGGER.info("Download plan created with %s IDs", len(ids))
        return ids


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
