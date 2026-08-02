from __future__ import annotations

from datetime import datetime, timezone
import json
import logging
from pathlib import Path
from typing import Any

from .config import ToolConfig


class ProjectStorage:
    def __init__(self, config: ToolConfig) -> None:
        self.config = config
        self.metadata_project_dir = config.paths.metadata_dir / config.project.name
        self.data_project_dir = config.paths.data_dir / config.project.name
        self.state_project_dir = config.paths.state_dir / config.project.name

    def ensure_dirs(self) -> None:
        for path in (
            self.config.paths.metadata_dir,
            self.config.paths.data_dir,
            self.config.paths.log_dir,
            self.config.paths.state_dir,
            self.metadata_project_dir,
            self.data_project_dir,
            self.state_project_dir,
        ):
            path.mkdir(parents=True, exist_ok=True)

    def path(self, kind: str, name: str) -> Path:
        if kind == "metadata":
            return self.metadata_project_dir / name
        if kind == "data":
            return self.data_project_dir / name
        if kind == "state":
            return self.state_project_dir / name
        raise ValueError(f"Unknown storage kind: {kind}")

    def write_json(self, kind: str, name: str, data: Any) -> Path:
        path = self.path(kind, name)
        with path.open("w", encoding="utf-8") as handle:
            json.dump(data, handle, ensure_ascii=False, indent=2)
        return path

    def read_json(self, kind: str, name: str, default: Any) -> Any:
        path = self.path(kind, name)
        if not path.exists():
            return default
        with path.open("r", encoding="utf-8") as handle:
            return json.load(handle)

    def write_text_atomic(self, path: Path, text: str) -> None:
        temp_path = path.with_suffix(path.suffix + ".part")
        with temp_path.open("w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        temp_path.replace(path)

    def timestamp(self) -> str:
        return datetime.now(timezone.utc).isoformat()


def setup_logging(config: ToolConfig) -> None:
    config.paths.log_dir.mkdir(parents=True, exist_ok=True)
    log_path = config.paths.log_dir / "ncbi_downloader.log"
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s - %(message)s",
        handlers=[
            logging.FileHandler(log_path, encoding="utf-8"),
            logging.StreamHandler(),
        ],
    )
