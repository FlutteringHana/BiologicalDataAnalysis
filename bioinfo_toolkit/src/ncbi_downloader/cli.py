from __future__ import annotations

import argparse
import logging
from pathlib import Path

from .client import NCBIClient
from .config import load_config
from .rate_limit import RateLimiter
from .storage import ProjectStorage, setup_logging
from .workflow import DownloadWorkflow, FastqWorkflow, MetadataWorkflow, PlanWorkflow

LOGGER = logging.getLogger(__name__)


class Application:
    def __init__(self, config_path: Path) -> None:
        self.config = load_config(config_path)
        self.storage = ProjectStorage(self.config)
        self.storage.ensure_dirs()
        setup_logging(self.config)
        has_key = bool(self.config.ncbi.resolved_api_key)
        self.limiter = RateLimiter(self.config.rate_limit, has_key)
        self.client = NCBIClient(self.config.ncbi, self.limiter)
        LOGGER.info(
            "API key detected: %s; request interval: %.3fs",
            "yes" if has_key else "no",
            self.limiter.interval_seconds,
        )
        if not has_key:
            LOGGER.warning("No NCBI API key found. Using conservative no-key rate limit.")

    def metadata(self) -> None:
        MetadataWorkflow(self.config, self.client, self.storage).run()

    def plan(self) -> None:
        PlanWorkflow(self.config, self.storage).run()

    def download(self) -> None:
        DownloadWorkflow(self.config, self.client, self.storage).run()

    def fastq(self) -> None:
        FastqWorkflow(self.config, self.storage).run()

    def all(self) -> None:
        self.metadata()
        self.plan()
        self.download()
        if self.config.fastq.enabled:
            self.fastq()

    def show_rate(self) -> None:
        key_status = "with API key" if self.client.has_api_key else "without API key"
        print(f"Running {key_status}; interval={self.limiter.interval_seconds:.3f}s")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="NCBI metadata and data downloader")
    parser.add_argument(
        "command",
        choices=("metadata", "plan", "download", "fastq", "all", "show-rate"),
        help="Workflow step to run",
    )
    parser.add_argument(
        "--config",
        default="config.toml",
        help="Path to TOML configuration file",
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    app = Application(Path(args.config))
    if args.command == "metadata":
        app.metadata()
    elif args.command == "plan":
        app.plan()
    elif args.command == "download":
        app.download()
    elif args.command == "fastq":
        app.fastq()
    elif args.command == "all":
        app.all()
    elif args.command == "show-rate":
        app.show_rate()
