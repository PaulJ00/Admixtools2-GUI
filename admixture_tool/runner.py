from __future__ import annotations

import json
import logging
import os
import subprocess
import threading
import time
from dataclasses import replace
from pathlib import Path
from typing import Sequence

from admixture_tool.models import QpAdmResult

PROJECT_ROOT = Path(__file__).resolve().parents[1]
LOGGER = logging.getLogger("admixture_tool.gui")


class QpAdmRunnerError(RuntimeError):
    pass


class QpAdmTimeoutError(TimeoutError):
    pass


class QpAdmCancelledError(RuntimeError):
    pass


class SubprocessQpAdmRunner:
    def __init__(
        self,
        command: Sequence[str],
        timeout_seconds: float = 60.0,
        poll_interval_seconds: float = 0.2,
    ) -> None:
        self.command = list(command)
        self.timeout_seconds = timeout_seconds
        self.poll_interval_seconds = poll_interval_seconds
        self._cancel_requested = threading.Event()
        self._process_lock = threading.Lock()
        self._process: subprocess.Popen[str] | None = None

    def cancel(self) -> None:
        self._cancel_requested.set()
        self._terminate_active_process()

    def run(self, run_dir: str | Path) -> QpAdmResult:
        if self._cancel_requested.is_set():
            raise QpAdmCancelledError("qpAdm run stopped by user")

        env = os.environ.copy()
        existing_pythonpath = env.get("PYTHONPATH")
        env["PYTHONPATH"] = (
            str(PROJECT_ROOT)
            if not existing_pythonpath
            else str(PROJECT_ROOT) + os.pathsep + existing_pythonpath
        )

        try:
            process = subprocess.Popen(
                self.command,
                cwd=Path(run_dir),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=env,
                text=True,
            )
        except OSError as exc:
            raise QpAdmRunnerError(f"Failed to start qpAdm subprocess: {exc}") from exc

        with self._process_lock:
            self._process = process

        try:
            stdout, stderr = self._wait_for_process(process)
        finally:
            with self._process_lock:
                if self._process is process:
                    self._process = None

        if self._cancel_requested.is_set():
            raise QpAdmCancelledError("qpAdm run stopped by user")

        if process.returncode != 0:
            raise QpAdmRunnerError(
                f"qpAdm subprocess failed with exit code {process.returncode}: "
                f"{stderr.strip() or stdout.strip()}"
            )
        result = parse_qpadm_output(stdout)
        warnings = tuple(
            line.strip()
            for line in stderr.splitlines()
            if line.strip()
        )
        if warnings:
            for warning in warnings:
                LOGGER.warning("qpAdm stderr: %s", warning)
            result = replace(result, warnings=warnings)
        return result

    def _wait_for_process(self, process: subprocess.Popen[str]) -> tuple[str, str]:
        started_at = time.monotonic()
        while True:
            try:
                stdout, stderr = process.communicate(timeout=self.poll_interval_seconds)
                return stdout or "", stderr or ""
            except subprocess.TimeoutExpired as exc:
                if self._cancel_requested.is_set():
                    _terminate_process(process)
                    process.communicate()
                    raise QpAdmCancelledError("qpAdm run stopped by user") from exc
                if time.monotonic() - started_at >= self.timeout_seconds:
                    _terminate_process(process)
                    process.communicate()
                    raise QpAdmTimeoutError(
                        f"qpAdm subprocess timed out after {self.timeout_seconds:.2f}s"
                    ) from exc

    def _terminate_active_process(self) -> None:
        with self._process_lock:
            process = self._process
        if process is not None:
            _terminate_process(process)


def parse_qpadm_output(output_text: str) -> QpAdmResult:
    payload = None
    for line in reversed([line.strip() for line in output_text.splitlines() if line.strip()]):
        if line.startswith("{") and line.endswith("}"):
            payload = line
            break

    if payload is None:
        raise QpAdmRunnerError("No JSON qpAdm payload found in subprocess output")

    try:
        raw = json.loads(payload)
        return QpAdmResult(
            target=str(raw["target"]),
            sources=tuple(str(item) for item in raw["sources"]),
            outgroups=tuple(str(item) for item in raw["outgroups"]),
            p_value=float(raw["p_value"]),
            rank=int(raw["rank"]),
            snp_count=int(raw["snp_count"]),
            weights={str(key): float(value) for key, value in raw["weights"].items()},
            stderr={str(key): float(value) for key, value in raw["stderr"].items()},
        )
    except (KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise QpAdmRunnerError(f"Invalid qpAdm JSON payload: {payload}") from exc


def _terminate_process(process: subprocess.Popen[str]) -> None:
    if process.poll() is not None:
        return

    try:
        process.terminate()
    except OSError:
        return

    try:
        process.wait(timeout=2)
    except subprocess.TimeoutExpired:
        process.kill()
        process.wait(timeout=2)
