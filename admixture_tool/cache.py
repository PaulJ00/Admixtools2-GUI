from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class F2CacheKey:
    panel_version: str
    populations: tuple[str, ...]
    snp_filter: dict[str, Any]
    parameters: dict[str, Any]

    def digest(self) -> str:
        payload = {
            "panel_version": self.panel_version,
            "populations": sorted(self.populations),
            "snp_filter": self.snp_filter,
            "parameters": self.parameters,
        }
        encoded = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(encoded).hexdigest()


class F2CacheStore:
    def __init__(self, cache_dir: str | Path) -> None:
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    def get_or_compute(self, cache_key: F2CacheKey, compute_fn: Callable[[], Any]) -> Any:
        cache_path = self.cache_dir / f"{cache_key.digest()}.json"
        if cache_path.exists():
            return json.loads(cache_path.read_text(encoding="utf-8"))

        value = compute_fn()
        temp_path = cache_path.with_suffix(".json.tmp")
        temp_path.write_text(
            json.dumps(value, sort_keys=True, indent=2),
            encoding="utf-8",
        )
        temp_path.replace(cache_path)
        return value
