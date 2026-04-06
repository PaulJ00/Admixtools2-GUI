from __future__ import annotations

import json
from pathlib import Path

SUBPROCESS_FLAG = "--mock-qpadm-subprocess"


def main() -> int:
    request = json.loads(Path("qpadm_request.json").read_text(encoding="utf-8"))
    sources = request.get("sources", [])
    if not sources:
        raise SystemExit("No source populations selected")

    weight = round(1.0 / len(sources), 6)
    weights = {source: weight for source in sources}
    stderrs = {source: 0.05 for source in sources}
    print("progress: loading f2 cache")
    print("progress: fitting qpAdm model")
    print(
        json.dumps(
            {
                "target": request["target"],
                "sources": sources,
                "outgroups": request.get("outgroups", []),
                "p_value": 0.42,
                "rank": max(len(sources) - 1, 0),
                "snp_count": max(int(request.get("target_variant_count", 0)), 1000),
                "weights": weights,
                "stderr": stderrs,
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
