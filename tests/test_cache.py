import time

from admixture_tool.cache import F2CacheKey, F2CacheStore


def test_f2_cache_key_is_stable_for_population_order() -> None:
    left = F2CacheKey(
        panel_version="AADR_1",
        populations=("Mbuti", "WHG", "Yamnaya"),
        snp_filter={"maf": 0.01, "geno": 0.05},
        parameters={"block": 0.05, "mode": "f2"},
    )
    right = F2CacheKey(
        panel_version="AADR_1",
        populations=("Yamnaya", "Mbuti", "WHG"),
        snp_filter={"geno": 0.05, "maf": 0.01},
        parameters={"mode": "f2", "block": 0.05},
    )

    assert left.digest() == right.digest()


def test_f2_cache_get_or_compute_reuses_disk_value(tmp_path) -> None:
    cache = F2CacheStore(tmp_path)
    cache_key = F2CacheKey(
        panel_version="AADR_1",
        populations=("Mbuti", "WHG"),
        snp_filter={"maf": 0.01},
        parameters={"block": 0.05},
    )
    calls = {"count": 0}

    def compute() -> dict[str, float]:
        calls["count"] += 1
        total = 0
        for idx in range(300_000):
            total += idx % 7
        return {"f2": float(total)}

    start_first = time.perf_counter()
    first = cache.get_or_compute(cache_key, compute)
    first_elapsed = time.perf_counter() - start_first

    start_second = time.perf_counter()
    second = cache.get_or_compute(cache_key, compute)
    second_elapsed = time.perf_counter() - start_second

    assert first == second
    assert calls["count"] == 1
    assert second_elapsed < first_elapsed
