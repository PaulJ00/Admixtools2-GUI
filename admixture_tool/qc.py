from __future__ import annotations

from admixture_tool.models import QcReport, QpAdmResult

STATUS_ORDER = {"PASS": 0, "WARN": 1, "FAIL": 2}


def evaluate_qpadm_result(
    result: QpAdmResult,
    min_snp_count: int = 500,
    min_p_value: float = 0.05,
    max_stderr: float = 0.2,
) -> QcReport:
    reasons: list[str] = []
    status = "PASS"

    if result.snp_count < min_snp_count:
        status = "FAIL"
        reasons.append(f"Too few SNPs for qpAdm: {result.snp_count} < {min_snp_count}")

    if result.p_value < min_p_value:
        status = "FAIL"
        reasons.append(f"qpAdm model rejected by p-value: {result.p_value:.6g} < {min_p_value:.6g}")

    expected_rank = max(len(result.sources) - 1, 0)
    if result.rank != expected_rank:
        if status != "FAIL":
            status = "WARN"
        reasons.append(f"Unexpected qpAdm rank: observed {result.rank}, expected {expected_rank}")

    if result.target in result.sources:
        status = "FAIL"
        reasons.append(f"Target {result.target} must not appear in source populations")

    overlap = set(result.sources) & set(result.outgroups)
    if overlap:
        status = "FAIL"
        reasons.append(f"Source and outgroup sets overlap: {', '.join(sorted(overlap))}")

    min_weight = min(result.weights.values()) if result.weights else 0.0
    max_weight = max(result.weights.values()) if result.weights else 0.0
    if min_weight < 0.0 or max_weight > 1.0:
        status = "FAIL"
        reasons.append(
            f"Admixture weights outside [0, 1]: min={min_weight:.4f}, max={max_weight:.4f}"
        )

    max_observed_stderr = max(result.stderr.values()) if result.stderr else 0.0
    if max_observed_stderr > max_stderr:
        if status != "FAIL":
            status = "WARN"
        reasons.append(
            f"Large standard error in qpAdm weights: {max_observed_stderr:.4f} > {max_stderr:.4f}"
        )

    return QcReport(
        status=status,
        reasons=tuple(reasons),
        metrics={
            "p_value": result.p_value,
            "rank": result.rank,
            "snp_count": result.snp_count,
            "min_weight": min_weight,
            "max_weight": max_weight,
            "max_stderr": max_observed_stderr,
        },
    )


def combine_qc_reports(*reports: QcReport) -> QcReport:
    if not reports:
        return QcReport(status="PASS", reasons=(), metrics={})

    status = max((report.status for report in reports), key=lambda item: STATUS_ORDER[item])
    reasons: list[str] = []
    metrics: dict[str, float | int | str] = {}
    for report in reports:
        reasons.extend(report.reasons)
        metrics.update(report.metrics)
    return QcReport(status=status, reasons=tuple(reasons), metrics=metrics)
