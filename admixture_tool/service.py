from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

from admixture_tool.matching import build_match_report, evaluate_match_qc
from admixture_tool.models import (
    GenotypeCall,
    JobProgress,
    QcReport,
    SampleData,
    UiAnalysisResult,
)
from admixture_tool.qc import combine_qc_reports, evaluate_qpadm_result
from admixture_tool.runner import QpAdmRunnerError, QpAdmTimeoutError, SubprocessQpAdmRunner

ProgressCallback = Callable[[JobProgress], None]
QpAdmInputBuilder = Callable[[Path], Mapping[str, object]]


class AnalysisService:
    def __init__(
        self,
        runner: SubprocessQpAdmRunner,
        min_match_count: int = 100,
        min_overlap_fraction: float = 0.05,
        min_qpadm_snps: int = 500,
        min_qpadm_pvalue: float = 0.05,
        max_qpadm_stderr: float = 0.2,
    ) -> None:
        self.runner = runner
        self.min_match_count = min_match_count
        self.min_overlap_fraction = min_overlap_fraction
        self.min_qpadm_snps = min_qpadm_snps
        self.min_qpadm_pvalue = min_qpadm_pvalue
        self.max_qpadm_stderr = max_qpadm_stderr

    def run_qpadm_job(
        self,
        job_id: str,
        target_sample: SampleData,
        reference_samples: list[SampleData],
        sources: list[str],
        outgroups: list[str],
        f2_cache_mode: str = "auto",
        qpadm_input_builder: QpAdmInputBuilder | None = None,
        progress_callback: ProgressCallback | None = None,
        extra_qc_metrics: Mapping[str, float | int | str] | None = None,
    ) -> UiAnalysisResult:
        progress = JobProgress(phase="import", percent=10)
        _notify(progress_callback, progress)

        merged_reference = _merge_reference_samples(reference_samples)
        progress = JobProgress(phase="snp_matching", percent=35)
        _notify(progress_callback, progress)

        match_report = build_match_report(target_sample, merged_reference)
        match_qc = evaluate_match_qc(
            match_report,
            min_matched_variants=self.min_match_count,
            min_overlap_fraction=self.min_overlap_fraction,
        )
        if match_qc.status == "FAIL":
            progress = JobProgress(phase="qc", percent=100)
            _notify(progress_callback, progress)
            return UiAnalysisResult(
                job_id=job_id,
                progress=progress,
                match_report=match_report,
                qc_report=_merge_qc_metrics(match_qc, extra_qc_metrics),
                qpadm_result=None,
            )

        progress = JobProgress(phase="qpadm", percent=70)
        _notify(progress_callback, progress)

        try:
            with TemporaryDirectory(prefix=f"{job_id}_") as run_dir_text:
                run_dir = Path(run_dir_text)
                request_extras = (
                    dict(qpadm_input_builder(run_dir))
                    if qpadm_input_builder is not None
                    else {}
                )
                _write_qpadm_request(
                    run_dir,
                    target_sample,
                    sources,
                    outgroups,
                    f2_cache_mode,
                    request_extras,
                )
                qpadm_result = self.runner.run(run_dir)
            qpadm_qc = evaluate_qpadm_result(
                qpadm_result,
                min_snp_count=self.min_qpadm_snps,
                min_p_value=self.min_qpadm_pvalue,
                max_stderr=self.max_qpadm_stderr,
            )
            qc_report = combine_qc_reports(match_qc, qpadm_qc)
        except (QpAdmRunnerError, QpAdmTimeoutError) as exc:
            qpadm_result = None
            qc_report = combine_qc_reports(
                match_qc,
                QcReport(status="FAIL", reasons=(str(exc),), metrics={}),
            )

        progress = JobProgress(phase="qc", percent=100)
        _notify(progress_callback, progress)
        return UiAnalysisResult(
            job_id=job_id,
            progress=progress,
            match_report=match_report,
            qc_report=_merge_qc_metrics(qc_report, extra_qc_metrics),
            qpadm_result=qpadm_result,
        )


@dataclass(frozen=True)
class HomRefFillStats:
    filled_hom_ref_count: int
    retained_explicit_missing_count: int
    skipped_uncovered_chrom_count: int


def fill_missing_reference_hom_ref_calls(
    target_sample: SampleData,
    reference_sample: SampleData,
) -> tuple[SampleData, HomRefFillStats]:
    filled_sample = SampleData(
        sample_id=target_sample.sample_id,
        genome_build=target_sample.genome_build,
        population=target_sample.population,
        calls=dict(target_sample.calls),
    )
    covered_chroms = {
        call.variant.key.chrom
        for call in target_sample.calls.values()
    }
    target_positions = {
        (call.variant.key.chrom, call.variant.key.position)
        for call in target_sample.calls.values()
    }
    called_positions = {
        (call.variant.key.chrom, call.variant.key.position)
        for call in target_sample.calls.values()
        if not call.is_missing
    }
    explicit_missing_positions = target_positions - called_positions
    filled_count = 0
    retained_missing_count = 0
    skipped_uncovered_chrom_count = 0

    for reference_call in reference_sample.calls.values():
        if reference_call.variant.key.chrom not in covered_chroms:
            skipped_uncovered_chrom_count += 1
            continue
        position_key = (
            reference_call.variant.key.chrom,
            reference_call.variant.key.position,
        )
        if position_key in explicit_missing_positions:
            retained_missing_count += 1
            continue
        if (
            reference_call.variant.key in filled_sample.calls
            or position_key in target_positions
        ):
            continue
        filled_sample.add_call(
            GenotypeCall(
                variant=reference_call.variant,
                alleles=(reference_call.variant.ref, reference_call.variant.ref),
            )
        )
        filled_count += 1

    return filled_sample, HomRefFillStats(
        filled_hom_ref_count=filled_count,
        retained_explicit_missing_count=retained_missing_count,
        skipped_uncovered_chrom_count=skipped_uncovered_chrom_count,
    )


def _notify(progress_callback: ProgressCallback | None, progress: JobProgress) -> None:
    if progress_callback is not None:
        progress_callback(progress)


def _merge_reference_samples(reference_samples: list[SampleData]) -> SampleData:
    merged = SampleData(sample_id="reference_panel", genome_build="UNKNOWN", population="PANEL")
    for sample in reference_samples:
        if merged.genome_build == "UNKNOWN":
            merged.genome_build = sample.genome_build
        for call in sample.calls.values():
            merged.calls.setdefault(
                call.variant.key,
                GenotypeCall(variant=call.variant, alleles=call.alleles),
            )
    return merged


def _merge_qc_metrics(
    qc_report: QcReport,
    extra_qc_metrics: Mapping[str, float | int | str] | None,
) -> QcReport:
    if not extra_qc_metrics:
        return qc_report
    return QcReport(
        status=qc_report.status,
        reasons=qc_report.reasons,
        metrics={**dict(qc_report.metrics), **dict(extra_qc_metrics)},
    )


def _write_qpadm_request(
    run_dir: Path,
    target_sample: SampleData,
    sources: list[str],
    outgroups: list[str],
    f2_cache_mode: str,
    request_extras: Mapping[str, object],
) -> None:
    request = {
        "target": target_sample.sample_id,
        "sources": list(sources),
        "outgroups": list(outgroups),
        "target_variant_count": len(target_sample.calls),
        "f2_cache_mode": f2_cache_mode,
    }
    request.update(request_extras)
    (run_dir / "qpadm_request.json").write_text(
        json.dumps(request, sort_keys=True, indent=2),
        encoding="utf-8",
    )
