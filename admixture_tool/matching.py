from __future__ import annotations

from admixture_tool.models import MatchReport, QcReport, SampleData

COMPLEMENT = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
}


def build_match_report(target: SampleData, reference: SampleData) -> MatchReport:
    reference_by_position = _build_reference_position_index(reference)
    matched_reference_keys: set = set()
    matched_count = 0
    compared_count = 0
    strand_flips = 0
    mismatches = 0

    for target_call in target.calls.values():
        reference_call = reference.calls.get(target_call.variant.key)
        if reference_call is None:
            position_key = (target_call.variant.key.chrom, target_call.variant.key.position)
            reference_call = reference_by_position.get(position_key)
        if reference_call is None:
            continue
        if reference_call.variant.key in matched_reference_keys:
            continue
        matched_reference_keys.add(reference_call.variant.key)
        compared_count += 1
        if target_call.is_missing or reference_call.is_missing:
            continue

        target_alleles = target_call.allele_set
        reference_alleles = reference_call.variant.allele_set

        if target_alleles.issubset(reference_alleles):
            matched_count += 1
            continue

        flipped = frozenset(COMPLEMENT.get(allele, allele) for allele in target_alleles)
        if flipped.issubset(reference_alleles):
            matched_count += 1
            strand_flips += 1
            continue

        mismatches += 1

    total_reference_variants = len(reference.calls)
    total_target_variants = len(target.calls)
    overlap_fraction = matched_count / total_reference_variants if total_reference_variants else 0.0
    target_overlap_fraction = matched_count / total_target_variants if total_target_variants else 0.0
    return MatchReport(
        target_sample_id=target.sample_id,
        reference_sample_id=reference.sample_id,
        matched_count=matched_count,
        total_target_variants=total_target_variants,
        compared_count=compared_count,
        total_reference_variants=total_reference_variants,
        overlap_fraction=overlap_fraction,
        target_overlap_fraction=target_overlap_fraction,
        strand_flips=strand_flips,
        mismatches=mismatches,
    )


def _build_reference_position_index(reference: SampleData) -> dict[tuple[str, int], object]:
    index = {}
    ambiguous_positions = set()
    for call in reference.calls.values():
        position_key = (call.variant.key.chrom, call.variant.key.position)
        if position_key in ambiguous_positions:
            continue
        if position_key in index and index[position_key].variant.key != call.variant.key:
            del index[position_key]
            ambiguous_positions.add(position_key)
            continue
        index[position_key] = call
    return index


def evaluate_match_qc(
    report: MatchReport,
    min_matched_variants: int = 100,
    min_overlap_fraction: float = 0.05,
    sparse_target_min_variant_ratio: float = 2.0,
    sparse_target_max_retention_fraction: float = 0.20,
    sparse_target_max_panel_overlap_fraction: float = 0.80,
) -> QcReport:
    reasons: list[str] = []
    status = "PASS"
    if report.matched_count < min_matched_variants:
        status = "FAIL"
        reasons.append(f"SNP overlap too low: {report.matched_count} < {min_matched_variants}")
    if report.overlap_fraction < min_overlap_fraction:
        status = "FAIL"
        reasons.append(
            f"Overlap fraction too low: {report.overlap_fraction:.4f} < {min_overlap_fraction:.4f}"
        )
    if report.mismatches > 0 and report.mismatches >= report.matched_count:
        status = "FAIL"
        reasons.append(
            f"Too many allele mismatches: {report.mismatches} mismatches vs {report.matched_count} matches"
        )

    target_to_panel_ratio = (
        report.total_target_variants / report.total_reference_variants
        if report.total_reference_variants
        else 0.0
    )
    if (
        status != "FAIL"
        and target_to_panel_ratio >= sparse_target_min_variant_ratio
        and report.target_overlap_fraction < sparse_target_max_retention_fraction
        and report.overlap_fraction < sparse_target_max_panel_overlap_fraction
    ):
        status = "WARN"
        reasons.append(
            "Target looks sparse relative to the panel: low Target retention plus incomplete "
            "panel overlap. For variant-only VCFs, homozygous-reference sites absent from the "
            "VCF are exported as missing (EIGENSTRAT code 9), which can destabilize qpAdm."
        )

    return QcReport(
        status=status,
        reasons=tuple(reasons),
        metrics={
            "matched_count": report.matched_count,
            "target_overlap_fraction": round(report.target_overlap_fraction, 6),
            "overlap_fraction": round(report.overlap_fraction, 6),
            "target_to_panel_variant_ratio": round(target_to_panel_ratio, 6),
            "strand_flips": report.strand_flips,
            "mismatches": report.mismatches,
        },
    )
