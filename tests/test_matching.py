from admixture_tool.matching import build_match_report, evaluate_match_qc
from admixture_tool.models import GenotypeCall, SampleData, VariantDefinition, VariantKey


def _sample(sample_id: str, build: str, calls: list[tuple[str, int, str, str, str, str]]) -> SampleData:
    sample = SampleData(sample_id=sample_id, genome_build=build)
    for chrom, pos, rsid, ref, alt, gt in calls:
        variant = VariantDefinition(
            key=VariantKey(chrom=chrom, position=pos, rsid=rsid),
            ref=ref,
            alt=alt,
        )
        sample.add_call(GenotypeCall(variant=variant, alleles=(gt[0], gt[1])))
    return sample


def test_build_match_report_counts_direct_and_strand_flipped_matches() -> None:
    target = _sample(
        "TARGET",
        "GRCh37",
        [
            ("1", 1, "rs1", "A", "G", "AG"),
            ("1", 2, "rs2", "A", "G", "TC"),
            ("1", 3, "rs3", "A", "C", "AA"),
        ],
    )
    reference = _sample(
        "REF",
        "GRCh37",
        [
            ("1", 1, "rs1", "A", "G", "AG"),
            ("1", 2, "rs2", "A", "G", "AA"),
            ("1", 3, "rs3", "C", "G", "CG"),
        ],
    )

    report = build_match_report(target, reference)

    assert report.matched_count == 2
    assert report.total_target_variants == 3
    assert report.strand_flips == 1
    assert report.mismatches == 1
    assert report.overlap_fraction == 2 / 3
    assert report.target_overlap_fraction == 2 / 3


def test_evaluate_match_qc_fails_for_too_low_overlap() -> None:
    report = build_match_report(
        _sample("TARGET", "GRCh37", [("1", 1, "rs1", "A", "G", "AG")]),
        _sample(
            "REF",
            "GRCh37",
            [
                ("1", 1, "rs1", "A", "G", "AG"),
                ("1", 2, "rs2", "A", "C", "AA"),
                ("1", 3, "rs3", "C", "T", "CT"),
            ],
        ),
    )

    qc = evaluate_match_qc(report, min_matched_variants=2, min_overlap_fraction=0.8)

    assert qc.status == "FAIL"
    assert any("SNP overlap too low" in reason for reason in qc.reasons)
    assert any("Overlap fraction too low" in reason for reason in qc.reasons)


def test_build_match_report_falls_back_to_position_when_target_rsid_is_missing() -> None:
    target = _sample(
        "TARGET",
        "GRCh37",
        [
            ("1", 752566, "1:752566", "G", "A", "GA"),
            ("1", 776546, "1:776546", "A", "G", "AA"),
        ],
    )
    reference = _sample(
        "REF",
        "GRCh37",
        [
            ("1", 752566, "rs3094315", "G", "A", "GA"),
            ("1", 776546, "rs12124819", "A", "G", "AA"),
        ],
    )

    report = build_match_report(target, reference)

    assert report.matched_count == 2
    assert report.compared_count == 2
    assert report.overlap_fraction == 1.0


def test_evaluate_match_qc_warns_for_sparse_variant_only_target_pattern() -> None:
    target = _sample(
        "TARGET",
        "GRCh37",
        [
            ("1", position, f"rs{position}", "A", "G", "AG")
            for position in range(1, 31)
        ],
    )
    reference = _sample(
        "REF",
        "GRCh37",
        [
            ("1", position, f"rs{position}", "A", "G", "AG")
            for position in range(1, 4)
        ]
        + [
            ("1", position, f"rs{position}", "A", "G", "AG")
            for position in range(40, 42)
        ],
    )

    report = build_match_report(target, reference)
    qc = evaluate_match_qc(
        report,
        min_matched_variants=3,
        min_overlap_fraction=0.5,
    )

    assert qc.status == "WARN"
    assert qc.metrics["target_to_panel_variant_ratio"] == 6.0
    assert any("variant-only VCFs" in reason for reason in qc.reasons)
