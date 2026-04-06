import sys
from pathlib import Path

from admixture_tool.importers import parse_23andme_txt
from admixture_tool.models import GenotypeCall, SampleData, VariantDefinition, VariantKey
from admixture_tool.panel_store import AadrPanelStore
from admixture_tool.runner import SubprocessQpAdmRunner
from admixture_tool.service import AnalysisService, fill_missing_reference_hom_ref_calls

FIXTURES = Path(__file__).parent / "fixtures"


def test_analysis_service_runs_e2e_smoke_pipeline(tmp_path) -> None:
    target = parse_23andme_txt(
        FIXTURES / "target_23andme.txt",
        sample_id="TARGET",
        expected_build="GRCh37",
    )
    panel = AadrPanelStore(FIXTURES / "aadr_subset.tsv")
    refs = list(panel.load_populations(["Yamnaya", "WHG", "Mbuti"]).values())

    script_path = tmp_path / "qpAdm_mock.py"
    script_path.write_text(
        "import json\n"
        "from pathlib import Path\n"
        "request = json.loads(Path('qpadm_request.json').read_text(encoding='utf-8'))\n"
        "print('progress: loading f2')\n"
        "print(json.dumps({"
        "'target': request['target'],"
        "'sources': request['sources'],"
        "'outgroups': request['outgroups'],"
        "'p_value': 0.5,"
        "'rank': 1,"
        "'snp_count': 1000,"
        "'weights': {'Yamnaya': 0.65, 'WHG': 0.35},"
        "'stderr': {'Yamnaya': 0.05, 'WHG': 0.04}"
        "}))\n",
        encoding="utf-8",
    )

    service = AnalysisService(
        runner=SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5),
        min_match_count=5,
        min_overlap_fraction=0.9,
        min_qpadm_snps=500,
        min_qpadm_pvalue=0.05,
        max_qpadm_stderr=0.2,
    )
    progress_events = []

    result = service.run_qpadm_job(
        job_id="job-001",
        target_sample=target,
        reference_samples=refs,
        sources=["Yamnaya", "WHG"],
        outgroups=["Mbuti"],
        progress_callback=progress_events.append,
    )

    assert result.job_id == "job-001"
    assert result.progress.phase == "qc"
    assert result.progress.percent == 100
    assert result.match_report.matched_count == 5
    assert result.match_report.overlap_fraction == 1.0
    assert result.qc_report.status == "PASS"
    assert result.qpadm_result is not None
    assert result.qpadm_result.weights["Yamnaya"] == 0.65
    assert [event.phase for event in progress_events] == ["import", "snp_matching", "qpadm", "qc"]


def test_analysis_service_returns_qc_fail_on_low_overlap_without_running_qpadm(tmp_path) -> None:
    target_path = tmp_path / "low_overlap_23andme.txt"
    target_path.write_text("# genome_build=GRCh37\nrs9999\t1\t9999\tAG\n", encoding="utf-8")
    target = parse_23andme_txt(target_path, sample_id="TARGET", expected_build="GRCh37")

    panel = AadrPanelStore(FIXTURES / "aadr_subset.tsv")
    refs = list(panel.load_populations(["Yamnaya", "WHG", "Mbuti"]).values())

    script_path = tmp_path / "qpAdm_should_not_run.py"
    script_path.write_text("raise SystemExit('should not run')\n", encoding="utf-8")

    service = AnalysisService(
        runner=SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5),
        min_match_count=5,
        min_overlap_fraction=0.9,
    )

    result = service.run_qpadm_job(
        job_id="job-low-overlap",
        target_sample=target,
        reference_samples=refs,
        sources=["Yamnaya", "WHG"],
        outgroups=["Mbuti"],
    )

    assert result.qc_report.status == "FAIL"
    assert result.qpadm_result is None
    assert any("SNP overlap too low" in reason for reason in result.qc_report.reasons)


def test_analysis_service_returns_qc_fail_for_broken_r_output(tmp_path) -> None:
    target = parse_23andme_txt(
        FIXTURES / "target_23andme.txt",
        sample_id="TARGET",
        expected_build="GRCh37",
    )
    panel = AadrPanelStore(FIXTURES / "aadr_subset.tsv")
    refs = list(panel.load_populations(["Yamnaya", "WHG", "Mbuti"]).values())

    script_path = tmp_path / "qpAdm_broken.py"
    script_path.write_text("print('broken output')\n", encoding="utf-8")

    service = AnalysisService(
        runner=SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5),
        min_match_count=5,
        min_overlap_fraction=0.9,
    )

    result = service.run_qpadm_job(
        job_id="job-broken-r",
        target_sample=target,
        reference_samples=refs,
        sources=["Yamnaya", "WHG"],
        outgroups=["Mbuti"],
    )

    assert result.qc_report.status == "FAIL"
    assert result.qpadm_result is None
    assert any("No JSON qpAdm payload" in reason for reason in result.qc_report.reasons)


def test_analysis_service_writes_qpadm_request_extras_from_input_builder(tmp_path) -> None:
    target = parse_23andme_txt(
        FIXTURES / "target_23andme.txt",
        sample_id="TARGET",
        expected_build="GRCh37",
    )
    panel = AadrPanelStore(FIXTURES / "aadr_subset.tsv")
    refs = list(panel.load_populations(["Yamnaya", "WHG", "Mbuti"]).values())

    script_path = tmp_path / "qpAdm_check_request.py"
    script_path.write_text(
        "import json\n"
        "from pathlib import Path\n"
        "request = json.loads(Path('qpadm_request.json').read_text(encoding='utf-8'))\n"
        "assert request['geno_prefix'].endswith('merged_qpadm_input')\n"
        "print(json.dumps({"
        "'target': request['target'],"
        "'sources': request['sources'],"
        "'outgroups': request['outgroups'],"
        "'p_value': 0.5,"
        "'rank': 1,"
        "'snp_count': 1000,"
        "'weights': {'Yamnaya': 0.65, 'WHG': 0.35},"
        "'stderr': {'Yamnaya': 0.05, 'WHG': 0.04}"
        "}))\n",
        encoding="utf-8",
    )

    service = AnalysisService(
        runner=SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5),
        min_match_count=5,
        min_overlap_fraction=0.9,
    )

    result = service.run_qpadm_job(
        job_id="job-request-extras",
        target_sample=target,
        reference_samples=refs,
        sources=["Yamnaya", "WHG"],
        outgroups=["Mbuti"],
        qpadm_input_builder=lambda run_dir: {
            "geno_prefix": str(run_dir / "merged_qpadm_input")
        },
    )

    assert result.qc_report.status == "PASS"


def test_fill_missing_reference_hom_ref_calls_adds_absent_panel_positions_as_ref_ref() -> None:
    target = SampleData(sample_id="TARGET", genome_build="GRCh37")
    target.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1001, rsid="1:1001"),
                ref="A",
                alt="G",
            ),
            alleles=("A", "G"),
        )
    )

    reference = SampleData(sample_id="PANEL", genome_build="GRCh37")
    reference.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1001, rsid="rs1001"),
                ref="A",
                alt="G",
            ),
            alleles=("A", "G"),
        )
    )
    reference.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1002, rsid="rs1002"),
                ref="C",
                alt="T",
            ),
            alleles=("C", "T"),
        )
    )

    filled_target, fill_stats = fill_missing_reference_hom_ref_calls(target, reference)

    assert fill_stats.filled_hom_ref_count == 1
    assert fill_stats.retained_explicit_missing_count == 0
    assert fill_stats.skipped_uncovered_chrom_count == 0
    assert len(target.calls) == 1
    assert len(filled_target.calls) == 2
    rs1002 = next(key for key in filled_target.calls if key.rsid == "rs1002")
    assert filled_target.calls[rs1002].alleles == ("C", "C")


def test_fill_missing_reference_hom_ref_calls_keeps_explicit_missing_calls_missing() -> None:
    target = SampleData(sample_id="TARGET", genome_build="GRCh37")
    target.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1001, rsid="1:1001"),
                ref="A",
                alt="G",
            ),
            alleles=(".", "."),
        )
    )

    reference = SampleData(sample_id="PANEL", genome_build="GRCh37")
    reference.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1001, rsid="rs1001"),
                ref="A",
                alt="G",
            ),
            alleles=("A", "G"),
        )
    )
    reference.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="1", position=1002, rsid="rs1002"),
                ref="C",
                alt="T",
            ),
            alleles=("C", "T"),
        )
    )
    reference.add_call(
        GenotypeCall(
            variant=VariantDefinition(
                key=VariantKey(chrom="2", position=2001, rsid="rs2001"),
                ref="G",
                alt="A",
            ),
            alleles=("G", "A"),
        )
    )

    filled_target, fill_stats = fill_missing_reference_hom_ref_calls(target, reference)

    assert fill_stats.filled_hom_ref_count == 1
    assert fill_stats.retained_explicit_missing_count == 1
    assert fill_stats.skipped_uncovered_chrom_count == 1
    pos1001 = next(key for key in filled_target.calls if key.position == 1001)
    pos1002 = next(key for key in filled_target.calls if key.position == 1002)
    assert filled_target.calls[pos1001].alleles == (".", ".")
    assert filled_target.calls[pos1002].alleles == ("C", "C")
