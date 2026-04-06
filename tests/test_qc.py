from admixture_tool.models import QpAdmResult
from admixture_tool.qc import evaluate_qpadm_result


def _result(**overrides) -> QpAdmResult:
    payload = {
        "target": "TARGET",
        "sources": ("Yamnaya", "WHG"),
        "outgroups": ("Mbuti",),
        "p_value": 0.25,
        "rank": 1,
        "snp_count": 1200,
        "weights": {"Yamnaya": 0.7, "WHG": 0.3},
        "stderr": {"Yamnaya": 0.04, "WHG": 0.03},
    }
    payload.update(overrides)
    return QpAdmResult(**payload)


def test_evaluate_qpadm_result_passes_valid_model() -> None:
    qc = evaluate_qpadm_result(_result(), min_snp_count=500, min_p_value=0.05, max_stderr=0.2)

    assert qc.status == "PASS"
    assert qc.reasons == ()


def test_evaluate_qpadm_result_fails_negative_weight_and_low_pvalue() -> None:
    qc = evaluate_qpadm_result(
        _result(
            p_value=0.001,
            weights={"Yamnaya": 1.2, "WHG": -0.2},
        ),
        min_snp_count=500,
        min_p_value=0.05,
        max_stderr=0.2,
    )

    assert qc.status == "FAIL"
    assert any("p-value" in reason for reason in qc.reasons)
    assert any("outside [0, 1]" in reason for reason in qc.reasons)


def test_evaluate_qpadm_result_warns_for_large_stderr_and_rank_mismatch() -> None:
    qc = evaluate_qpadm_result(
        _result(rank=0, stderr={"Yamnaya": 0.35, "WHG": 0.03}),
        min_snp_count=500,
        min_p_value=0.05,
        max_stderr=0.2,
    )

    assert qc.status == "WARN"
    assert any("Unexpected qpAdm rank" in reason for reason in qc.reasons)
    assert any("Large standard error" in reason for reason in qc.reasons)


def test_evaluate_qpadm_result_fails_source_target_overlap() -> None:
    qc = evaluate_qpadm_result(
        _result(target="WHG", sources=("Yamnaya", "WHG")),
        min_snp_count=500,
        min_p_value=0.05,
        max_stderr=0.2,
    )

    assert qc.status == "FAIL"
    assert any("must not appear in source" in reason for reason in qc.reasons)
