import json
import sys
import threading
import time
from pathlib import Path

import pytest

from admixture_tool.runner import (
    QpAdmCancelledError,
    QpAdmRunnerError,
    QpAdmTimeoutError,
    SubprocessQpAdmRunner,
    parse_qpadm_output,
)

FIXTURES = Path(__file__).parent / "fixtures"


def test_parse_qpadm_output_reads_last_json_line() -> None:
    result = parse_qpadm_output((FIXTURES / "qpadm_valid.jsonl").read_text(encoding="utf-8"))

    assert result.target == "TARGET"
    assert result.sources == ("Yamnaya", "WHG")
    assert result.outgroups == ("Mbuti",)
    assert result.p_value == 0.42
    assert result.weights["Yamnaya"] == 0.7


def test_subprocess_runner_parses_valid_payload(tmp_path) -> None:
    script_path = tmp_path / "emit_qpadm.py"
    script_path.write_text(
        "import json\n"
        "print('progress: fitting model')\n"
        "print(json.dumps({"
        "'target':'TARGET',"
        "'sources':['Yamnaya','WHG'],"
        "'outgroups':['Mbuti'],"
        "'p_value':0.42,"
        "'rank':1,"
        "'snp_count':1234,"
        "'weights':{'Yamnaya':0.7,'WHG':0.3},"
        "'stderr':{'Yamnaya':0.04,'WHG':0.03}"
        "}))\n",
        encoding="utf-8",
    )
    runner = SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5)

    result = runner.run(tmp_path)

    assert result.target == "TARGET"
    assert result.snp_count == 1234


def test_subprocess_runner_can_execute_repo_module_from_temp_run_dir(tmp_path) -> None:
    request_path = tmp_path / "qpadm_request.json"
    request_path.write_text(
        json.dumps(
            {
                "target": "TARGET",
                "sources": ["Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG"],
                "outgroups": ["Mbuti.DG"],
                "target_variant_count": 1234,
            }
        ),
        encoding="utf-8",
    )
    runner = SubprocessQpAdmRunner(
        [
            sys.executable,
            "-m",
            "admixture_tool.gui.mock_qpadm",
        ],
        timeout_seconds=5,
    )

    result = runner.run(tmp_path)

    assert result.target == "TARGET"
    assert result.sources == ("Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG")
    assert result.snp_count == 1234


def test_subprocess_runner_captures_stderr_warnings(tmp_path, caplog) -> None:
    script_path = tmp_path / "emit_qpadm_warning.py"
    script_path.write_text(
        "import json\n"
        "import sys\n"
        "print('warning: solve(): system is singular', file=sys.stderr)\n"
        "print(json.dumps({"
        "'target':'TARGET',"
        "'sources':['Yamnaya','WHG'],"
        "'outgroups':['Mbuti'],"
        "'p_value':0.42,"
        "'rank':1,"
        "'snp_count':1234,"
        "'weights':{'Yamnaya':0.7,'WHG':0.3},"
        "'stderr':{'Yamnaya':0.04,'WHG':0.03}"
        "}))\n",
        encoding="utf-8",
    )
    runner = SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5)

    with caplog.at_level("WARNING", logger="admixture_tool.gui"):
        result = runner.run(tmp_path)

    assert result.warnings == ("warning: solve(): system is singular",)
    assert "qpAdm stderr: warning: solve(): system is singular" in caplog.text


def test_subprocess_runner_raises_for_invalid_stdout(tmp_path) -> None:
    script_path = tmp_path / "emit_bad.py"
    script_path.write_text("print('not-json')\n", encoding="utf-8")
    runner = SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=5)

    with pytest.raises(QpAdmRunnerError, match="No JSON qpAdm payload"):
        runner.run(tmp_path)


def test_subprocess_runner_times_out(tmp_path) -> None:
    script_path = tmp_path / "sleep.py"
    script_path.write_text("import time\ntime.sleep(2)\n", encoding="utf-8")
    runner = SubprocessQpAdmRunner([sys.executable, str(script_path)], timeout_seconds=0.1)

    with pytest.raises(QpAdmTimeoutError, match="timed out"):
        runner.run(tmp_path)


def test_subprocess_runner_can_cancel_running_process(tmp_path) -> None:
    marker_path = tmp_path / "started.marker"
    script_path = tmp_path / "sleep_until_cancelled.py"
    script_path.write_text(
        "import json\n"
        "import time\n"
        "from pathlib import Path\n"
        f"Path({str(marker_path)!r}).write_text('started', encoding='utf-8')\n"
        "time.sleep(30)\n"
        "print(json.dumps({"
        "'target':'TARGET',"
        "'sources':['Yamnaya','WHG'],"
        "'outgroups':['Mbuti'],"
        "'p_value':0.42,"
        "'rank':1,"
        "'snp_count':1234,"
        "'weights':{'Yamnaya':0.7,'WHG':0.3},"
        "'stderr':{'Yamnaya':0.04,'WHG':0.03}"
        "}))\n",
        encoding="utf-8",
    )
    runner = SubprocessQpAdmRunner(
        [sys.executable, str(script_path)],
        timeout_seconds=30,
        poll_interval_seconds=0.05,
    )
    outcome: dict[str, object] = {}

    def run_job() -> None:
        try:
            runner.run(tmp_path)
        except Exception as exc:
            outcome["error"] = exc

    thread = threading.Thread(target=run_job)
    thread.start()

    deadline = time.monotonic() + 5
    while not marker_path.exists() and time.monotonic() < deadline:
        time.sleep(0.05)

    runner.cancel()
    thread.join(timeout=5)

    assert marker_path.exists()
    assert not thread.is_alive()
    assert isinstance(outcome.get("error"), QpAdmCancelledError)


def test_parse_qpadm_output_raises_for_broken_json_schema() -> None:
    payload = json.dumps({"target": "TARGET", "sources": ["Yamnaya"]})

    with pytest.raises(QpAdmRunnerError, match="Invalid qpAdm JSON payload"):
        parse_qpadm_output(payload)
