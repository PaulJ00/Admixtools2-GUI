import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6.QtCore import QPoint, QPointF, Qt
from PySide6.QtWidgets import QApplication
from PySide6.QtGui import QColor, QImage, QWheelEvent
import pytest

from admixture_tool.gui import main_window
from admixture_tool.gui.main_window import (
    CONFIGURATION_PLACEHOLDER_LABEL,
    GERMAN_ANCIENT_OUTGROUP_PRESET,
    GERMAN_ANCIENT_SOURCE_PRESET,
    MOCK_QPADM_COMMAND,
    MOCK_QPADM_SUBPROCESS_FLAG,
    MODERN_WEST_GERMAN_HO_OUTGROUP_PRESET,
    MODERN_WEST_GERMAN_HO_SOURCE_GROUPS,
    MODERN_WEST_GERMAN_HO_SOURCE_PRESET,
    MODERN_WEST_GERMAN_HO_V2_OUTGROUP_PRESET,
    MODERN_WEST_GERMAN_HO_V2_SOURCE_GROUPS,
    MODERN_WEST_GERMAN_HO_V2_SOURCE_PRESET,
    MODERN_WEST_EURO_OUTGROUP_PRESET,
    MODERN_WEST_EURO_SOURCE_GROUPS,
    MODERN_WEST_EURO_SOURCE_PRESET,
    V3_BRONZE_WEST_EUROPE_OUTGROUP_PRESET,
    V3_BRONZE_WEST_EUROPE_SOURCE_GROUPS,
    V3_BRONZE_WEST_EUROPE_SOURCE_PRESET,
    V3_EARLY_MEDIEVAL_NORTH_SEA_OUTGROUP_PRESET,
    V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_GROUPS,
    V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_PRESET,
    V4_DIVERSE_EUROPE_OUTGROUP_PRESET,
    V4_DIVERSE_EUROPE_SOURCE_GROUPS,
    V4_DIVERSE_EUROPE_SOURCE_PRESET,
    PIE_COLORS,
    AdmixturePieChart,
    AdmixtureMainWindow,
    _build_mock_qpadm_command,
    _build_source_models,
    _format_results_export_tsv,
    _format_top_models_display,
    _runner_setup_status,
)
from admixture_tool.models import JobProgress, MatchReport, QcReport, QpAdmResult, UiAnalysisResult


def test_main_window_can_be_constructed() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()

    assert window.windowTitle() == "AdmixtureToolV1"
    assert "Runner mode:" in window._runner_mode_label.text()
    assert window._stop_button.text() == "Stop qpAdm"
    assert not window._stop_button.isEnabled()
    assert [window._configuration_list.item(index).text() for index in range(window._configuration_list.count())] == [
        CONFIGURATION_PLACEHOLDER_LABEL,
        "Modern West Euro Best Fit",
        "German Ancient",
        "Modern West Euro",
        "Modern West German HO",
        "Modern West German HO v2",
        "v3_bronze_west_europe",
        "v3_early_medieval_north_sea",
        "v4_diverse_europe",
    ]
    assert window._configuration_list.currentItem().text() == CONFIGURATION_PLACEHOLDER_LABEL
    assert window._configuration_list.currentItem().data(main_window.Qt.UserRole) is None

    window.close()
    app.processEvents()


def test_f2_cache_combo_ignores_scroll_until_user_opens_it() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    window._f2_cache_combo.setCurrentIndex(1)

    wheel_event = QWheelEvent(
        QPointF(5, 5),
        QPointF(5, 5),
        QPoint(0, 0),
        QPoint(0, -120),
        Qt.NoButton,
        Qt.NoModifier,
        Qt.ScrollPhase.ScrollUpdate,
        False,
    )
    QApplication.sendEvent(window._f2_cache_combo, wheel_event)

    assert window._f2_cache_combo.currentText() == "precompute"

    window.close()
    app.processEvents()


def test_modern_west_euro_best_fit_preset_selects_expected_populations() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    best_fit_sources = (
        "Turkey_Marmara_Barcin_N.SG",
        "Russia_MLBA_Sintashta.AG",
        "Luxembourg_Mesolithic.DG",
    )
    for population in best_fit_sources + MODERN_WEST_EURO_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(1))

    assert [item.text() for item in window._source_list.selectedItems()] == list(best_fit_sources)
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        MODERN_WEST_EURO_OUTGROUP_PRESET
    )
    assert not window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == ()

    window.close()
    app.processEvents()


def test_german_ancient_preset_selects_expected_populations() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in GERMAN_ANCIENT_SOURCE_PRESET + GERMAN_ANCIENT_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(2))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        GERMAN_ANCIENT_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        GERMAN_ANCIENT_OUTGROUP_PRESET
    )

    window.close()
    app.processEvents()


def test_modern_west_euro_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in MODERN_WEST_EURO_SOURCE_PRESET + MODERN_WEST_EURO_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(3))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        MODERN_WEST_EURO_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        MODERN_WEST_EURO_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == MODERN_WEST_EURO_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_configuration_list_applies_xml_configuration_selection() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in MODERN_WEST_EURO_SOURCE_PRESET + MODERN_WEST_EURO_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(3))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        MODERN_WEST_EURO_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        MODERN_WEST_EURO_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == MODERN_WEST_EURO_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_modern_west_german_ho_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in MODERN_WEST_GERMAN_HO_SOURCE_PRESET + MODERN_WEST_GERMAN_HO_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(4))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        MODERN_WEST_GERMAN_HO_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        MODERN_WEST_GERMAN_HO_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == MODERN_WEST_GERMAN_HO_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_modern_west_german_ho_v2_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in MODERN_WEST_GERMAN_HO_V2_SOURCE_PRESET + MODERN_WEST_GERMAN_HO_V2_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(5))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        MODERN_WEST_GERMAN_HO_V2_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        MODERN_WEST_GERMAN_HO_V2_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == MODERN_WEST_GERMAN_HO_V2_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_v3_bronze_west_europe_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in V3_BRONZE_WEST_EUROPE_SOURCE_PRESET + V3_BRONZE_WEST_EUROPE_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(6))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        V3_BRONZE_WEST_EUROPE_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        V3_BRONZE_WEST_EUROPE_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == V3_BRONZE_WEST_EUROPE_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_v3_early_medieval_north_sea_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in (
        V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_PRESET + V3_EARLY_MEDIEVAL_NORTH_SEA_OUTGROUP_PRESET
    ):
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(7))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        V3_EARLY_MEDIEVAL_NORTH_SEA_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_v4_diverse_europe_preset_selects_rotation_sources_and_outgroups() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in V4_DIVERSE_EUROPE_SOURCE_PRESET + V4_DIVERSE_EUROPE_OUTGROUP_PRESET:
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._configuration_list.itemClicked.emit(window._configuration_list.item(8))

    assert [item.text() for item in window._source_list.selectedItems()] == list(
        V4_DIVERSE_EUROPE_SOURCE_PRESET
    )
    assert [item.text() for item in window._outgroup_list.selectedItems()] == list(
        V4_DIVERSE_EUROPE_OUTGROUP_PRESET
    )
    assert window._source_rotation_checkbox.isChecked()
    assert window._rotation_source_groups == V4_DIVERSE_EUROPE_SOURCE_GROUPS

    window.close()
    app.processEvents()


def test_build_source_models_uses_grouped_rotation_before_generic_combinations() -> None:
    source_models = _build_source_models(
        [
            "Germany_EN_LBK.AG",
            "Turkey_Marmara_Barcin_N.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
        ],
        rotate_sources=True,
        rotation_source_groups=MODERN_WEST_EURO_SOURCE_GROUPS,
    )

    assert source_models == [
        (
            "Germany_EN_LBK.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Serbia_IronGates_Mesolithic.AG",
        ),
        (
            "Germany_EN_LBK.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Luxembourg_Mesolithic.DG",
        ),
        (
            "Turkey_Marmara_Barcin_N.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Serbia_IronGates_Mesolithic.AG",
        ),
        (
            "Turkey_Marmara_Barcin_N.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Luxembourg_Mesolithic.DG",
        ),
    ]


def test_format_results_export_tsv_contains_excel_friendly_model_rows() -> None:
    result = UiAnalysisResult(
        job_id="job-1",
        progress=JobProgress(phase="qc", percent=100),
        match_report=MatchReport(
            target_sample_id="TARGET",
            reference_sample_id="reference_panel",
            matched_count=138877,
            total_target_variants=637492,
            compared_count=138879,
            total_reference_variants=1231910,
            overlap_fraction=0.1127,
            target_overlap_fraction=0.2178,
            strand_flips=0,
            mismatches=2,
        ),
        qc_report=QcReport(
            status="PASS",
            reasons=("No issues",),
            metrics={"max_stderr": 0.07, "min_weight": 0.12, "max_weight": 0.62},
        ),
        qpadm_result=QpAdmResult(
            target="TARGET",
            sources=("Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG", "Luxembourg_Mesolithic.DG"),
            outgroups=("Mbuti.DG", "Han.DG"),
            p_value=0.42,
            rank=2,
            snp_count=138877,
            weights={
                "Germany_EN_LBK.AG": 0.51,
                "Russia_Samara_EBA_Yamnaya.AG": 0.37,
                "Luxembourg_Mesolithic.DG": 0.12,
            },
            stderr={
                "Germany_EN_LBK.AG": 0.05,
                "Russia_Samara_EBA_Yamnaya.AG": 0.07,
                "Luxembourg_Mesolithic.DG": 0.04,
            },
        ),
    )

    export_text = _format_results_export_tsv([result])

    assert export_text.startswith("model_index\tqc_status\tp_value\tqpAdm_rank\t")
    assert "1\tPASS\t0.42\t2\t138877\t0.07\t0.12\t0.62\t" in export_text
    assert (
        "Germany_EN_LBK.AG + Russia_Samara_EBA_Yamnaya.AG + Luxembourg_Mesolithic.DG"
        in export_text
    )
    assert "Germany_EN_LBK.AG=0.510000" in export_text
    assert "\t138877\t0.1127\t0.2178\t0\t2\tNo issues\n" in export_text


def test_format_top_models_display_summarizes_best_rotation_models() -> None:
    result = UiAnalysisResult(
        job_id="job-1",
        progress=JobProgress(phase="qc", percent=100),
        match_report=MatchReport(
            target_sample_id="TARGET",
            reference_sample_id="reference_panel",
            matched_count=120,
            total_target_variants=300,
            compared_count=130,
            total_reference_variants=1000,
            overlap_fraction=0.12,
            target_overlap_fraction=0.4,
            strand_flips=2,
            mismatches=1,
        ),
        qc_report=QcReport(status="PASS", reasons=(), metrics={}),
        qpadm_result=QpAdmResult(
            target="TARGET",
            sources=("Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG", "Luxembourg_Mesolithic.DG"),
            outgroups=("Mbuti.DG",),
            p_value=0.42,
            rank=2,
            snp_count=1200,
            weights={
                "Germany_EN_LBK.AG": 0.51,
                "Russia_Samara_EBA_Yamnaya.AG": 0.37,
                "Luxembourg_Mesolithic.DG": 0.12,
            },
            stderr={
                "Germany_EN_LBK.AG": 0.05,
                "Russia_Samara_EBA_Yamnaya.AG": 0.07,
                "Luxembourg_Mesolithic.DG": 0.04,
            },
        ),
    )

    summary = _format_top_models_display([result])

    assert summary == (
        "1. PASS | p=0.42 | maxSE=0.0700 | w=[0.120,0.510] | "
        "Germany_EN_LBK.AG (51.0%) + Russia_Samara_EBA_Yamnaya.AG (37.0%) + "
        "Luxembourg_Mesolithic.DG (12.0%)"
    )


def test_pie_chart_legend_uses_matching_slice_colors() -> None:
    app = QApplication.instance() or QApplication([])
    chart = AdmixturePieChart()
    chart.resize(400, 220)
    chart.set_weights(
        {
            "Germany_EN_LBK.AG": 0.5,
            "Russia_Samara_EBA_Yamnaya.AG": 0.3,
            "Luxembourg_Mesolithic.DG": 0.2,
        }
    )
    image = QImage(chart.size(), QImage.Format_ARGB32)
    image.fill(QColor("white"))

    chart.render(image)

    assert QColor(image.pixel(233, 37)).name() == PIE_COLORS[0].name()
    assert QColor(image.pixel(233, 61)).name() == PIE_COLORS[1].name()
    assert QColor(image.pixel(233, 85)).name() == PIE_COLORS[2].name()

    chart.close()
    app.processEvents()


def test_main_window_can_switch_to_mock_runner_mode() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()

    window._set_mock_runner_command()

    assert "admixture_tool.gui.mock_qpadm" in window._command_edit.text()
    assert window._expert_command_checkbox.isChecked()
    assert not window._command_edit.isHidden()
    assert "MOCK DEMO" in window._runner_mode_label.text()

    window.close()
    app.processEvents()


def test_build_mock_qpadm_command_uses_exe_flag_when_frozen(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(main_window.sys, "frozen", True, raising=False)
    monkeypatch.setattr(main_window.sys, "executable", "C:/temp/Admixtools2-GUI.exe")

    command = _build_mock_qpadm_command()

    assert command == '"C:/temp/Admixtools2-GUI.exe" --mock-qpadm-subprocess'
    assert MOCK_QPADM_SUBPROCESS_FLAG in command


def test_main_window_builds_qpadm_command_from_runner_paths(tmp_path: Path) -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    rscript_path = tmp_path / "Rscript.exe"
    wrapper_path = tmp_path / "run_admixtools2_qpadm.R"
    rscript_path.write_text("binary", encoding="utf-8")
    wrapper_path.write_text("script", encoding="utf-8")

    window._expert_command_checkbox.setChecked(False)
    window._rscript_path_edit.setText(str(rscript_path))
    window._wrapper_script_path_edit.setText(str(wrapper_path))
    app.processEvents()

    assert window._resolve_runner_command() == f'"{rscript_path}" "{wrapper_path}"'
    assert window._runner_status_label.text() == "R found | Script found | Command ready"
    assert window._command_edit.isHidden()

    window.close()
    app.processEvents()


def test_main_window_can_autodetect_rscript_and_wrapper_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    rscript_path = tmp_path / "Rscript.exe"
    wrapper_path = tmp_path / "run_admixtools2_qpadm.R"
    rscript_path.write_text("binary", encoding="utf-8")
    wrapper_path.write_text("script", encoding="utf-8")
    monkeypatch.setattr(main_window, "_find_rscript_path", lambda: str(rscript_path))
    monkeypatch.setattr(main_window, "ADMIXTOOLS2_WRAPPER_SCRIPT", wrapper_path)

    window._set_admixtools2_runner_command()

    assert window._rscript_path_edit.text() == str(rscript_path)
    assert window._wrapper_script_path_edit.text() == str(wrapper_path)
    assert window._resolve_runner_command() == f'"{rscript_path}" "{wrapper_path}"'

    window.close()
    app.processEvents()


def test_main_window_browse_buttons_update_runner_paths(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    selected_path = tmp_path / "selected.R"
    selected_path.write_text("script", encoding="utf-8")
    monkeypatch.setattr(
        main_window.QFileDialog,
        "getOpenFileName",
        lambda *args, **kwargs: (str(selected_path), ""),
    )

    window._browse_rscript()
    assert window._rscript_path_edit.text() == str(selected_path)

    window._browse_wrapper_script()
    assert window._wrapper_script_path_edit.text() == str(selected_path)

    window.close()
    app.processEvents()


def test_main_window_missing_runner_paths_falls_back_to_mock_command(tmp_path: Path) -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()

    window._expert_command_checkbox.setChecked(False)
    window._rscript_path_edit.setText(str(tmp_path / "missing" / "Rscript.exe"))
    window._wrapper_script_path_edit.setText(str(tmp_path / "missing" / "run_admixtools2_qpadm.R"))
    app.processEvents()

    assert window._resolve_runner_command() == MOCK_QPADM_COMMAND
    assert window._runner_status_label.text() == "R missing | Script missing | Command ready"
    assert "MOCK DEMO" in window._runner_mode_label.text()

    window.close()
    app.processEvents()


def test_runner_setup_status_reports_missing_script_but_mock_command_ready(tmp_path: Path) -> None:
    rscript_path = tmp_path / "Rscript.exe"
    rscript_path.write_text("binary", encoding="utf-8")

    status_messages, is_ready = _runner_setup_status(
        str(rscript_path),
        str(tmp_path / "missing.R"),
        MOCK_QPADM_COMMAND,
    )

    assert status_messages == ["R found", "Script missing", "Command ready"]
    assert is_ready


def test_main_window_renders_model_verdict_and_pie_chart_data() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    result = UiAnalysisResult(
        job_id="job-1",
        progress=JobProgress(phase="qc", percent=100),
        match_report=MatchReport(
            target_sample_id="TARGET",
            reference_sample_id="reference_panel",
            matched_count=120,
            total_target_variants=300,
            compared_count=130,
            total_reference_variants=1000,
            overlap_fraction=0.12,
            target_overlap_fraction=0.4,
            strand_flips=2,
            mismatches=1,
        ),
        qc_report=QcReport(status="PASS", reasons=(), metrics={}),
        qpadm_result=QpAdmResult(
            target="TARGET",
            sources=("Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG"),
            outgroups=("Mbuti.DG",),
            p_value=0.42,
            rank=1,
            snp_count=1200,
            weights={"Germany_EN_LBK.AG": 0.6, "Russia_Samara_EBA_Yamnaya.AG": 0.4},
            stderr={"Germany_EN_LBK.AG": 0.03, "Russia_Samara_EBA_Yamnaya.AG": 0.04},
        ),
    )

    window._on_analysis_finished(result)

    assert "Model Verdict: PASS" in window._qc_status_label.text()
    assert "Panel overlap: 120/1000 (12.00%)" in window._match_label.text()
    assert "Target retention: 120/300 (40.00%)" in window._match_label.text()
    assert window._pie_chart._weights == [
        ("Germany_EN_LBK.AG", 0.6),
        ("Russia_Samara_EBA_Yamnaya.AG", 0.4),
    ]

    window.close()
    app.processEvents()


def test_main_window_cancelled_analysis_resets_run_controls() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    window._run_button.setEnabled(False)
    window._stop_button.setEnabled(True)

    window._on_analysis_cancelled("qpAdm run stopped by user")

    assert window._run_button.isEnabled()
    assert not window._stop_button.isEnabled()
    assert window._phase_label.text() == "Stopped"
    assert "Model Verdict: STOPPED" in window._qc_status_label.text()
    assert window._qc_reasons.toPlainText() == "qpAdm run stopped by user"

    window.close()
    app.processEvents()


def test_main_window_shows_top_models_only_for_rotation_results() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    result = UiAnalysisResult(
        job_id="job-1",
        progress=JobProgress(phase="qc", percent=100),
        match_report=MatchReport(
            target_sample_id="TARGET",
            reference_sample_id="reference_panel",
            matched_count=120,
            total_target_variants=300,
            compared_count=130,
            total_reference_variants=1000,
            overlap_fraction=0.12,
            target_overlap_fraction=0.4,
            strand_flips=2,
            mismatches=1,
        ),
        qc_report=QcReport(status="PASS", reasons=(), metrics={}),
        qpadm_result=QpAdmResult(
            target="TARGET",
            sources=("Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG"),
            outgroups=("Mbuti.DG",),
            p_value=0.42,
            rank=1,
            snp_count=1200,
            weights={"Germany_EN_LBK.AG": 0.6, "Russia_Samara_EBA_Yamnaya.AG": 0.4},
            stderr={"Germany_EN_LBK.AG": 0.03, "Russia_Samara_EBA_Yamnaya.AG": 0.04},
        ),
    )

    window._on_model_results_ready([result, result])
    assert not window._top_models_view.isHidden()
    assert "1. PASS | p=0.42" in window._top_models_view.toPlainText()

    window._on_model_results_ready([result])
    assert window._top_models_view.isHidden()

    window.close()
    app.processEvents()


def test_population_search_filters_lists_case_insensitively() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()
    for population in ("Germany_EN_LBK.AG", "Mbuti.DG", "Russia_Samara_EBA_Yamnaya.AG"):
        window._source_list.addItem(population)
        window._outgroup_list.addItem(population)

    window._source_search_edit.setText("yamnaya")
    window._outgroup_search_edit.setText("mbuti")
    app.processEvents()

    assert window._source_list.item(0).isHidden()
    assert window._source_list.item(1).isHidden()
    assert not window._source_list.item(2).isHidden()
    assert window._outgroup_list.item(0).isHidden()
    assert not window._outgroup_list.item(1).isHidden()
    assert window._outgroup_list.item(2).isHidden()

    window.close()
    app.processEvents()


def test_main_window_uses_larger_population_and_result_widgets() -> None:
    app = QApplication.instance() or QApplication([])
    window = AdmixtureMainWindow()

    assert window._source_list.minimumHeight() >= 420
    assert window._outgroup_list.minimumHeight() >= 420
    assert window._result_table.minimumHeight() >= 160
    assert window._qc_reasons.minimumHeight() >= 140
    assert window._log_view.minimumHeight() >= 140

    window.close()
    app.processEvents()
