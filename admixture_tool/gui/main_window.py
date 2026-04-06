from __future__ import annotations

from itertools import combinations, product
import shlex
import sys
import threading
import traceback
from pathlib import Path
from xml.etree import ElementTree

from PySide6.QtCore import QObject, Qt, QThread, QRectF, Signal, Slot
from PySide6.QtGui import QColor, QPainter, QPen, QWheelEvent
from PySide6.QtWidgets import (
    QFileDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QCheckBox,
    QComboBox,
    QScrollArea,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from admixture_tool.importers import parse_23andme_txt, parse_vcf
from admixture_tool.gui.logging_setup import LOG_FILE, gui_logger
from admixture_tool.gui.mock_qpadm import SUBPROCESS_FLAG as MOCK_QPADM_SUBPROCESS_FLAG
from admixture_tool.gui.population_configurations import (
    DEFAULT_POPULATION_CONFIG_PATH,
    PopulationConfiguration,
    load_population_configurations,
)
from admixture_tool.models import JobProgress
from admixture_tool.panel_store import AadrPanelStore
from admixture_tool.runner import QpAdmCancelledError, SubprocessQpAdmRunner
from admixture_tool.service import AnalysisService, fill_missing_reference_hom_ref_calls


class ClickOnlyComboBox(QComboBox):
    """Prevent accidental value changes from touchpad or mouse-wheel scrolling."""

    def wheelEvent(self, event: QWheelEvent) -> None:
        if self.view().isVisible():
            super().wheelEvent(event)
            return
        event.ignore()


FALLBACK_POPULATION_CONFIGURATIONS = (
    PopulationConfiguration(
        name="Modern West Euro Best Fit",
        sources=(
            "Turkey_Marmara_Barcin_N.SG",
            "Russia_MLBA_Sintashta.AG",
            "Luxembourg_Mesolithic.DG",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
        ),
        rotate_sources=False,
    ),
    PopulationConfiguration(
        name="German Ancient",
        sources=(
            "Germany_EN_LBK.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Serbia_IronGates_Mesolithic.AG",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
        ),
        rotate_sources=False,
    ),
    PopulationConfiguration(
        name="Modern West Euro",
        sources=(
            "Germany_EN_LBK.AG",
            "Turkey_Marmara_Barcin_N.AG",
            "Turkey_Marmara_Barcin_N.SG",
            "Spain_EN.AG",
            "Russia_Samara_EBA_Yamnaya.AG",
            "Russia_Afanasievo.AG",
            "Russia_MLBA_Sintashta.AG",
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
            "Italy_Epigravettian.AG.BY.AA",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "Germany_EN_LBK.AG",
                "Turkey_Marmara_Barcin_N.AG",
                "Turkey_Marmara_Barcin_N.SG",
                "Spain_EN.AG",
            ),
            (
                "Russia_Samara_EBA_Yamnaya.AG",
                "Russia_Afanasievo.AG",
                "Russia_MLBA_Sintashta.AG",
            ),
            (
                "Serbia_IronGates_Mesolithic.AG",
                "Luxembourg_Mesolithic.DG",
                "Italy_Epigravettian.AG.BY.AA",
            ),
        ),
    ),
    PopulationConfiguration(
        name="Modern West German HO",
        sources=(
            "English.HO",
            "French.HO",
            "Orcadian.HO",
            "Norwegian.HO",
            "Basque.HO",
            "Italian_North.HO",
            "Czech.HO",
            "Hungarian.HO",
        ),
        outgroups=(
            "Mbuti.HO",
            "Yoruba.HO",
            "Han.HO",
            "Papuan.HO",
            "Mixe.HO",
            "Druze.HO",
            "Kalash.HO",
            "Lezgin.HO",
            "Finnish.HO",
            "Russian.HO",
            "Sardinian.HO",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "English.HO",
                "French.HO",
                "Orcadian.HO",
                "Norwegian.HO",
            ),
            (
                "Basque.HO",
                "Italian_North.HO",
            ),
            (
                "Czech.HO",
                "Hungarian.HO",
            ),
        ),
    ),
    PopulationConfiguration(
        name="Modern West German HO v2",
        sources=(
            "French.HO",
            "English.HO",
            "Scottish.HO",
            "Orcadian.HO",
            "Norwegian.HO",
            "Icelandic.HO",
            "Basque.HO",
            "Spanish_North.HO",
            "Italian_North.HO",
        ),
        outgroups=(
            "Mbuti.HO",
            "Yoruba.HO",
            "Han.HO",
            "Papuan.HO",
            "Mixe.HO",
            "Druze.HO",
            "Kalash.HO",
            "Lezgin.HO",
            "Finnish.HO",
            "Russian.HO",
            "Sardinian.HO",
            "Greek.HO",
            "Bulgarian.HO",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "French.HO",
                "English.HO",
                "Scottish.HO",
                "Orcadian.HO",
                "Norwegian.HO",
                "Icelandic.HO",
            ),
            (
                "Basque.HO",
                "Spanish_North.HO",
            ),
            (
                "Italian_North.HO",
            ),
        ),
    ),
    PopulationConfiguration(
        name="v3_bronze_west_europe",
        sources=(
            "Germany_EN_LBK.AG",
            "France_MN.AG",
            "Spain_MLN.AG",
            "Germany_BellBeaker.AG",
            "Netherlands_LNB_BellBeaker.AG",
            "England_BellBeaker.AG",
            "Germany_EBA_Unetice.AG",
            "Netherlands_MBA.AG",
            "England_MBA.AG",
            "Switzerland_EBA_2.AG",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "Germany_EN_LBK.AG",
                "France_MN.AG",
                "Spain_MLN.AG",
            ),
            (
                "Germany_BellBeaker.AG",
                "Netherlands_LNB_BellBeaker.AG",
                "England_BellBeaker.AG",
            ),
            (
                "Germany_EBA_Unetice.AG",
                "Netherlands_MBA.AG",
                "England_MBA.AG",
                "Switzerland_EBA_2.AG",
            ),
        ),
    ),
    PopulationConfiguration(
        name="v3_early_medieval_north_sea",
        sources=(
            "Germany_EarlyMedieval_Saxon.AG",
            "Netherlands_Groningen_Medieval_Saxon.AG",
            "Netherlands_Friesland_Medieval_Saxon.AG",
            "England_EarlyMedieval_Saxon.AG",
            "England_Saxon.AG",
            "England_Viking.SG",
            "Scotland_Viking.SG",
            "Germany_Hallstat_IronAge.AG",
            "England_MIA_LIA.AG",
            "Netherlands_MIA_LIA.AG",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "Germany_EarlyMedieval_Saxon.AG",
                "Netherlands_Groningen_Medieval_Saxon.AG",
                "Netherlands_Friesland_Medieval_Saxon.AG",
            ),
            (
                "England_EarlyMedieval_Saxon.AG",
                "England_Saxon.AG",
                "England_Viking.SG",
                "Scotland_Viking.SG",
            ),
            (
                "Germany_Hallstat_IronAge.AG",
                "England_MIA_LIA.AG",
                "Netherlands_MIA_LIA.AG",
            ),
        ),
    ),
    PopulationConfiguration(
        name="v4_diverse_europe",
        sources=(
            "Sweden_Viking.SG",
            "Denmark_Viking.SG",
            "Norway_Viking.SG",
            "England_MIA_LIA.AG",
            "France_GrandEst_IA2.AG",
            "Germany_Hallstat_IronAge.AG",
            "Germany_AltInden_EarlyMedieval_Saxon.AG",
            "Czechia_IA_LaTene.AG",
            "Hungary_IA_LaTene.AG",
            "Poland_Kowalewko_Wielbark_IA.SG",
            "Spain_IA.AG",
            "Italy_Tuscany_Grosseto_Etruscan.AG",
            "Greece_Crete_Chania_LBA.AG",
        ),
        outgroups=(
            "Mbuti.DG",
            "Yoruba.DG",
            "Han.DG",
            "Papuan.DG",
            "Karitiana.DG",
            "Russia_MA1_UP.SG",
            "Russia_Kostenki14_UP.SG",
            "Israel_Natufian.AG",
            "Iran_GanjDareh_N.AG",
            "Georgia_Kotias_Mesolithic.SG",
            "Serbia_IronGates_Mesolithic.AG",
            "Luxembourg_Mesolithic.DG",
        ),
        rotate_sources=True,
        rotation_source_groups=(
            (
                "Sweden_Viking.SG",
                "Denmark_Viking.SG",
                "Norway_Viking.SG",
            ),
            (
                "England_MIA_LIA.AG",
                "France_GrandEst_IA2.AG",
                "Germany_Hallstat_IronAge.AG",
                "Germany_AltInden_EarlyMedieval_Saxon.AG",
            ),
            (
                "Czechia_IA_LaTene.AG",
                "Hungary_IA_LaTene.AG",
                "Poland_Kowalewko_Wielbark_IA.SG",
            ),
            (
                "Spain_IA.AG",
                "Italy_Tuscany_Grosseto_Etruscan.AG",
                "Greece_Crete_Chania_LBA.AG",
            ),
        ),
    ),
)
GERMAN_ANCIENT_CONFIG_NAME = "German Ancient"
MODERN_WEST_EURO_CONFIG_NAME = "Modern West Euro"
MODERN_WEST_GERMAN_HO_CONFIG_NAME = "Modern West German HO"
MODERN_WEST_GERMAN_HO_V2_CONFIG_NAME = "Modern West German HO v2"
V3_BRONZE_WEST_EUROPE_CONFIG_NAME = "v3_bronze_west_europe"
V3_EARLY_MEDIEVAL_NORTH_SEA_CONFIG_NAME = "v3_early_medieval_north_sea"
V4_DIVERSE_EUROPE_CONFIG_NAME = "v4_diverse_europe"
_DEFAULT_POPULATION_CONFIG_MAP = {
    configuration.name: configuration
    for configuration in FALLBACK_POPULATION_CONFIGURATIONS
}
GERMAN_ANCIENT_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    GERMAN_ANCIENT_CONFIG_NAME
].sources
GERMAN_ANCIENT_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    GERMAN_ANCIENT_CONFIG_NAME
].outgroups
MODERN_WEST_EURO_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_EURO_CONFIG_NAME
].sources
MODERN_WEST_EURO_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_EURO_CONFIG_NAME
].outgroups
MODERN_WEST_EURO_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_EURO_CONFIG_NAME
].rotation_source_groups
MODERN_WEST_GERMAN_HO_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_CONFIG_NAME
].sources
MODERN_WEST_GERMAN_HO_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_CONFIG_NAME
].outgroups
MODERN_WEST_GERMAN_HO_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_CONFIG_NAME
].rotation_source_groups
MODERN_WEST_GERMAN_HO_V2_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_V2_CONFIG_NAME
].sources
MODERN_WEST_GERMAN_HO_V2_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_V2_CONFIG_NAME
].outgroups
MODERN_WEST_GERMAN_HO_V2_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    MODERN_WEST_GERMAN_HO_V2_CONFIG_NAME
].rotation_source_groups
V3_BRONZE_WEST_EUROPE_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_BRONZE_WEST_EUROPE_CONFIG_NAME
].sources
V3_BRONZE_WEST_EUROPE_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_BRONZE_WEST_EUROPE_CONFIG_NAME
].outgroups
V3_BRONZE_WEST_EUROPE_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_BRONZE_WEST_EUROPE_CONFIG_NAME
].rotation_source_groups
V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_EARLY_MEDIEVAL_NORTH_SEA_CONFIG_NAME
].sources
V3_EARLY_MEDIEVAL_NORTH_SEA_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_EARLY_MEDIEVAL_NORTH_SEA_CONFIG_NAME
].outgroups
V3_EARLY_MEDIEVAL_NORTH_SEA_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    V3_EARLY_MEDIEVAL_NORTH_SEA_CONFIG_NAME
].rotation_source_groups
V4_DIVERSE_EUROPE_SOURCE_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V4_DIVERSE_EUROPE_CONFIG_NAME
].sources
V4_DIVERSE_EUROPE_OUTGROUP_PRESET = _DEFAULT_POPULATION_CONFIG_MAP[
    V4_DIVERSE_EUROPE_CONFIG_NAME
].outgroups
V4_DIVERSE_EUROPE_SOURCE_GROUPS = _DEFAULT_POPULATION_CONFIG_MAP[
    V4_DIVERSE_EUROPE_CONFIG_NAME
].rotation_source_groups
CONFIGURATION_PLACEHOLDER_LABEL = "Please select a configuration"
MAX_ROTATION_MODELS = 120
PROJECT_ROOT = Path(__file__).resolve().parents[2]
ADMIXTOOLS2_WRAPPER_SCRIPT = (
    PROJECT_ROOT / "admixture_tool" / "r_scripts" / "run_admixtools2_qpadm.R"
)
MOCK_QPADM_MODULE = "admixture_tool.gui.mock_qpadm"


def _build_mock_qpadm_command() -> str:
    if getattr(sys, "frozen", False):
        return f'"{sys.executable}" {MOCK_QPADM_SUBPROCESS_FLAG}'
    return f'"{sys.executable}" -m {MOCK_QPADM_MODULE}'


MOCK_QPADM_COMMAND = _build_mock_qpadm_command()

PIE_COLORS = (
    QColor("#4e79a7"),
    QColor("#f28e2b"),
    QColor("#e15759"),
    QColor("#76b7b2"),
    QColor("#59a14f"),
    QColor("#edc948"),
    QColor("#b07aa1"),
    QColor("#ff9da7"),
)


class AdmixturePieChart(QWidget):
    def __init__(self) -> None:
        super().__init__()
        self._weights: list[tuple[str, float]] = []
        self.setMinimumHeight(220)

    def set_weights(self, weights: dict[str, float] | None) -> None:
        self._weights = [
            (population, max(0.0, float(weight)))
            for population, weight in (weights or {}).items()
            if float(weight) > 0.0
        ]
        self.update()

    def paintEvent(self, event) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.Antialiasing)
        painter.fillRect(self.rect(), self.palette().base())

        if not self._weights:
            painter.setPen(QPen(self.palette().text().color()))
            painter.drawText(self.rect(), Qt.AlignCenter, "No qpAdm weights to plot.")
            painter.end()
            return

        total = sum(weight for _, weight in self._weights)
        if total <= 0:
            painter.drawText(self.rect(), Qt.AlignCenter, "No positive qpAdm weights.")
            painter.end()
            return

        diameter = min(self.width() * 0.45, self.height() * 0.8)
        pie_rect = QRectF(20, (self.height() - diameter) / 2, diameter, diameter)
        start_angle = 0
        for index, (_, weight) in enumerate(self._weights):
            span_angle = round(16 * 360 * weight / total)
            painter.setPen(QPen(Qt.white, 1))
            painter.setBrush(PIE_COLORS[index % len(PIE_COLORS)])
            painter.drawPie(pie_rect, start_angle, span_angle)
            start_angle += span_angle

        legend_x = int(pie_rect.right() + 30)
        legend_y = 30
        text_pen = QPen(self.palette().text().color())
        painter.setBrush(Qt.NoBrush)
        for index, (population, weight) in enumerate(self._weights):
            color = PIE_COLORS[index % len(PIE_COLORS)]
            painter.fillRect(legend_x, legend_y + index * 24, 14, 14, color)
            painter.setPen(text_pen)
            painter.drawRect(legend_x, legend_y + index * 24, 14, 14)
            painter.drawText(
                legend_x + 22,
                legend_y + 12 + index * 24,
                f"{population}: {weight:.2%}",
            )
        painter.end()


class PopulationLoadWorker(QObject):
    loaded = Signal(object, object)
    failed = Signal(str)

    def __init__(self, panel_path: str) -> None:
        super().__init__()
        self._panel_path = panel_path

    @Slot()
    def run(self) -> None:
        try:
            store = AadrPanelStore(self._panel_path)
            populations = store.available_populations()
            self.loaded.emit(store, populations)
        except Exception:
            error_text = traceback.format_exc()
            gui_logger().exception("Panel population loading failed")
            self.failed.emit(error_text)


class AnalysisWorker(QObject):
    progress = Signal(object)
    model_results = Signal(object)
    finished = Signal(object)
    cancelled = Signal(str)
    info = Signal(str)
    failed = Signal(str)

    def __init__(
        self,
        target_path: str,
        sample_id: str,
        expected_build: str,
        panel_path: str,
        panel_store: AadrPanelStore | None,
        source_populations: list[str],
        outgroup_populations: list[str],
        source_models: list[tuple[str, ...]],
        command: str,
        f2_cache_mode: str,
        fill_missing_vcf_hom_ref: bool,
        use_allsnps: bool,
    ) -> None:
        super().__init__()
        self._target_path = target_path
        self._sample_id = sample_id
        self._expected_build = expected_build
        self._panel_path = panel_path
        self._panel_store = panel_store
        self._source_populations = source_populations
        self._outgroup_populations = outgroup_populations
        self._source_models = source_models
        self._command = command
        self._f2_cache_mode = f2_cache_mode
        self._fill_missing_vcf_hom_ref = fill_missing_vcf_hom_ref
        self._use_allsnps = use_allsnps
        self._cancel_requested = threading.Event()
        self._runner: SubprocessQpAdmRunner | None = None

    @Slot()
    def request_stop(self) -> None:
        self._cancel_requested.set()
        if self._runner is not None:
            self._runner.cancel()

    @Slot()
    def run(self) -> None:
        model_results = []
        try:
            self._raise_if_cancelled()
            target = _load_target_sample(
                self._target_path,
                self._sample_id,
                self._expected_build,
            )
            self._raise_if_cancelled()
            panel = self._panel_store or AadrPanelStore(self._panel_path)
            source_models = self._source_models or [tuple(self._source_populations)]
            reference_proxy = panel.load_reference_proxy(
                list(
                    dict.fromkeys(
                        [
                            population
                            for model_sources in source_models
                            for population in model_sources
                        ]
                        + self._outgroup_populations
                    )
                )
            )
            extra_qc_metrics = {}
            if self._fill_missing_vcf_hom_ref and _is_vcf_path(Path(self._target_path)):
                target, fill_stats = fill_missing_reference_hom_ref_calls(
                    target,
                    reference_proxy,
                )
                extra_qc_metrics = {
                    "vcf_hom_ref_filled_count": fill_stats.filled_hom_ref_count,
                    "vcf_explicit_missing_retained_count": (
                        fill_stats.retained_explicit_missing_count
                    ),
                    "vcf_uncovered_chrom_skipped_count": (
                        fill_stats.skipped_uncovered_chrom_count
                    ),
                }
                self.info.emit(
                    "WARN: variant-only VCF hom-ref fill is enabled. "
                    f"{fill_stats.filled_hom_ref_count} missing panel SNPs were filled as 0/0; "
                    f"{fill_stats.retained_explicit_missing_count} explicit VCF missing sites remained missing; "
                    f"{fill_stats.skipped_uncovered_chrom_count} panel sites on unobserved chromosomes were not filled. "
                    "Use only if the VCF is truly variant-only and build/REF match the panel."
                )
            self._raise_if_cancelled()
            self._runner = SubprocessQpAdmRunner(
                _parse_command(self._command),
                timeout_seconds=300 if _is_mock_runner_command(self._command) else 7200,
            )
            service = AnalysisService(
                runner=self._runner,
                min_match_count=100,
                min_overlap_fraction=0.01,
                min_qpadm_snps=500,
                min_qpadm_pvalue=0.05,
                max_qpadm_stderr=0.2,
            )
            for model_index, model_sources in enumerate(source_models):
                self._raise_if_cancelled()
                if len(source_models) > 1:
                    self.info.emit(
                        "Running rotation model "
                        f"{model_index + 1}/{len(source_models)}: sources={list(model_sources)}"
                    )
                result = service.run_qpadm_job(
                    job_id=f"gui-job-{model_index + 1}",
                    target_sample=target,
                    reference_samples=[reference_proxy],
                    sources=list(model_sources),
                    outgroups=self._outgroup_populations,
                    f2_cache_mode=self._f2_cache_mode,
                    qpadm_input_builder=(
                        None
                        if _is_mock_runner_command(self._command)
                        else lambda run_dir, current_sources=model_sources: {
                            "geno_prefix": str(
                                panel.export_merged_eigenstrat_for_qpadm(
                                    target_sample=target,
                                    populations=list(current_sources)
                                    + self._outgroup_populations,
                                    output_prefix=run_dir / "merged_qpadm_input",
                                )
                            ),
                            "allsnps": self._use_allsnps,
                        }
                    ),
                    progress_callback=lambda progress, index=model_index, total=len(source_models): (
                        self._emit_progress(progress, index, total)
                    ),
                    extra_qc_metrics=extra_qc_metrics,
                )
                self._raise_if_cancelled()
                if result.qpadm_result is not None and result.qpadm_result.warnings:
                    model_label = (
                        f" ({model_index + 1}/{len(source_models)})"
                        if len(source_models) > 1
                        else ""
                    )
                    for warning in result.qpadm_result.warnings:
                        self.info.emit(f"qpAdm warning{model_label}: {warning}")
                model_results.append(result)

            self._raise_if_cancelled()
            if len(model_results) == 1:
                self.model_results.emit(model_results)
                self.finished.emit(model_results[0])
                return

            ranked_results = sorted(model_results, key=_rotation_result_sort_key)
            best_result = ranked_results[0]
            self.model_results.emit(ranked_results)
            self.info.emit(_format_rotation_summary(ranked_results))
            self.finished.emit(best_result)
        except QpAdmCancelledError as exc:
            if model_results:
                self.model_results.emit(sorted(model_results, key=_rotation_result_sort_key))
            self.info.emit(str(exc))
            self.cancelled.emit(str(exc))
        except Exception:
            error_text = traceback.format_exc()
            gui_logger().exception("Analysis worker failed")
            self.failed.emit(error_text)
        finally:
            self._runner = None

    def _emit_progress(self, progress: JobProgress, model_index: int, model_total: int) -> None:
        self._raise_if_cancelled()
        self.progress.emit(_aggregate_rotation_progress(progress, model_index, model_total))

    def _raise_if_cancelled(self) -> None:
        if self._cancel_requested.is_set():
            raise QpAdmCancelledError("qpAdm run stopped by user")


class AdmixtureMainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("AdmixtureToolV1")
        self.resize(1300, 900)

        self._panel_store: AadrPanelStore | None = None
        self._panel_thread: QThread | None = None
        self._panel_worker: PopulationLoadWorker | None = None
        self._analysis_thread: QThread | None = None
        self._analysis_worker: AnalysisWorker | None = None

        self._target_path_edit = QLineEdit()
        self._panel_path_edit = QLineEdit()
        self._sample_id_edit = QLineEdit("TARGET")
        self._build_edit = QLineEdit("GRCh37")
        self._fill_missing_vcf_hom_ref_checkbox = QCheckBox(
            "Variant-only VCF: fill missing panel SNPs as 0/0"
        )
        self._fill_missing_vcf_hom_ref_warning = QLabel(
            "WARN: Use only for true variant-only VCFs. "
            "Missing panel SNPs are assumed to be homozygous REF."
        )
        self._fill_missing_vcf_hom_ref_warning.setStyleSheet(
            "font-weight: 700; color: #b26a00;"
        )
        self._fill_missing_vcf_hom_ref_warning.setWordWrap(True)
        self._allsnps_checkbox = QCheckBox("Use qpAdm allsnps=TRUE")
        self._allsnps_warning = QLabel(
            "Note: allsnps=FALSE is often more robust for sparse targets. "
            "allsnps=TRUE can strongly depress p-values for missing or ascertainment-biased VCFs."
        )
        self._allsnps_warning.setStyleSheet("color: #555555;")
        self._allsnps_warning.setWordWrap(True)
        self._rscript_path_edit = QLineEdit(_find_rscript_path() or "")
        self._wrapper_script_path_edit = QLineEdit(str(ADMIXTOOLS2_WRAPPER_SCRIPT))
        self._runner_status_label = QLabel("")
        self._expert_command_checkbox = QCheckBox("Expert mode: edit raw command")
        self._command_label = QLabel("Raw qpAdm command")
        self._command_edit = QLineEdit()
        self._runner_mode_label = QLabel("")
        self._f2_cache_combo = ClickOnlyComboBox()
        self._f2_cache_combo.addItems(["auto", "precompute", "reuse", "clear"])

        self._source_list = QListWidget()
        self._source_list.setSelectionMode(QListWidget.MultiSelection)
        self._source_list.setMinimumHeight(420)
        self._outgroup_list = QListWidget()
        self._outgroup_list.setSelectionMode(QListWidget.MultiSelection)
        self._outgroup_list.setMinimumHeight(420)
        self._source_search_edit = QLineEdit()
        self._source_search_edit.setPlaceholderText("Search sources...")
        self._outgroup_search_edit = QLineEdit()
        self._outgroup_search_edit.setPlaceholderText("Search outgroups...")
        self._configuration_list = QListWidget()
        self._configuration_list.setMinimumHeight(420)

        self._load_panel_button = QPushButton("Load AADR Populations")
        self._source_rotation_checkbox = QCheckBox("Rotate source models")
        self._use_admixtools2_button = QPushButton("Auto-detect R")
        self._use_mock_button = QPushButton("Use Mock Runner")
        self._run_button = QPushButton("Run qpAdm")
        self._stop_button = QPushButton("Stop qpAdm")
        self._stop_button.setEnabled(False)
        self._export_results_button = QPushButton("Export Results TSV")
        self._export_results_button.setEnabled(False)
        self._progress = QProgressBar()
        self._phase_label = QLabel("Idle")
        self._panel_status_label = QLabel("No panel loaded")

        self._match_label = QLabel("Matched SNPs: - | Overlap: - | Strand flips: - | Mismatches: -")
        self._qc_status_label = QLabel("Model Verdict: -")
        self._log_file_path = LOG_FILE
        self._log_file_label = QLabel(f"Log file: {self._log_file_path}")
        self._log_file_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._qc_reasons = QPlainTextEdit()
        self._qc_reasons.setReadOnly(True)
        self._qc_reasons.setMinimumHeight(140)
        self._log_view = QPlainTextEdit()
        self._log_view.setReadOnly(True)
        self._log_view.setMinimumHeight(140)

        self._result_table = QTableWidget(0, 3)
        self._result_table.setHorizontalHeaderLabels(["Population", "Weight", "StdErr"])
        self._result_table.horizontalHeader().setStretchLastSection(True)
        self._result_table.setMinimumHeight(160)
        self._pie_chart = AdmixturePieChart()
        self._top_models_label = QLabel("Top Rotation Models")
        self._top_models_view = QPlainTextEdit()
        self._top_models_view.setReadOnly(True)
        self._top_models_view.setMinimumHeight(140)
        self._top_models_label.setVisible(False)
        self._top_models_view.setVisible(False)
        self._population_configurations = _load_population_configurations_with_fallback()
        self._rotation_source_groups: tuple[tuple[str, ...], ...] = ()
        self._latest_model_results: list[object] = []

        self._wire_ui()
        self._populate_configuration_list()
        scroll_area = QScrollArea()
        scroll_area.setWidgetResizable(True)
        scroll_area.setWidget(self._build_main_widget())
        scroll_area.verticalScrollBar().setFixedWidth(18)
        scroll_area.setStyleSheet(
            """
            QScrollBar:vertical {
                width: 18px;
                margin: 0;
                background: #f0f0f0;
            }
            QScrollBar::handle:vertical {
                min-height: 48px;
                border-radius: 10px;
                background: #b0b0b0;
            }
            QScrollBar::handle:vertical:hover {
                background: #909090;
            }
            QScrollBar::add-line:vertical,
            QScrollBar::sub-line:vertical {
                height: 0;
            }
            QScrollBar::add-page:vertical,
            QScrollBar::sub-page:vertical {
                background: transparent;
            }
            """
        )
        self.setCentralWidget(scroll_area)
        self._command_label.setVisible(False)
        self._command_edit.setVisible(False)
        self._refresh_runner_configuration()

    def closeEvent(self, event) -> None:
        gui_logger().info("Closing AdmixtureToolV1 GUI")
        if self._analysis_worker is not None:
            self._analysis_worker.request_stop()
        self._shutdown_thread(self._panel_thread, self._panel_worker)
        self._shutdown_thread(self._analysis_thread, self._analysis_worker)
        super().closeEvent(event)

    def set_log_file(self, log_file: Path) -> None:
        self._log_file_path = log_file
        self._log_file_label.setText(f"Log file: {self._log_file_path}")

    def _build_main_widget(self) -> QWidget:
        root = QWidget()
        layout = QVBoxLayout(root)
        layout.addWidget(self._build_input_group())
        layout.addWidget(self._build_population_group(), stretch=2)
        layout.addWidget(self._build_status_group())
        layout.addWidget(self._build_result_group(), stretch=2)
        return root

    def _build_input_group(self) -> QGroupBox:
        group = QGroupBox("Input & Runner")
        layout = QGridLayout(group)

        target_button = QPushButton("Browse Target")
        target_button.clicked.connect(self._browse_target)
        panel_button = QPushButton("Browse AADR Panel")
        panel_button.clicked.connect(self._browse_panel)

        layout.addWidget(QLabel("Target file (23andMe .txt or WGS .vcf/.vcf.gz)"), 0, 0)
        layout.addWidget(self._target_path_edit, 0, 1)
        layout.addWidget(target_button, 0, 2)

        layout.addWidget(QLabel("AADR panel (.ind/.snp/.geno or TSV)"), 1, 0)
        layout.addWidget(self._panel_path_edit, 1, 1)
        layout.addWidget(panel_button, 1, 2)

        layout.addWidget(QLabel("Target sample ID (optional)"), 2, 0)
        layout.addWidget(self._sample_id_edit, 2, 1)

        layout.addWidget(QLabel("Expected genome build"), 3, 0)
        layout.addWidget(self._build_edit, 3, 1)

        rscript_button = QPushButton("Browse Rscript")
        rscript_button.clicked.connect(self._browse_rscript)
        wrapper_script_button = QPushButton("Browse qpAdm Script")
        wrapper_script_button.clicked.connect(self._browse_wrapper_script)

        layout.addWidget(self._fill_missing_vcf_hom_ref_checkbox, 4, 1, 1, 2)
        layout.addWidget(self._fill_missing_vcf_hom_ref_warning, 5, 1, 1, 2)

        layout.addWidget(self._allsnps_checkbox, 6, 1, 1, 2)
        layout.addWidget(self._allsnps_warning, 7, 1, 1, 2)

        layout.addWidget(QLabel("Rscript.exe"), 8, 0)
        layout.addWidget(self._rscript_path_edit, 8, 1)
        layout.addWidget(rscript_button, 8, 2)

        layout.addWidget(QLabel("qpAdm R script"), 9, 0)
        layout.addWidget(self._wrapper_script_path_edit, 9, 1)
        layout.addWidget(wrapper_script_button, 9, 2)

        runner_help = QLabel(
            "Rscript = R executable | qpAdm R script = wrapper from this project"
        )
        runner_help.setStyleSheet("color: #555555;")
        layout.addWidget(runner_help, 10, 1, 1, 2)

        runner_buttons = QHBoxLayout()
        runner_buttons.addWidget(self._use_admixtools2_button)
        runner_buttons.addWidget(self._use_mock_button)
        layout.addLayout(runner_buttons, 11, 1, 1, 2)
        layout.addWidget(self._runner_status_label, 12, 1, 1, 2)
        layout.addWidget(self._runner_mode_label, 13, 1, 1, 2)
        layout.addWidget(self._expert_command_checkbox, 14, 1, 1, 2)
        layout.addWidget(self._command_label, 15, 0)
        layout.addWidget(self._command_edit, 15, 1, 1, 2)

        layout.addWidget(QLabel("F2 cache mode"), 16, 0)
        layout.addWidget(self._f2_cache_combo, 16, 1)

        return group

    def _build_population_group(self) -> QGroupBox:
        group = QGroupBox("Population Selection")
        layout = QGridLayout(group)
        layout.addWidget(self._load_panel_button, 0, 0)
        layout.addWidget(self._source_rotation_checkbox, 0, 3)
        layout.addWidget(self._panel_status_label, 1, 0, 1, 4)
        layout.addWidget(QLabel("Sources"), 2, 0)
        layout.addWidget(QLabel("Outgroups"), 2, 1)
        layout.addWidget(QLabel("Configurations"), 2, 2)
        layout.addWidget(self._source_search_edit, 3, 0)
        layout.addWidget(self._outgroup_search_edit, 3, 1)
        layout.addWidget(self._source_list, 4, 0)
        layout.addWidget(self._outgroup_list, 4, 1)
        layout.addWidget(self._configuration_list, 3, 2, 2, 1)
        layout.setRowStretch(4, 1)
        layout.setColumnStretch(0, 1)
        layout.setColumnStretch(1, 1)
        layout.setColumnStretch(2, 1)
        return group

    def _build_status_group(self) -> QGroupBox:
        group = QGroupBox("Progress & Matching")
        layout = QGridLayout(group)
        layout.addWidget(self._run_button, 0, 0)
        layout.addWidget(self._stop_button, 0, 1)
        layout.addWidget(self._export_results_button, 0, 2)
        layout.addWidget(self._progress, 0, 3)
        layout.addWidget(self._phase_label, 0, 4)
        layout.addWidget(self._match_label, 1, 0, 1, 5)
        return group

    def _build_result_group(self) -> QGroupBox:
        group = QGroupBox("QC & qpAdm Result")
        layout = QGridLayout(group)
        layout.addWidget(self._qc_status_label, 0, 0, 1, 2)
        layout.addWidget(self._log_file_label, 1, 0, 1, 2)
        layout.addWidget(QLabel("QC Reasons"), 2, 0)
        layout.addWidget(QLabel("Run Log"), 2, 1)
        layout.addWidget(self._qc_reasons, 3, 0)
        layout.addWidget(self._log_view, 3, 1)
        layout.addWidget(QLabel("qpAdm Weights"), 4, 0, 1, 2)
        layout.addWidget(self._result_table, 5, 0, 1, 2)
        layout.addWidget(QLabel("Ancestry Pie Chart"), 6, 0, 1, 2)
        layout.addWidget(self._pie_chart, 7, 0, 1, 2)
        layout.addWidget(self._top_models_label, 8, 0, 1, 2)
        layout.addWidget(self._top_models_view, 9, 0, 1, 2)
        layout.setRowStretch(3, 1)
        layout.setRowStretch(5, 1)
        layout.setRowStretch(7, 2)
        layout.setRowStretch(9, 1)
        layout.setColumnStretch(0, 1)
        layout.setColumnStretch(1, 1)
        return group

    def _wire_ui(self) -> None:
        self._load_panel_button.clicked.connect(self._start_population_load)
        self._configuration_list.itemClicked.connect(self._apply_population_configuration_item)
        self._configuration_list.itemDoubleClicked.connect(
            self._apply_population_configuration_item
        )
        self._use_admixtools2_button.clicked.connect(self._set_admixtools2_runner_command)
        self._use_mock_button.clicked.connect(self._set_mock_runner_command)
        self._run_button.clicked.connect(self._start_analysis)
        self._stop_button.clicked.connect(self._stop_analysis)
        self._export_results_button.clicked.connect(self._export_latest_results)
        self._rscript_path_edit.textChanged.connect(self._refresh_runner_configuration)
        self._wrapper_script_path_edit.textChanged.connect(self._refresh_runner_configuration)
        self._expert_command_checkbox.toggled.connect(self._toggle_expert_command_mode)
        self._command_edit.textChanged.connect(self._update_runner_mode_label)
        self._source_search_edit.textChanged.connect(self._filter_source_populations)
        self._outgroup_search_edit.textChanged.connect(self._filter_outgroup_populations)
        self._progress.setRange(0, 100)
        self._progress.setValue(0)

    @Slot()
    def _browse_target(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select target sample",
            str(Path.cwd()),
            "DNA files (*.txt *.vcf *.vcf.gz);;All files (*.*)",
        )
        if path:
            self._target_path_edit.setText(path)

    @Slot()
    def _browse_panel(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select AADR panel",
            str(Path.cwd()),
            "AADR panel (*.ind *.snp *.geno *.tsv *.txt);;All files (*.*)",
        )
        if path:
            self._panel_path_edit.setText(path)

    @Slot()
    def _browse_rscript(self) -> None:
        current_path = self._rscript_path_edit.text().strip()
        start_dir = str(Path(current_path).parent if current_path else Path.cwd())
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Rscript.exe",
            start_dir,
            "Rscript executable (Rscript.exe);;All files (*.*)",
        )
        if path:
            self._rscript_path_edit.setText(path)

    @Slot()
    def _browse_wrapper_script(self) -> None:
        current_path = self._wrapper_script_path_edit.text().strip()
        start_dir = str(
            Path(current_path).parent if current_path else ADMIXTOOLS2_WRAPPER_SCRIPT.parent
        )
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select qpAdm R script",
            start_dir,
            "R scripts (*.R);;All files (*.*)",
        )
        if path:
            self._wrapper_script_path_edit.setText(path)

    @Slot()
    def _start_population_load(self) -> None:
        panel_path = self._panel_path_edit.text().strip()
        if not panel_path:
            QMessageBox.warning(self, "Missing panel", "Please select an AADR panel TSV first.")
            return
        if self._panel_thread is not None and self._panel_thread.isRunning():
            return

        self._source_list.clear()
        self._outgroup_list.clear()
        self._panel_status_label.setText("Loading populations...")
        self._append_log(f"Indexing panel: {panel_path}")

        self._panel_thread = QThread(self)
        self._panel_worker = PopulationLoadWorker(panel_path)
        self._panel_worker.moveToThread(self._panel_thread)
        self._panel_thread.started.connect(self._panel_worker.run)
        self._panel_worker.loaded.connect(self._on_populations_loaded)
        self._panel_worker.failed.connect(self._on_population_load_failed)
        self._panel_worker.loaded.connect(lambda *_: self._cleanup_panel_thread())
        self._panel_worker.failed.connect(lambda *_: self._cleanup_panel_thread())
        self._panel_thread.start()

    @Slot()
    def _start_analysis(self) -> None:
        if self._analysis_thread is not None and self._analysis_thread.isRunning():
            return

        target_path = self._target_path_edit.text().strip()
        panel_path = self._panel_path_edit.text().strip()
        sample_id = self._sample_id_edit.text().strip() or "TARGET"
        expected_build = self._build_edit.text().strip() or "GRCh37"
        source_pops = [item.text() for item in self._source_list.selectedItems()]
        outgroup_pops = [item.text() for item in self._outgroup_list.selectedItems()]
        source_models = _build_source_models(
            source_pops,
            rotate_sources=self._source_rotation_checkbox.isChecked(),
            rotation_source_groups=self._rotation_source_groups,
        )

        if not target_path or not panel_path:
            QMessageBox.warning(
                self,
                "Missing input",
                "Please select both a target sample and an AADR panel.",
            )
            return
        if not source_pops or not outgroup_pops:
            QMessageBox.warning(
                self,
                "Missing populations",
                "Please select at least one source and one outgroup population.",
            )
            return

        self._run_button.setEnabled(False)
        self._stop_button.setEnabled(True)
        self._progress.setValue(0)
        self._phase_label.setText("Starting")
        self._set_model_verdict("running")
        self._qc_reasons.clear()
        self._result_table.setRowCount(0)
        self._pie_chart.set_weights(None)
        self._latest_model_results = []
        self._set_top_models_text("")
        self._export_results_button.setEnabled(False)
        self._append_log(
            f"Running qpAdm for {sample_id} | sources={source_pops} | outgroups={outgroup_pops} "
            f"| f2_cache={self._f2_cache_combo.currentText()} "
            f"| allsnps={self._allsnps_checkbox.isChecked()} "
            f"| vcf_hom_ref_fill={self._fill_missing_vcf_hom_ref_checkbox.isChecked()}"
        )
        if self._source_rotation_checkbox.isChecked():
            self._append_log(f"Source rotation enabled: testing {len(source_models)} model(s)")

        self._analysis_thread = QThread(self)
        self._analysis_worker = AnalysisWorker(
            target_path=target_path,
            sample_id=sample_id,
            expected_build=expected_build,
            panel_path=panel_path,
            panel_store=(
                self._panel_store
                if self._panel_store is not None and self._panel_store.panel_path == Path(panel_path)
                else None
            ),
            source_populations=source_pops,
            outgroup_populations=outgroup_pops,
            source_models=source_models,
            command=self._resolve_runner_command(),
            f2_cache_mode=self._f2_cache_combo.currentText(),
            fill_missing_vcf_hom_ref=self._fill_missing_vcf_hom_ref_checkbox.isChecked(),
            use_allsnps=self._allsnps_checkbox.isChecked(),
        )
        self._analysis_worker.moveToThread(self._analysis_thread)
        self._analysis_thread.started.connect(self._analysis_worker.run)
        self._analysis_worker.progress.connect(self._on_progress)
        self._analysis_worker.model_results.connect(self._on_model_results_ready)
        self._analysis_worker.info.connect(self._append_log)
        self._analysis_worker.finished.connect(self._on_analysis_finished)
        self._analysis_worker.cancelled.connect(self._on_analysis_cancelled)
        self._analysis_worker.failed.connect(self._on_analysis_failed)
        self._analysis_worker.finished.connect(lambda *_: self._cleanup_analysis_thread())
        self._analysis_worker.cancelled.connect(lambda *_: self._cleanup_analysis_thread())
        self._analysis_worker.failed.connect(lambda *_: self._cleanup_analysis_thread())
        self._analysis_thread.start()

    @Slot()
    def _stop_analysis(self) -> None:
        if self._analysis_thread is None or not self._analysis_thread.isRunning():
            return
        if self._analysis_worker is None:
            return

        self._stop_button.setEnabled(False)
        self._phase_label.setText("Stopping...")
        self._append_log("Stop requested for running qpAdm analysis.")
        self._analysis_worker.request_stop()

    @Slot(object, object)
    def _on_populations_loaded(self, store: object, populations: object) -> None:
        self._panel_store = store
        self._source_list.clear()
        self._outgroup_list.clear()
        for population in populations:
            self._source_list.addItem(QListWidgetItem(str(population)))
            self._outgroup_list.addItem(QListWidgetItem(str(population)))

        self._panel_status_label.setText(
            f"Loaded {len(populations)} populations | genome build={self._panel_store.genome_build}"
        )
        self._filter_source_populations(self._source_search_edit.text())
        self._filter_outgroup_populations(self._outgroup_search_edit.text())
        self._append_log(f"Loaded populations: {len(populations)}")

    @Slot(str)
    def _on_population_load_failed(self, message: str) -> None:
        self._panel_status_label.setText("Panel loading failed")
        self._append_log(message)
        QMessageBox.critical(
            self,
            "Panel load failed",
            f"{message}\n\nFull log: {self._log_file_path}",
        )

    @Slot()
    def _apply_selected_population_configuration(self) -> None:
        current_item = self._configuration_list.currentItem()
        if current_item is None or current_item.data(Qt.UserRole) is None:
            QMessageBox.warning(
                self,
                "No configuration selected",
                "Please select a population configuration first.",
            )
            return
        self._apply_population_configuration_item(current_item)

    @Slot(QListWidgetItem)
    def _apply_population_configuration_item(self, item: QListWidgetItem) -> None:
        configuration = item.data(Qt.UserRole)
        if configuration is None:
            return
        self._apply_population_configuration(configuration)

    def _apply_population_configuration(
        self,
        configuration: PopulationConfiguration,
    ) -> None:
        if self._source_list.count() == 0 or self._outgroup_list.count() == 0:
            QMessageBox.warning(
                self,
                "Panel not loaded",
                f"Load AADR populations first, then apply the {configuration.name} configuration.",
            )
            return

        missing_sources = _select_list_items(self._source_list, configuration.sources)
        missing_outgroups = _select_list_items(self._outgroup_list, configuration.outgroups)
        self._source_rotation_checkbox.setChecked(configuration.rotate_sources)
        self._rotation_source_groups = (
            configuration.rotation_source_groups if configuration.rotate_sources else ()
        )

        self._append_log(
            f"Applied {configuration.name} configuration | "
            f"rotate_sources={configuration.rotate_sources} | "
            f"sources={list(configuration.sources)} | "
            f"outgroups={list(configuration.outgroups)}"
        )
        if missing_sources or missing_outgroups:
            missing_text = ", ".join(missing_sources + missing_outgroups)
            self._append_log(
                f"Configuration warning: missing populations in loaded panel: {missing_text}"
            )
            QMessageBox.warning(
                self,
                "Configuration partially applied",
                "Some configuration populations are missing in the loaded panel:\n"
                f"{missing_text}",
            )

    @Slot(object)
    def _on_progress(self, progress: object) -> None:
        self._progress.setValue(progress.percent)
        self._phase_label.setText(progress.phase)
        self._append_log(f"Progress: {progress.phase} ({progress.percent}%)")

    @Slot(object)
    def _on_model_results_ready(self, model_results: object) -> None:
        self._latest_model_results = list(model_results)
        if len(self._latest_model_results) > 1:
            self._set_top_models_text(_format_top_models_display(self._latest_model_results))
        else:
            self._set_top_models_text("")

    @Slot(object)
    def _on_analysis_finished(self, result: object) -> None:
        report = result.match_report
        self._match_label.setText(
            f"Matched SNPs: {report.matched_count} "
            f"| Panel overlap: {report.matched_count}/{report.total_reference_variants} "
            f"({report.overlap_fraction:.2%}) "
            f"| Target retention: {report.matched_count}/{report.total_target_variants} "
            f"({report.target_overlap_fraction:.2%}) "
            f"| Strand flips: {report.strand_flips} "
            f"| Mismatches: {report.mismatches}"
        )
        self._set_model_verdict(result.qc_report.status)
        self._qc_reasons.setPlainText(
            "\n".join(result.qc_report.reasons) if result.qc_report.reasons else "No QC warnings."
        )
        self._render_qpadm_table(result)
        self._run_button.setEnabled(True)
        self._stop_button.setEnabled(False)
        self._export_results_button.setEnabled(bool(self._latest_model_results))
        self._append_log(f"Analysis finished with QC={result.qc_report.status}")
        if result.qc_report.reasons:
            self._append_log(
                "QC reasons: " + " | ".join(str(reason) for reason in result.qc_report.reasons)
            )

    @Slot(str)
    def _on_analysis_cancelled(self, message: str) -> None:
        self._run_button.setEnabled(True)
        self._stop_button.setEnabled(False)
        self._phase_label.setText("Stopped")
        self._set_model_verdict("STOPPED")
        self._qc_reasons.setPlainText(message)
        self._export_results_button.setEnabled(bool(self._latest_model_results))
        self._append_log(message)

    @Slot(str)
    def _on_analysis_failed(self, message: str) -> None:
        self._run_button.setEnabled(True)
        self._stop_button.setEnabled(False)
        self._phase_label.setText("Failed")
        self._set_model_verdict("FAIL")
        self._qc_reasons.setPlainText(message)
        self._pie_chart.set_weights(None)
        self._export_results_button.setEnabled(bool(self._latest_model_results))
        self._append_log(message)
        QMessageBox.critical(
            self,
            "Analysis failed",
            f"{message}\n\nFull log: {self._log_file_path}",
        )

    def _render_qpadm_table(self, result: object) -> None:
        self._result_table.setRowCount(0)
        if result.qpadm_result is None:
            self._pie_chart.set_weights(None)
            return

        rows = list(result.qpadm_result.weights.items())
        self._result_table.setRowCount(len(rows))
        for row_index, (population, weight) in enumerate(rows):
            stderr = result.qpadm_result.stderr.get(population, "")
            self._result_table.setItem(row_index, 0, QTableWidgetItem(str(population)))
            self._result_table.setItem(row_index, 1, QTableWidgetItem(f"{weight:.6f}"))
            self._result_table.setItem(row_index, 2, QTableWidgetItem(f"{stderr:.6f}"))
        self._pie_chart.set_weights(dict(result.qpadm_result.weights))

    def _set_top_models_text(self, text: str) -> None:
        self._top_models_view.setPlainText(text)
        has_text = bool(text.strip())
        self._top_models_label.setVisible(has_text)
        self._top_models_view.setVisible(has_text)

    def _populate_configuration_list(self) -> None:
        self._configuration_list.clear()
        placeholder_item = QListWidgetItem(CONFIGURATION_PLACEHOLDER_LABEL)
        placeholder_item.setData(Qt.UserRole, None)
        self._configuration_list.addItem(placeholder_item)
        for configuration in self._population_configurations:
            item = QListWidgetItem(configuration.name)
            item.setData(Qt.UserRole, configuration)
            self._configuration_list.addItem(item)
        self._configuration_list.setCurrentRow(0)

    @Slot()
    def _export_latest_results(self) -> None:
        if not self._latest_model_results:
            QMessageBox.warning(self, "No results", "Run qpAdm first before exporting results.")
            return

        default_path = str(Path.cwd() / "qpadm_results.tsv")
        save_path, _ = QFileDialog.getSaveFileName(
            self,
            "Export qpAdm model results",
            default_path,
            "TSV files (*.tsv);;Text files (*.txt);;All files (*.*)",
        )
        if not save_path:
            return

        Path(save_path).write_text(
            _format_results_export_tsv(self._latest_model_results),
            encoding="utf-8",
            newline="\n",
        )
        self._append_log(f"Exported {len(self._latest_model_results)} model result(s) to {save_path}")

    def _set_model_verdict(self, status: str) -> None:
        color_map = {
            "PASS": "#1b7f3a",
            "WARN": "#b26a00",
            "FAIL": "#b00020",
            "STOPPED": "#444444",
            "running": "#444444",
        }
        self._qc_status_label.setText(f"Model Verdict: {status}")
        self._qc_status_label.setStyleSheet(
            f"font-weight: 700; color: {color_map.get(status, '#444444')};"
        )

    @Slot()
    def _update_runner_mode_label(self) -> None:
        command = self._resolve_runner_command()
        if _is_mock_runner_command(command):
            self._runner_mode_label.setText(
                "Runner mode: MOCK DEMO - weights are equal placeholders, not real qpAdm output."
            )
            self._runner_mode_label.setStyleSheet("font-weight: 700; color: #b26a00;")
        elif "run_admixtools2_qpadm.R" in command:
            self._runner_mode_label.setText("Runner mode: REAL Admixtools2 qpAdm via Rscript")
            self._runner_mode_label.setStyleSheet("font-weight: 700; color: #1b7f3a;")
        else:
            self._runner_mode_label.setText("Runner mode: external qpAdm/Rscript command")
            self._runner_mode_label.setStyleSheet("font-weight: 700; color: #1b7f3a;")

    @Slot(bool)
    def _toggle_expert_command_mode(self, enabled: bool) -> None:
        self._command_label.setVisible(enabled)
        self._command_edit.setVisible(enabled)
        if enabled:
            self._command_edit.setText(_build_admixtools2_command(
                self._rscript_path_edit.text().strip(),
                self._wrapper_script_path_edit.text().strip(),
            ) or MOCK_QPADM_COMMAND)
        self._refresh_runner_configuration()

    @Slot()
    def _set_admixtools2_runner_command(self) -> None:
        rscript_path = _find_rscript_path()
        if rscript_path is None:
            QMessageBox.warning(
                self,
                "Rscript not found",
                "Could not locate Rscript.exe under C:/Program Files/R.",
            )
            self._refresh_runner_configuration()
            return
        self._rscript_path_edit.setText(rscript_path)
        self._wrapper_script_path_edit.setText(str(ADMIXTOOLS2_WRAPPER_SCRIPT))
        if self._expert_command_checkbox.isChecked():
            self._command_edit.setText(_build_admixtools2_command(
                rscript_path,
                str(ADMIXTOOLS2_WRAPPER_SCRIPT),
            ))
        self._refresh_runner_configuration()

    @Slot()
    def _set_mock_runner_command(self) -> None:
        self._expert_command_checkbox.setChecked(True)
        self._command_edit.setText(MOCK_QPADM_COMMAND)
        self._refresh_runner_configuration()

    @Slot()
    def _refresh_runner_configuration(self) -> None:
        command = _build_admixtools2_command(
            self._rscript_path_edit.text().strip(),
            self._wrapper_script_path_edit.text().strip(),
        )
        if not self._expert_command_checkbox.isChecked():
            self._command_edit.setText(command or MOCK_QPADM_COMMAND)

        status_messages, is_ready = _runner_setup_status(
            self._rscript_path_edit.text().strip(),
            self._wrapper_script_path_edit.text().strip(),
            self._resolve_runner_command(),
        )
        self._runner_status_label.setText(" | ".join(status_messages))
        status_color = "#1b7f3a" if is_ready else "#b00020"
        self._runner_status_label.setStyleSheet(
            f"font-weight: 700; color: {status_color};"
        )
        self._update_runner_mode_label()

    def _resolve_runner_command(self) -> str:
        if self._expert_command_checkbox.isChecked():
            return self._command_edit.text().strip() or MOCK_QPADM_COMMAND

        return _build_admixtools2_command(
            self._rscript_path_edit.text().strip(),
            self._wrapper_script_path_edit.text().strip(),
        ) or MOCK_QPADM_COMMAND

    @Slot(str)
    def _filter_source_populations(self, text: str) -> None:
        _apply_population_filter(self._source_list, text)

    @Slot(str)
    def _filter_outgroup_populations(self, text: str) -> None:
        _apply_population_filter(self._outgroup_list, text)

    def _append_log(self, message: str) -> None:
        self._log_view.appendPlainText(message)
        gui_logger().info(message)

    def _cleanup_panel_thread(self) -> None:
        self._shutdown_thread(self._panel_thread, self._panel_worker)
        self._panel_thread = None
        self._panel_worker = None

    def _cleanup_analysis_thread(self) -> None:
        self._shutdown_thread(self._analysis_thread, self._analysis_worker)
        self._analysis_thread = None
        self._analysis_worker = None

    @staticmethod
    def _shutdown_thread(thread: QThread | None, worker: QObject | None) -> None:
        if thread is None:
            return
        thread.quit()
        thread.wait(3000)
        if worker is not None:
            worker.deleteLater()
        thread.deleteLater()


def _load_target_sample(path_text: str, sample_id: str, expected_build: str):
    path = Path(path_text)
    if _is_vcf_path(path):
        return parse_vcf(path, expected_build=expected_build, sample_id=sample_id)
    return parse_23andme_txt(path, sample_id=sample_id, expected_build=expected_build)


def _parse_command(command_text: str) -> list[str]:
    if not command_text.strip():
        command_text = _build_mock_qpadm_command()
    return [part.strip('"') for part in shlex.split(command_text, posix=False)]


def _is_mock_runner_command(command_text: str) -> bool:
    return MOCK_QPADM_MODULE in command_text or MOCK_QPADM_SUBPROCESS_FLAG in command_text


def _default_qpadm_command() -> str:
    return _default_admixtools2_command() or _build_mock_qpadm_command()


def _default_admixtools2_command() -> str:
    rscript_path = _find_rscript_path()
    if rscript_path is None:
        return ""
    return _build_admixtools2_command(rscript_path, str(ADMIXTOOLS2_WRAPPER_SCRIPT))


def _build_admixtools2_command(rscript_path: str, wrapper_script_path: str) -> str:
    if not rscript_path or not wrapper_script_path:
        return ""
    if not Path(rscript_path).exists() or not Path(wrapper_script_path).exists():
        return ""
    return f'"{rscript_path}" "{wrapper_script_path}"'


def _find_rscript_path() -> str | None:
    preferred = (
        Path("C:/Program Files/R/R-4.5.2/bin/Rscript.exe"),
        Path("C:/Program Files/R/R-4.5.2/bin/x64/Rscript.exe"),
    )
    for candidate in preferred:
        if candidate.exists():
            return str(candidate)

    r_root = Path("C:/Program Files/R")
    if not r_root.exists():
        return None

    for candidate in sorted(r_root.glob("R-*/bin/Rscript.exe"), reverse=True):
        if candidate.exists():
            return str(candidate)
    for candidate in sorted(r_root.glob("R-*/bin/x64/Rscript.exe"), reverse=True):
        if candidate.exists():
            return str(candidate)
    return None


def _runner_setup_status(
    rscript_path: str,
    wrapper_script_path: str,
    command: str,
) -> tuple[list[str], bool]:
    rscript_ok = bool(rscript_path) and Path(rscript_path).exists()
    wrapper_ok = bool(wrapper_script_path) and Path(wrapper_script_path).exists()
    command_ok = bool(command) and (rscript_ok and wrapper_ok or _is_mock_runner_command(command))
    status_messages = [
        f"R {'found' if rscript_ok else 'missing'}",
        f"Script {'found' if wrapper_ok else 'missing'}",
        f"Command {'ready' if command_ok else 'not ready'}",
    ]
    return status_messages, command_ok


def _load_population_configurations_with_fallback() -> tuple[PopulationConfiguration, ...]:
    try:
        configurations = load_population_configurations(DEFAULT_POPULATION_CONFIG_PATH)
    except (ElementTree.ParseError, OSError, ValueError):
        gui_logger().exception(
            "Population config loading failed; using built-in fallback configurations"
        )
        return FALLBACK_POPULATION_CONFIGURATIONS
    return configurations or FALLBACK_POPULATION_CONFIGURATIONS


def _select_list_items(list_widget: QListWidget, names: tuple[str, ...]) -> list[str]:
    wanted = set(names)
    found = set()
    list_widget.clearSelection()
    for index in range(list_widget.count()):
        item = list_widget.item(index)
        if item.text() in wanted:
            item.setSelected(True)
            found.add(item.text())
    return [name for name in names if name not in found]


def _apply_population_filter(list_widget: QListWidget, filter_text: str) -> None:
    needle = filter_text.strip().lower()
    for index in range(list_widget.count()):
        item = list_widget.item(index)
        item.setHidden(bool(needle) and needle not in item.text().lower())


def _is_vcf_path(path: Path) -> bool:
    suffixes = [suffix.lower() for suffix in path.suffixes]
    return suffixes[-1:] == [".vcf"] or suffixes[-2:] == [".vcf", ".gz"]


def _aggregate_rotation_progress(progress: JobProgress, model_index: int, model_total: int) -> JobProgress:
    if model_total <= 1:
        return progress

    model_span = 100.0 / model_total
    percent = round(model_index * model_span + (progress.percent / 100.0) * model_span)
    if model_index == model_total - 1 and progress.phase == "qc":
        percent = 100
    return JobProgress(
        phase=f"{progress.phase} ({model_index + 1}/{model_total})",
        percent=max(0, min(100, int(percent))),
    )


def _rotation_result_sort_key(result: object) -> tuple[int, int, float, float, str]:
    status_rank = {"PASS": 0, "WARN": 1, "FAIL": 2}.get(result.qc_report.status, 3)
    has_output_rank = 0 if result.qpadm_result is not None else 1
    p_value = result.qpadm_result.p_value if result.qpadm_result is not None else -1.0
    max_stderr = (
        max(result.qpadm_result.stderr.values(), default=999.0)
        if result.qpadm_result is not None
        else 999.0
    )
    source_key = ",".join(result.qpadm_result.sources) if result.qpadm_result is not None else result.job_id
    return status_rank, has_output_rank, -p_value, max_stderr, source_key


def _format_rotation_summary(sorted_results: list[object], top_n: int = 10) -> str:
    lines = ["Source rotation summary (best models first):"]
    for index, result in enumerate(sorted_results[:top_n], start=1):
        if result.qpadm_result is None:
            sources_text = "-"
            p_value_text = "n/a"
            stderr_text = "n/a"
        else:
            sources_text = " + ".join(result.qpadm_result.sources)
            p_value_text = f"{result.qpadm_result.p_value:.6g}"
            stderr_text = f"{max(result.qpadm_result.stderr.values(), default=999.0):.4f}"
        lines.append(
            f"{index}. {result.qc_report.status} | p={p_value_text} | max_se={stderr_text} | "
            f"sources={sources_text}"
        )
    if len(sorted_results) > top_n:
        lines.append(f"... {len(sorted_results) - top_n} additional models omitted")
    return "\n".join(lines)


def _format_top_models_display(sorted_results: list[object], top_n: int = 5) -> str:
    lines = []
    for index, result in enumerate(sorted_results[:top_n], start=1):
        if result.qpadm_result is None:
            lines.append(f"{index}. {result.qc_report.status} | no qpAdm output")
            continue

        p_value = result.qpadm_result.p_value
        max_stderr = max(result.qpadm_result.stderr.values(), default=0.0)
        min_weight = min(result.qpadm_result.weights.values(), default=0.0)
        max_weight = max(result.qpadm_result.weights.values(), default=0.0)
        sources_text = " + ".join(
            f"{population} ({result.qpadm_result.weights.get(population, 0.0):.1%})"
            for population in result.qpadm_result.sources
        )
        lines.append(
            f"{index}. {result.qc_report.status} | p={p_value:.6g} | maxSE={max_stderr:.4f} | "
            f"w=[{min_weight:.3f},{max_weight:.3f}] | {sources_text}"
        )
    return "\n".join(lines)


def _format_results_export_tsv(model_results: list[object]) -> str:
    headers = [
        "model_index",
        "qc_status",
        "p_value",
        "qpAdm_rank",
        "snp_count",
        "max_stderr",
        "min_weight",
        "max_weight",
        "sources",
        "outgroups",
        "weights",
        "stderr",
        "matched_snps",
        "panel_overlap",
        "target_retention",
        "strand_flips",
        "mismatches",
        "qc_reasons",
    ]
    lines = ["\t".join(headers)]
    for model_index, result in enumerate(model_results, start=1):
        metrics = result.qc_report.metrics
        if result.qpadm_result is None:
            p_value = ""
            qp_adm_rank = ""
            snp_count = ""
            sources = ""
            outgroups = ""
            weights = ""
            stderr = ""
        else:
            p_value = f"{result.qpadm_result.p_value:.10g}"
            qp_adm_rank = str(result.qpadm_result.rank)
            snp_count = str(result.qpadm_result.snp_count)
            sources = " + ".join(result.qpadm_result.sources)
            outgroups = " + ".join(result.qpadm_result.outgroups)
            weights = "; ".join(
                f"{population}={weight:.6f}"
                for population, weight in result.qpadm_result.weights.items()
            )
            stderr = "; ".join(
                f"{population}={value:.6f}"
                for population, value in result.qpadm_result.stderr.items()
            )

        row = [
            str(model_index),
            str(result.qc_report.status),
            p_value,
            qp_adm_rank,
            snp_count,
            _format_tsv_metric(metrics.get("max_stderr", "")),
            _format_tsv_metric(metrics.get("min_weight", "")),
            _format_tsv_metric(metrics.get("max_weight", "")),
            sources,
            outgroups,
            weights,
            stderr,
            _format_tsv_metric(result.match_report.matched_count),
            _format_tsv_metric(result.match_report.overlap_fraction),
            _format_tsv_metric(result.match_report.target_overlap_fraction),
            _format_tsv_metric(result.match_report.strand_flips),
            _format_tsv_metric(result.match_report.mismatches),
            " | ".join(result.qc_report.reasons),
        ]
        lines.append("\t".join(row))
    return "\n".join(lines) + "\n"


def _format_tsv_metric(value: object) -> str:
    if value == "":
        return ""
    if isinstance(value, float):
        return f"{value:.10g}"
    return str(value)


def _build_source_models(
    source_populations: list[str],
    rotate_sources: bool,
    rotation_source_groups: tuple[tuple[str, ...], ...],
) -> list[tuple[str, ...]]:
    selected_sources = tuple(dict.fromkeys(source_populations))
    if not selected_sources:
        return []
    if not rotate_sources:
        return [selected_sources]

    grouped_models = _build_grouped_source_models(selected_sources, rotation_source_groups)
    if grouped_models:
        return grouped_models[:MAX_ROTATION_MODELS]

    model_size = 3 if len(selected_sources) >= 3 else 2
    if len(selected_sources) < model_size:
        return [selected_sources]
    return list(combinations(selected_sources, model_size))[:MAX_ROTATION_MODELS]


def _build_grouped_source_models(
    selected_sources: tuple[str, ...],
    rotation_source_groups: tuple[tuple[str, ...], ...],
) -> list[tuple[str, ...]]:
    if not rotation_source_groups:
        return []

    grouped_choices = [
        tuple(source for source in group if source in selected_sources)
        for group in rotation_source_groups
    ]
    if not grouped_choices or any(not group for group in grouped_choices):
        return []
    return list(dict.fromkeys(tuple(model_sources) for model_sources in product(*grouped_choices)))
