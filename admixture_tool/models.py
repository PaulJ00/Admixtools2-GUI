from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping


@dataclass(frozen=True, order=True)
class VariantKey:
    chrom: str
    position: int
    rsid: str


@dataclass(frozen=True)
class VariantDefinition:
    key: VariantKey
    ref: str
    alt: str

    @property
    def allele_set(self) -> frozenset[str]:
        return frozenset({self.ref.upper(), self.alt.upper()})


@dataclass(frozen=True)
class GenotypeCall:
    variant: VariantDefinition
    alleles: tuple[str, str]

    @property
    def allele_set(self) -> frozenset[str]:
        return frozenset(allele.upper() for allele in self.alleles)

    @property
    def is_missing(self) -> bool:
        return any(allele in {"", "0", ".", "N", "-"} for allele in self.alleles)


@dataclass
class SampleData:
    sample_id: str
    genome_build: str
    population: str | None = None
    calls: dict[VariantKey, GenotypeCall] = field(default_factory=dict)

    def add_call(self, call: GenotypeCall) -> None:
        self.calls[call.variant.key] = call


@dataclass(frozen=True)
class MatchReport:
    target_sample_id: str
    reference_sample_id: str
    matched_count: int
    total_target_variants: int
    compared_count: int
    total_reference_variants: int
    overlap_fraction: float
    target_overlap_fraction: float
    strand_flips: int
    mismatches: int


@dataclass(frozen=True)
class QpAdmResult:
    target: str
    sources: tuple[str, ...]
    outgroups: tuple[str, ...]
    p_value: float
    rank: int
    snp_count: int
    weights: Mapping[str, float]
    stderr: Mapping[str, float]
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class QcReport:
    status: str
    reasons: tuple[str, ...]
    metrics: Mapping[str, float | int | str]


@dataclass(frozen=True)
class JobProgress:
    phase: str
    percent: int


@dataclass(frozen=True)
class UiAnalysisResult:
    job_id: str
    progress: JobProgress
    match_report: MatchReport
    qc_report: QcReport
    qpadm_result: QpAdmResult | None
