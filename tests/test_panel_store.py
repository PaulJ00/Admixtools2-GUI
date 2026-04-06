import time
from pathlib import Path

import pytest

from admixture_tool.models import GenotypeCall, SampleData, VariantDefinition, VariantKey
from admixture_tool.panel_store import AadrPanelStore

FIXTURES = Path(__file__).parent / "fixtures"


def test_aadr_panel_store_loads_only_requested_populations() -> None:
    store = AadrPanelStore(FIXTURES / "aadr_subset.tsv")

    samples = store.load_populations(["Yamnaya", "WHG"])

    assert set(samples) == {"YAM001", "WHG001"}
    assert store.last_loaded_rows == 10
    assert store.available_populations() == ("Mbuti", "WHG", "Yamnaya")


def test_aadr_panel_store_loads_eigenstrat_populations_from_ind_file() -> None:
    store = AadrPanelStore(FIXTURES / "aadr_eigen_subset.ind")

    samples = store.load_populations(["Yamnaya", "WHG"])

    assert store.available_populations() == ("Mbuti", "WHG", "Yamnaya")
    assert set(samples) == {"YAM001", "WHG001"}
    assert store.last_loaded_rows == 10
    assert len(samples["YAM001"].calls) == 5
    assert next(call for key, call in samples["YAM001"].calls.items() if key.rsid == "rs1001").alleles == (
        "A",
        "G",
    )


def test_aadr_panel_store_accepts_eigenstrat_prefix_without_suffix() -> None:
    store = AadrPanelStore(FIXTURES / "aadr_eigen_subset")

    assert store.available_populations() == ("Mbuti", "WHG", "Yamnaya")


def test_aadr_panel_store_handles_aadr_versioned_prefix_with_dot(tmp_path) -> None:
    prefix = tmp_path / "v62.0_1240k_public"
    for suffix in (".ind", ".snp", ".geno"):
        source = FIXTURES / f"aadr_eigen_subset{suffix}"
        (tmp_path / f"v62.0_1240k_public{suffix}").write_text(
            source.read_text(encoding="utf-8"),
            encoding="utf-8",
        )

    store_from_ind = AadrPanelStore(Path(f"{prefix}.ind"))
    store_from_prefix = AadrPanelStore(prefix)

    assert store_from_ind.available_populations() == ("Mbuti", "WHG", "Yamnaya")
    assert store_from_prefix.available_populations() == ("Mbuti", "WHG", "Yamnaya")


def test_aadr_panel_store_loads_packed_ancestrymap_geno(tmp_path) -> None:
    prefix = tmp_path / "packed_panel"
    (tmp_path / "packed_panel.ind").write_text(
        (FIXTURES / "aadr_eigen_subset.ind").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (tmp_path / "packed_panel.snp").write_text(
        (FIXTURES / "aadr_eigen_subset.snp").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    _write_packed_geno(tmp_path / "packed_panel.geno")

    store = AadrPanelStore(prefix)
    samples = store.load_populations(["Yamnaya", "WHG"])

    assert set(samples) == {"YAM001", "WHG001"}
    assert store.last_loaded_rows == 10
    rs1001 = next(key for key in samples["YAM001"].calls if key.rsid == "rs1001")
    assert samples["YAM001"].calls[rs1001].alleles == ("A", "G")
    assert samples["WHG001"].calls[rs1001].alleles == ("A", "A")


def test_aadr_panel_store_builds_reference_proxy_from_packed_geno(tmp_path) -> None:
    prefix = tmp_path / "packed_panel"
    (tmp_path / "packed_panel.ind").write_text(
        (FIXTURES / "aadr_eigen_subset.ind").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (tmp_path / "packed_panel.snp").write_text(
        (FIXTURES / "aadr_eigen_subset.snp").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    _write_packed_geno(tmp_path / "packed_panel.geno")

    store = AadrPanelStore(prefix)
    proxy = store.load_reference_proxy(["Yamnaya", "WHG", "Mbuti"])

    assert proxy.sample_id == "reference_panel"
    assert len(proxy.calls) == 5
    assert store.last_loaded_rows == 5


def test_export_merged_eigenstrat_for_qpadm_appends_target_and_position_fallback(tmp_path) -> None:
    prefix = tmp_path / "packed_panel"
    (tmp_path / "packed_panel.ind").write_text(
        (FIXTURES / "aadr_eigen_subset.ind").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (tmp_path / "packed_panel.snp").write_text(
        (FIXTURES / "aadr_eigen_subset.snp").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    _write_packed_geno(tmp_path / "packed_panel.geno")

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

    store = AadrPanelStore(prefix)
    out_prefix = store.export_merged_eigenstrat_for_qpadm(
        target_sample=target,
        populations=["Yamnaya", "WHG"],
        output_prefix=tmp_path / "merged_qpadm",
    )

    assert Path(f"{out_prefix}.ind").read_text(encoding="utf-8").splitlines() == [
        "YAM001 U Yamnaya",
        "WHG001 U WHG",
        "TARGET U TARGET",
    ]
    assert Path(f"{out_prefix}.snp").read_text(encoding="utf-8").splitlines()[0] == (
        "rs1001 1 0.0 1001 A G"
    )
    assert Path(f"{out_prefix}.geno").read_text(encoding="utf-8").splitlines()[0] == "101"


def test_export_population_subset_writes_selected_samples_without_target(tmp_path) -> None:
    prefix = tmp_path / "packed_panel"
    (tmp_path / "packed_panel.ind").write_text(
        (FIXTURES / "aadr_eigen_subset.ind").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    (tmp_path / "packed_panel.snp").write_text(
        (FIXTURES / "aadr_eigen_subset.snp").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    _write_packed_geno(tmp_path / "packed_panel.geno")

    store = AadrPanelStore(prefix)
    out_prefix = store.export_population_subset(
        populations=["Yamnaya", "WHG"],
        output_prefix=tmp_path / "subset_only",
    )

    assert Path(f"{out_prefix}.ind").read_text(encoding="utf-8").splitlines() == [
        "YAM001 U Yamnaya",
        "WHG001 U WHG",
    ]
    assert Path(f"{out_prefix}.snp").read_text(encoding="utf-8").splitlines()[0] == (
        "rs1001 1 0.0 1001 A G"
    )
    assert Path(f"{out_prefix}.geno").read_text(encoding="utf-8").splitlines()[0] == "10"


def test_aadr_panel_store_raises_for_missing_population() -> None:
    store = AadrPanelStore(FIXTURES / "aadr_subset.tsv")

    with pytest.raises(KeyError, match="Populations not found"):
        store.load_populations(["Atlantis"])


def test_lazy_loading_is_faster_than_loading_full_panel(tmp_path) -> None:
    panel_path = tmp_path / "medium_panel.tsv"
    _write_medium_panel(panel_path, population_count=80, snp_count=250)

    store = AadrPanelStore(panel_path)
    assert "POP000" in store.available_populations()

    start_lazy = time.perf_counter()
    lazy_samples = store.load_populations(["POP000", "POP001"])
    lazy_elapsed = time.perf_counter() - start_lazy

    start_full = time.perf_counter()
    full_samples = store.load_all_populations()
    full_elapsed = time.perf_counter() - start_full

    assert len(lazy_samples) == 2
    assert len(full_samples) == 80
    assert lazy_elapsed < full_elapsed


def _write_medium_panel(panel_path: Path, population_count: int, snp_count: int) -> None:
    lines = [
        "# genome_build=GRCh37",
        "population\tsample_id\trsid\tchrom\tposition\tref\talt\tgenotype",
    ]
    for pop_idx in range(population_count):
        population = f"POP{pop_idx:03d}"
        sample_id = f"S{pop_idx:03d}"
        for snp_idx in range(snp_count):
            rsid = f"rs{snp_idx:06d}"
            genotype = "AG" if (pop_idx + snp_idx) % 2 == 0 else "AA"
            lines.append(
                f"{population}\t{sample_id}\t{rsid}\t1\t{snp_idx + 1}\tA\tG\t{genotype}"
            )
    panel_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_packed_geno(geno_path: Path) -> None:
    header = b"GENO 3 5 0 0"
    blocks = [header + b"\x00" * (48 - len(header))]
    # Sample order: YAM001, WHG001, MBT001.
    # Packed codes use 0=ALT/ALT, 1=REF/ALT, 2=REF/REF, 3=missing.
    first_bytes = [
        0b01_10_00_00,  # AG, CC, TT
        0b10_01_00_00,  # CC, CT, TT
        0b00_01_10_00,  # TT, AT, AA
        0b00_01_10_00,  # GG, CG, CC
        0b10_01_00_00,  # AA, AC, CC
    ]
    blocks.extend(bytes([first_byte]) + b"\x00" * 47 for first_byte in first_bytes)
    geno_path.write_bytes(b"".join(blocks))
