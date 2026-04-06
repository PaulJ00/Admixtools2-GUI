from __future__ import annotations

import gzip
import re
from contextlib import contextmanager
from collections.abc import Iterator
from io import TextIOBase
from pathlib import Path

from admixture_tool.models import GenotypeCall, SampleData, VariantDefinition, VariantKey

VALID_BASES = {"A", "C", "G", "T"}


def parse_23andme_txt(
    path: str | Path,
    sample_id: str,
    expected_build: str | None = None,
) -> SampleData:
    path = Path(path)
    sample = SampleData(sample_id=sample_id, genome_build="UNKNOWN")

    with _open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if line.lower().startswith("# genome_build="):
                    sample.genome_build = _normalize_build_label(line.split("=", 1)[1].strip())
                    continue

                parsed_build = _parse_23andme_header_build(line)
                if parsed_build is not None:
                    sample.genome_build = parsed_build
                continue

            fields = line.split()
            if len(fields) != 4:
                raise ValueError(f"Invalid 23andMe row in {path}: {line!r}")

            rsid, chrom, position_text, genotype = fields
            if genotype in {"--", "00"}:
                continue
            if len(genotype) == 1:
                alleles = (genotype.upper(), genotype.upper())
            elif len(genotype) == 2:
                alleles = (genotype[0].upper(), genotype[1].upper())
            else:
                raise ValueError(f"Unsupported genotype encoding for {rsid}: {genotype!r}")

            if not set(alleles).issubset(VALID_BASES):
                continue

            key = VariantKey(chrom=_normalize_chrom(chrom), position=int(position_text), rsid=rsid)
            variant = VariantDefinition(key=key, ref=alleles[0], alt=alleles[1])
            sample.add_call(GenotypeCall(variant=variant, alleles=alleles))

    if sample.genome_build == "UNKNOWN" and expected_build is not None:
        sample.genome_build = expected_build
    _validate_build(sample.genome_build, expected_build, path)
    return sample


def parse_vcf(
    path: str | Path,
    expected_build: str | None = None,
    sample_id: str | None = None,
) -> SampleData:
    path = Path(path)
    genome_build = "UNKNOWN"
    selected_sample_id = sample_id
    selected_index = None
    sample = None

    with _open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("##reference="):
                genome_build = _normalize_build_label(line.split("=", 1)[1].strip())
                if sample is not None:
                    sample.genome_build = genome_build
                continue
            if line.startswith("##contig=") and genome_build == "UNKNOWN":
                parsed_build = _parse_vcf_contig_build(line)
                if parsed_build is not None:
                    genome_build = parsed_build
                    if sample is not None:
                        sample.genome_build = genome_build
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.split("\t")
                if len(header) < 10:
                    raise ValueError("VCF must contain at least one sample column")
                sample_columns = header[9:]
                if selected_sample_id is None or selected_sample_id not in sample_columns:
                    if selected_sample_id is not None and len(sample_columns) > 1:
                        raise ValueError(
                            f"Sample {selected_sample_id!r} not found in VCF. "
                            f"Available samples: {', '.join(sample_columns[:20])}"
                        )
                    selected_sample_id = sample_columns[0]
                    selected_index = 9
                else:
                    selected_index = header.index(selected_sample_id)
                sample = SampleData(
                    sample_id=sample_id or selected_sample_id,
                    genome_build=genome_build,
                )
                continue

            if sample is None or selected_index is None:
                raise ValueError("VCF header missing before variant rows")

            fields = line.split("\t")
            if len(fields) <= selected_index:
                raise ValueError(f"Invalid VCF row in {path}: {line!r}")

            chrom, pos_text, rsid, ref, alt = fields[:5]
            if len(ref) != 1 or len(alt) != 1 or "," in alt:
                continue
            if ref.upper() not in VALID_BASES or alt.upper() not in VALID_BASES:
                continue

            format_keys = fields[8].split(":")
            sample_values = fields[selected_index].split(":")
            if "GT" not in format_keys:
                raise ValueError(f"VCF FORMAT column lacks GT for {rsid or chrom + ':' + pos_text}")
            gt_raw = sample_values[format_keys.index("GT")]
            if gt_raw in {"./.", ".|."}:
                alleles = (".", ".")
                variant_id = rsid if rsid and rsid != "." else f"{_normalize_chrom(chrom)}:{pos_text}"
                key = VariantKey(chrom=_normalize_chrom(chrom), position=int(pos_text), rsid=variant_id)
                variant = VariantDefinition(key=key, ref=ref.upper(), alt=alt.upper())
                sample.add_call(GenotypeCall(variant=variant, alleles=alleles))
                continue

            allele_indexes = gt_raw.replace("|", "/").split("/")
            if len(allele_indexes) == 1:
                allele_indexes = [allele_indexes[0], allele_indexes[0]]
            if len(allele_indexes) != 2:
                raise ValueError(f"Unsupported GT field for {rsid}: {gt_raw!r}")

            allele_map = {"0": ref.upper(), "1": alt.upper()}
            try:
                alleles = (allele_map[allele_indexes[0]], allele_map[allele_indexes[1]])
            except KeyError as exc:
                raise ValueError(f"Only biallelic GT values 0/1 are supported, got {gt_raw!r}") from exc

            variant_id = rsid if rsid and rsid != "." else f"{_normalize_chrom(chrom)}:{pos_text}"
            key = VariantKey(chrom=_normalize_chrom(chrom), position=int(pos_text), rsid=variant_id)
            variant = VariantDefinition(key=key, ref=ref.upper(), alt=alt.upper())
            sample.add_call(GenotypeCall(variant=variant, alleles=alleles))

    if sample is None:
        raise ValueError("VCF file does not contain a #CHROM header")

    if sample.genome_build == "UNKNOWN" and expected_build is not None:
        sample.genome_build = expected_build
    _validate_build(sample.genome_build, expected_build, path)
    return sample


def _normalize_chrom(chrom: str) -> str:
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


def _validate_build(observed_build: str, expected_build: str | None, path: Path) -> None:
    if expected_build is None:
        return
    if observed_build == "UNKNOWN":
        raise ValueError(f"Genome build is unknown for {path}")
    if observed_build != expected_build:
        raise ValueError(
            f"Genome build mismatch for {path}: expected {expected_build}, observed {observed_build}"
        )


def _parse_23andme_header_build(comment_line: str) -> str | None:
    match = re.search(r"\bbuild\s+(37|38)\b", comment_line, flags=re.IGNORECASE)
    if match is None:
        return None
    return _normalize_build_label(match.group(1))


def _parse_vcf_contig_build(contig_line: str) -> str | None:
    match = re.search(r"ID=chr?1,length=(\d+)", contig_line)
    if match is None:
        return None
    chr1_length = int(match.group(1))
    if chr1_length == 249_250_621:
        return "GRCh37"
    if chr1_length == 248_956_422:
        return "GRCh38"
    return None


def _normalize_build_label(build_label: str) -> str:
    normalized = build_label.strip().upper()
    if normalized in {"37", "BUILD37", "HG19", "GRCH37"}:
        return "GRCh37"
    if normalized in {"38", "BUILD38", "HG38", "GRCH38"}:
        return "GRCh38"
    return build_label.strip()


@contextmanager
def _open_text(path: Path) -> Iterator[TextIOBase]:
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            yield handle
        return

    with path.open("r", encoding="utf-8") as handle:
        yield handle
