from __future__ import annotations

from pathlib import Path

from admixture_tool.models import GenotypeCall, SampleData, VariantDefinition, VariantKey

PACKED_ANCESTRYMAP_HEADER_PREFIX = b"GENO"
TGENO_HEADER_PREFIX = b"TGENO"
COMPLEMENT = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",
}


class AadrPanelStore:
    def __init__(self, panel_path: str | Path) -> None:
        self.panel_path = Path(panel_path)
        self._panel_format = self._detect_panel_format()
        self._population_offsets: dict[str, list[int]] = {}
        self._population_sample_indices: dict[str, list[int]] = {}
        self._sample_rows: list[tuple[str, str, str]] = []
        self._index_ready = False
        self._genome_build = "UNKNOWN"
        self.last_loaded_rows = 0

    @property
    def genome_build(self) -> str:
        self._ensure_index()
        return self._genome_build

    def available_populations(self) -> tuple[str, ...]:
        self._ensure_index()
        if self._panel_format == "eigenstrat":
            return tuple(sorted(self._population_sample_indices))
        return tuple(sorted(self._population_offsets))

    def load_populations(self, populations: list[str] | tuple[str, ...]) -> dict[str, SampleData]:
        self._ensure_index()
        requested = list(dict.fromkeys(populations))
        population_index = (
            self._population_offsets
            if self._panel_format == "tsv"
            else self._population_sample_indices
        )
        missing = sorted(set(requested) - set(population_index))
        if missing:
            raise KeyError(f"Populations not found in AADR panel: {', '.join(missing)}")

        if self._panel_format == "eigenstrat":
            return self._load_eigenstrat_populations(requested)
        return self._load_tsv_populations(requested)

    def load_all_populations(self) -> dict[str, SampleData]:
        return self.load_populations(self.available_populations())

    def load_reference_proxy(
        self,
        populations: list[str] | tuple[str, ...],
        sample_id: str = "reference_panel",
    ) -> SampleData:
        self._ensure_index()
        requested = list(dict.fromkeys(populations))
        population_index = (
            self._population_offsets
            if self._panel_format == "tsv"
            else self._population_sample_indices
        )
        missing = sorted(set(requested) - set(population_index))
        if missing:
            raise KeyError(f"Populations not found in AADR panel: {', '.join(missing)}")

        if self._panel_format == "eigenstrat":
            return self._load_eigenstrat_reference_proxy(requested, sample_id=sample_id)

        samples = self._load_tsv_populations(requested)
        proxy = SampleData(sample_id=sample_id, population="PANEL", genome_build=self._genome_build)
        for sample in samples.values():
            for call in sample.calls.values():
                proxy.calls.setdefault(call.variant.key, call)
        self.last_loaded_rows = len(proxy.calls)
        return proxy

    def export_merged_eigenstrat_for_qpadm(
        self,
        target_sample: SampleData,
        populations: list[str] | tuple[str, ...],
        output_prefix: str | Path,
    ) -> Path:
        self._ensure_index()
        requested = list(dict.fromkeys(populations))
        population_index = (
            self._population_offsets
            if self._panel_format == "tsv"
            else self._population_sample_indices
        )
        missing = sorted(set(requested) - set(population_index))
        if missing:
            raise KeyError(f"Populations not found in AADR panel: {', '.join(missing)}")

        output_prefix = Path(output_prefix)
        if self._panel_format == "eigenstrat":
            return self._export_eigenstrat_panel_with_target(
                target_sample,
                requested,
                output_prefix,
            )
        return self._export_tsv_panel_with_target(target_sample, requested, output_prefix)

    def export_population_subset(
        self,
        populations: list[str] | tuple[str, ...],
        output_prefix: str | Path,
    ) -> Path:
        self._ensure_index()
        requested = list(dict.fromkeys(populations))
        population_index = (
            self._population_offsets
            if self._panel_format == "tsv"
            else self._population_sample_indices
        )
        missing = sorted(set(requested) - set(population_index))
        if missing:
            raise KeyError(f"Populations not found in AADR panel: {', '.join(missing)}")

        output_prefix = Path(output_prefix)
        if self._panel_format == "eigenstrat":
            return self._export_eigenstrat_population_subset(requested, output_prefix)
        return self._export_tsv_population_subset(requested, output_prefix)

    def _detect_panel_format(self) -> str:
        suffix = self.panel_path.suffix.lower()
        if suffix in {".tsv", ".txt"}:
            return "tsv"
        if suffix in {".ind", ".snp", ".geno"}:
            return "eigenstrat"
        ind_path, snp_path, geno_path = _eigenstrat_paths_for(self.panel_path)
        if ind_path.exists() and snp_path.exists() and geno_path.exists():
            return "eigenstrat"
        raise ValueError(
            f"Unsupported panel input {self.panel_path}. Use .tsv or AADR .ind/.snp/.geno files."
        )

    def _load_tsv_populations(self, populations: list[str]) -> dict[str, SampleData]:
        samples: dict[str, SampleData] = {}
        loaded_rows = 0
        with self.panel_path.open("rb") as handle:
            for population in populations:
                for offset in self._population_offsets[population]:
                    handle.seek(offset)
                    row = handle.readline().decode("utf-8").strip()
                    if not row:
                        continue
                    parsed_population, sample_id, variant, alleles = _parse_panel_row(row)
                    sample = samples.setdefault(
                        sample_id,
                        SampleData(
                            sample_id=sample_id,
                            population=parsed_population,
                            genome_build=self._genome_build,
                        ),
                    )
                    sample.add_call(GenotypeCall(variant=variant, alleles=alleles))
                    loaded_rows += 1

        self.last_loaded_rows = loaded_rows
        return samples

    def _ensure_index(self) -> None:
        if self._index_ready:
            return

        if self._panel_format == "eigenstrat":
            self._index_eigenstrat_panel()
        else:
            self._index_tsv_panel()

        self._index_ready = True

    def _index_tsv_panel(self) -> None:
        with self.panel_path.open("rb") as handle:
            while True:
                offset = handle.tell()
                raw_line = handle.readline()
                if not raw_line:
                    break

                line = raw_line.decode("utf-8").strip()
                if not line:
                    continue
                if line.startswith("# genome_build="):
                    self._genome_build = line.split("=", 1)[1].strip()
                    continue
                if line.startswith("#"):
                    continue
                if line.lower().startswith("population\t"):
                    continue

                population = line.split("\t", 1)[0]
                self._population_offsets.setdefault(population, []).append(offset)

    def _index_eigenstrat_panel(self) -> None:
        ind_path, snp_path, _ = self._eigenstrat_paths()
        with ind_path.open("r", encoding="utf-8") as handle:
            for sample_index, raw_line in enumerate(handle):
                fields = raw_line.split()
                if len(fields) < 3:
                    raise ValueError(f"Invalid .ind row in {ind_path}: {raw_line.strip()!r}")
                sample_id, sex, population = fields[0], fields[1], " ".join(fields[2:])
                self._sample_rows.append((sample_id, sex, population))
                self._population_sample_indices.setdefault(population, []).append(sample_index)

        if not self._sample_rows:
            raise ValueError(f"No samples found in {ind_path}")

        # AADR 1240k/HO releases are GRCh37-based.
        self._genome_build = "GRCh37"
        if not snp_path.exists():
            raise FileNotFoundError(f"Missing .snp file for AADR panel: {snp_path}")

    def _load_eigenstrat_populations(self, populations: list[str]) -> dict[str, SampleData]:
        _, snp_path, geno_path = self._eigenstrat_paths()
        selected_indices = [
            sample_index
            for population in populations
            for sample_index in self._population_sample_indices[population]
        ]
        samples = {
            self._sample_rows[sample_index][0]: SampleData(
                sample_id=self._sample_rows[sample_index][0],
                population=self._sample_rows[sample_index][2],
                genome_build=self._genome_build,
            )
            for sample_index in selected_indices
        }

        if _is_packed_geno_file(geno_path):
            self.last_loaded_rows = self._load_packed_ancestrymap_genotypes(
                snp_path=snp_path,
                geno_path=geno_path,
                selected_indices=selected_indices,
                samples=samples,
            )
            return samples

        loaded_rows = 0
        with snp_path.open("r", encoding="utf-8") as snp_handle, geno_path.open(
            "r", encoding="utf-8"
        ) as geno_handle:
            for snp_line, geno_line in zip(snp_handle, geno_handle, strict=False):
                variant = _parse_snp_row(snp_line)
                genotype_row = geno_line.strip()
                if len(genotype_row) < len(self._sample_rows):
                    raise ValueError(
                        "Invalid .geno row length: "
                        f"expected at least {len(self._sample_rows)}, got {len(genotype_row)}"
                    )
                for sample_index in selected_indices:
                    genotype_code = genotype_row[sample_index]
                    alleles = _decode_eigenstrat_genotype(genotype_code, variant.ref, variant.alt)
                    if alleles is None:
                        continue
                    sample_id = self._sample_rows[sample_index][0]
                    samples[sample_id].add_call(GenotypeCall(variant=variant, alleles=alleles))
                    loaded_rows += 1

        self.last_loaded_rows = loaded_rows
        return samples

    def _load_packed_ancestrymap_genotypes(
        self,
        snp_path: Path,
        geno_path: Path,
        selected_indices: list[int],
        samples: dict[str, SampleData],
    ) -> int:
        loaded_rows = 0
        selected_byte_offsets = [
            (sample_index, sample_index // 4, 6 - 2 * (sample_index % 4))
            for sample_index in selected_indices
        ]

        with snp_path.open("r", encoding="utf-8") as snp_handle, geno_path.open("rb") as geno_handle:
            sample_count, block_size = _read_packed_geno_header(
                geno_handle,
                len(self._sample_rows),
                geno_path,
            )
            if sample_count != len(self._sample_rows):
                raise ValueError(
                    f".geno/.ind sample count mismatch: geno={sample_count}, ind={len(self._sample_rows)}"
                )

            while True:
                snp_line = snp_handle.readline()
                geno_block = geno_handle.read(block_size)
                if not snp_line and not geno_block:
                    break
                if not snp_line or len(geno_block) != block_size:
                    raise ValueError(
                        f".snp/.geno length mismatch while reading packed EIGENSTRAT panel {geno_path}"
                    )

                variant = _parse_snp_row(snp_line)
                for sample_index, byte_index, bit_shift in selected_byte_offsets:
                    packed_code = (geno_block[byte_index] >> bit_shift) & 0b11
                    alleles = _decode_packed_eigenstrat_genotype(
                        packed_code,
                        variant.ref,
                        variant.alt,
                    )
                    if alleles is None:
                        continue
                    sample_id = self._sample_rows[sample_index][0]
                    samples[sample_id].add_call(GenotypeCall(variant=variant, alleles=alleles))
                    loaded_rows += 1

        return loaded_rows

    def _load_eigenstrat_reference_proxy(
        self,
        populations: list[str],
        sample_id: str,
    ) -> SampleData:
        _, snp_path, geno_path = self._eigenstrat_paths()
        selected_indices = [
            sample_index
            for population in populations
            for sample_index in self._population_sample_indices[population]
        ]
        proxy = SampleData(
            sample_id=sample_id,
            population="PANEL",
            genome_build=self._genome_build,
        )

        if _is_packed_geno_file(geno_path):
            self.last_loaded_rows = self._load_packed_reference_proxy(
                snp_path=snp_path,
                geno_path=geno_path,
                selected_indices=selected_indices,
                proxy=proxy,
            )
            return proxy

        loaded_rows = 0
        with snp_path.open("r", encoding="utf-8") as snp_handle, geno_path.open(
            "r", encoding="utf-8"
        ) as geno_handle:
            for snp_line, geno_line in zip(snp_handle, geno_handle, strict=False):
                variant = _parse_snp_row(snp_line)
                genotype_row = geno_line.strip()
                for sample_index in selected_indices:
                    alleles = _decode_eigenstrat_genotype(
                        genotype_row[sample_index],
                        variant.ref,
                        variant.alt,
                    )
                    if alleles is None:
                        continue
                    proxy.add_call(GenotypeCall(variant=variant, alleles=alleles))
                    loaded_rows += 1
                    break

        self.last_loaded_rows = loaded_rows
        return proxy

    def _load_packed_reference_proxy(
        self,
        snp_path: Path,
        geno_path: Path,
        selected_indices: list[int],
        proxy: SampleData,
    ) -> int:
        loaded_rows = 0
        selected_byte_offsets = [
            (sample_index // 4, 6 - 2 * (sample_index % 4)) for sample_index in selected_indices
        ]

        with snp_path.open("r", encoding="utf-8") as snp_handle, geno_path.open("rb") as geno_handle:
            sample_count, block_size = _read_packed_geno_header(
                geno_handle,
                len(self._sample_rows),
                geno_path,
            )
            if sample_count != len(self._sample_rows):
                raise ValueError(
                    f".geno/.ind sample count mismatch: geno={sample_count}, ind={len(self._sample_rows)}"
                )

            while True:
                snp_line = snp_handle.readline()
                geno_block = geno_handle.read(block_size)
                if not snp_line and not geno_block:
                    break
                if not snp_line or len(geno_block) != block_size:
                    raise ValueError(
                        f".snp/.geno length mismatch while reading packed EIGENSTRAT panel {geno_path}"
                    )

                variant = _parse_snp_row(snp_line)
                for byte_index, bit_shift in selected_byte_offsets:
                    packed_code = (geno_block[byte_index] >> bit_shift) & 0b11
                    alleles = _decode_packed_eigenstrat_genotype(
                        packed_code,
                        variant.ref,
                        variant.alt,
                    )
                    if alleles is None:
                        continue
                    proxy.add_call(GenotypeCall(variant=variant, alleles=alleles))
                    loaded_rows += 1
                    break

        return loaded_rows

    def _eigenstrat_paths(self) -> tuple[Path, Path, Path]:
        return _eigenstrat_paths_for(self.panel_path)

    def _export_tsv_panel_with_target(
        self,
        target_sample: SampleData,
        populations: list[str],
        output_prefix: Path,
    ) -> Path:
        samples = self._load_tsv_populations(populations)
        variant_rows: dict[VariantKey, VariantDefinition] = {}
        for sample in samples.values():
            for call in sample.calls.values():
                variant_rows.setdefault(call.variant.key, call.variant)

        target_exact, target_by_position = _build_target_call_indexes(target_sample)
        sample_ids = list(samples)

        ind_path = Path(f"{output_prefix}.ind")
        snp_path = Path(f"{output_prefix}.snp")
        geno_path = Path(f"{output_prefix}.geno")

        with ind_path.open("w", encoding="utf-8", newline="\n") as ind_handle:
            for sample in samples.values():
                ind_handle.write(f"{sample.sample_id} U {sample.population}\n")
            ind_handle.write(f"{target_sample.sample_id} U {target_sample.sample_id}\n")

        with snp_path.open("w", encoding="utf-8", newline="\n") as snp_handle, geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as geno_handle:
            for variant in sorted(
                variant_rows.values(),
                key=lambda item: (_chrom_sort_key(item.key.chrom), item.key.position, item.key.rsid),
            ):
                snp_handle.write(
                    f"{variant.key.rsid}\t{variant.key.chrom}\t0.0\t{variant.key.position}\t"
                    f"{variant.ref}\t{variant.alt}\n"
                )
                row_codes = []
                for sample_id in sample_ids:
                    call = samples[sample_id].calls.get(variant.key)
                    row_codes.append(
                        _encode_eigenstrat_genotype_from_alleles(
                            call.alleles if call is not None else None,
                            variant.ref,
                            variant.alt,
                        )
                    )
                target_code = _encode_target_call_for_variant(
                    variant,
                    target_exact,
                    target_by_position,
                )
                geno_handle.write("".join(row_codes) + target_code + "\n")

        return output_prefix

    def _export_tsv_population_subset(
        self,
        populations: list[str],
        output_prefix: Path,
    ) -> Path:
        samples = self._load_tsv_populations(populations)
        variant_rows: dict[VariantKey, VariantDefinition] = {}
        for sample in samples.values():
            for call in sample.calls.values():
                variant_rows.setdefault(call.variant.key, call.variant)

        sample_ids = list(samples)
        ind_path = Path(f"{output_prefix}.ind")
        snp_path = Path(f"{output_prefix}.snp")
        geno_path = Path(f"{output_prefix}.geno")

        with ind_path.open("w", encoding="utf-8", newline="\n") as ind_handle:
            for sample in samples.values():
                ind_handle.write(f"{sample.sample_id} U {sample.population}\n")

        with snp_path.open("w", encoding="utf-8", newline="\n") as snp_handle, geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as geno_handle:
            for variant in sorted(
                variant_rows.values(),
                key=lambda item: (_chrom_sort_key(item.key.chrom), item.key.position, item.key.rsid),
            ):
                snp_handle.write(
                    f"{variant.key.rsid}\t{variant.key.chrom}\t0.0\t{variant.key.position}\t"
                    f"{variant.ref}\t{variant.alt}\n"
                )
                row_codes = []
                for sample_id in sample_ids:
                    call = samples[sample_id].calls.get(variant.key)
                    row_codes.append(
                        _encode_eigenstrat_genotype_from_alleles(
                            call.alleles if call is not None else None,
                            variant.ref,
                            variant.alt,
                        )
                    )
                geno_handle.write("".join(row_codes) + "\n")

        return output_prefix

    def _export_eigenstrat_panel_with_target(
        self,
        target_sample: SampleData,
        populations: list[str],
        output_prefix: Path,
    ) -> Path:
        ind_path, snp_path, geno_path = self._eigenstrat_paths()
        out_ind_path = Path(f"{output_prefix}.ind")
        out_snp_path = Path(f"{output_prefix}.snp")
        out_geno_path = Path(f"{output_prefix}.geno")
        target_exact, target_by_position = _build_target_call_indexes(target_sample)

        selected_indices = [
            sample_index
            for population in populations
            for sample_index in self._population_sample_indices[population]
        ]
        with out_ind_path.open("w", encoding="utf-8", newline="\n") as out_ind_handle:
            for sample_index in selected_indices:
                sample_id, sex, population = self._sample_rows[sample_index]
                out_ind_handle.write(f"{sample_id} {sex} {population}\n")
            out_ind_handle.write(f"{target_sample.sample_id} U {target_sample.sample_id}\n")

        if _is_packed_geno_file(geno_path):
            self._export_packed_eigenstrat_panel_with_target(
                snp_path=snp_path,
                geno_path=geno_path,
                out_snp_path=out_snp_path,
                out_geno_path=out_geno_path,
                selected_indices=selected_indices,
                target_exact=target_exact,
                target_by_position=target_by_position,
            )
            return output_prefix

        with snp_path.open("r", encoding="utf-8") as in_snp_handle, geno_path.open(
            "r",
            encoding="utf-8",
        ) as in_geno_handle, out_snp_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_snp_handle, out_geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_geno_handle:
            for snp_line, geno_line in zip(in_snp_handle, in_geno_handle, strict=False):
                variant = _parse_snp_row(snp_line)
                genotype_row = geno_line.strip()
                out_snp_handle.write(snp_line.rstrip("\n") + "\n")
                row_codes = [genotype_row[sample_index] for sample_index in selected_indices]
                row_codes.append(
                    _encode_target_call_for_variant(
                        variant,
                        target_exact,
                        target_by_position,
                    )
                )
                out_geno_handle.write("".join(row_codes) + "\n")

        return output_prefix

    def _export_eigenstrat_population_subset(
        self,
        populations: list[str],
        output_prefix: Path,
    ) -> Path:
        ind_path, snp_path, geno_path = self._eigenstrat_paths()
        out_ind_path = Path(f"{output_prefix}.ind")
        out_snp_path = Path(f"{output_prefix}.snp")
        out_geno_path = Path(f"{output_prefix}.geno")

        selected_indices = [
            sample_index
            for population in populations
            for sample_index in self._population_sample_indices[population]
        ]
        with out_ind_path.open("w", encoding="utf-8", newline="\n") as out_ind_handle:
            for sample_index in selected_indices:
                sample_id, sex, population = self._sample_rows[sample_index]
                out_ind_handle.write(f"{sample_id} {sex} {population}\n")

        if _is_packed_geno_file(geno_path):
            self._export_packed_eigenstrat_population_subset(
                snp_path=snp_path,
                geno_path=geno_path,
                out_snp_path=out_snp_path,
                out_geno_path=out_geno_path,
                selected_indices=selected_indices,
            )
            return output_prefix

        with snp_path.open("r", encoding="utf-8") as in_snp_handle, geno_path.open(
            "r",
            encoding="utf-8",
        ) as in_geno_handle, out_snp_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_snp_handle, out_geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_geno_handle:
            for snp_line, geno_line in zip(in_snp_handle, in_geno_handle, strict=False):
                genotype_row = geno_line.strip()
                out_snp_handle.write(snp_line.rstrip("\n") + "\n")
                row_codes = [genotype_row[sample_index] for sample_index in selected_indices]
                out_geno_handle.write("".join(row_codes) + "\n")

        return output_prefix

    def _export_packed_eigenstrat_panel_with_target(
        self,
        snp_path: Path,
        geno_path: Path,
        out_snp_path: Path,
        out_geno_path: Path,
        selected_indices: list[int],
        target_exact: dict[VariantKey, GenotypeCall],
        target_by_position: dict[tuple[str, int], GenotypeCall],
    ) -> None:
        selected_byte_offsets = [
            (sample_index // 4, 6 - 2 * (sample_index % 4)) for sample_index in selected_indices
        ]

        with snp_path.open("r", encoding="utf-8") as in_snp_handle, geno_path.open(
            "rb"
        ) as in_geno_handle, out_snp_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_snp_handle, out_geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_geno_handle:
            sample_count, block_size = _read_packed_geno_header(
                in_geno_handle,
                len(self._sample_rows),
                geno_path,
            )
            if sample_count != len(self._sample_rows):
                raise ValueError(
                    f".geno/.ind sample count mismatch: geno={sample_count}, ind={len(self._sample_rows)}"
                )

            while True:
                snp_line = in_snp_handle.readline()
                geno_block = in_geno_handle.read(block_size)
                if not snp_line and not geno_block:
                    break
                if not snp_line or len(geno_block) != block_size:
                    raise ValueError(
                        f".snp/.geno length mismatch while exporting packed EIGENSTRAT panel {geno_path}"
                    )

                variant = _parse_snp_row(snp_line)
                out_snp_handle.write(snp_line.rstrip("\n") + "\n")
                row_codes = []
                for byte_index, bit_shift in selected_byte_offsets:
                    packed_code = (geno_block[byte_index] >> bit_shift) & 0b11
                    row_codes.append(_packed_code_to_eigenstrat_code(packed_code))
                row_codes.append(
                    _encode_target_call_for_variant(
                        variant,
                        target_exact,
                        target_by_position,
                    )
                )
                out_geno_handle.write("".join(row_codes) + "\n")

    def _export_packed_eigenstrat_population_subset(
        self,
        snp_path: Path,
        geno_path: Path,
        out_snp_path: Path,
        out_geno_path: Path,
        selected_indices: list[int],
    ) -> None:
        selected_byte_offsets = [
            (sample_index // 4, 6 - 2 * (sample_index % 4)) for sample_index in selected_indices
        ]

        with snp_path.open("r", encoding="utf-8") as in_snp_handle, geno_path.open(
            "rb"
        ) as in_geno_handle, out_snp_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_snp_handle, out_geno_path.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as out_geno_handle:
            sample_count, block_size = _read_packed_geno_header(
                in_geno_handle,
                len(self._sample_rows),
                geno_path,
            )
            if sample_count != len(self._sample_rows):
                raise ValueError(
                    f".geno/.ind sample count mismatch: geno={sample_count}, ind={len(self._sample_rows)}"
                )

            while True:
                snp_line = in_snp_handle.readline()
                geno_block = in_geno_handle.read(block_size)
                if not snp_line and not geno_block:
                    break
                if not snp_line or len(geno_block) != block_size:
                    raise ValueError(
                        f".snp/.geno length mismatch while exporting packed EIGENSTRAT panel {geno_path}"
                    )

                out_snp_handle.write(snp_line.rstrip("\n") + "\n")
                row_codes = []
                for byte_index, bit_shift in selected_byte_offsets:
                    packed_code = (geno_block[byte_index] >> bit_shift) & 0b11
                    row_codes.append(_packed_code_to_eigenstrat_code(packed_code))
                out_geno_handle.write("".join(row_codes) + "\n")


def _parse_panel_row(row: str) -> tuple[str, str, VariantDefinition, tuple[str, str]]:
    fields = row.split("\t")
    if len(fields) != 8:
        raise ValueError(f"Invalid panel row: {row!r}")

    population, sample_id, rsid, chrom, position_text, ref, alt, genotype = fields
    if len(genotype) == 1:
        alleles = (genotype.upper(), genotype.upper())
    elif len(genotype) == 2:
        alleles = (genotype[0].upper(), genotype[1].upper())
    else:
        raise ValueError(f"Unsupported panel genotype encoding: {genotype!r}")

    variant = VariantDefinition(
        key=VariantKey(chrom=chrom, position=int(position_text), rsid=rsid),
        ref=ref.upper(),
        alt=alt.upper(),
    )
    return population, sample_id, variant, alleles


def _parse_snp_row(row: str) -> VariantDefinition:
    fields = row.split()
    if len(fields) < 6:
        raise ValueError(f"Invalid .snp row: {row.strip()!r}")

    rsid, chrom, _, position_text, ref, alt = fields[:6]
    return VariantDefinition(
        key=VariantKey(chrom=_normalize_chrom(chrom), position=int(position_text), rsid=rsid),
        ref=ref.upper(),
        alt=alt.upper(),
    )


def _decode_eigenstrat_genotype(
    genotype_code: str,
    ref: str,
    alt: str,
) -> tuple[str, str] | None:
    if genotype_code == "0":
        return (ref, ref)
    if genotype_code == "1":
        return (ref, alt)
    if genotype_code == "2":
        return (alt, alt)
    if genotype_code == "9":
        return None
    raise ValueError(f"Unsupported EIGENSTRAT genotype code: {genotype_code!r}")


def _decode_packed_eigenstrat_genotype(
    genotype_code: int,
    ref: str,
    alt: str,
) -> tuple[str, str] | None:
    if genotype_code == 0:
        return (alt, alt)
    if genotype_code == 1:
        return (ref, alt)
    if genotype_code == 2:
        return (ref, ref)
    if genotype_code == 3:
        return None
    raise ValueError(f"Unsupported PACKEDANCESTRYMAP genotype code: {genotype_code!r}")


def _packed_code_to_eigenstrat_code(genotype_code: int) -> str:
    if genotype_code == 0:
        return "2"
    if genotype_code == 1:
        return "1"
    if genotype_code == 2:
        return "0"
    if genotype_code == 3:
        return "9"
    raise ValueError(f"Unsupported PACKEDANCESTRYMAP genotype code: {genotype_code!r}")


def _normalize_chrom(chrom: str) -> str:
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


def _eigenstrat_paths_for(panel_path: Path) -> tuple[Path, Path, Path]:
    panel_text = str(panel_path)
    lower_text = panel_text.lower()
    for suffix in (".ind", ".snp", ".geno"):
        if lower_text.endswith(suffix):
            prefix_text = panel_text[: -len(suffix)]
            break
    else:
        prefix_text = panel_text
    prefix = Path(prefix_text)
    return (
        Path(f"{prefix}.ind"),
        Path(f"{prefix}.snp"),
        Path(f"{prefix}.geno"),
    )


def _is_packed_geno_file(geno_path: Path) -> bool:
    with geno_path.open("rb") as handle:
        magic = handle.read(5)
    return magic.startswith(PACKED_ANCESTRYMAP_HEADER_PREFIX) or magic.startswith(
        TGENO_HEADER_PREFIX
    )


def _read_packed_geno_header(
    geno_handle,
    sample_count: int,
    geno_path: Path,
) -> tuple[int, int]:
    block_size = max(48, (sample_count + 3) // 4)
    header_block = geno_handle.read(block_size)
    header_text = header_block.split(b"\x00", 1)[0].decode("ascii", errors="strict")
    header_fields = header_text.split()
    if not header_fields or header_fields[0] != "GENO":
        raise ValueError(f"Unsupported binary .geno header in {geno_path}: {header_text!r}")
    return int(header_fields[1]), block_size


def _build_target_call_indexes(
    target_sample: SampleData,
) -> tuple[dict[VariantKey, GenotypeCall], dict[tuple[str, int], GenotypeCall]]:
    exact_calls = dict(target_sample.calls)
    position_calls: dict[tuple[str, int], GenotypeCall] = {}
    ambiguous_positions = set()
    for call in target_sample.calls.values():
        position_key = (call.variant.key.chrom, call.variant.key.position)
        if position_key in ambiguous_positions:
            continue
        if position_key in position_calls and position_calls[position_key].variant.key != call.variant.key:
            del position_calls[position_key]
            ambiguous_positions.add(position_key)
            continue
        position_calls[position_key] = call
    return exact_calls, position_calls


def _encode_target_call_for_variant(
    panel_variant: VariantDefinition,
    target_exact: dict[VariantKey, GenotypeCall],
    target_by_position: dict[tuple[str, int], GenotypeCall],
) -> str:
    call = target_exact.get(panel_variant.key)
    if call is None:
        call = target_by_position.get((panel_variant.key.chrom, panel_variant.key.position))
    if call is None or call.is_missing:
        return "9"
    return _encode_eigenstrat_genotype_from_alleles(call.alleles, panel_variant.ref, panel_variant.alt)


def _encode_eigenstrat_genotype_from_alleles(
    alleles: tuple[str, str] | None,
    ref: str,
    alt: str,
) -> str:
    if alleles is None:
        return "9"
    normalized = tuple(allele.upper() for allele in alleles)
    panel_alleles = {ref.upper(), alt.upper()}
    if set(normalized).issubset(panel_alleles):
        mapped = normalized
    else:
        flipped = tuple(COMPLEMENT.get(allele, allele) for allele in normalized)
        if not set(flipped).issubset(panel_alleles):
            return "9"
        mapped = flipped

    alt_count = sum(1 for allele in mapped if allele == alt.upper())
    if alt_count == 0:
        return "0"
    if alt_count == 1:
        return "1"
    if alt_count == 2:
        return "2"
    return "9"


def _chrom_sort_key(chrom: str) -> tuple[int, str]:
    normalized = _normalize_chrom(chrom)
    if normalized.isdigit():
        return int(normalized), ""
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return order.get(normalized.upper(), 99), normalized
