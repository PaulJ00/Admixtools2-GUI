# AdmixtureToolV1

AdmixtureToolV1 is a local Python/PySide6 desktop application for exploratory admixture
analysis with AADR/reference panels and qpAdm-based model evaluation.

It imports target genotypes, matches SNPs against a reference panel, runs quality checks,
and displays qpAdm weights, standard errors, overlap statistics, and execution logs in one
GUI workflow.

## Features

- Import target genotypes from 23andMe TXT or VCF files
- Load reference panels from TSV or EIGENSTRAT/AADR files
- Select source and outgroup populations manually or via XML presets
- Includes a modern-only `HO` preset for west German comparison models
- Detect strand flips and allele mismatches during SNP matching
- Run qpAdm through a configurable subprocess runner or the built-in mock runner
- Inspect QC status, model weights, standard errors, SNP counts, and logs in the GUI
- Run automated tests for importers, panel loading, matching, QC, runner, and GUI smoke checks

## VCF Notes

- Optional variant-only VCF hom-ref fill only imputes missing panel SNPs as `0/0` on
  chromosomes observed in the target VCF.
- Explicit VCF missing calls (`./.`) stay missing and are not overwritten to `0/0`.
- The GUI logs and QC metrics expose `vcf_hom_ref_filled_count`,
  `vcf_explicit_missing_retained_count`, and `vcf_uncovered_chrom_skipped_count`.
- `qpAdm allsnps=TRUE` is exposed as an optional checkbox, but the default stays `FALSE`
  because `allsnps=TRUE` can strongly depress p-values for sparse or ascertainment-biased
  targets.

## Quick Start

Requirements:

- Python 3.10+
- Optional for real qpAdm runs: a local R/admixtools2 setup plus a qpAdm wrapper script

Install and start the GUI:

```bash
python -m pip install -e .
python main.py
```

Run tests:

```bash
python -m pip install pytest
python -m pytest
```

## GitHub Release Build

Publishing a GitHub release triggers `.github/workflows/release-windows-exe.yml`.
The workflow builds a Windows bundle with PyInstaller and attaches
`Admixtools2-GUI-windows-x64.zip` to the release so the packaged `.exe` can be downloaded.

## Basic Workflow

1. Load a target genotype file (`.txt` or `.vcf`)
2. Load an AADR/reference panel (`.tsv`, `.ind`, `.snp`, or `.geno`)
3. Set the expected genome build, for example `GRCh37`
4. Load panel populations and choose sources/outgroups or click a preset configuration
5. Configure `Rscript.exe` and the qpAdm R wrapper, or enable the mock runner for demos
6. Run qpAdm and review the result table, QC messages, and logs

## Repository Layout

- `main.py` - GUI entry point
- `admixture_tool/` - import, matching, QC, runner, service, cache, and GUI code
- `admixture_tool/r_scripts/run_admixtools2_qpadm.R` - qpAdm wrapper script
- `admixture_tool/gui/population_configurations.xml` - preset population models
- `tests/` - automated tests and fixtures
- `logs/admixture_gui.log` - GUI log output

## Documentation

The previous detailed German README was moved to [DOCUMENTATION_DE.md](DOCUMENTATION_DE.md).
