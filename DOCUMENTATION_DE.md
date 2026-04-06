# AdmixtureToolV1 Dokumentation

AdmixtureToolV1 ist eine lokale Python/PySide6-GUI fuer explorative Admixture-Analysen mit
AADR-Referenzpanels und einem `qpAdm`-Runner. Das Projekt importiert Zielgenotypen, gleicht
SNPs gegen ein Referenzpanel ab, fuehrt QC-Pruefungen aus und zeigt Modellgewichte,
Standardfehler, Matching-Statistiken und Logs in der Oberflaeche an.

## Funktionen

- Desktop-GUI mit PySide6
- Import von Target-Dateien im 23andMe-Textformat und VCF
- Laden von AADR-Panels aus TSV oder EIGENSTRAT (`.ind/.snp/.geno`, auch PACKEDANCESTRYMAP)
- Auswahl von Source- und Outgroup-Populationen aus dem Panel
- XML-basierte Preset-Konfigurationen fuer German Ancient, Modern West Euro und ein modernes `HO`-Preset fuer westdeutsche Vergleiche
- Source-Rotation kann pro XML-Konfiguration aktiviert werden
- SNP-Matching inklusive Strand-Flip-Erkennung und Mismatch-Zaehlern
- QC fuer SNP-Ueberlappung und `qpAdm`-Resultate
- Konfigurierbarer `qpAdm`-Subprozess mit `f2`-Cache-Modus
- GUI-Logging nach `logs/admixture_gui.log`
- Test-Suite mit Importer-, Matching-, Runner-, QC-, Cache-, Panel- und GUI-Smoke-Tests

## Projektstruktur

```text
.
|-- main.py                         # Startpunkt der GUI
|-- pyproject.toml                  # Paketmetadaten und pytest-Konfiguration
|-- admixture_tool/
|   |-- importers.py                # 23andMe- und VCF-Parser
|   |-- panel_store.py              # AADR/Referenzpanel-Loader
|   |-- matching.py                 # SNP-Abgleich und Match-QC
|   |-- qc.py                       # qpAdm-QC und QC-Kombination
|   |-- runner.py                   # Subprozess-Runner fuer qpAdm
|   |-- service.py                  # Orchestrierung des Analysejobs
|   |-- cache.py                    # Dateibasierter Cache
|   |-- models.py                   # Datenmodelle
|   `-- gui/
|       |-- app.py                  # QApplication-Setup
|       |-- main_window.py          # Hauptfenster und Worker-Threads
|       |-- logging_setup.py        # GUI-Logging
|       `-- mock_qpadm.py           # Lokaler Mock-Runner fuer Demo/Tests
`-- tests/                          # Automatisierte Tests und Fixtures
```

## Voraussetzungen

- Python 3.10 oder neuer
- Windows/Linux/macOS mit einer funktionierenden Python-Installation
- Optional fuer echte Analysen: eine `qpAdm`-Installation bzw. ein Wrapper-Skript, das JSON ausgibt

Die Python-Abhaengigkeit ist in `pyproject.toml` definiert:

```bash
python -m pip install -e .
```

Falls du die Tests ausfuehren willst:

```bash
python -m pip install pytest
```

## GUI starten

Im Projektordner:

```bash
python main.py
```

Danach in der GUI:

1. Target-Datei auswaehlen (`.txt` von 23andMe oder `.vcf`)
2. AADR-Panel auswaehlen (`.tsv`, `.ind`, `.snp` oder `.geno`)
3. Erwarteten Genome Build setzen, z. B. `GRCh37`
4. Panel-Populationen laden
5. Source- und Outgroup-Populationen markieren oder rechts eine XML-Konfiguration anklicken
6. Im Runner-Block `Rscript.exe` und `qpAdm R-Skript` pruefen oder `R automatisch suchen` klicken
7. `Run qpAdm` starten und QC/Weights in der GUI ansehen

## Population-Konfigurationen

Die rechte Konfigurationsliste wird direkt per Klick angewendet und aus
`admixture_tool/gui/population_configurations.xml` geladen. Dort sind aktuell
`German Ancient`, `Modern West Euro` und `Modern West German HO` hinterlegt,
inklusive Source-Populationen, Outgroups, optionalen Rotationsgruppen und dem
`rotateSources`-Flag. Fuer moderne-only Vergleiche ist das `HO`-Panel meist
sinnvoller als `1240k`, weil dort deutlich mehr aktuelle Referenzpopulationen
vorliegen.

## qpAdm-Runner

Die GUI startet den Runner als Subprozess im jeweiligen Run-Verzeichnis. Vor dem Start wird dort
eine `qpadm_request.json` mit Target, Sources, Outgroups, Variantenzahl und `f2_cache_mode`
geschrieben.

In der GUI werden dafuer standardmaessig zwei Pfade getrennt gesetzt:

- `Rscript.exe`: der R-Interpreter aus deiner lokalen R-Installation
- `qpAdm R-Skript`: das Wrapper-Skript `admixture_tool/r_scripts/run_admixtools2_qpadm.R`

Der Button `R automatisch suchen` versucht `Rscript.exe` unter `C:/Program Files/R` zu finden
und setzt das Projekt-Wrapper-Skript automatisch. Die Statuszeile zeigt danach direkt
`R gefunden/fehlt`, `Skript gefunden/fehlt` und ob der finale Befehl startklar ist.

Fuer Sonderfaelle gibt es einen einklappbaren Expert-Modus, in dem der rohe qpAdm-Command
weiterhin manuell editiert werden kann. `Use Mock Runner` schaltet diesen Expert-Modus mit dem
internen Demo-Runner ein.

Der Runner muss am Ende eine JSON-Zeile auf `stdout` ausgeben, z. B.:

```json
{
  "target": "TARGET",
  "sources": ["Germany_EN_LBK.AG", "Russia_Samara_EBA_Yamnaya.AG"],
  "outgroups": ["Mbuti.DG", "Han.DG"],
  "p_value": 0.42,
  "rank": 1,
  "snp_count": 12345,
  "weights": {
    "Germany_EN_LBK.AG": 0.55,
    "Russia_Samara_EBA_Yamnaya.AG": 0.45
  },
  "stderr": {
    "Germany_EN_LBK.AG": 0.04,
    "Russia_Samara_EBA_Yamnaya.AG": 0.04
  }
}
```

Wenn kein eigener Runner eingetragen ist, nutzt die GUI standardmaessig den Mock:

```bash
python -m admixture_tool.gui.mock_qpadm
```

## Unterstuetzte Datenformate

### Target: 23andMe TXT

- Erwartet 4 Spalten pro Datenzeile: `rsid chrom position genotype`
- Header-Kommentare koennen den Build enthalten, z. B. `# genome_build=GRCh37`
- Fehlende Genotypen `--` oder `00` werden uebersprungen
- Nur A/C/G/T-Allele werden uebernommen

### Target: VCF

- Benoetigt einen `#CHROM`-Header und mindestens eine Sample-Spalte
- Biallelische SNPs mit `GT` werden importiert
- Multiallelische Varianten, Indels und Missing Calls werden uebersprungen
- `##reference=` wird als Genome-Build verwendet
- Fuer variant-only VCFs gibt es in der GUI eine optionale Hom-Ref-Ergaenzung:
  fehlende Panel-SNPs werden als `0/0` mit Panel-REF imputiert. WARN: Nur nutzen,
  wenn das VCF wirklich variant-only ist und Build/REF sicher zum Panel passen.

### Panel: TSV

- Tab-separierte Zeilen mit 8 Feldern:
  `population, sample_id, rsid, chrom, position, ref, alt, genotype`
- Optionaler Header `# genome_build=GRCh37`

### Panel: EIGENSTRAT/AADR

- Erwartet zusammengehoerige `.ind`, `.snp` und `.geno`-Dateien mit gleichem Prefix
- Populationen werden aus `.ind` indexiert
- Das Panel wird als `GRCh37` behandelt

## QC-Regeln

### SNP-Matching

- Mindestanzahl gematchter SNPs: `100`
- Mindest-Overlap gegen das Referenzpanel: `0.01` in der GUI-Servicekonfiguration
- Zu viele Allel-Mismatches fuehren zu `FAIL`

### qpAdm-QC

- Mindestanzahl SNPs: `500`
- Mindest-p-Wert: `0.05`
- Erwarteter Rank: `len(sources) - 1`
- Target darf nicht in den Sources vorkommen
- Sources und Outgroups duerfen sich nicht ueberlappen
- Weights muessen in `[0, 1]` liegen
- Grosse Standardfehler erzeugen `WARN` bzw. bei anderen harten Fehlern `FAIL`

## Tests

```bash
python -m pytest
```

Die Testdaten liegen unter `tests/fixtures/`.

## Logs und Fehlersuche

- GUI-Logdatei: `logs/admixture_gui.log`
- Fehler aus Worker-Threads werden in der GUI angezeigt und zusaetzlich geloggt
- Bei Genome-Build-Abweichungen bricht der Import mit einer klaren Fehlermeldung ab

## Entwicklungsstand

Das Projekt stellt bereits einen lokalen Analyse-Workflow, einen Mock-Runner und eine
automatisierte Testbasis bereit. Fuer produktive `qpAdm`-Runs muss der externe Runner passend
angebunden werden, sodass er das erwartete JSON-Resultat liefert.
