# d2mz — Bruker .d → mzML/mzXML batch converter

[![tests](https://github.com/stephanegreff/d2mz/actions/workflows/tests.yml/badge.svg)](https://github.com/stephanegreff/d2mz/actions/workflows/tests.yml)

Pure-Python (standard library only) batch converter for **Bruker micrOTOF-Q series
`.d` folders** (BAF format), with **lock-mass mass recalibration** and
**precursor re-phasing**: each precursor m/z declared in the MS2
spectra is re-aligned on the
recalibrated MS1 apex it was isolated from.

No dependency, no proprietary Bruker library, no MSConvert export: the BAF
format is decoded directly (index `.baf_idx`, calibration `.baf_xtr`, peak list
`.baf` maxima blocks, `analysis.sqlite` metadata), so MS1 spectra and MS2
precursors are consistent ("phased") in the converted files.

## Why: the precursor phasing problem

In DDA, the precursor m/z written by the instrument is the **quadrupole
isolation setpoint** (the centre of the isolation window, whatever width you set in the method), not a measurement. On Bruker qTOFs the
exported value is the un-recalibrated window centre — the accurate value is not
even stored in the vendor metadata (ProteoWizard issue #483; Defossez et al.
2023, *Mass Spectrometry Reviews*). d2mz therefore recalibrates every scan on
lock masses and re-phases each precursor onto the recalibrated MS1 apex.

## Features

- **Batch**: converts every `*.d` folder under the input path
- **Lock-mass recalibration**: per-scan ppm error on reference peaks →
  quadratic drift model vs RT (2nd-order polynomial — the same order
  Bruker uses to schematize mass deviations, largest at low masses
  where TOF m/z scales with the square of the flight time) → applied
  to MS1 *and* MS2 (report: ppm RMS
  before/after)
- **Precursor re-phasing**: for each MS2, the declared precursor m/z
  (Bruker `Steps.Mass`) is replaced by the apex of the closest recalibrated
  MS1 peak; a TSV table reports scan, declared vs corrected m/z, delta ppm,
  matched MS1 intensity
- **Outputs**: `indexedmzML` 1.1.0 and/or `mzXML` 3.2, 32- or 64-bit
  binary arrays, optional zlib compression, Bruker centroid data only
- **UV, chromatographic method & retention standards, all inside the
  mzML**: no wavelength is hardcoded — d2mz records the **acquired UV
  channels of each `.d`** (by default the analytical channel, i.e. the
  first acquired wavelength above 250 nm, e.g. 280 nm) as mzML
  `<chromatogram>` elements, together with the other acquired traces
  (second UV channel, lamp and column-oven temperatures, pump pressure,
  MS base peak); `--uv-trace NM` (repeatable) requests specific
  wavelengths extracted from the DAD cube. MS-only software ignores
  these; the mzXML output stays free of them. The **full wavelength
  spectrum is kept only at the chromatographic apexes**, as
  human-readable mzML run-level userParams (`d2mz:uv_spectrum`): the mzML
  is self-contained, and the heavy `.d` folders never need to be
  archived or shared. **Retention-index standards attach the same way,
  automatically**: when `parabens` runs (`.d` whose name contains
  "parabens") sit in the folder, d2mz measures the standard series
  (GallAc, pHOHAc, Me/Et/Pr/Bu/Pe/Hex/HepParaben — RI slots 600 to 1400;
  RI = 100 × carbons of the p-hydroxybenzoate series, GallAc pinned at
  600 because it elutes before pHOHAc) and pools **all parabens runs of
  the folder, both polarities merged, into a single anchor set**
  (retention does not depend on polarity: same column, same gradient) —
  RT = mean across runs, the reported m/z/ion comes from the run
  closest to the mean, and the userParam value embeds the raw
  per-run measurements with their EICs so any anchor can be re-plotted
  from the mzML alone. Every mzML of the batch receives this one set.
  Manual `--parabene name=rt` entries add anchors, or override a
  measured one of the same name. All of it lives in the
  mzML only; `report.json` carries processing statistics, never
  measurement data.
- **Reports**: JSON processing report + `<sample>.precursors.tsv`
- **Zero dependency**: Python ≥ 3.8, standard library only
- **Continuous integration**: syntax check, `--help`/`--version` and the
  full synthetic test suite run automatically on every push (GitHub
  Actions, Python 3.12 / 3.13, Ubuntu + Windows), plus end-to-end
  validation on real acquisitions (100+ Bruker `.d` folders, including
  12 parabens runs, converted in production without warnings)

## Point-and-click usage

Two click-button options, no command line:

- **`d2mz_gui.exe`** (Windows, from the [releases](https://github.com/stephanegreff/d2mz/releases)):
  standalone executable, double-click, no console, **no Python
  required**. Pick the folder containing your `.d` acquisitions, press
  *Convert*; polarity detection and lock-mass recalibration are fully
  automatic (built-in Bruker sodium formate/acetate cluster series,
  positive and negative).
- **`d2mz.bat`** (Windows, from the source repository): double-click it.
  Same small window, but requires Python 3.8+ installed.

### Windows executables (no Python at all)

Every release (tagged `vYYYY-MM-DD_xx`) carries two standalone
executables:

- **`d2mz.exe`** — console: drag one or several folders (or `.zip`
  archives, or a single `.d`) onto it, exactly like `d2mz_drop.bat`;
  the console pauses at the end of the run (and on errors) so the
  report stays readable.
- **`d2mz_gui.exe`** — graphical interface, double-click, no console.

`d2mz.exe --version` prints the embedded release tag.

The GUI is plain `tkinter` (standard library, file `d2mz_gui.pyw`);
it just drives the same `d2mz.main()` as the command line.

## Usage

```bash
# convert every .d under one or several folders (batch).
# Nothing to set: polarity is detected per file, and the lock-mass
# recalibration uses the built-in sodium formate/acetate cluster series
# of the standard Bruker calibrant.
python3 d2mz.py /path/to/runs /path/to/other_runs --format both --precision 32

# single .d, 64-bit mzML only (precursor re-phasing is automatic)
python3 d2mz.py /path/to/runs/Sample.d --format mzml --precision 64

# which version is this script?
python3 d2mz.py --version
```

Each input folder receives its own `d2mz_output_<source-name>/` folder,
mirroring the Zenodo-ready archive layout:

```
<input folder>/
└── d2mz_output_<source-name>/
    ├── analyses/                  # every mzML / mzXML, FLAT
    └── annexes/
        ├── TSV/                   # one precursor table per analysis
        ├── report_<source-name>.json   # per-series processing report
        └── CITATION.cff / .bib / .txt
```

| Option | Default | Description |
|---|---|---|
| `--out` | `d2mz_output` | output folder created inside each input folder (or absolute path) |
| `--format` | `both` | `mzml` / `mzxml` / `both` |
| `--precision` | `32` | binary array float precision (32/64) |
| `--no-compress` | off | disable zlib compression |
| `--gzip` | off | write .mzML/.mzXML files gzipped (lossless) |
| `--gzip-both` | off | with `--gzip`, ALSO write uncompressed copies of the mzML files (one run gives gz archival + plain files for GNPS2) |
| `--uv-trace` | first acquired channel above 250 nm | wavelength (nm) of an additional UV chromatographic trace (repeatable), extracted from the DAD cube |
| `--parabene` | — | retention-time standard, repeatable, e.g. `--parabene C4=12.34` (minutes); stored as mzML userParams + report. Automatic when a `parabens` run is in the folder (measured anchors) |
| `--no-prec-correct` | off | disable precursor re-phasing |
| `--prec-window` | `0.5` | precursor search window half-width (Da) — the isolation window, a physical bound |
| `--polarity` | `auto` | `auto` (detected per file) / `positive` / `negative` |
| `--report` | — | JSON processing report path |
| `--probe FOLDER.d` | — | diagnostic: dump the calibration records found in this .d folder and exit (no conversion) |

## Outputs per `.d` (inside `<input>/d2mz_output_<source-name>/`)

- `analyses/<sample>.mzML` — indexedmzML 1.1.0 (little-endian arrays,
  valid for MZmine, GNPS, MS-DIAL, pyteomics, pymzML…)
- `analyses/<sample>.mzXML` — mzXML 3.2 (network byte order, as per spec)
- `annexes/TSV/<sample>.precursors.tsv` — precursor re-phasing table
  (declared vs corrected m/z, delta ppm, MS1 intensity)
- `annexes/report_<source-name>.json` — per-series processing report
  incl. lock-mass calibration RMS (before/after); an extra copy can be
  written with `--report`
- `annexes/CITATION.cff` / `.bib` / `.txt` — how to cite d2mz

## Post-run hook: convert automatically on the acquisition PC

`d2mz_postrun.vb` is a small **Bruker DataAnalysis script (Visual Basic
.NET)** to save in your acquisition method: at the end of each run it
launches the standalone `d2mz.exe` on the just-written `.d` folder — no
export, no DataAnalysis session, no Python installation.

1. put `d2mz.exe` at a fixed location (e.g. `C:\d2mz\d2mz.exe`) and set
   the `D2MZ_EXE` constant at the top of the script accordingly;
2. in DataAnalysis, open the script editor, paste the script, save it in
   the acquisition method (menus differ slightly between DA 4.x and 5.x);
3. check the two lines marked `--- CHECK` (the analysis-path property
   name) against the *DataAnalysis Script Reference Manual* of your
   version — the candidates are already in the script.

The converted files land in `<run folder>\d2mz_output\` as usual.

## Data embedded in the mzML (self-describing format)

Besides the MS spectra, each mzML written by d2mz carries the non-MS
information of the run, split between run-level userParams (the
"header") and the chromatogram list (the "body") — in plain text that
any tool ignores and any reader can extract. No dedicated software is
needed — the format is self-describing:

- **Chromatographic method (header)** — run-level `<userParam>` elements
  in the `<run>` header: `d2mz:lc_column` (column description read from
  the HyStar method's `<ColumnInfo>`, stamped when it carries a
  description), `d2mz:lc_solvents`, `d2mz:lc_flow`, `d2mz:lc_gradient`,
  `d2mz:lc_column_oven`, plus the conversion record itself.
- **UV traces (body)** — `<chromatogramList>`: one `<chromatogram>`
  per acquired trace — the analytical UV channel (first acquired
  wavelength above 250 nm, e.g. `280 nm`), the other UV channel, lamp
  and column-oven temperatures, pump pressure, MS base peak, gradient
  (%B) — each with a `<userParam name="wavelength">` label when the
  wavelength is known, a time array (seconds, `MS:1000595`) and an
  intensity array (`MS:1000515`), same precision and zlib compression
  as the spectra. Intensities are **raw** (as acquired); retention
  times are those of the acquisition's scan table (no offset applied).
- **UV spectra at chromatographic apexes (header)** — one run-level
  `<userParam name="d2mz:uv_spectrum">` per apex, value readable in any
  text editor:
  `trace=280 nm; rt=3.5000 min; data=wl:intensity,wl:intensity,…`
  wavelengths in nm, intensities raw, sorted by wavelength. The full
  spectrum is kept only at the apexes (no per-scan bloat).
- **Retention-time standards (header)** — either measured automatically
  from the `parabens` runs of the folder, or given with `--parabene`:
  one `<userParam name="d2mz:retention_standard:NAME" value="…"/>` per
  standard. All parabens runs of the folder (both polarities) are
  pooled into one anchor set; the value of a measured anchor reads
  `rt 3.0000 min; ri 1100; mz 193.0873 ([M-H]-); source mean of Parabens_NEG_29042.d, Parabens_POS_29045.d | raw: Parabens_NEG_29042.d rt 3.0083 min mz 193.0871 ([M-H]-) eic=(…); …`
  (RI = 100 × carbons of the p-hydroxybenzoate series, GallAc pinned at
  600 — it elutes before pHOHAc; manual entries carry `rt X.XXXX min`
  only and win over a measured anchor of the same name).

The mzML is the only carrier of these data; `report.json` contains
processing statistics only (calibration RMS, scan counts, trace point
counts), never measurement data.

Nothing else is embedded; the mzXML output carries none of it
(its schema has no room for it).

## Method (for a manuscript)

1. **Decode**: BAF index/calibration/peak blocks + `analysis.sqlite`
   (RT, precursor `Steps.Mass`, collision energy `PerSpectrumVariables`).
2. **Recalibrate**: for each MS1 scan, the most intense peak within
   tolerance of each lock mass gives a ppm error; the per-scan median is
   deviation from the expected mass regressed against RT with a
   2nd-order polynomial (Bruker schematizes mass deviations this way,
   most visible at low masses); the model removes the drift from all
   spectra of the run (same correction applied to MS2 product ions).
3. **Re-phase precursors**: each precursor m/z declared in the MS2
   spectra is matched against the peaks of the last preceding
   recalibrated MS1 scan; the apex inside the isolation window
   (+-0.5 Da) replaces the declared value — the most intense MS1 apex
   wins, automatically, and the correction is reported. This makes DDA
   precursor lists consistent with the (recalibrated) MS1 trace — a
   prerequisite for unambiguous annotation of positional isomers.

## Tests

```bash
python3 test_synthetic.py
```

Builds a synthetic `.d` (known calibration, injected quadratic drift —
+3 ppm linear component + 0.8 ppm curvature, declared precursors
offset by 7 ppm), runs the full conversion and asserts: recalibration
residual < 2 ppm (Bruker's own mass-accuracy guarantee), precursor
error < 0.2 ppm, valid mzML/mzXML round-trip. The same tests run
automatically via GitHub Actions (`.github/workflows/tests.yml`) on
Python 3.12 / 3.13 (Ubuntu + Windows) at each push and pull request.
Beyond the
synthetic harness, every release is validated end to end on real
Bruker acquisitions (100+ `.d` folders including 12 parabens runs;
production reports show median ppm residuals below 0.2).

## Repo layout (GitHub)

```
d2mz/
├── .github/workflows/tests.yml
├── .gitignore            (__pycache__/, *.pyc, build/, dist/, d2mz_output_*/)
├── AUTHORS
├── CHANGELOG.md
├── CITATION.cff
├── GITHUB_PAGE.md        (GitHub Pages content)
├── LICENSE               (PolyForm-Noncommercial-1.0.0)
├── README.md
├── codemeta.json
├── docs/                 (explanatory notice, one PDF per release)
├── d2mz.py
├── d2mz.bat / d2mz_drop.bat    (double-click / drag-and-drop launchers)
├── d2mz_gui.pyw          (tkinter front-end, driven by d2mz.bat)
├── d2mz_postrun.vb       (DataAnalysis post-run hook)
├── test_synthetic.py
└── test_segment_cal.py
```

## Credits & licence

BAF reverse engineering derived from the public work of **H3Jones
(bruker-baf)**, itself derived from the R package **rtms**
(N. Twarog), and from the **baf2sql / kbaf2mzml** knowledge (bjonnh).
Precursor re-phasing inspired by lock-mass-based precursor correction
strategies used in plant metabolomics
([mzxml-precursor-corrector](https://github.com/elnurgar/mzxml-precursor-corrector) by E. Garayev).

**Authorship**: the d2mz code was written by **Vibe** (AI coding agent
powered by GLM, developed by Mistral AI) at the request of, and under the
scientific direction of, Stéphane GREFF (IMBE, Aix-Marseille Université).
The same statement is embedded in the `CITATION.cff` / `.bib` / `.txt`
files generated in every `reports/` folder.

**Transparency**: d2mz was developed through an interactive collaboration
between Stéphane GREFF (IMBE, Marseille) and Vibe, across successive versions
since November 2026, each version being validated by automated tests before
release. The explanatory notice (`docs/d2mz_explication_2026-12-16h.pdf`) was likewise
written by Vibe from the source code of each version.

**Funding**: This work was developed within the BeeMed project, funded by the French National Research Programme for Environmental and Occupational Health (PNR EST) of ANSES (project 22-EST-063).

PolyForm Noncommercial 1.0.0 licence — see `LICENSE`. Everyone may use, modify and redistribute the code freely for any **noncommercial** purpose; charitable, educational and public research organizations are expressly covered regardless of funding. **Commercial use (e.g. integration into a paid module) requires prior written permission from the author.**
