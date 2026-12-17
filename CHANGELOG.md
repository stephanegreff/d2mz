# Changelog

Versions are dated `YYYY-MM-DD_xx`. The version embedded in `d2mz.py`
(`__version__`) always matches the git tag of the release.

## 2026-12-16h
- **Column description in the mzML**: the `<ColumnInfo>` field of the
  HyStar method (empty on our acquisitions, part of the method schema)
  is now read and stamped as `d2mz:lc_column` in every converted file
  when it carries a description - so the retention anchors travel with
  their full chromatographic context, column included. Empty field =
  no userParam, no behaviour change.

## 2026-12-16g
- **No-MS2-without-collision-energy invariant** (GNPS2 msmschooser
  silently drops a whole mzML file if a single MS2 scan lacks a
  collision energy cvParam). New `infer_missing_collision_energies`
  pass runs at the head of the mzML/mzXML writers (idempotent):
  a scan whose CE was never recorded by the BAF inherits the CE of
  its sweep context (same precursor, consecutive scans, 5-window
  scheme, signed-CE aware), stamped `d2mz:ce_inferred="sweep-context"`.
  A group with no sibling carrying a CE is never invented. A loud
  final guard lists any scan still lacking a CE with the explicit
  msmschooser warning.

## 2026-12-16f
- **LONG-PATH WARNING** guard (Windows MAX_PATH 260): a .d folder
  whose absolute path exceeds ~230 characters breaks silently
  (analysis.baf reported absent while intact). Loud warning with
  the fix proposal before conversion starts.

## 2026-12-16e
- A 0-byte or non-SQLite `analysis.sqlite` cache (aborted baf2sql
  generation) is now treated as ABSENT: the plausibility check
  prevents "convertible" verdicts that then fall back to a missing
  analysis.baf_idx (real case: Raw_Standards_flavonoids_level_1).

## 2026-12-16c
- `find_d_folders` reports WHAT an ignored .d folder is missing
  (diagnostic instead of silent skip).

## 2026-12-16b
- Bruker stores per-scan collision energies SIGNED (negative in
  negative polarity): sweep-context sequencing now handles signed
  CE correctly.

## 2026-12-16a
- indexedmzML schema compliance: spectrum/@index is the 0-based
  position, spectrumRef/idRef use real ids, indexListOffset and
  offsets are BYTE positions, file written in binary mode.

## 2026-12-15a
- Paraben retention-standard anchors harmonized with
  standards_bank_builder: NEG runs converted first, consensus
  steering (re-election of an anchor >30 s from the multi-run
  consensus when a co-eluting shape-valid cluster exists), and a
  consolidated `retention_standards.summary` block in the report.

## 2026-12-14c
- UV apex detection uses a MAD noise floor (median + 8 x MAD)
  instead of %-of-max: one giant un-saturated peak no longer
  starves the co-elution guard; the "<3 UV apexes = guard OFF"
  safety net is now actually enforced.

## 2026-12-14b
- Adaptive cluster-break threshold for anchor XICs:
  `PARABEN_GAP_FACTOR` (1.5), tolerance = max(2.0 s, 1.5 x the
  median MS1 interval of the run). Folders acquired at half the
  scan rate (2.02 s cycles) no longer lose every anchor.

## 2026-12-14a
- A multi-run anchor is ALWAYS kept (RT = mean over runs, console
  note if spread > 15 s); the previous 15 s inter-run spread
  threshold could silently delete a valid RI anchor.

## 2026-12-12_ct / _de
- Anchor hardening: an anchor is a CHROMATOGRAPHIC PEAK or nothing
  (shape test, >= 3 consecutive scans); solvent-front ions can no
  longer be elected. The 2018 inverted-gain DAD defect is
  sign-corrected at the chromatogram level before apex detection
  (bank lineage, `d2mz:trace_uv_defectueuse`).


## 2026-12-09_cq
- New `--gzip-both` option: with `--gzip`, write the compressed
  `.mzML.gz` / `.mzXML.gz` files AND uncompressed copies of the mzML
  files in the same conversion run (archival gz + plain uploads, e.g.
  GNPS2 which rejects `.gz`, from one pass).
- GUI: new checkbox writes both variants; `d2mz_gui.pyw` is now
  shipped in the repository alongside `d2mz.py`.

## 2026-11-25_cp
- **License change: GPL-3.0 -> PolyForm Noncommercial 1.0.0.**
  The code remains free to use, modify and redistribute for any
  noncommercial purpose (research, education and public organizations
  are expressly covered); commercial use, e.g. integration into a paid
  module, now requires prior written permission from the author.
- Calibration traceability port: the per-file calibration fit
  (n_targets, median/max ppm) is now sealed in the conversion and
  exported for every file (`calibration_applied`, `calibration_mode`,
  `calibration_n_targets`, `calibration_ppm_median`,
  `calibration_ppm_max`, plus `calibration_borrowed_from` for borrowed
  fits), together with a batch-level `report['calibration']` block and
  a `quality_gate` GO/NO-GO verdict (new warning
  "NO mass calibration applied"). Both are stamped on series reports
  before writing.

## 2026-11-25_co
- Fixed a systematic false-positive quality warning: a residual
  `MSMSManual_List*` entry in the acquisition `.method` made every
  never-opened `.d` file (baf-metadata fallback) report
  "targeted MS/MS list (MSMSManual_List*)" even when the run was pure
  auto-DDA. The per-scan `MSMS_Isolation_Act` bookkeeping counter
  (`_modes['iso_act']`) was silently disabling the existing
  data-based retraction on that code path. The retraction now only
  depends on the acquired precursor m/z (real case: 38087,
  auto-DDA with 2839 jittering precursors, wrongly flagged).
- The "!! acquisition outside the validated scope" console banner is
  now printed once, AFTER the retraction has decided: an auto-DDA
  file with a leftover manual list shows the calm "coverage warning
  withdrawn" note instead of a scary double message.
- New helper `manual_list_targeted()` (unit-tested discriminator:
  bit-identical precursor replays); synthetic suite extended with
  never-opened e2e cases (withdrawn in auto-DDA, kept for a real
  targeted list).


## 2026-11-21_cn
- Licence switched from MIT to GPL-3.0: LICENSE file, README,
  GitHub page, CITATION.cff, and the citation templates embedded in
  d2mz (CITATION.cff / .bib / plain-string generated in reports/).

## 2026-11-21_cm
- Compiled-exe behaviour: the console executable pauses at the end of
  the run (and on errors) so the report stays readable on Windows.
- mzML `<run>` startTimeStamp now carries the acquisition start
  (SampleInfo.xml, UTC); mzXML carries the same date as an XML comment.
- Conversion provenance: "Stéphane GREFF, IMBE, Marseille -- BEEMED
  project, ANSES PNR EST 22-EST-063".
- Comment cleanup: English-only, no internal housekeeping tags.

## 2026-11-12_cg/ch
- Two validated Impact-II maxima-block layouts, auto-detected by
  geometry (MS1 = 16n with SNR, MS2/lock = 12n without SNR).
- Acquisition-mode declaration and warnings outside the validated
  scope (DDA CID, constant CE or ramps).

## 2026-11-09 / 2026-11-10
- Never-opened .d support (scan table rebuilt from the baf metadata),
  self-diagnosing metadata errors, per-series reports, quality gate at
  the end of the batch run, Zenodo-ready --zip-output, output folder
  mirroring the archive layout, UV channel selection above 250 nm.

## 2026-11-07 / 2026-11-08
- Impact II calibration from the calibrant segment (Segment == 2)
  with exact .m reference vectors, anion/cation counterpart handling,
  calibration borrowing from a same-mode file, retention-index
  anchoring on the parabens series, every existing trace written to
  the mzML.

## Earlier (2026-10 / 2026-11-06)
- Pure-Python BAF reader, lock-mass quadratic recalibration, precursor
  re-phasing, mzML/mzXML writers, batch mode, reports.
