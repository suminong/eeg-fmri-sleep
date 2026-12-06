# Data Card: OpenNeuro ds003768

## Source
- **Dataset:** Simultaneous EEG and fMRI signals during sleep from humans (OpenNeuro ds003768, v1.0.13)
- **Authors:** Gu, Han, Sainburg, Schade, Liu (Pennsylvania State University)
- **Citation:** Gu Y, Sainburg LE, Han F, Liu X. Simultaneous EEG and functional MRI data during rest and sleep from humans. *Data in Brief* 48, 109059 (2023).
- **License:** CC0 (confirm in `dataset_description.json`)
- **Not redistributed here.** Download from OpenNeuro.

## Contents
| Item | Detail |
|---|---|
| Participants | 33 healthy adults (sub-01 to sub-33) |
| Runs | 255 in total: 66 resting-state (2 x 10 min per subject) and 189 sleep (0 to 8 x 15 min per subject) |
| EEG | 32-channel Brain Products, 10-20 system, EOG and ECG, 5000 Hz, raw (no gradient or BCG correction) |
| fMRI | 3T Siemens Prisma, EPI, TR = 2.1 s, 35 slices |
| Markers | `R128` = fMRI volume trigger; `S1` = wakefulness button press during sleep runs |
| Sleep staging | 30-s epochs scored by a Registered Polysomnographic Technologist, in `sourcedata/` |
| Size | 86.56 GB, 1346 files |

## Sleep stage summary
Counts from `scripts/count_stages.py` (full tables in `reports/qc/`).

| Stage | Epochs | Minutes |
|---|---|---|
| W | 3344 | 1672 |
| N1 | 2148 | 1074 |
| N2 | 1325 | 662.5 |
| N3 | 42 | 21 |
| Flagged uncertain | 98 | 49 |
| Flagged unscorable | 33 | 16.5 |
| **Total** | **6990** | **3495** |

No REM sleep was scored. N3 appears in only 4 of 33 subjects, and 29 of its 42 epochs come from sub-23.

## Known issues in the label files
All are handled automatically in `scripts/count_stages.py`.

1. **Inconsistent columns.** Only `sub-01` has a `subject` column. Subject IDs are taken from file names.
2. **Malformed row.** One row in `sub-32` (sleep run-1, 810 s) uses a space instead of a tab between time and stage. It is split and repaired, and the repair is logged.
3. **Compound labels.** The README lists `uncertain` and `unscorable` as labels, but most appear as suffixes (e.g. `2 (uncertain)`, `2 or 3 (unscorable)`). These are parsed into a base stage plus a flag.

Every run has contiguous 30-s epochs and the expected length (20 for rest, 30 for sleep).

**Cross-check with an independent pipeline (besra).** Applying their label-parsing code to the same files reproduces our counts exactly. Their documentation reports W 3,343 because that count was written into their pre-registration about five hours before they fixed the same malformed sub-32 row (confirmed from git history).

## Labeling decisions
- **Labels come from staging, not task name.** About 44% of scorable resting-state epochs were scored as sleep (559 of 1267), so "rest" does not mean "awake".
- **Flagged epochs are excluded** from training and evaluation (131 epochs, 1.9%) but kept in counts.
- **Primary target:** Wake vs Sleep (N1 + N2 + N3). Confident epochs are close to balanced (3344 vs 3515).
- **Secondary target:** W / N1 / N2+N3. N3 is too rare and too concentrated in one subject to be its own class.
- **Staging time 0** is taken as the first `R128`: the recording starts 8 to 166 s before the scan, and the number of staging epochs matches scan length in every run. Not yet checked against `S1` button presses.

## Inclusion
- **Training:** all subjects with confident epochs.
- **Per-subject evaluation:** subjects with at least 10 W epochs and 10 sleep epochs, and at most 20% unscorable. 29 of 33 qualify. Excluded: sub-03, sub-07, sub-16 (too little wake) and sub-08 (too little sleep).

## EEG-fMRI timing (all 255 runs)
`scripts/check_alignment.py`, results in `reports/qc/alignment_by_run.csv`.
- Every run has the expected number of `R128` triggers (286 rest, 429 sleep) with no gaps, and the number of staging epochs matches scan length.
- Against an exact TR grid (10500 samples), 235 runs deviate by 0 samples and 10 by 1 sample.
- **sub-32 drifts.** All 10 of its runs deviate by 22 to 37 samples, growing with run length (about 0.08 samples per volume). Its marker files contain no `SyncStatus/Sync On` markers, unlike other subjects (for example, 468 in sub-01 sleep run-1), so the EEG appears not to be synchronized to the scanner clock. sub-32 needs a separate gradient-correction strategy and is not yet processed.

## Known issues in the EEG files
Checked on sub-01 and sub-23 with `scripts/inspect_dataset.py`.
- **Raw signal.** Median channel SD is 680 to 1080 uV, confirming that gradient artifacts are present.
- **Amplifier ceiling.** Values are stored as 16-bit integers at 0.5 uV resolution, so the maximum is 16383.5 uV. Samples at this value are clipped.
- **ECG clips in 2.5 to 3.6% of samples** in every run checked. ECG is used only to time R-peaks, but see the R-peak detection issue below.
- **Bad channels.** sub-01 F8 clips in 2.9% of samples in sleep run-3 only. sub-23 T8 degrades over the session (0% in rest run-1, 24% in rest run-2, 95 to 100% in all sleep runs) and is treated as bad from rest run-2 onward. Bad channels are identified but not yet interpolated.
- **R-peak detection fails at slow heart rates.** In sub-23 (about 48 bpm), the besra refined detector counts a trough about 0.6 s after each R-peak as an extra beat in 9 of 10 runs, because its minimum beat gap is set from MNE's heart-rate estimate, which is too high. Setting the gap from the detected intervals fixes it. Details in `docs/bcg_evaluation.md`.

## Gradient artifact correction
`scripts/correct_gradient.py`, results in `reports/qc/gradient_summary.csv`.
- **Method:** average artifact subtraction (AAS). One segment per volume on an exact 10500-sample grid from the first `R128`, each segment demeaned, a sliding template from 21 neighboring volumes subtracted, then 0.5 to 35 Hz band-pass and downsampling to 250 Hz.
- **Results (15 runs, sub-01 and sub-23):** median channel SD fell from 690 to 1120 uV to 29 to 55 uV. The 16.7 Hz slice peak ratio fell from 22 to 67 to 0.5 to 2.3.
- **Cross-check:** using the besra R-peak detector, the O1 heartbeat-locked pulse amplitude after our gradient correction on sub-01 sleep run-1 is 86.8 uV, matching besra's 86.9 uV.
- **Residual scanner peaks** near 38 to 48 Hz (not slice harmonics) are removed by the 35 Hz low-pass.
- **Not yet shown: signal preservation.** Power below 15 Hz overlaps before and after correction, which is indirect evidence only. In several runs the slice peak ratio drops below 1, suggesting slight over-subtraction near 16.7 Hz, close to the spindle band (12 to 16 Hz). A signal-injection test is planned before any spindle analysis.

## BCG (pulse) artifact correction
Not yet part of this pipeline; evaluated on besra's AAS implementation. Summary (details in `docs/bcg_evaluation.md`):
- The heartbeat-locked residual has a nonzero noise floor that depends on the evaluation scheme, so it is interpretable only against a matched sham-beat null.
- Against that null, sub-01 shows no detectable residual, while sub-23 shows residual artifact in 10 of 10 runs, traced to the R-peak detection issue above.

## Limitations
- EEG is raw and requires gradient and BCG artifact correction before analysis. Only sub-01 and sub-23 are gradient-corrected so far.
- No REM sleep; results apply to wake and NREM light sleep only.
- N1 has the lowest inter-rater agreement of any stage in general, so N1 labels are expected to be noisier.
- sub-02 and sub-21 have no sleep runs (rest only, 20 min each).
- Flagged epochs cluster in a few subjects (sub-23, sub-11, sub-07, sub-32).
- fMRI has not been downloaded or checked yet (volume counts vs triggers).