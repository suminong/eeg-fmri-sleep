# BCG Correction Evaluation

Evaluates AAS pulse-artifact correction as implemented in the besra pipeline (21-beat template, segments from -0.25 to +0.75 of the median RR interval), applied to our gradient-corrected EEG. Scripts: `scripts/bcg_eval_multi.py`, `scripts/plot_bcg_heldout.py`, `scripts/compare_bcg_eval.py`. Results in `reports/bcg_eval/`.

## Metric
Heartbeat-locked residual: EEG segments aligned to each R-peak and averaged; peak-to-peak of the average. Brain activity averages out, so what remains reflects pulse artifact plus averaging noise. All conditions are evaluated on the same odd-numbered beats.

## Conditions
| Condition | Template built from |
|---|---|
| standard | 21 nearest beats, including the evaluated beat (usual AAS) |
| loo | 20 nearest beats, excluding only the evaluated beat |
| even_odd | even beats only (11 nearest), evaluated on odd beats |
| adaptive | 21 nearest beats, each beat corrected only up to the next beat |

**Sham-beat null:** the same conditions run on fake beats (real RR intervals shuffled, so not locked to the heart) on the BCG-cleaned signal. This gives each condition's expected value when no pulse artifact remains.

## Findings
1. **The metric needs a matched null.** Each condition has a different noise floor. even_odd compares two independent halves of the beats, so its null is about twice that of standard. Without a null, the gap between standard (3.0 uV) and even_odd (5.7 uV) on sub-01 looked like hidden artifact; against the null (3.2 and 6.5 uV) both are noise.
2. **Self-inclusion is a small effect.** loo is 5 to 8% above standard across 11 runs, matching the 1/21 weight of the evaluated beat.
3. **sub-01 is clean; sub-23 is not.** On sub-01 sleep run-1, every condition is within its null. On sub-23, standard exceeds the 95th percentile of its null at O1 in 10 of 10 runs (median 1.64x the null median). even_odd detects it in only 2 of 10, because of its higher noise floor.
4. **Cause in sub-23: extra R-peaks.** Implausibly short intervals (< 0.6 x median) number 66 to 174 per run, except sleep run-7 (0). Their count tracks residual/null (Spearman 0.79) better than RR variability (0.64). In sleep run-2, MNE estimates 64.1 bpm against about 48 bpm from the longer intervals, so besra's minimum gap becomes 0.56 s and a trough about 0.6 s after each R-peak is counted as a beat; the shortest intervals are exactly 560 ms. In sleep run-7, MNE's estimate is close (49.9 vs 45.2 bpm), the gap is 0.72 s, and there are no extra beats.
5. **Fix confirmed on sleep run-2.** Setting the minimum gap to 0.6 x the median of the longer half of detected intervals (two passes): beats fall from 873 to 731, the pre-correction pulse amplitude at O1 rises from 108.6 to 138.7 uV, and the standard residual falls from 14.6 uV (2.60x null) to 6.8 uV (1.07x, within the null). Sleep run-7 is borderline (8.57 vs a null 95th percentile of 8.48 at O1, with only 10 sham repeats).
6. **Fixed segment length is not the cause.** RR-adaptive segments made sleep run-2 worse with the original beats (14.6 to 20.4 uV) and matched standard once beats were fixed.

## Retracted
An earlier version of this analysis, without a null, concluded that in-sample evaluation understates residual artifact by 2 to 4 times. The sham null shows that gap is a difference in noise floors, not hidden artifact.

## R-peak detector comparison (sub-01 sleep run-1)
- MNE's default detector finds 1,268 beats and besra's refined detector 1,215. Only 74% of MNE peaks fall within 40 ms of a besra peak. MNE has 114 intervals shorter than 0.6 x median vs 11 for besra.
- On clean ECG, besra's detector marks R-peaks regularly; MNE sometimes marks a point about 100 ms before the R-peak.
- Both fail on a stretch of corrupted ECG (about 220 to 266 s, about 5% of the run).
- Using MNE peaks to evaluate halves the measured pulse amplitude (86.8 to 46.1 uV), because mistimed beats blur the average.
- No hand-labelled R-peaks exist, so neither detector is validated against ground truth.

## Open items
- Run all sub-23 runs and sub-01 with the fixed detector and 50 sham repeats.
- Extend to more subjects, especially those with slow heart rates.
- Signal-injection test for preservation of brain signal, especially in the spindle band.
- Literature table: whether published BCG evaluations compare against a null, and how they validate R-peak detection.