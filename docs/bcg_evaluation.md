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
5. **Fix resolves most runs.** Setting the minimum gap to 0.6 x the median of the longer half of detected intervals (two passes) removes 2 to 201 extra beats per run. With 50 sham repeats, the standard residual at O1 exceeds its null in 4 of 10 runs (median 1.17x), down from 10 of 10 (1.64x). In sleep run-2, the pre-correction pulse amplitude rises from 108.6 to 138.7 uV and the residual falls from 2.60x to 1.05x its null. Four runs keep a residual (rest run-2 1.69x, sleep run-4 1.78x, sleep run-6 2.17x, sleep run-8 1.45x); in three of them even_odd also exceeds its null. Next: check remaining detection errors, then compare with OBS.
- With the fixed detector, all sub-23 runs have clean beat counts (0 short intervals, at most 2 long, no 30-s window off by more than 25%) and RR CV of 0.13 to 0.15. The earlier CV of about 0.27 was inflated by extra beats. The four runs that keep a residual are indistinguishable from resolved runs on these measures, so their residual is not explained by beat-count errors.
6. **Fixed segment length is not the cause.** RR-adaptive segments made sleep run-2 worse with the original beats (14.6 to 20.4 uV) and matched standard once beats were fixed.
7. **Remaining residual is borderline.** After the detector fix, four sub-23 runs still exceed the 95th percentile of the sham null. In those runs, standard is almost exactly half of even_odd (0.50 to 0.56), as expected because standard on odd beats measures (odd mean - all mean) = (odd - even)/2. A pair-swap null (real beats; within each consecutive pair, group assignment is randomized) tests whether the odd/even split is special. Across 11 runs (10 sub-23, 1 sub-01), the observed odd/even difference is above the 95th percentile in none; percentiles range from 18 to 94% (mean about 67%), a weak upward skew. No beat alternation is established, and the remaining residual is treated as borderline. Note that the four runs were selected by residual size, so their high percentiles alone are not evidence.

### Finding 8: detection errors are common and inflate the residual (80 runs, 10 subjects)
Scripts: `screen_detection.py`, `screen_fiducial.py`, `bcg_eval_multi.py --standard-only [--pruned]`, `plot_fix_effect.py`. Figure: `reports/figures/bcg_fix_effect.png`.

- Metric change: the residual is now averaged over odd-beat and even-beat evaluation. Evaluating on one parity made the value jump when a single beat was added or removed upstream (median |odd - even| 1.18 uV, up to 9.5 uV).
- Detector change: `--pruned` keeps besra's peaks and removes only inserted beats (a peak that splits one normal interval into two short ones, so the two intervals add up to within 25% of the typical RR). Kept beats keep their exact timing, so the comparison with besra isolates the extra beats. The earlier robust detector also moved kept beats and is no longer used for this comparison.
- ECG-only screens: inserted beats in 31 runs (6 subjects), mixed fiducial in all 8 runs of sub-24, clean detection in 41 runs. Errors occur from 42 to 94 bpm, so slow heart rate is not the cause.
- Removing inserted beats lowers the channel-median residual by a median of 19% in error runs (6.49 to 5.05 uV, 33/39 decreased, Wilcoxon p = 1.2e-6) and leaves clean runs unchanged (5.07 to 4.90 uV, p = 0.45). Error vs clean change: Mann-Whitney p = 2.7e-6. Dose response: Spearman rho = -0.61 between the share of short RR intervals and the relative change. O1 alone: -15%, p = 6e-5.
- Excluding sub-24 (72 runs): channel median -16% in error runs (p = 6e-7), clean runs unchanged, rho = -0.63.
- Exception: sub-24 sleep run-5 rises after pruning (10.5 to 13.1 uV on O1), consistent with its mixed fiducial, which pruning does not fix.

**Two nulls, two questions.** The sham null (fake beats on the BCG-cleaned signal) tests whether heartbeat-locked variability exceeds background EEG and is the QC test: it flags misaligned beats. The pair-swap null keeps real beats and includes beat-to-beat artifact variability, so it is wider and tests only whether a particular split of beats is special.

## Retracted
An earlier version of this analysis, without a null, concluded that in-sample evaluation understates residual artifact by 2 to 4 times. The sham null shows that gap is a difference in noise floors, not hidden artifact.
- "Slow heart rate causes the R-peak errors." Errors occur at 66 to 84 bpm (sub-24) and are absent at 42 bpm (sub-27 rest).
- "The sham flag identifies detection-error runs." With the both-parity metric on 80 runs (O1), the flag has sensitivity 0.92 but specificity 0.37; 25/41 clean runs stay above the sham 95th percentile after the fix, and the flag does not track the share of short intervals (rho = 0.03).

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