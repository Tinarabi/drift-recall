# Tradeoff protocol

Written after reproducing the published run and before any new outcome was computed.

**Question.** When the recording circuit drifts, does a detector that adapts its threshold gain true spikes, or does it only exchange missed spikes for false alarms?

## Why the first run could not answer

It reported detections per second. That number adds true detections and false alarms, so 20 detections during 20 spikes can hide a miss behind an extra. The twelve published draws, their tables and figures stay as they are. Everything below is written to `tradeoff/`.

## Quantities

- True detections, misses and false alarms, each as a count.
- Recall = true detections / true spikes, no unit. A window with no true spike has no recall. It is stored empty, never as zero or one.
- False alarms per second of recording.
- Detections per second = true detections + false alarms, per second. This is what a user without labels sees.

Match over the whole recording, one to one in time order, within ±1 ms inclusive. Give a hit or a miss to the window that holds the true spike, a false alarm to the window that holds the detection. Windows are 0–0.1, 0.1–1, 1–2, 2–3, 3–4 and 4–5 s. The last one is always silent.

## Conditions

The pulse, 25 kHz sampling and noise model of the first run are kept (−60 µV, σ 0.16 ms, 9 µV RMS before the circuit, 4 µV RMS after). Spikes are now jittered. At 20 Hz each lies within ±15 ms of the middle of its own 50 ms slot, at 40 Hz within ±7.5 ms of its 25 ms slot. Counts per window are therefore fixed while the times are not locked to the 100 ms threshold blocks.

| Name | Resistance | Spikes per second | Background |
|---|---|---|---|
| steady | 40 kΩ | 20 | 9 µV |
| high | 600 kΩ | 20 | 9 µV |
| rise | 40 to 600 kΩ, linear | 20 | 9 µV |
| fall | 600 to 40 kΩ, linear | 20 | 9 µV |
| curve | 40 to 600 kΩ, logistic, middle 2 s, scale 0.15 s | 20 | 9 µV |
| double | 40 kΩ | 20, then 40 from 2 s | 9 µV |
| rise and double | as rise | 20, then 40 from 2 s | 9 µV |
| fall and halve | as fall | 40, then 20 from 2 s | 9 µV |
| louder | 40 kΩ | 20 | 9 µV, 15 µV from 2.55 s |
| swell | 40 kΩ | 20 | 9 µV × (1 + 0.5 sin 2πt) |
| electrode | see below | 20 | 9 µV |

`curve` is the held-out drift. No setting may be changed after looking at it. `electrode` replaces the resistor with the circuit of the exchanged spectrum in `rc/`. Its series resistance starts at the exchanged 10 kΩ and rises linearly to 900 kΩ. The parallel 1 MΩ and 1 nF stay fixed, and the amplifier input is 10 MΩ in parallel with 100 pF, the load named in that manifest.

## Detectors

Both are the published ones. A fixed threshold is a multiple k of a noise scale measured beforehand. The adaptive one starts at that threshold and then, every 100 ms, uses k times the scale of the preceding 100 ms. Both report a minimum one sample after it. The published k is 4.25. The sweep runs from 3 to 7 in steps of 0.25.

The noise scale is measured in quiet recordings, once at the lowest resistance and once at the highest. The second is the high-resistance start.

## Seeds

Pilot 20000–20007, only for run time and code errors. Calibration 21000–21031, 1 s each. Evaluation 22000–22023 and 23000–23023, reported together and as two separate blocks. No seed was used before. One seed gives the same spike jitter and the same noise draws in every condition.

## Main contrast

Condition `rise`, 3–4 s, low-resistance calibration, k = 4.25. Adaptive minus fixed, paired by trial, for recall and for false alarms per second.

Then the same question at equal cost. Read the recall of each rule at one false alarm per second from the sweep, by linear interpolation between neighbouring thresholds. For the fixed rule merge both calibrations and sort by threshold, so that it is allowed the best single threshold, one a user could not know. Do this for 3–4 s alone and for all spikes with false alarms counted over the full 5 s, silence included.

For a genuine rate change report detections per second in 3–4 s divided by detections per second in 0–1 s, next to the true ratio. `fall and halve` is built to hide a real slowing behind improving recall. Also list every one-second trial window in which the number of detections equals the number of true spikes although some were missed.

**What would falsify the claims**

1. *Adaptation recovers spikes under rising drift.* False if the 95% interval for the recall difference includes zero.
2. *It pays for them in false alarms.* False if the interval for the false alarm difference includes zero.
3. *Within one second, where the circuit hardly changes, adaptation only moves along the same curve.* Expected, since both rules are then nearly constant thresholds. False if recall at equal false alarms differs by more than 0.02 with an interval excluding zero.
4. *Over a whole drifting recording adaptation is better than any single threshold.* False if the interval at equal false alarms includes zero or lies below it.
5. *Adaptation does not protect the first 100 ms.* Both rules share a threshold there, so their counts must be identical.

## Uncertainty

95% percentile intervals from 2000 resamples of the 48 trials (generator seed 24000), keeping each trial's conditions and detectors together. When no false alarm occurred the upper limit is −ln(0.025)/T for T seconds observed. The intervals cover noise and spike jitter in this simulation. They do not cover the choice of circuit, pulse shape, noise model or drift.

## Checks and tolerances

- **Circuit.** Fourth-order Runge–Kutta on the differential equation with continuous resistance, against the sample-by-sample update, around the steepest part of `curve`. Tolerance 0.01 µV, 0.25% of the 4 µV amplifier noise.
- **Electrode circuit.** With resistance held at 10 kΩ, the response to sinusoids at frequencies in `rc/impedance.csv` against Z_L/(Z + Z_L) computed from that file. Steps are held between samples, so the reference includes the hold. Tolerance 10⁻⁶ of the input.
- **False alarm rate.** For steady resistance the probability that a sample is a local minimum below the threshold follows from a three-variable Gaussian integral. No simulation enters it. The silent-second count must lie within three Poisson standard deviations at k = 3, 3.5 and 4.25. The noise scale must agree within 1%.
- **Causality.** Replace every sample after n by large values. All decisions made by n and all thresholds up to n must stay identical. As a control for the check itself, a rule that uses its own current block must fail.
- **Scoring.** An independent maximum matching by dynamic programming must give the same number of hits.
- **Negative control.** In `steady` the fixed rule already matches the circuit, so adaptation should gain no recall.
- **Positive control.** With falling resistance and the low calibration, the fixed rule must miss spikes at the start and not at the end.

## Deviations

- The first full run missed the electrode tolerance, 1.4×10⁻⁴ against 10⁻⁶. The error was in the reference. Its sum over images of the held input was cut at 20 000 terms and converges as one over their number. Extrapolating two lengths brings the difference to 1.7×10⁻⁹. The simulated circuit was not changed.
- `picks.csv` holds the predictions of the low-resistance calibration only. The other set is recomputed by the same command. Its counts are stored in full.
- Added after seeing the main result, and exploratory: recall at 0.1 and 0.3 false alarms per second, 40 µV pulses, 150 Hz firing, and a 30 µV, 8 Hz wave under the spikes.
- Added `rise` on 96 further seeds, 25000–25095. Only 4 false alarms occurred in 48 s of the main contrast, all in the first block of seeds. The repeat gives 22 in 96 s. Resampling a count of four gives an interval that is too narrow, so the later rate is the better estimate.
- The page shows seed 22000, except for `louder`. There it shows 22023, chosen because its fourth second is one of the two deceptive windows found.
- Added after an independent check: `limits.py`. It repeats the main contrast with inputs of 1000, 500, 200 and 100 pF, with pulse SDs of 0.08, 0.12, 0.16 and 0.24 ms, and with waves of 0 to 30 µV. It also reads equal-cost recall for 2–4 s alone and for the adaptive rule from either calibration. The main results did not change. The text had left out how strongly they depend on the 1 nF input.
- The equal-cost comparison gives the fixed rule both calibrations and the adaptive rule only the low one. Thresholds are chosen and scored on the same recordings. A separate check with 48 recordings to choose and 48 others to score gave 0.000, 0.064 and −0.012 for `rise`, `curve` and `fall`.

## Outcome against the protocol

1. Holds. Recall rises by 0.149 (0.126 to 0.173).
2. Holds, weakly in the main block (4 events) and clearly in the silent second and the repeat.
3. Holds as expected. At equal false alarms both rules reach full recall in 3–4 s.
4. Fails for the linear rise. The gain at one false alarm per second is 0.0003 (0 to 0.0008). It holds for `curve`, 0.063 (0.054 to 0.072), and reverses for `fall`, −0.010 (−0.012 to −0.008), because of the first 100 ms. It is zero when the adaptive rule also starts from the high-resistance calibration.
5. Holds. The counts agree in all 1056 comparisons.
