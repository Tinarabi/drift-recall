# Silence protocol

Written before any evaluation recording was generated. Development recordings had been seen.

**Question.** When a neuron stops firing for a second, what does a threshold detector report, and does that depend on when the silence comes?

In the [first comparison](DESIGN.md) the silent second was always the last. Time since the start, a change in noise and the absence of spikes could not be told apart. Here the silent second lies at 0–1, 2–3 or 4–5 s, and the step in background noise comes at 0.55, 2.55 or 4.55 s, independently of the silence.

## Recordings

Pulse, circuit, noise and 25 kHz sampling are those of the first comparison, including its 1 nF input. One seed gives the same noise and the same spike jitter in each second for every setting, so settings are paired. Eleven scenarios times three positions give 33 cells.

| Scenario | Resistance | Spikes per second | Background before the circuit |
|---|---|---|---|
| steady | 40 kΩ | 20 | 9 µV |
| rise, fall, curve | as in the first comparison | 20 | 9 µV |
| swell | 40 kΩ | 20 | 9 µV × (1 + 0.5 sin 2πt) |
| louder at 0.55, 2.55 or 4.55 s | 40 kΩ | 20 | 9 µV, then 15 µV |
| double | 40 kΩ | 20, then 40 after two active seconds | 9 µV |
| rise and double | rise | 20, then 40 | 9 µV |
| fall and halve | fall | 40, then 20 | 9 µV |

Seeds: development 30000–30007, calibration 31000–31031 (1 s each), evaluation 32000–32095, resampling 34000. None was used before.

## Detectors

A detection is a sample below the one before, not above the one after, and at or below minus the threshold. It is reported one sample later. Two detections are at least 1.5 ms apart, which is 38 samples. The first and last sample can never be detections. The threshold is 4.25 times a noise scale, at least 0.01 µV.

- **fixed**: the scale of separate quiet recordings.
- **adaptive**: that scale for the first 100 ms, then always the scale of the 100 ms block before.
- **frozen**: that scale for the first 100 ms, then the scale of the first block for the rest of the recording. It separates measuring noise in the recording itself from continuing to measure it.

Main results use the calibration at 40 kΩ and 9 µV. The one at 600 kΩ is stored as a sensitivity check. The factor 4.25 comes from the first study and is not tuned here.

## Counts

Spikes and detections are matched over the whole recording, one to one in time order, within 1 ms inclusive. Windows are half open. A hit or miss belongs to the window of its spike, a false alarm to the window of its detection. Counts are given for each second and, after every transition, for the first 100 ms and the following 350 ms. Transitions are the recording start, the start and end of the silence, the noise step and the change of rate.

A window without spikes has no recall. It is stored empty.

**Recovery lag** is the time from the noise step to the first block whose threshold is within 10% of the value the circuit formula gives for 15 µV. The steps lie in the middle of a block, so the earliest useful block starts 0.15 s after them. For a step elsewhere the lag of this rule is between 0.1 and 0.2 s.

**Apparent rate change** compares detections in the last and first active second. A direction is read only if the whole 95% interval is more than 10% away from no change. One false alarm per second is 5% of 20 spikes per second and may fall in either window, hence 10%.

## Decisions

Adaptation is called an improvement in a cell only if

1. the lower 95% limit of the paired recall difference over the recording is above zero, and
2. the upper 95% limit of its false alarms is at most 1 per second, over the whole recording and in the silent second alone.

Everything else is **no decision**, with the reason. One per second is one twentieth of the true rate, and the same budget as in the first comparison. The rule is applied against the fixed and against the frozen detector.

Expected, and what would contradict it:

- *False alarms in silence follow the noise at that time and not the position of the silence.* Contradicted if a detector in `steady` differs by more than 1 per second between silence at the start and at the end.
- *The absence of spikes does not itself cause false alarms.* The same second of the same noise is compared with and without spikes. Contradicted by a difference whose interval lies beyond ±1 per second.
- *After a noise step inside the silence the adaptive detector also invents spikes, for the time of its lag.* Contradicted if the first 100 ms after the step show no more than 1 per second.
- *Going on measuring matters after a step.* Contradicted if the frozen detector gives as few false alarms as the adaptive one in silence after the step.

## Uncertainty

The recording is the unit. Intervals are 2.5 and 97.5% points of 10 000 resamples of the 96 recordings, with all settings of a recording kept together. For false alarms the wider of this and the exact Poisson limits is used, so a count of zero still has an upper limit of 0.038 per second in 96 s. Decisions are made per cell. Intervals that hold for all 33 cells together are stored beside them. They cover noise and spike timing in this model, nothing else.

## Checks

- A second detector reads four seeds of every cell sample by sample in pieces of 1 to 125 000 samples. All decisions must agree and be made one sample after the minimum.
- All samples after a cut are replaced. Decisions made before the cut must not move. A rule that uses its own current block must fail this.
- True detections plus misses equal the spikes, and true detections plus false alarms equal the detections, in every recording and over all windows.
- An all-zero input gives no detection.
- An independent matcher finds the same number of hits.
- Silent time is counted from the true spikes alone.

## Held input

The published circuits hold every input sample for 40 µs. `hold.py` compares this with a band-limited input at eight steps per sample. The tolerance is 0.2% of the steady gain from 300 to 6000 Hz. The published counts are repeated with both versions and shown side by side. The published results stay as they are, and this study uses the held input too.

## Reading recall at a fixed false alarm rate

`cost_rules.py` states the rule of this study and the one shared between studies and applies both to the published sweep.

## Results and checks, 24 December 2026

The sections above record the planned comparison. The following observations came after the run. No threshold or seed changed. The 96 seeds yielded 3,168 paired combinations of recording and setting, each with a full second free of spikes. All three detectors and both calibrations used every combination.

With a steady background, last minus first silent false alarms per second were −0.05 fixed, −0.13 frozen and −0.04 adaptive. No difference crossed the one-per-second margin. But comparing the same second with and without spikes contradicted the second expectation in **6 of 99** comparisons. Three were fixed and three frozen. The intervals were entirely outside ±1/s, with differences ranging from −5.41 to +3.83/s. These are differences in *scored* false alarms. Adding spikes also changes which detections match a true event and can affect later thresholds or refractory exclusions. In a rate-change control moving silence can also shift the rate transition.

With the noise step inside silence the adaptive rule gave 30.1, 29.6 and 31.1 false alarms/s in the first 100 ms for the three jump times in order. The middle jump gave 1.22/s over the following 350 ms. All adaptive scales settled in 150 ms for the tested alignments. The planned text above says 0.1 to 0.2 s for steps elsewhere. That is wrong for the lower end. In a later check on eight development seeds with steps at 2.501 to 2.53 s the lag was 0.07 to 0.18 s, because a block that is mostly loud can already be within 10%. Neither of the other rules settled. For the middle jump and middle silence the adaptive rate over the silent second was 3.49/s (95% interval 3.11–3.89). The overall rate was 0.881/s (0.790–0.975). The overall budget alone would miss this failure.

With falling resistance and silence at the start, the frozen detector at low calibration reported a rise by a factor of 1.176 (1.146–1.207) while firing halved. In 83 of 96 recordings it gave the wrong direction. The [complete table](silence/results.json) gives first and last active seconds, ratios and counts of sign errors. The intervals adjusted for 33 cells apply to paired recall gains only and have about eight resamples in each tail. Decisions use per-cell intervals.

In steady recordings with silence last, the standard deviation of the scale in 100 ms blocks was 2.29% of its mean during firing and 2.07% in silence in development. On the evaluation seeds these values were 2.41% and 2.43%. None of the 4,800 evaluation blocks differed from its group mean by over 10%. The largest deviation was 8.1%.

## Input assumptions

At 1 kHz with 10 kΩ series resistance and a 1,500 pF load, holding each sample gave a gain 0.83% above the continuous sinusoidal divider. This fails the 0.2% target. The two paths in the divider lead the continuous response by different amounts, 5.93 and 19.94 µs when sampled at the ends of the held intervals. Summing their complex responses predicts the same 0.83% error. The largest absolute error across 24 tones and circuit settings was 9.99% at 900 kΩ, 100 pF and 6 kHz.

The alternative uses periodic Fourier interpolation, eight midpoint steps per sample and output at the sample instant. Its largest gain error was 0.162% on the same grid. This offline sensitivity check uses the entire input for interpolation. Only the detector on a given voltage trace is causal. In the earlier 48 recordings the threshold was recalibrated separately for each input model. The resistor circuit at 40 kΩ gave noise scales of 7.30 and 6.98 µV respectively. Both the waveform and the starting threshold therefore changed. See [all paired counts](silence/hold.json). The original simulated voltages and counts are preserved.

## Which threshold?

At a target of one false alarm per second, consider thresholds 5, 4, 3, 2 with respective recalls 0.2, 0.4, 0.6, 0.9 and false alarm rates 0, 2, 0.5, 3/s. Starting at the permissive end and tightening until the rate falls to one gives recall 0.66. Starting at the strict end and relaxing until the rate rises to one gives 0.30. Both interpolate between neighbors. On a plateau the two rules choose opposite ends. A target already met at the permissive start is undefined under the first rule. The second returns an exact tie but leaves a strict start above target undefined. Both leave an unreachable target undefined. All 44 earlier sweep results agree under both rules. See the [examples and full comparison](silence/cost_rules.json).
