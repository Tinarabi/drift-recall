# The second in which a quiet neuron seemed to fire

A spike detector is usually judged by an average. Its false alarms are counted over a whole recording and divided by the duration. The average uses every second and weighs every mistake alike, which is sensible when spikes are counted over a long time. It is less sensible when the question is whether a neuron fell silent at a particular moment.

This article describes a simulated test of that weakness. A neuron stops firing for one second, and within that second the background noise rises. In an earlier simulation the detector reported 3.49 false alarms per second of silence, while its average over five seconds stayed below one. A new test, with another pulse and other timings, was to show the same. **The false alarms returned, at 18.47 per second of silence. The average did not conceal them.** Against a limit of one, it was 3.84 per second. The prediction that the burst would stay hidden had failed.

![Simulated voltage from 1.66 to 1.86 s. The noise rises at 1.72 s, the threshold stays until 1.8 s, and orange dots mark false alarms](report/figures/a04-trace.svg)

*One simulated recording of a neuron that is silent throughout this window. The noise rises at 1.72 s. The threshold follows at 1.8 s. Every orange dot is a false alarm.*

## A threshold that arrives late

The detector places a threshold below zero and marks each minimum that reaches it. After a mark it waits for a short time, so that one dip is not counted twice. In quiet noise the threshold may lie close to zero. In loud noise it must lie further away.

The distance follows from the typical size of the fluctuations. The detector takes the median voltage, then the median distance of the samples from it, and divides by 0.6745. For Gaussian noise this gives the standard deviation, and a few deep spikes hardly affect it. An earlier detection method also uses a median of absolute values [1]. The present simulation centres the voltage first and applies no band-pass filter.

A *fixed* rule keeps the threshold at 4.25 times the initial noise. The *adaptive* rule starts there and renews the estimate every 0.1 s from the block that has just ended.

![Three successive blocks of noise. The noise size of each block sets the threshold under the next one](report/figures/a02-detector.svg)

*Each block is judged by a threshold that was set from the one before. Schematic, not data.*

The rise comes at 1.72 s, inside a block. Until 1.80 s the threshold belongs to a background that no longer exists. Let m′ be the factor by which the noise grows at the detector. The amplifier adds 4 µV that do not grow, so m′ is 1.97 rather than 2.3. The old threshold then lies at about 2.16 new-noise units, and noise alone crosses it often.

Two counts agree with this picture. In the first 0.1 s after the rise the fixed rule reports 228 false alarms per second. Over a wait of 0.08 s that would be about 18 for each recording. The adaptive rule reports 1147 in 64 recordings during the same 0.1 s, again about 18 each. The two windows differ, so the comparison is a rough one.

## How much an average can hide

Let $S$ be the number of alarms in the silent second, $R$ the number elsewhere and $T$ the duration in seconds. The average false alarm rate is

$$
A = (S+R)/T \ge S/T .
$$

A recording of five seconds can hold five false alarms before its average passes one per second. The earlier count of 3.49 left room. The new one does not. Even if the rest of the recording were free of error, the average would be 3.69.

![Mean silent false alarms per recording against a budget of five. The earlier count fits within it, the planned count far exceeds it](report/figures/a09-average.svg)

*Mean false alarms in the silent second of one recording. The dashed line marks what the whole recording may hold.*

## The planned test

The new test kept the rules for the threshold. It used a pulse with a narrow leading side and a delayed positive lobe. Any pulse that would touch the silent second was left out. A simulated circuit carried the pulses and white background noise to the amplifier. A detection counted as a hit if it matched one spike within 1 ms. In silence there is nothing to find, and *recall*, the share of spikes found, is undefined there.

Of six conditions, only c1 placed the rise inside the silence. Three predictions had to hold in it. The first compares recordings that share their noise and differ only in the rise.

| Prediction for c1 | Result (95% interval) | Holds |
|---|---|---|
| Rise adds alarms in silence | +18.17/s (17.48 to 18.84) | yes |
| Silent rate exceeds 1/s | 18.47/s (17.43 to 19.55) | yes |
| Average stays within 1/s | 3.84/s (3.63 to 4.06) | no |

![The silent rate and the five-second rate with their intervals, both to the right of the limit](report/figures/a07-budget.svg)

*Condition c1. The orange point is the prediction that failed.*

The finding as a whole therefore did not carry over. The earlier rise had been smaller, and too many things changed at once to blame the shape of the pulse.

## Moving the silence

The controls separate the rise from the silence. Without the rise, c1 has 0.30 adaptive false alarms per second in silence. If the silence begins at 2.22 s, after the detector has adjusted, the silent rate is 0.25. The average is still 3.19 per second, because the burst now falls among real spikes.

![Adaptive false alarms fall after the block with the rise, while fixed alarms remain high](report/figures/a10-blocks.svg)

*The 64 recordings of c1, counted in blocks of 0.1 s. The pale band is the silence. The single tall adaptive block contains the rise.*

The remaining conditions vary the timing. The columns give false alarms per second, and c6 has no silent second.

| Condition | Silent, adaptive | All, adaptive | Silent, fixed |
|---|---:|---:|---:|
| c2 rise before | 0.23 | 0.29 | 7.55 |
| c3 rise after | 0.31 | 4.10 | 0.25 |
| c4 fall before | 0.28 | 0.17 | 0.00 |
| c5 steady | 0.23 | 0.23 | 0.19 |
| c6 falling resistance | — | 0.18 | — |

In c6 the fixed threshold misses 1226 of 5440 spikes and the adaptive one 102. A rule that updates only once reports 4.11 false alarms per second there. In a separate test the neuron slows from 31 to 18 spikes per second, a true ratio of 0.581. The adaptive detector multiplies its apparent rate by 0.585 (0.582 to 0.588). All three rules read the direction correctly.

## What adaptation costs

Over the whole of c1 the fixed threshold has recall 0.962 and 45286 false alarms. The adaptive one has recall 0.863 and 1229. A threshold that moves away from the noise also moves away from the spikes.

![False alarm rate and fraction of spikes found for the fixed, updated once and adaptive rules](report/figures/a13-cost.svg)

*What updating gains and what it costs, over whole recordings of c1.*

A second prediction concerned speed. The noise estimate was to come within 10% of its reference in at most 0.2 s, in every recording. The medians are 0.18, 0.12, 0.14 and 0.16 s for c1 to c4. One recording in c1 needed 0.28 s, so this prediction failed as well. With the silence moved later, two recordings of 64 took longer than 0.2 s.

The treatment of the input matters here. The planned input interpolates between samples and matches the complex gain of the circuit within 0.062% at the tested tones. A comparison that holds each sample constant, with its own calibration, gives 21.20 silent and 4.40 average false alarms per second in c1. With it all 64 settled within 0.18 s.

## A rise that does hide

After the verdicts were known, the study repeated c1 with eleven sizes of the rise. The sweep is exploratory. It uses the same seeds and cannot rescue a failed prediction.

![Both rates grow with the noise. At 1.5 times the initial background their intervals fall on opposite sides of one](report/figures/a15-sweep.svg)

*Exploratory. Adaptive rule, 64 recordings per setting, 95% intervals, logarithmic scale.*

At 1.5 times the background the rates were 2.16 (1.80 to 2.55) in silence and 0.55 (0.47 to 0.64) over five seconds. Here the average does hide the burst. At 1.4 the silent rate was undecided at 1.23 (0.95 to 1.54). At 1.667, close to the earlier ratio, the rates were 4.17 (3.69 to 4.70) and 0.96 (0.85 to 1.08), and the average could be above one. Even then the wait for the next update differs, 0.08 s against 0.05 s in the earlier study.

## Checks that can fail

A second detector, reading the trace in pieces, agreed in all 72 comparisons. Replacing later samples moved no earlier decision in 360 comparisons. A deliberately unfair rule, which used its own block, moved in 15 of 120. This last control exposed a fault in the first run. An error in adding the pulses had produced invalid voltages in the trace checks. After the repair the counts of the trials were unchanged.

Among the shortest gaps, one taken from each detector run, 742 intervals were exactly 38 samples long and none was shorter. A separate calculation gives the same pooled rates in c1, although two single counts differ by one in opposite directions.

## What this does not show

Everything is simulated. The intervals cover random noise and spike timing within one model, and one timing decided the verdict. The silent second was named in advance. A search for the worst second after the fact would need its own analysis.

For a test of a detector the advice is brief. The worst second belongs beside the average, together with a statement of how it was chosen.

The [technical report](report/report.md) gives every step. In the [live experiment](report/experiment.html) the planned rise and the smaller exploratory one can be heard and compared.

## References

1. “Unsupervised spike detection and sorting with wavelets and superparamagnetic clustering”, *Neural Computation* 16, 1661–1687 (2004), equation 3.1. [Author copy](https://vis.caltech.edu/documents/9384/quiroga_2004.pdf).
