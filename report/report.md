# False spikes in a silent second

Can a five-second average hide a burst of detector errors after a sudden rise in noise? A simulation with a test fixed before the conditions were opened.

![The whole study: a silent neuron, louder noise and false alarms, then what held, what failed and what stays open](figures/01-story.svg)

*Figure 1. The whole study. Everything in it is simulated.*

## The answer first

A neuron stops firing for one second. During that second the background gets louder. The detector keeps reporting spikes. A reader who sees only the average over five seconds might never know.

That was the worry, and the planned test did not bear it out.

**The planned rise to 2.3 times the background gave 18.47 false alarms per second of silence and 3.84 per second over five seconds.** The limit was one. The burst was there, and the average showed it too.

So the prediction that the burst would stay hidden **failed**. Only one of the planned conditions put a rise inside silence.

A second prediction also failed. The design required the detector to adjust within 0.2 s in every recording. One of the 64 recordings took 0.28 s.

The hiding does appear at a smaller rise, 1.5 times the background: 2.16 per second in silence and 0.55 overall. This was found only after the results were seen, on the same recordings. It is exploratory.

## The detector

A voltage trace holds spikes and noise. A simple detector calls a deep enough dip a spike. Its only setting is how deep is deep enough. That depth is the threshold, drawn here as a line below zero.

![Three blocks of 0.1 s. Each block's noise sets the line for the next one. Four steps: listen, size the noise, draw the line, mark dips](figures/02-detector.svg)

*Figure 2. The adaptive rule. Each block of 0.1 s is judged by a line set from the block before. A sketch.*

Three rules were compared. All start from the same line, set from separate quiet simulations.

| Rule | What it does with the line |
|---|---|
| Fixed | keeps the starting value |
| Updated once (called frozen in the tables) | updates after the first 100 ms, then stops |
| Adaptive | updates after every 100 ms block |

The noise size of a finished block is estimated as

$$
\widehat\sigma = \frac{\operatorname{median}_i |v_i-\operatorname{median}_j v_j|}{0.67448975}.
$$

Here $v_i$ and $v_j$ are voltage samples of that block, $i$ and $j$ index the samples and $\widehat\sigma$ is a voltage. In words: find the middle voltage, take each sample's distance from it, take the middle distance, and convert it to a standard deviation for Gaussian noise. A few large excursions have little influence on a middle value. A related median estimate appears in the spike detection method cited below.

The line lies 4.25 times $\widehat\sigma$ below zero, at least 0.01 µV deep. A candidate is a sample lower than the one before, no higher than the one after, and at or below the line. The first candidate is accepted. The next one must be at least 38 samples later. One sample after a minimum is needed to confirm it, and the time stamp is that of the minimum.

## The trap: the line is late

The adaptive rule can only react to what it has heard. A change inside a block is seen when the block ends.

![A sketch: quiet noise, then loud noise from 1.72 s while the line stays where it was until 1.8 s](figures/03-late.svg)

*Figure 3. The noise jumps at 1.72 s and the line moves at 1.8 s. A sketch with no voltage scale.*

The noise at the detector grows less than the background, because the amplifier's noise is added after the circuit and stays the same. Dividing the mean post-step noise size from quiet simulations by the starting one gives 1.97. An old line 4.25 units deep is then only about 2.16 new units deep. This is a scale estimate. The real line moves a little from block to block.

Here is one simulated recording around that moment.

![Voltage of one simulated recording from 1.66 to 1.86 s with the line and orange crosses where false alarms were accepted](figures/04-trace.svg)

*Figure 4. The first seed of condition c1, replayed for this report. The neuron is silent throughout this window. Data in `data/04-trace.csv`.*

Some dips go deeper than a marked one and have no cross of their own. They fall inside the waiting period after an accepted pick. So the chance that one sample lies below the line does not by itself give the number of alarms.

## Why a silent second

In a stretch of ordinary firing, a plausible total count can disguise a poor detector. One missed spike and one noise dip counted in its place leave the total unchanged.

![Two sketches. While the neuron fires, a found, missed and false pick add up to the right count. While it is silent, every pick is a false alarm](figures/05-silence.svg)

*Figure 5. A silent second removes the doubt. A sketch.*

The simulation leaves out every pulse that could touch a chosen second. A detection inside it cannot be a change of firing rate. The price is that nothing in that second tests whether real spikes are found. The firing parts of the recording are needed for that.

## How the traces were made

### Pulses and pauses

Each recording lasts five seconds at 25 kHz. A nominal rate sets the spacing of time slots. One pulse centre is drawn in each slot, shifted from its midpoint by up to 0.3 of a slot either way. A change of rate starts a new sequence of slots. Centres are rounded to the nearest sample.

The pulse has a narrow approach to a negative trough, a broader return and a delayed positive lobe. Its largest absolute value before the circuit is 60 µV. Its shape is given in [the settings](../transfer/settings.json). A pulse is removed if any sample of it falls in the silent second or outside the recording. The guarantee concerns added pulse samples at the input. The circuit has memory, and the noise remains.

### Circuit and noise

Independent white Gaussian draws give the background before the circuit and the amplifier noise after it. Their starting root mean square levels are 9 µV and 4 µV. A noise step multiplies the background alone. The series resistance is 40 kΩ in the exposed condition. The load is 10 MΩ in parallel with 1 nF. The voltage follows

$$
C\frac{dv}{dt}=\frac{x-v}{R}-\frac{v}{L}.
$$

Here $C$ is the input capacitance, $v$ the voltage across it and $t$ time. The input $x$ holds pulses and background. The series resistance $R$ feeds the load resistance $L$. Current that does not leave through the load charges the capacitor, so short fluctuations lose height on the way.

The main calculation interpolates the sampled input with a Fourier series. It advances the voltage through 16 equal parts of each sample interval, with the input taken at each midpoint, and reads it at the sample times. This uses the whole input, later values included. Only the detector that reads the resulting voltage is tested for using the past alone.

The starting noise size is the mean over 32 separate quiet seconds at 40 kΩ. Calibration uses the same input treatment as the recordings it scores. Quiet simulations avoid choosing a line that happens to suit the test noise.

## The test

A development run used earlier settings. The [transfer design](../transfer-design.md) then set out the rules before the new conditions were opened. The pulse formula was supplied with those conditions and filled in after opening. A later repair of the trace checks is described below.

![Three timelines of condition c1 as planned, without the rise and with later silence, above three predictions](figures/06-test.svg)

*Figure 6. Condition c1, its two paired controls and the three predictions. Times are to scale. Spike ticks are schematic.*

Every condition uses the same 64 seeds. A seed fixes the noise draws and the timing jitter. Removing the step leaves the spikes alone. Moving the silence removes pulses in another interval, so it changes the spikes as well as the window scored.

The multiplier acts on the background before the circuit. Rates are nominal firing rates outside silence.

| Case | Spikes/s | Silence | Change |
|---|---:|---|---|
| c1 | 27 | includes step | ×2.3 |
| c2 | 13 | after step | ×1.35 |
| c3 | 33 | before step | ×2.7 |
| c4 | 24 | after step | ×0.6 |
| c5 | 8 | present | steady |
| c6 | 17 | absent | resistance falls |
| r1 | 31 to 18 | absent | firing slows |

Only c1 puts a rise inside its silent second. The others probe different errors and are no extra tests of that rise.

### Scoring

The scorer matches detections in time order to the earliest free spike within 1 ms on either side. Each spike and each detection is used at most once. Matching runs over the whole recording before counting by window. A hit or miss belongs to the time of its true spike. An unmatched detection is a false alarm at its own time. Windows include their start and exclude their end.

The false alarm rate is the count divided by the combined length of the windows. Recall is the share of true spikes that were found. In silence there are no true spikes, so recall there is undefined and the tables leave it empty. A detector that called nothing in silence would still have undefined recall there.

### Decision rules and uncertainty

Three requirements applied together to the adaptive detector in every exposed condition.

1. The lower 95% limit of the paired increase in silent false alarms, against the run without the step, had to exceed zero.
2. The lower 95% limit of the silent rate had to exceed one per second.
3. The upper 95% limit of the five-second rate had to be at most one per second.

The recording is the unit of resampling. Each of 10,000 resamples draws 64 recordings with replacement, a pair getting the same weight on both sides. The middle 95% of the resampled values gives the interval of a difference. For a single false alarm rate the study also computes an exact Poisson interval of the pooled count divided by exposure, and takes the wider of the two ends. Keeping a recording whole keeps the alarms of one burst together. The Poisson part gives a bound even when every recording has no events. It is a design convention and does not claim that alarms in a burst form a Poisson process. Intervals are per condition, with no adjustment for multiple comparisons.

## Result: the average failed its test

![Two estimates with intervals against the limit of one: silent second and all five seconds](figures/07-budget.svg)

*Figure 7. Adaptive detector in c1, pooled over 64 simulated recordings, with 95% intervals. Orange marks the failed prediction. Data in `data/07-budget.csv`.*

| Quantity in c1 | Per second | 95% interval | Prediction |
|---|---:|---:|---|
| Paired increase in silence | +18.17 | 17.48 to 18.84 | held |
| Silent rate | 18.47 | 17.43 to 19.55 | held |
| Five-second rate | 3.84 | 3.63 to 4.06 | failed |

Even the lower end of the five-second interval exceeds one. The failure is not a matter of noise in the estimate.

Nor is it the work of a few bad recordings. Each of the 64 has more than five false alarms. The fewest is 12 and the most is 27.

![False alarms in each of the 64 recordings, silent second and whole recording, all far above five](figures/08-records.svg)

*Figure 8. Each recording of c1 on its own, sorted by its total. Data in `data/08-records.csv`.*

## Why the average could not hide it

There were 1,182 false alarms in 64 seconds of silence. The rest of the recordings added only 47. Together, 1,229 alarms in 320 seconds give the five-second rate.

The two rates share those silent alarms, which gives a simple bound:

$$
A=\frac{S+R}{T}\geq\frac{S}{T}.
$$

Here $S$ is the mean count in the silent second, $R$ the mean count elsewhere and $T$ the length of one recording in seconds. The average $A$ cannot fall below what the silence alone contributes.

![Two buckets that hold five alarms. The earlier silent count fits, the planned one overflows](figures/09-average.svg)

*Figure 9. A limit of one per second leaves room for five alarms in five seconds. A sketch with means over recordings.*

In c1 even perfect behaviour elsewhere would have left 3.69 per second. In the earlier simulation, with the jump at 2.55 s and silence from 2 to 3 s, the adaptive rate was 3.49 in silence and 0.88 overall. A silent count below five leaves room for the rest to stay under the limit. It does not guarantee it.

## Why the burst is brief

![Fixed and adaptive false alarm rates in blocks of 0.1 s over five seconds](figures/10-blocks.svg)

*Figure 10. False alarms per block of 0.1 s in c1, over 6.4 s of combined exposure. The grey band is silence. The dotted line is the step. Data in `data/10-blocks.csv`.*

The silent second runs from 1.30 to 2.30 s. The step at 1.72 s comes early in a block. Until 1.80 s the line still reflects the old noise. The update at 1.80 s uses a block that mixes quiet and loud samples. Only after a fully loud block does the line rest on the new background alone.

In the block from 1.7 s the adaptive rate is 177.97 per second. It drops to 3.91 in the next block and 0.16 in the one after. The fixed detector keeps comparing loud noise with its first line.

A second way to time the burst starts a window exactly at the step. Its first 100 ms end at 1.82 s, a little after the update. There the fixed detector gives 228 false alarms per second. Held for the 0.08 s before the update, that is about 18 alarms per recording. The adaptive detector gives 1,147 over the 64 windows, again about 18 each. The two windows differ, so this is a rough check of the delay explanation.

## What the controls show

![Silent false alarm rate with the step inside silence, without the step and with later silence](figures/11-controls.svg)

*Figure 11. Silent rates of c1 and its two paired controls, with 95% intervals, on a logarithmic axis. Data in `data/11-controls.csv`.*

Without the step the silent rate is 0.30 per second. With silence starting at 2.22 s, after the detector has adjusted, it is 0.25. Both upper limits lie below one. The timing of the change against the silent second is what matters.

Moving the silence does not remove the burst. The five-second rate is still 3.19, and the burst now falls among real spikes. Someone who checked only the later silence would miss it.

![Silent and five-second rates of conditions c1 to c5](figures/12-conditions.svg)

*Figure 12. The five conditions that have a silent second, adaptive rule, 95% intervals. Data in `data/12-conditions.csv`.*

In c3 the rise comes during firing. The adaptive rate there is 0.31 per second in silence and 4.10 overall.

## What adapting costs

A higher line stops noise dips. It also stops weak spikes.

![False alarm rate and share of spikes found for the three rules](figures/13-cost.svg)

*Figure 13. Full recordings of c1. All rules read the same 64 voltages. 95% intervals. Data in `data/13-cost.csv`.*

| Rule | Hits | Misses | False alarms |
|---|---:|---:|---:|
| Fixed | 6,647 | 265 | 45,286 |
| Updated once | 6,668 | 244 | 40,094 |
| Adaptive | 5,967 | 945 | 1,229 |

The adaptive rule finds 86.3% of the true spikes, the fixed one 96.2%. The fixed one also reports far more noise. When detections are frequent, some match a spike by chance. The table compares these rules at a common starting multiple. It cannot rank them at equal false alarm rates.

The direction of the recall difference depends on the condition. In c6 the series resistance falls from 600 to 40 kΩ and there is no silent window. The fixed detector misses 1,226 of 5,440 spikes and the adaptive one 102. The rule that updates once gives 4.11 false alarms per second.

The separate test r1 slows the true firing rate from 31 to 18 spikes per second at 2.36 s, a ratio of 0.581. The adaptive detector gives an after-to-before ratio of 0.585, with a 95% interval from 0.582 to 0.588. The design tested the direction, and the whole interval lies more than 10% away from one. The true ratio lies just below the interval of the apparent one.

## One slow recovery

The reference asks how large the noise estimate would be if the new background had been there from the start. It uses separate quiet simulations at that level and averages the 32 calibration recordings block by block. Recovery is the time from the step to the start of the first block within 10% of that reference. A later departure does not cancel the first entry.

![Median and slowest recovery time in the four conditions with a step](figures/14-recovery.svg)

*Figure 14. Adaptive recovery in 64 recordings per condition. Data in `data/14-recovery.csv`.*

The design required every recording with a step to recover within 0.2 s. The c1 median was 0.18 s, but only 63 of 64 met the limit. The last needed 0.28 s. In c2 to c4 even the slowest met it. The c1 control with later silence had two late recoveries. The published verdict scores the given conditions, so the control is reported here on its own.

A comparison input holds each sample for 40 µs and has its own calibration. With it all 64 recordings of c1 recover within 0.18 s. It also gives 21.20 false alarms per second in silence and 4.40 overall. So the recovery verdict depends on the input treatment, while both rates exceed one either way. This comparison has no paired run without the step.

## A smaller burst can stay hidden

**This section is exploratory.** It was run after the verdicts were known, with the same 64 seeds, and cannot rescue the failed prediction.

The earlier simulation raised the background from 9 to 15 µV. The planned test used a much larger step. The sweep varied only the multiplier in c1. Its point at 2.3 repeats the planned run and adds no evidence.

![Silent and five-second rates against the size of the rise, with 1.5 ringed](figures/15-sweep.svg)

*Figure 15. Exploratory repeats of c1 at eleven multipliers, adaptive rule, 95% intervals, logarithmic scale. Data in `data/15-sweep.csv`.*

| Multiplier | Silent rate (95% interval) | Five-second rate (95% interval) |
|---|---|---|
| 1.4 | 1.23 (0.95 to 1.54) | 0.37 (0.30 to 0.44) |
| 1.5 | 2.16 (1.80 to 2.55) | 0.55 (0.47 to 0.64) |
| 1.667 | 4.17 (3.69 to 4.70) | 0.96 (0.85 to 1.08) |

At 1.4 the silent verdict is open. At 1.667, close to the earlier ratio, the average is not safely below one: its upper limit is 1.08, and the design judged by the upper limit. Only 1.5 puts the two intervals fully on opposite sides of one.

Even at a similar step the earlier study differs. Its line had 0.05 s to wait for an update, against 0.08 s here. A new test could vary the step size and the waiting time separately, fixing both in advance. The sweep does not locate a general boundary.

## Checks

### A control that caught an error

The first run gave invalid voltage samples in the trace checks of the main process. A pulse array added across a two-dimensional array of positions had produced wrong sums. Two detectors agreeing on invalid input passed without meaning. A deliberately unfair rule that used its own current block also seemed immune to changes in future samples. That failed control exposed the fault.

The repair flattened positions and pulse values to equal lengths and added a count of non-finite samples. The design records that all 10,752 trial rows of the worker processes stayed the same. Predictions and seeds did not change. The saved trace checks come from the repeated run.

A second detector read the first two recordings of each main input configuration in pieces. It agreed in all 72 comparisons and confirmed each minimum one sample later. Replacing later samples moved no earlier decision in 360 comparisons. The unfair rule moved in 15 of 120. A separate matcher agreed on hit counts. These checks cover a sample of the traces.

In all trial counts hits plus misses equalled spikes and hits plus false alarms equalled detections. No shortest interval fell below 38 samples. In 742 detector runs the shortest interval equalled that boundary. The code records one minimum per run that has enough detections, so this is not a count of every gap of that length.

### A second circuit calculation

With constant resistance the circuit also has a frequency response

$$
H(f)=\frac{k}{1+2\pi \mathrm{i} f k R C},\qquad k=\frac{L}{R+L}.
$$

Here $H$ is output over input at frequency $f$, $\mathrm{i}$ is the imaginary unit and $k$ the steady voltage ratio. At 300, 1000, 3000 and 6000 Hz, with 40 and 600 kΩ, the largest relative error of the complex gain of the main circuit calculation was 0.062%, inside the 0.2% limit.

A second program applies this response to a periodic input, builds its own pulses and detects and matches on its own. It shares the settings and the random draws. Both pooled rates agree exactly in c1.

![Difference per recording between the second calculation and the saved counts](figures/16-routes.svg)

*Figure 16. The separate calculation in `independent.py` minus the saved counts, for each c1 seed. Made for this report. Data in `data/16-routes.csv`.*

Single recordings are a stricter check. The silent counts agree on 62 of 64 seeds. One changes from 16 to 15 and another from 18 to 19, in the whole recording too. They cancel in the total. Agreement of totals alone cannot show that the same minima were chosen. This comparison does not show which numerical difference changed a decision.

## Limits

One timing and one size of rise decided the transfer verdict. The noise draws vary inside a specified circuit and pulse model. The intervals cannot describe differences among real neurons or instruments. The simulation also supplies the true spike times. In an unlabelled trace a detection in a supposedly quiet stretch might be a real event.

## The closing map

For a detector evaluation, report the worst second beside the average, and say how that second was chosen. A search for the worst interval after looking at the data needs its own uncertainty analysis. This study fixed the silent window in advance and never searched all seconds.

![Closing map: what held, what failed, the price of updating, the exploratory result and what stays open](figures/17-closing.svg)

*Figure 17. The whole study on one page.*

## Reproduce

The [interactive experiment](experiment.html) works offline. Compare the planned step with the smaller exploratory rise. Switch the updating rule and watch both false alarms and recall.

From the repository root these commands use the saved results. The figure script replays one trace and the separate calculation. The checks compare quoted values with the tables.

```sh
python3 report/figures.py
python3 report/quoted.py --check
python3 -m unittest -q
```

To simulate again, work in a separate copy. These commands replace the result files there.

```sh
python3 transfer.py
python3 sweep.py
python3 transfer_figures.py
python3 transfer_page.py
```

The [table dictionary](data/DATA.md) connects every chart to its input. The [trial table](../transfer/trials.csv) keeps the pairing needed to check the increase against the run without the step.

## References

1. “Unsupervised spike detection and sorting with wavelets and superparamagnetic clustering”, *Neural Computation* 16, 1661–1687 (2004), equation 3.1. [Author copy](https://vis.caltech.edu/documents/9384/quiroga_2004.pdf).
