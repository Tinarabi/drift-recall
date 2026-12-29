# Design of the transfer test

Written after a pilot on repo settings with development seeds 30000–30007 and before the test settings were opened.

**Question.** In the [silence study](SILENCE.md) a background step inside the silent second raised the adaptive detector's false alarms in that second to 3.49/s, while its average over five seconds stayed under 1/s. Does this hold for another pulse shape, other silence positions, step sizes and firing rates?

## What is fixed

- **Detectors.** Fixed, measured once and adaptive, at 4.25 × the noise scale, 100 ms blocks, local minima at least 38 samples apart, reported one sample later. The code of the earlier studies is called, not copied.
- **Calibration.** Mean noise scale of 32 separate quiet seconds (seeds 31000–31031) at 40 kΩ and 9 µV, or at 10 kΩ for the electrode circuit. It is repeated through the circuit in use.
- **Input.** The study uses a band-limited input: `hold.fine_circuit` (or `hold.fine`) with 16 steps per sample, voltage read at the sample times. The earlier studies held each sample for 40 µs, which failed a 0.2% gain limit at one electrode setting. The pilot showed that 8 steps miss 0.2% in complex gain at 40 kΩ and 6 kHz (0.247%), so 16 are used. The held input is run beside it on the same seeds, with its own calibration, as a comparison only.
- **Recordings.** Five seconds at 25 kHz. Noise before the circuit 9 µV RMS, multiplied from the step time on. 4 µV RMS after the circuit.
- **Spikes.** One per slot of length 1/rate from time zero, jittered by up to ±0.3 slot. A pulse whose support would touch the silent second or leave the recording is left out, so the silent second holds no signal. At a rate change the slots restart.
- **Pulse.** `waveform.shape` times the amplitude, added with the sign it carries. The reference time of the pulse is the truth. The formula is in the sealed settings, so `waveform.py` is a stub at the freeze and is completed after opening, together with a copy of the settings in `transfer/settings.json`. Nothing else in the frozen code is to change.
- **Counts.** One-to-one matching within ±1 ms over the whole recording. A hit or miss belongs to its spike, a false alarm to its detection. Regions are half open. A region without spikes has no recall.

## Paired controls

Each condition with a step is also run without it. Where the step raises the background inside the silent second, it is also run with the silence moved to start 0.5 s after the step, if that fits in the recording. All variants share seeds, jitter and noise draws.

## Predictions

A condition is **exposed** if the multiplier is above 1 and the step lies inside the silent second. For each exposed condition, for the adaptive detector:

1. silent false alarms exceed those without the step (95% interval of the paired difference above zero);
2. silent false alarms exceed one per second (lower 95% limit);
3. the average over the whole recording stays within one per second (upper 95% limit).

The finding **transfers** to a condition only if all three hold, and transfers overall only if it does so in every exposed condition. A failure of any one is reported by name. Further predictions:

4. both controls of a condition keep silent false alarms within one per second (upper limit);
5. in every recording with a step, the adaptive noise scale is within 10% of its reference within 0.2 s of the step. The reference of a block is its mean scale over the calibration seeds with the background after the step throughout;
6. the adaptive detector reads the direction of the real rate change: the whole 95% interval of the ratio of detections per second after and before lies beyond 10% from 1, on the true side.

The budget, margins and settling tolerance are those of the silence study. Conditions with no exposure are reported, not used to support the finding.

## Uncertainty

The recording is the unit. 10 000 resamples of the 64 recordings (seed 34000). False alarms take the wider of the resampled and the exact Poisson limits. Intervals are per condition and not adjusted for the number of conditions. They cover noise and spike timing in this model only.

## Checks on the new traces

A second detector reading pieces of 1 to 125 000 samples must agree and decide one sample after each minimum. Replacing all samples after a cut, at block edges and at the step and silence boundaries, must not move earlier decisions, and a rule that uses its own block must fail this. Detections are at least 38 samples apart. Found plus missed equals spikes and found plus false equals detections in every recording. An independent matcher finds the same number of hits. The silent second holds no pulse sample. The band-limited circuit must match the sinusoidal divider within 0.2% in complex gain at 300, 1000, 3000 and 6000 Hz.

The causality check concerns the detector on a given voltage trace. Band-limiting by a Fourier series uses the whole input and is not a causal filter.

## Limits known beforehand

Simulated only. One new pulse shape, white noise, a specified circuit. The settings were chosen separately and were not opened before the freeze, within a format that fixes the kind of change.

## Deviation, 25 December 2026, after the first run had been read

The frozen `transfer.py` added pulses with `np.add.at`, giving a one-dimensional pulse to a two-dimensional index. NumPy 2.5.5 reads past the pulse there and returns wrong sums. The first run showed every prediction result, then its control for the causality check reported that no decision of the self-peeking rule had moved. Looking into that showed that in the main process the test traces were not-a-number, so the trace checks of that run had passed on no signal.

The index and pulse are now flattened to one length (`add_pulses`), and the checks count samples that are not finite. No prediction, limit, seed or setting changed. One sentence under the known limits was also reworded, and the checks gained a count of peeking comparisons. The repeated run gave the same 10 752 rows of `transfer/trials.csv` as the first, so the worker processes that produced the counts had added the pulses correctly. The trace checks in `transfer/results.json` are those of the repeated run.

## Added after the result, exploratory

`sweep.py` repeats condition c1 at eleven step sizes on the same seeds. It was chosen after the verdicts were known and supports no prediction.
