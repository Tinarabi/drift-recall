# Did the neuron slow down?

When a recording drifts, does an adaptive spike detector really find more spikes, or does it swap missed spikes for false alarms?

![Simulated recording whose series resistance jumps near 2 s. With this held input the fixed threshold then misses more than half of the spikes. The adaptive threshold follows the noise and misses none, but it also reports false spikes in the silent last second.](tradeoff.png)

It does both, and a firing rate alone cannot show it. After the jump the fixed threshold misses 1224 of 1920 true spikes. The adaptive one misses none. In the silent second that follows, the fixed threshold reports nothing and the adaptive one reports 14 spikes in 48 s that never happened.

**[Open the interactive experiment](index.html)** in a browser. It needs no server or network. Pick what drifts, move the threshold and see each spike marked as found, missed or invented.

These are the original held-input results. With a band-limited input and fresh calibration on the same seeds, the fixed detector misses 915 of 1920 after the jump and 60 of 960 in the fourth second of the rise, where the held input gives 143. Almost all of this comes from the threshold: its noise scale is 4.4% lower. The counts are that sensitive to calibration. See the [sensitivity check](../SILENCE.md#input-assumptions) and [moving silence experiment](../README.md).

Everything here is simulated. Drift was not observed in tissue.

## What the counts show

48 recordings per row, published threshold of 4.25 × noise, noise measured at 40 kΩ beforehand (10 kΩ for the electrode circuit).

| What drifts, window | Missed, fixed | Missed, adaptive | False per s, fixed | False per s, adaptive |
|---|---:|---:|---:|---:|
| Nothing, 3–4 s | 0 of 960 | 0 | 0.29 | 0.21 |
| Resistance rises, 3–4 s | 143 of 960 | 0 | 0 | 0.08 |
| Resistance rises, silent 4–5 s | no spikes | no spikes | 0 | 0.31 |
| Resistance jumps, 2–4 s | 1224 of 1920 | 0 | 0 | 0.13 |
| Resistance falls, first 0.1 s | 61 of 96 | 61 | 0 | 0 |
| Background gets louder, 3–4 s | 11 of 960 | 4 | 48.94 | 0.21 |
| Electrode circuit with 100 pF input, 3–4 s | 1 of 960 | 0 | 0 | 0.21 |

The third row has no recall. It is undefined, not zero.

**The size of the loss depends on the circuit and the pulse.** All rows but the last use a large 1 nF input, which turns a rising resistance into a strong low-pass filter. Missed spikes in the fourth second of the rise, of 960:

| One change | Fixed | Adaptive |
|---|---:|---:|
| Input 1 nF, as above | 143 | 0 |
| Input 500 pF | 9 | 0 |
| Input 200 or 100 pF | 0 | 0 |
| Pulse half as wide, SD 0.08 ms | 942 | 69 |
| Pulse 1.5 times wider, SD 0.24 ms | 0 | 0 |

So these counts show what can happen. They do not say how often it happens with a real electrode.

- **A single good threshold can do as well.** Allow both rules one false alarm per second, silence included. Under the steady rise the best fixed threshold reaches a recall of 0.9997 and the adaptive rule 1.0000. The advantage is that nobody has to know that threshold in advance. When the resistance jumps, no single threshold suits the recording both before and after, and over the whole recording it is 0.937 against 0.9997 (difference 0.063, 95% interval 0.054 to 0.072). In 2–4 s alone a single fixed threshold again reaches 1.0000. Thresholds were chosen and scored on the same recordings.
- **Adaptation cannot help at the start.** It begins with the same threshold. If that was calibrated at the wrong resistance, both rules lose the same spikes for 100 ms. When resistance falls this makes the adaptive rule worse at equal cost, 0.990 against 1.000. The fixed rule was allowed either calibration there. Given the high-resistance start, the adaptive rule also reaches 1.000.
- **Drift can hide a real change.** Firing halves from 40 to 20 Hz while resistance falls. The fixed detector reports 18.0 and then 20.0 per second, a slight rise. The adaptive one reports 37.3 and then 20.1.
- **A perfect count can be wrong.** In one second of the louder background the adaptive rule reports 20 detections for 20 spikes. One is false and one spike is missing. This recording was picked because it shows this. It is the only such second for the adaptive rule in 144 with that background. Choose “Background jumps” in the experiment to see it.

**Where adaptation breaks.** Add a 30 µV, 8 Hz wave under the spikes. The adaptive rule takes the wave for noise and misses 936 of 960 spikes. The fixed rule misses 49 and adds 182 false alarms per second. At 15 µV the adaptive rule already misses 461. Neither has a high-pass filter.

The rate of 0.08 false alarms per second rests on four events. A repeat with 96 new recordings gave 0.23 per second. The adaptive rate is not always this low. It is 0.56 in the silence after a fall, up to 2.1 when the background swells and 3.0 in the second when it jumps.

## Run it

Run from the repository root with Python 3.14 on Linux.

```sh
python3.14 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -q
python tradeoff.py        # main results in tradeoff/, about 45 s, two processes
python limits.py          # circuit, pulse and wave checks, about 15 s
```

To try one recording with another threshold, change the 4.25:

```sh
python -c "
from tradeoff import *
x, truth = scene('rise', 7)
for adaptive in (False, True):
    found = detect(x, 4.25, scales(x, 7.3, adaptive))
    print('adaptive' if adaptive else 'fixed', tally(found, truth).tolist())"
```

Each row is one time window. Its three numbers are true detections, false alarms and misses.

## The first study

The [first replay](../index.html) and its twelve recordings are unchanged. It reported 15.67 detections per second in the fourth second of rising resistance with the fixed rule and 20.08 with the adaptive one, against 20 true spikes. The size of that loss depends on the noise drawn. The new recordings give 17.02 and 20.08. `python exchange.py` repeats the static check and `python study.py` rebuilds all first results in about 3 s.

## Limits

- One neuron, one pulse shape, white noise, and in most conditions a 1 nF input. With 40 µV pulses instead of 60 the recall gap in the fourth second of rising resistance grows from 0.15 to 0.94.
- The size and speed of the drift are assumed. So is which part of the electrode changes. In the `electrode` condition only the series resistance grows, from 10 to 900 kΩ. If the capacitance changed too, one would also have to say what happens to its stored charge.
- The larger resistance adds no thermal noise of its own. Real drift may therefore look noisier.
- Intervals cover noise and spike timing in this model, nothing else.

## Read further

[Protocol, tolerances and deviations](../DESIGN.md) · [Circuit and detector](../methods.md) · [All results and checks](results.json) · [Circuit, pulse and wave checks](limits.json) · [Counts by window](summary.csv) · [Threshold sweep](sweep.csv) · [Counts by recording](trials.csv) · [Detections](picks.csv) · [True spikes](truth.csv)

`picks.csv` and `truth.csv` give sample numbers at 25 kHz. [Neto et al.](https://www.frontiersin.org/journals/neuroscience/articles/10.3389/fnins.2018.00715/full) discuss loading and noise in real recording systems.
