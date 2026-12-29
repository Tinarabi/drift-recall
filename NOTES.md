# Can an average hide false spikes?

A simulated neuron falls silent for one second while the background noise jumps. A detector that adapts its threshold every 0.1 s is late, and invents spikes. In the [earlier study](SILENCE.md) the five-second average hid them. A test with another pulse, new timings and a step of 2.3 times the background, fixed before its conditions were opened, gave **18.47 false alarms per second of silence and 3.84 per second over the whole recording**. The false alarms transferred; the hiding did not. The strongest objection: that step was 2.3 times against 1.667 in the earlier study, so the average exceeding one per second follows largely from the larger step. At 1.667 the average is 0.96 (0.85 to 1.08), an exploratory value that is undecided.

![False alarms in time for one simulated condition: a short burst for the adaptive threshold, a lasting rise for the fixed one](figures/timecourse.png)

The main limit: one condition put the step inside the silence, and everything is simulated. At 1.5 times the background, a value tried after the verdicts were known, the average hides the burst again.

[Article](article.md) · [experiment](transfer/index.html) · [design](transfer-design.md) · [counts](transfer/summary.csv). Quick run: `python transfer.py && python transfer_page.py`.

## The earlier study: what does a detector report during silence?

When background noise jumped at 2.55 s, an adaptive detector reported **0.30 false alarms/s** in the silent final second. Moving the silence to the second containing the jump raised that rate to **3.49/s**. The simulated neuron fired no spikes in either window, so recall there is undefined.

![False alarms during one second of silence before, during or after a noise change. With steady noise all three detectors stay below one per second. During a periodic swell all three exceed it.](silence/silence.png)

[Move the silence and the noise jump](silence/index.html) offline, or run `python silence.py` to repeat the simulation.

### Timing matters

Each row uses the same 96 paired five-second recordings with one second silenced, a 1 nF input and calibration at 40 kΩ. The background rises from 9 to 15 µV at 2.55 s. Each entry gives false alarms per second of silence.

| Silent window | Fixed | Measured once | Adaptive |
|---|---:|---:|---:|
| 0–1 s | 0.31 | 0.36 | 0.34 |
| 2–3 s | 22.21 | 20.06 | 3.49 |
| 4–5 s | 50.01 | 44.88 | 0.30 |

All thresholds start at 4.25 times the calibrated noise scale. The middle detector measures noise once in the first 100 ms and freezes its threshold. The adaptive detector updates every 100 ms using the preceding block. It took 150 ms to settle after this jump. In the first 100 ms it reported **284 false alarms in 9.6 s** of combined silence.

Across 33 settings, adaptation met both tests for improvement in **21 of 33** against fixed and **19 of 33** against frozen. The paired recall gain must have a positive lower 95% limit. The upper 95% limit for false alarms must stay within one per second both overall and during silence. Otherwise the result is **no decision**, including the middle row above. At 600 kΩ calibration the counts fell to **4 of 33** against each. Under a periodic swell in the middle silent second, freezing gave 1.16 false alarms/s and adapting gave 2.09.

### Limits

These simulations use one pulse shape, artificial noise and a specified circuit. Detection rates alone can even give the wrong direction of a firing change. The intervals cover noise and spike timing in this model only.

The [earlier threshold sweep](tradeoff/README.md) held each input sample for 40 µs. Replaying the same seeds with a band-limited input and recalibrating changes fixed-detector misses from **143 to 60 of 960** during a resistance rise (3–4 s) and from **1224 to 915 of 1920** during a jump (2–4 s). Both are 1 nF stress cases. The silence experiment keeps the held input. The [electrode tone check](SILENCE.md#input-assumptions) also missed its 0.2% target.

## Reproduce

Run from the repository root with Python 3.14 on Linux. The stored tables let you run the tests and redraw the page before repeating the study.

```sh
python3.14 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -q
python silence.py
python cost_rules.py
python hold.py
python silence_page.py
python transfer.py
python sweep.py
python transfer_figures.py
python transfer_page.py
python independent.py
```

[Protocol and findings](SILENCE.md) · [Window counts and intervals](silence/summary.csv) · [Counts per recording](silence/trials.csv) · [Decisions and rate changes](silence/results.json) · [Input sensitivity](silence/hold.json) · [Threshold rules](silence/cost_rules.json) · [Original replay](index.html)
