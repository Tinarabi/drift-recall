**Neural signal processing** · [Article](article.md) · [PDF](report/article.pdf) · [Figure data](report/data/) · [Download ZIP](https://github.com/Tinarabi/drift-recall/archive/refs/heads/main.zip)

# False alarms during a silent second

A detector keeps reporting spikes after the simulated neuron stops firing. The noise has changed faster than the threshold can follow. Can a five-second average hide the burst?

![Simulated voltage of a silent neuron. The noise rises, the threshold follows late, and orange dots mark false alarms](report/figures/a04-trace.svg)

> **Try it yourself** · Extract the [ZIP](https://github.com/Tinarabi/drift-recall/archive/refs/heads/main.zip) and open `report/experiment.html` in a browser. Find the noise increase at 1.72 s. Count the false alarms before the next threshold update at 1.8 s.

[Check the results](#check-the-results) · [Full report](report/report.pdf)

## What the experiment shows

In this simulated recording the neuron fires nothing. The noise rises at 1.72 s, and the detector moves its threshold at 1.8 s. Every orange dot is a false alarm.

In the only planned condition where noise rose during silence, the adaptive detector gave **18.47 false alarms per second of silence and 3.84 per second over the whole recording**. Both exceeded the limit of one. The burst returned from an earlier simulation. The prediction that the average would hide it failed.

![The silent rate and the five-second rate with 95% intervals, both above the limit of one](report/figures/a07-budget.svg)

The points pool 64 simulations of this condition. The bars are 95% intervals over noise and spike timing. The orange point marks the failed prediction. [Figure data](report/data/07-budget.csv)

[Try the experiment offline](report/experiment.html) · [article](article.md) · [technical report](report/report.pdf) · [one page](report/summary.pdf) · [slides](report/slides.pdf) · [figures and data](report/README.md)

## Why the threshold is late

![Each block of noise sets the threshold for the next block](report/figures/a02-detector.svg)

The detector looks for deep dips in voltage. It judges their depth against the noise in the previous 0.1 s block. In this test the background jumped to 2.3 times its old size at 1.72 s. The detector had to wait another 0.08 s for its next update.

Even if the detector made no mistakes outside the silence, more than five false alarms in that second would already put the five-second average over budget.

## What updating costs

![False alarms and fraction of true spikes found for three rules](report/figures/a13-cost.svg)

Across the same 64 recordings, the fixed threshold found 96.2% of spikes and gave 45,286 false alarms. Updating every block found 86.3% and gave 1,229. The bars show 95% intervals for each rule. [Figure data](report/data/13-cost.csv)

## When the average looks safe

Only after reading the verdicts did the study repeat the test at other step sizes. At 1.5 times the initial background the silent rate was 2.16 per second and the average was 0.55. This exploratory result uses the same seeds. At 1.667 times, close to the earlier rise, the interval for the average crosses one.

[![Preview of the interactive simulation](report/figures/experiment.jpg)](report/experiment.html)

Open the experiment locally and compare the planned rise with the smaller one. When testing a detector, report the worst second alongside the average. Specify how the window was chosen. Here the silent second was fixed in advance.

## Check the results

Use Python 3.13 from the repository root. Create a separate environment for the [pinned packages](requirements.txt). The interactive experiment runs without Python.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python report/quoted.py --check
python -m unittest -q
```

<details>
<summary>Windows Command Prompt</summary>

```bat
python -m venv .venv
.venv\Scripts\activate.bat
python -m pip install -r requirements.txt
set OPENBLAS_NUM_THREADS=1
set PYTHONUTF8=1
python report/quoted.py --check
python -m unittest -q
```

</details>

On Windows with Python 3.13, the reported values matched the saved results. **85 of 85 tests passed.**

## Reproduce

From the repository root, with the versions in [requirements.txt](requirements.txt), run

```sh
python independent.py
python report/figures.py
```

The [design](transfer-design.md) records the predictions and a repair to the trace checks. [Methods](methods.md) describe the circuit. [Trial counts](transfer/trials.csv) feed the [summary](transfer/summary.csv). The [earlier study](SILENCE.md) and [original notes](NOTES.md) explain the change of input and include full simulation commands. Everything here uses artificial noise. No recording from tissue enters the test.
