# Can an average hide false spikes?

A simulated neuron stops firing for a second. The background gets louder. A detector reports a burst of spikes during the silence. Would its average error rate over five seconds give that burst away?

![Simulated voltage of a silent neuron. The noise rises, the threshold follows late, and orange dots mark false alarms](report/figures/a04-trace.svg)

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

## Reproduce

From the repository root, with the versions in [requirements.txt](requirements.txt), run

```sh
python3 independent.py
python3 report/figures.py
python3 report/quoted.py --check
python3 -m unittest -q
```

The [design](transfer-design.md) records the predictions and a repair to the trace checks. [Methods](methods.md) describe the circuit. [Trial counts](transfer/trials.csv) feed the [summary](transfer/summary.csv). The [earlier study](SILENCE.md) and [original notes](NOTES.md) explain the change of input and include full simulation commands. Everything here uses artificial noise. No recording from tissue enters the test.
