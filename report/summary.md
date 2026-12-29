# The burst the average could not hide

A simulated neuron stops firing for a second while the background gets louder. Can a detector report false spikes then and still meet a limit of one false alarm per second over five seconds?

**In the planned test the adaptive detector gave 18.47 false alarms per second of silence and 3.84 per second overall.** The burst returned from an earlier simulation. The prediction that the average would hide it failed.

![Silent rate and five-second average, both above the limit of one](figures/a07-budget.svg)

*The one planned condition with a noise rise in silence. 95% intervals over 64 simulations. The orange point is the failed prediction. Values in `data/07-budget.csv`.*

**What happened.** The background rose to 2.3 times its starting size at 1.72 s. The detector sets its threshold from the 0.1 s block it has just heard, so it had to wait another 0.08 s. Meanwhile noise alone crossed the old threshold often. Those silent alarms by themselves force the average to at least 3.69 per second.

**The controls.** Without the rise the silent rate was 0.30. With the silence moved later it was 0.25, though the overall rate was still 3.19.

**The price.** In the planned condition the adaptive rule found 86.3% of the spikes against 96.2% with a fixed threshold. The fixed rule gave 45,286 false alarms against 1,229.

**Exploratory.** Only after seeing the verdicts did the study try a rise to 1.5 times the starting background. The silent rate was 2.16 per second and the average 0.55, so there the average does hide the burst. The same seeds were used.

Report the worst second beside the average, and say how it was chosen. Here the silent second was fixed in advance.
