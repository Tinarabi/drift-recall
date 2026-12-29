# Values behind the figures

All voltages and events are simulated. The main condition is c1 with the given timing and band-limited input. Rows labelled adaptive use the noise size of the previous block after the first block. The fixed rule keeps the calibration. The frozen rule updates once. A figure named with an a, such as a07-budget, is the calm form of figure 07 and uses the same table or drawing.

## Rows taken from the saved summary

[07-budget](07-budget.csv), [11-controls](11-controls.csv), [12-conditions](12-conditions.csv) and [13-cost](13-cost.csv) select rows from [the summary](../../transfer/summary.csv). The first compares two regions in c1. The second compares silence in three variants. The third gives silence and the whole recording for the five conditions with a silent second. The last compares three detectors over the whole recording.

- `condition`, `variant` and `input` identify the setting, the change to its timing or noise and the input treatment.
- `detector` is the rule. `region` spans `start_s` inclusive to `stop_s` exclusive in seconds.
- `recordings` counts simulations. Multiply it by the region length to get the exposure in seconds.
- `true_detections`, `false_alarms` and `misses` are pooled counts. `recall` is hits divided by hits plus misses. An empty field means there were no true spikes.
- `false_alarms_per_s` and `detections_per_s` divide the alarms and all detections by the exposure.
- `recall_low` and `recall_high` are the limits of the middle 95% of resampled recalls. `fa_low` and `fa_high` enclose both the resampling and the exact Poisson intervals.

[10-blocks](10-blocks.csv) reproduces [the block table](../../figures/timecourse.csv). Each row begins at `start_s` and covers 100 ms. The other two columns are the fixed and adaptive false alarms per second. The step falls inside a block, so this differs from counting 100 ms from the step.

[15-sweep](15-sweep.csv) selects the adaptive rows of [the exploratory sweep](../../transfer/sweep.csv). The multiplier is the new background over the old, before the circuit. The prefixes `silent` and `recording` name the two windows. The suffixes give pooled counts, rates per second and their lower and upper 95% limits.

## Extracted or calculated values

[04-trace](04-trace.csv) was made for this report. The first seed of [the settings](../../transfer/settings.json) is replayed with the study code from 1.66 to 1.86 s. Each row has the seed, the sample index, the time in seconds, the voltage and the signed threshold in µV. A one in `false_alarm` marks a minimum accepted by the adaptive rule and left unmatched by the scorer.

[08-records](08-records.csv) takes the c1 adaptive rows of [the trials](../../transfer/trials.csv). Each row is one recording, ranked by its total. `silent_second` and `all_five_seconds` are false alarm counts.

[14-recovery](14-recovery.csv) reads [the results](../../transfer/results.json). Each row gives the condition, the number of recordings and the number that came within tolerance. The median and longest times are in seconds. `within_limit` counts those within tolerance by 0.2 s.

[16-routes](16-routes.csv) was made for this report. For each seed and region, `saved` is the adaptive false alarm count in [the trials](../../transfer/trials.csv) and `second` is the count of [the separate calculation](../../independent.py) with the same seed.

The average drawing a09 also reads the earlier rates from [the earlier summary](../../silence/summary.csv). The hand drawings are sketches. Their curves encode no data. Numbers written in them are in [numbers.json](../numbers.json).
