# Drift and recall

| Document | What it covers | Formats |
|---|---|---|
| Summary | The verdict on one page | [Source](summary.md) · [PDF](summary.pdf) |
| Article | Why a time average has a floor | [Source](../article.md) · [Web](article.html) · [PDF](article.pdf) |
| Technical report | From the detector to the failed predictions | [Source](report.md) · [Web](report.html) · [PDF](report.pdf) |
| Talk | The experiment in ten slides | [Source](slides.md) · [PDF](slides.pdf) |
| Experiment | Listen to the simulated detector and change the noise | [Offline page](experiment.html) |

## Figures of the report

| Figure | What to look for | Source |
|---|---|---|
| [01](figures/01-story.svg) | The whole story | [Drawing](figures/01-story.excalidraw) |
| [02](figures/02-detector.svg) | Each block sets the next threshold | [Drawing](figures/02-detector.excalidraw) |
| [03](figures/03-late.svg) | The noise jumps before the line follows | [Drawing](figures/03-late.excalidraw) |
| [04](figures/04-trace.svg) | False alarms on one simulated trace | [CSV](data/04-trace.csv) |
| [05](figures/05-silence.svg) | In silence every pick is false | [Drawing](figures/05-silence.excalidraw) |
| [06](figures/06-test.svg) | The controls and predictions | [Drawing](figures/06-test.excalidraw) |
| [07](figures/07-budget.svg) | Both rates exceed one | [CSV](data/07-budget.csv) |
| [08](figures/08-records.svg) | Every recording is over the limit | [CSV](data/08-records.csv) |
| [09](figures/09-average.svg) | Why this average cannot hide the burst | [Drawing](figures/09-average.excalidraw) |
| [10](figures/10-blocks.svg) | The adaptive burst is short | [CSV](data/10-blocks.csv) |
| [11](figures/11-controls.svg) | The silent rate falls in both controls | [CSV](data/11-controls.csv) |
| [12](figures/12-conditions.svg) | The other conditions | [CSV](data/12-conditions.csv) |
| [13](figures/13-cost.svg) | Fewer alarms come with lower recall | [CSV](data/13-cost.csv) |
| [14](figures/14-recovery.svg) | One recovery exceeds the limit | [CSV](data/14-recovery.csv) |
| [15](figures/15-sweep.svg) | Exploratory step sizes | [CSV](data/15-sweep.csv) |
| [16](figures/16-routes.svg) | Two differences cancel in the total | [CSV](data/16-routes.csv) |
| [17](figures/17-closing.svg) | The closing map | [Drawing](figures/17-closing.excalidraw) |

The calm figures of the article, the README and the summary are [a02](figures/a02-detector.svg), [a04](figures/a04-trace.svg), [a07](figures/a07-budget.svg), [a09](figures/a09-average.svg), [a10](figures/a10-blocks.svg), [a13](figures/a13-cost.svg) and [a15](figures/a15-sweep.svg). Each shares the table or drawing of the report figure with its number.

Each figure also has a PNG in [figures](figures/). The [dictionary](data/DATA.md) connects plotted values to the original tables. [Figure code](figures.py) makes the charts. The drawings are written in the study's sketch folder and rendered by the shared kit. [Number code](quoted.py) writes the [quoted values](numbers.json).

## Study tables

- [Settings](../transfer/settings.json) give the timing and pulse shape.
- [Trial counts](../transfer/trials.csv) keep the seed of each simulation.
- [Summary](../transfer/summary.csv) gives counts and intervals for every region.
- [Decisions](../transfer/results.json) include recovery times and checks.
- [Sweep](../transfer/sweep.csv) holds the later comparison of step sizes.
- [Earlier study](../silence/summary.csv) gives the original rates by position of silence.
