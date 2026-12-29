# The burst the average could not hide

Can a simulated neuron fall silent while a detector keeps reporting spikes?

## A silent neuron, a louder background

![](figures/01-story.svg)

A detector can report spikes from a simulated neuron that fires nothing.

## Each block sets the line for the next

![](figures/02-detector.svg)

The adaptive detector judges each block of 0.1 s by the noise of the block before.

## The line is late by 0.08 s

![](figures/03-late.svg)

The noise rises at 1.72 s and the line moves only at 1.8 s.

## In silence every pick is false

![](figures/05-silence.svg)

Nothing was fired there, so each pick is a false alarm.

## The predictions were fixed first

![](figures/06-test.svg)

The planned test expected the five-second average to hide the burst.

## The average failed too

![](figures/07-budget.svg)

The rates were 18.47 per second in silence and 3.84 per second overall.

## Updating also costs true spikes

![](figures/13-cost.svg)

Updating found 86.3% of the spikes and a fixed threshold found 96.2%.

## Exploratory: a smaller rise hides the burst

![](figures/15-sweep.svg)

At 1.5 times the noise, tried after the results, the rates were 2.16 and 0.55.

## Report the worst second beside the average

![](figures/17-closing.svg)

Say how the worst second was chosen, since here it was fixed in advance.
