# Distinguishing drift from a rate change

## Circuit

At 25 kHz, a single unit produces negative 60 µV Gaussian pulses of width σ = 0.16 ms every 50 ms starting 20 ms into each of four seconds. The fifth second is quiet. For the rate challenge the interval drops to 25 ms at 2 s. Truth marks pulse centers.

A series resistance R drives a 10 MΩ input L shunted by 1 nF C. Hold R at 40 kΩ, ramp from 40 to 600 kΩ across 5 s excluding the endpoint, or reverse that ramp. The large cable capacitance deliberately stresses loading. These are illustrative recording conditions. No measured longitudinal linkage is assumed.

Kirchhoff's law gives C dv/dt = (x−v)/R − v/L. Set k = L/(R+L), a = exp(−Δt/(kRC)). For each held sample advance v ← av + (1−a)kx with v initially zero. Assign that end value to the input sample index. State carries continuously across every sample. Comparing one, two and four resistance updates per held signal sample on a noiseless rising ramp gives maximum successive differences of 0.000215 and 0.000107 µV. The fixed step response agrees with the analytic exponential within 2×10⁻¹³ of unit input. This checks drift discretization at fixed acquisition rate.

Draw independent white Gaussian background (9 µV RMS before the circuit) and amplifier noise (4 µV RMS after). Reuse each seed 860–871 across scenarios. This isolates loading with fixed additive noise assumptions. There is no separate electrode thermal source, movement, sorting or change in waveform morphology.

## Detection before scoring

Eight disjoint one-second static quiet trials (800–807) set a common trigger at 4.25 times the mean median absolute deviation divided by 0.67448975, or 31.026 µV. This conservative Gaussian threshold was fixed before evaluation. The adaptive rule starts there, then every 100 ms replaces the scale with the preceding 100 ms estimate (minimum trigger 0.01 µV). It has no access to event timestamps. A negative local minimum at or below the signed trigger is reported one sample later. Use the first sample on a flat minimum. Require at least 1.5 ms between picks. Tests change future samples and check the prefix through the last decidable minimum.

Save picks before scoring, then match the earliest unmatched admissible truth once per detection within ±1 ms inclusive in each one-second half-open window. No truth lies within tolerance of a boundary. Bias is the mean signed detection minus reference time in ms for matches. Empty bias means no matches. Empty recall means no reference events. Calculate standard errors of apparent Hz across trials using sample SD divided by √12. Silent windows expose false positives, including 0.33/s for adaptive detection on the falling ramp. Its first second also misses about 7% of events because static warm-up is poorly matched. The improvement in the rising case depends on reduced upstream noise as loading grows.

## Independent fixtures

The [source](source/manifest.json) is a separate synthetic half-second Hodgkin–Huxley cable recording. A −1 µV fixed trigger with no added filtering recovers 10 of 10 events without extras. [Bundle](bundle/manifest.json) holds timestamps and scores for this test alone. The [RC spectrum](rc/manifest.json) tests SI units, domain and complex sign against 10 kΩ + 1 MΩ ∥ 1 nF (parallel branch added to series resistance) over 300–6000 Hz with exp(+iωt). The drift benchmark uses the simpler variable resistor. Neither fixture estimates an experimental trend.

## Transfer test

The question, fixed limits and predictions are in [transfer-design.md](transfer-design.md), the results in [article.md](article.md). The pulse is g(t)/max|g| × 60 µV with g(t) = −exp(−t²/2σ₁²) for t < 0 and −exp(−t²/2σ₂²) otherwise, plus a exp(−(t−d)²/2s²). Times are in ms from the true spike time: σ₁ = 0.09, σ₂ = 0.21, a = 0.34, d = 0.62, s = 0.24, support −0.6 to 1.6. The background is 9 µV RMS before the circuit and 4 µV after. The input is band-limited by Fourier interpolation with 16 midpoint steps per sample (`hold.fine_circuit`). The reference for recovery is the per-block noise scale, averaged over the 32 calibration seeds, of quiet recordings with the background after the step throughout.
