"""References that do not use the production method, and the causality test."""
import math
from pathlib import Path
import numpy as np
from drift import FS, BLOCK, circuit, spread
import tradeoff as t


def circuit_error():
    """Largest difference in µV from Runge–Kutta over 60 ms at the steepest part of `curve`.

    The whole pulse train and noise enter as held samples. Resistance is continuous here
    and held for one sample in production. Integration starts from the production state.
    """
    x = 9*np.random.default_rng(20100).normal(size=t.N)
    x[int(2*FS)-25:int(2*FS)+26] -= 60*np.exp(-.5*(np.arange(-25, 26)/4)**2)
    y = circuit(x, t.path('curve'))
    first, sub = int(1.97*FS), 40
    h = 1/FS/sub
    slope = lambda s, v, u: ((u-v)/t.logistic(s)-v/1e7)/1e-9
    v, worst = y[first-1], 0.
    for i in range(first, first+1500):
        for j in range(sub):
            s = i/FS+j*h
            a = slope(s, v, x[i])
            b = slope(s+h/2, v+h*a/2, x[i])
            c = slope(s+h/2, v+h*b/2, x[i])
            d = slope(s+h, v+h*c, x[i])
            v += h*(a+2*b+2*c+d)/6
        worst = max(worst, abs(v-y[i]))
    return float(worst)


def electrode_error(images=20000):
    """Largest error of the settled response to held sinusoids, per unit input.

    The in-band impedance comes from the exchanged file. A held input also contains
    images at multiples of the sampling rate. Those use the circuit formula. The rest of
    that sum falls as one over its length, so two lengths are extrapolated.
    """
    table = np.loadtxt(Path(__file__).resolve().parent/'rc/impedance.csv', delimiter=',', skiprows=1)
    worst = 0.
    for row in table[[0, len(table)//3, len(table)//2, 2*len(table)//3, -1]]:
        w0 = 2*np.pi*row[0]
        w = w0+2*np.pi*FS*np.arange(-2*images, 2*images+1)
        z = 1e4+1/(1e-6+1j*w*1e-9)
        z[2*images] = row[1]+1j*row[2]
        gain = 1/(1+z*(1e-7+1j*w*1e-10))
        term = (1-np.exp(-1j*w0/FS))/(1j*w/FS)*gain
        expected = np.exp(1j*w0/FS)*(2*term.sum()-term[images:3*images+1].sum())
        n = np.arange(2500)
        phase = np.exp(1j*w0*n/FS)
        r = np.full(len(n), 1e4)
        got = (t.electrode(phase.real, r)+1j*t.electrode(phase.imag, r))/phase
        worst = max(worst, abs(got[-1]-expected))
    return float(worst)


def noise_rms(r):
    """µV after the circuit for held white input, plus amplifier noise."""
    k = 1/(1+r/1e7)
    a = np.exp(-1/(FS*k*r*1e-9))
    return 9*k*np.sqrt((1-a)/(1+a)), a


def false_alarm_rate(r, level):
    """Per second. P(x0 > x1 ≤ x2, x1 ≤ −level) for three Gaussian samples, then the dead time."""
    s, a = noise_rms(r)
    total = s*s+16
    r1, r2 = a*s*s/total, a*a*s*s/total
    q = lambda v: .5*np.vectorize(math.erfc)(v/math.sqrt(2))
    g, w = np.polynomial.legendre.leggauss(80)
    z = level/np.sqrt(total)
    u = z+(g+1)*3                                   # depth of the middle sample, z to z+6
    c = 1-r1*r1
    rho = (r2-r1*r1)/c
    p = 0.
    for ui, wi in zip(u, 3*w):
        low = -ui*(1-r1)/math.sqrt(c)               # neighbours, standardised given the middle
        v = low+(g+1)*(8-low)/2
        inner = np.sum(w*(8-low)/2*np.exp(-v*v/2)/math.sqrt(2*np.pi)*q((low-rho*v)/math.sqrt(1-rho*rho)))
        p += wi*math.exp(-ui*ui/2)/math.sqrt(2*np.pi)*inner
    rate = p*FS
    return rate/(1+rate*.0015)


def most_hits(pred, truth, tol=FS//1000):
    """Maximum number of one-to-one pairs in time order, by dynamic programming."""
    row = [0]*(len(truth)+1)
    for p in pred:
        new = [0]
        for j, q in enumerate(truth):
            new.append(max(row[j+1], new[j], row[j]+(abs(int(p)-int(q)) <= tol)))
        row = new
    return row[-1]


def peeking(x, start, adaptive=True):
    """Not causal on purpose. Uses the block it is deciding on."""
    return np.array([spread(x[i:i+BLOCK]) for i in range(0, len(x), BLOCK)])


def changed_decisions(x, start, cuts, rule=t.scales, adaptive=True):
    """Decisions and thresholds that move when every sample after a cut is replaced."""
    before = rule(x, start, adaptive)
    base = t.detect(x, 4.25, before)
    changed = 0
    for n in cuts:
        y = x.copy()
        y[n+1:] = 1e4*np.random.default_rng(n).normal(size=len(x)-n-1)
        after = rule(y, start, adaptive)
        # a minimum at sample p is reported at p+1
        changed += [p for p in base if p+1 <= n] != [p for p in t.detect(y, 4.25, after) if p+1 <= n]
        changed += not np.array_equal(before[:n//BLOCK+1], after[:n//BLOCK+1])
    return int(changed)


def references(starts, counts, kept):
    names = list(t.CONDITIONS)
    out = dict(circuit_uV=dict(error=circuit_error(), tolerance=.01),
               electrode_per_unit=dict(error=electrode_error(), tolerance=1e-6))
    out['noise_scale_uV'] = [dict(ohm=r, simulated=s, theory=float(math.hypot(noise_rms(r)[0], 4)), tolerance=.01)
                             for r, s in zip((40e3, 600e3), starts['steady'])]
    out['silent_false_alarms'] = []
    for name, r, cal in (('steady', 40e3, 0), ('high', 600e3, 1)):
        for k in (3, 3.5, 4.25):
            seen = int(counts[:, names.index(name), cal, 0, list(t.KS).index(k), 5, 1].sum())
            want = false_alarm_rate(r, k*starts[name][cal])*len(counts)
            out['silent_false_alarms'].append(dict(condition=name, k=k, seconds=len(counts), theory=want, simulated=seen,
                                                   poisson_sd=(seen-want)/math.sqrt(want)))
    cuts = [2498, 2499, 2500, 2501, 9999, 40321, 63750, 100001]
    causal = peeked = 0
    for name in names:
        x, _ = t.scene(name, t.SEEDS[0])
        for start in starts[name]:
            causal += changed_decisions(x, start, cuts)
            peeked += changed_decisions(x, start, cuts, peeking)
    out['causality'] = dict(cuts=cuts, traces=2*len(names), changed=causal, changed_by_peeking_rule=peeked)
    checked = wrong = 0
    for q, seed in list(zip(kept, t.SEEDS))[:4]:
        jitter = t.draws(seed)[0]
        for (name, _, _), pred in q.items():
            truth = t.spikes(t.CONDITIONS[name][1], jitter)
            checked += 1
            wrong += most_hits(pred, truth) != len(t.pairs(pred, truth))
    out['matching'] = dict(recordings=checked, disagreements=wrong)
    z = counts[:, :, 0, :, t.K0].sum(0)
    recall = lambda name, r, w: float(z[names.index(name), r, w, 0]/(z[names.index(name), r, w, 0]+z[names.index(name), r, w, 2]))
    out['negative_control_steady'] = [recall('steady', r, 4) for r in range(2)]
    out['positive_control_fall_fixed'] = [recall('fall', 0, w) for w in (1, 4)]
    first = counts[:, :, 0, :, t.K0, 0]
    out['first_100ms_rules_differ_in'] = int((first[:, :, 0] != first[:, :, 1]).any(-1).sum())
    return out
