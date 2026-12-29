"""True detections, misses and false alarms under drift. Voltages in µV, resistance in Ω.

python tradeoff.py          full run, writes tradeoff/
python tradeoff.py pilot    eight pilot trials, prints the run time, writes nothing
"""
import csv
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import numpy as np
from drift import FS, BLOCK, circuit, pick, spread

SPAN = 5
N = SPAN*FS
OUT = Path(__file__).resolve().parent/'tradeoff'
WINDOWS = [(0, .1), (.1, 1), (1, 2), (2, 3), (3, 4), (4, 5)]
KS = np.arange(3, 7.01, .25)
K0 = 5                                  # index of the published 4.25
CALS = ['low', 'high']                  # resistance during calibration
RULES = ['fixed', 'adaptive']
CALIBRATION = range(21000, 21032)
BLOCKS = [range(22000, 22024), range(23000, 23024)]
SEEDS = [s for b in BLOCKS for s in b]
REPEAT = range(25000, 25096)            # `rise` once more, after the main run
BOOT, BOOT_SEED = 2000, 24000

# name: resistance, spikes in each of the four active seconds, background
CONDITIONS = {
    'steady': ('low', (20, 20, 20, 20), 'even'),
    'high': ('high', (20, 20, 20, 20), 'even'),
    'rise': ('rise', (20, 20, 20, 20), 'even'),
    'fall': ('fall', (20, 20, 20, 20), 'even'),
    'curve': ('curve', (20, 20, 20, 20), 'even'),
    'double': ('low', (20, 20, 40, 40), 'even'),
    'rise and double': ('rise', (20, 20, 40, 40), 'even'),
    'fall and halve': ('fall', (40, 40, 20, 20), 'even'),
    'louder': ('low', (20, 20, 20, 20), 'louder'),
    'swell': ('low', (20, 20, 20, 20), 'swell'),
    'electrode': ('electrode', (20, 20, 20, 20), 'even'),
}
# Added after the main run. Smaller pulses, firing fast enough to disturb the noise estimate,
# and a 30 µV, 8 Hz wave under the spikes.
STRESS = {
    'small pulses': ('rise', (20, 20, 20, 20), 'even', 40),
    'very fast': ('low', (20, 20, 150, 150), 'even'),
    'slow wave': ('low', (20, 20, 20, 20), 'wave'),
}
TABLE = {**CONDITIONS, **STRESS}


def path(kind):
    """Resistance at the start of every sample interval."""
    t = np.arange(N)/FS
    low, high = 40e3, 600e3
    ramp = low+(high-low)*t/SPAN
    if kind == 'low':
        return np.full(N, low)
    if kind == 'high':
        return np.full(N, high)
    if kind == 'rise':
        return ramp
    if kind == 'fall':
        return high+low-ramp
    if kind == 'curve':
        return logistic(t)
    if kind == 'electrode':
        return 10e3+890e3*t/SPAN
    raise ValueError('Unknown resistance path')


def logistic(t):
    return 40e3+560e3/(1+np.exp(-(t-2)/.15))


def background(kind):
    """RMS in µV before the circuit."""
    t = np.arange(N)/FS
    if kind in ('even', 'wave'):
        return np.full(N, 9.)
    if kind == 'louder':
        return np.where(t < 2.55, 9., 15.)
    if kind == 'swell':
        return 9*(1+.5*np.sin(2*np.pi*t))
    raise ValueError('Unknown background')


def electrode(x, rs, rp=1e6, c=1e-9, rl=1e7, cl=1e-10, fs=FS):
    """Series rs, then rp parallel c, into rl parallel cl. Exact for held x and rs.

    States are the voltages on c and on cl, both zero at the start.
    """
    x, rs = np.asarray(x, float), np.asarray(rs, float)
    if x.ndim != 1 or x.shape != rs.shape or not np.isfinite([x, rs]).all() or np.any(rs <= 0):
        raise ValueError('Expected finite aligned samples and positive resistance')
    values, back = np.unique(rs, return_inverse=True)
    g = 1/values
    A = np.empty((len(g), 2, 2))
    A[:, 0, 0], A[:, 0, 1] = -(g+1/rp)/c, -g/c
    A[:, 1, 0], A[:, 1, 1] = -g/cl, -(g+1/rl)/cl
    # Scaling by the square roots of the capacitances makes the matrix symmetric
    root = np.sqrt([c, cl])
    w, v = np.linalg.eigh(A*root[:, None]/root)
    step = (v*np.exp(w/fs)[:, None, :])@np.swapaxes(v, 1, 2)/root[:, None]*root
    drive = np.linalg.solve(A, (step-np.eye(2))@np.stack([g/c, g/cl], -1)[..., None])[..., 0]
    step = step.reshape(-1, 4)[back].tolist()
    drive = (drive[back]*x[:, None]).tolist()
    y = np.empty(len(x))
    p = q = 0.
    for i, ((a, b, d, e), (f, h)) in enumerate(zip(step, drive)):
        p, q = a*p+b*q+f, d*p+e*q+h
        y[i] = q
    return y


def load(name, x, r):
    return electrode(x, r) if name == 'electrode' else circuit(x, r)


def draws(seed):
    rng = np.random.default_rng(seed)
    return rng.uniform(-1, 1, 160), rng.normal(size=N), rng.normal(size=N)


def spikes(rates, jitter):
    """Sample numbers of pulse centres. One jittered spike per slot."""
    out = []
    if sum(rates) > len(jitter):
        jitter = np.resize(jitter, sum(rates))
    for second, rate in enumerate(rates):
        slot = FS/rate
        u = jitter[len(out):len(out)+rate]
        out.extend(np.rint(second*FS+(np.arange(rate)+.5+.3*u)*slot).astype(int))
    return np.array(out, int)


def scene(name, seed):
    kind, rates, noise, *size = TABLE[name]
    jitter, before, after = draws(seed)
    truth = spikes(rates, jitter)
    x = before*background(noise)
    if noise == 'wave':
        x += 30*np.sin(16*np.pi*np.arange(N)/FS)
    offsets = np.arange(-25, 26)
    x[truth[:, None]+offsets] -= (size or [60])[0]*np.exp(-.5*(offsets/4)**2)
    return load(name, x, path(kind))+4*after, truth


def calibrate(name, seeds=CALIBRATION):
    """Mean noise scale of separate quiet seconds at the lowest and highest resistance."""
    ends = (10e3, 900e3) if name == 'electrode' else (40e3, 600e3)
    out = []
    for r in ends:
        s = []
        for seed in seeds:
            _, before, after = draws(seed)
            s.append(spread(load(name, 9*before[:FS], np.full(FS, r))+4*after[:FS]))
        out.append(float(np.mean(s)))
    return out


def scales(x, start, adaptive):
    """Noise scale in force during each 100 ms block. Uses finished blocks only."""
    if not adaptive:
        return np.full(len(x)//BLOCK, start)
    return np.array([start]+[spread(x[i-BLOCK:i]) for i in range(BLOCK, len(x), BLOCK)])


def detect(x, k, scale):
    return pick(x, np.repeat(np.maximum(.01, k*scale), BLOCK))


def pairs(pred, truth):
    """Hits as (detection, spike) positions. Same rule as drift.match, in samples."""
    out, j = [], 0
    for i, p in enumerate(pred):
        while j < len(truth) and p-truth[j] > FS//1000:
            j += 1
        if j < len(truth) and truth[j]-p <= FS//1000:
            out.append((i, j))
            j += 1
    return out


EDGES = np.array([w[0] for w in WINDOWS]+[SPAN])*FS


def tally(pred, truth):
    """Rows are windows, columns true detections, false alarms, misses."""
    hits = pairs(pred, truth)
    hit_truth = np.zeros(len(truth), bool)
    hit_truth[[j for _, j in hits]] = True
    extra = np.ones(len(pred), bool)
    extra[[i for i, _ in hits]] = False
    count = lambda v: np.histogram(v, EDGES)[0]
    return np.stack([count(truth[hit_truth]), count(np.asarray(pred, int)[extra]),
                     count(truth[~hit_truth])], -1)


def trial(job):
    seed, starts, names = job
    counts = np.zeros((len(names), 2, 2, len(KS), len(WINDOWS), 3), int)
    kept = {}
    for c, name in enumerate(names):
        x, truth = scene(name, seed)
        for a, start in enumerate(starts[name]):
            for r in range(2):
                scale = scales(x, start, r)
                for i, k in enumerate(KS):
                    pred = detect(x, k, scale)
                    if i == K0:
                        kept[name, CALS[a], RULES[r]] = pred
                    counts[c, a, r, i] = tally(pred, truth)
    return counts, kept


# Summaries. counts has axes trial, condition, calibration, rule, k, window, kind.

def ratio(top, bottom):
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(bottom > 0, top/bottom, np.nan)


def interval(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return [float(q) for q in np.percentile(v, [2.5, 97.5])] if len(v) else [None, None]


def weights(n):
    return np.random.default_rng(BOOT_SEED).multinomial(n, np.full(n, 1/n), BOOT)


def at_cost(level, recall, fa, target=1.):
    """Recall where false alarms per second first fall to target, going up in threshold."""
    order = np.argsort(level, kind='stable')
    recall, fa = recall[order], fa[order]
    below = np.flatnonzero(fa <= target)
    if not len(below) or below[0] == 0:
        return np.nan
    i = below[0]
    f = (fa[i-1]-target)/(fa[i-1]-fa[i])
    return recall[i-1]+f*(recall[i]-recall[i-1])


def equal_cost(counts, name, starts, hit_windows, fa_windows, target=1., names=tuple(CONDITIONS)):
    c = names.index(name)
    seconds = sum(np.diff(WINDOWS[w])[0] for w in fa_windows)
    levels = np.concatenate([KS*s for s in starts[name]])

    def both(w):
        z = np.tensordot(w, counts[:, c], 1)
        tp, fn = (z[..., hit_windows, j].sum(-1) for j in (0, 2))
        recall, fa = tp/(tp+fn), z[..., fa_windows, 1].sum(-1)/w.sum()/seconds
        return (at_cost(levels, recall[:, 0].ravel(), fa[:, 0].ravel(), target),
                at_cost(KS, recall[0, 1], fa[0, 1], target))
    n = len(counts)
    f, a = both(np.ones(n))
    boot = np.array([both(w) for w in weights(n)])
    diff = boot[:, 1]-boot[:, 0]
    return dict(fixed=float(f), adaptive=float(a), difference=float(a-f),
                interval=interval(diff), undefined_resamples=int(np.isnan(diff).sum()))


def save(name, header, rows):
    with (OUT/name).open('w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)


def blank(v):
    return '' if v is None or not np.isfinite(v) else float(v)


def summarise(counts):
    """One row per condition, calibration, rule and window at k = 4.25."""
    n = len(counts)
    W = weights(n)
    half = n//2
    rows = []
    for c, name in enumerate(CONDITIONS):
        for a, cal in enumerate(CALS):
            for r, rule in enumerate(RULES):
                for w, (lo, hi) in enumerate(WINDOWS):
                    z = counts[:, c, a, r, K0, w]
                    tp, fp, fn = z.sum(0)
                    T = n*(hi-lo)
                    b = W@z
                    ci = interval(ratio(b[:, 0], b[:, 0]+b[:, 2]))
                    fci = interval(b[:, 1]/T) if fp else [0., -math.log(.025)/T]
                    blocks = [float(ratio(q[:, 0].sum(), q[:, 0].sum()+q[:, 2].sum()))
                              for q in (z[:half], z[half:])]
                    fas = [q[:, 1].sum()/(T/2) for q in (z[:half], z[half:])]
                    rows.append([name, cal, rule, lo, hi, tp+fn, tp, fn, fp, round(T, 6),
                                 blank(ratio(tp, tp+fn)), *map(blank, ci), fp/T, *fci,
                                 (tp+fp)/T, *map(blank, blocks), *fas])
    return rows


SUMMARY = ('condition,calibration,detector,start_s,stop_s,true_spikes,true_detections,misses,'
           'false_alarms,seconds,recall,recall_low,recall_high,false_alarms_per_s,fa_low,fa_high,'
           'detections_per_s,recall_block1,recall_block2,fa_block1,fa_block2')


def contrast(counts, name, window, cal=0, names=tuple(CONDITIONS)):
    """Adaptive minus fixed at k = 4.25, paired by trial."""
    z = counts[:, names.index(name), cal, :, K0, window]
    T = np.diff(WINDOWS[window])[0]
    b = np.tensordot(weights(len(z)), z, 1)
    total = z.sum(0)
    rec = lambda q: ratio(q[..., 0], q[..., 0]+q[..., 2])
    out = dict(false_alarms_per_s=float((total[1, 1]-total[0, 1])/len(z)/T),
               false_alarms_interval=interval((b[:, 1, 1]-b[:, 0, 1])/len(z)/T))
    if total[0, 0]+total[0, 2]:
        out.update(recall=float(rec(total)[1]-rec(total)[0]),
                   recall_interval=interval(rec(b)[:, 1]-rec(b)[:, 0]))
    return out


def apparent_change(counts, name):
    """Detections per second in 3–4 s over those in 0–1 s, low calibration."""
    c = list(CONDITIONS).index(name)
    d = counts[:, c, 0, :, K0, :, :2].sum(-1)
    first, last = d[..., 0]+d[..., 1], d[..., 4]
    W = weights(len(d))
    rates = CONDITIONS[name][1]
    out = dict(true=rates[3]/rates[0])
    for r, rule in enumerate(RULES):
        out[rule] = dict(first_per_s=float(first[:, r].mean()), last_per_s=float(last[:, r].mean()),
                         ratio=float(last[:, r].sum()/first[:, r].sum()),
                         interval=interval((W@last[:, r])/(W@first[:, r])))
    return out


def deceptive(counts):
    """One-second windows whose detection count is right although spikes were missed."""
    out = []
    for c, name in enumerate(CONDITIONS):
        for r, rule in enumerate(RULES):
            z = counts[:, c, 0, r, K0, 2:5]
            tp, fp, fn = np.moveaxis(z, -1, 0)
            hit = (fp == fn) & (fn > 0)
            row = dict(condition=name, detector=rule, windows=int(hit.size), deceptive=int(hit.sum()))
            if hit.any():
                m = np.where(hit, fn, 0)
                t, w = np.unravel_index(m.argmax(), m.shape)
                row['largest'] = dict(seed=SEEDS[t], start_s=int(w+1), true=int(tp[t, w]+fn[t, w]),
                                      detections=int(tp[t, w]+fp[t, w]), true_detections=int(tp[t, w]),
                                      misses=int(fn[t, w]), false_alarms=int(fp[t, w]))
            out.append(row)
    return out


def stress(counts, extra, again, starts):
    names = tuple(STRESS)
    out = dict(note='Chosen after the main run. Exploratory.')
    whole = list(range(5)), list(range(6))
    out['recall_at_other_costs'] = {
        n: {str(q): equal_cost(counts, n, starts, *whole, q) for q in (.1, .3)} for n in ('rise', 'fall', 'curve')}
    out['small pulses'] = dict(
        pulse_uV=40, published=contrast(extra, 'small pulses', 4, names=names),
        **{f'{scope}_at_one_false_alarm_per_s': equal_cost(extra, 'small pulses', starts, *w, names=names)
           for scope, w in (('fourth_second', ([4], [4])), ('whole', whole))})
    out['repeat of rise'] = dict(seeds=[REPEAT[0], REPEAT[-1]], **{
        f'{lo}-{hi}': dict(contrast(again, 'rise', w, names=('rise',)),
                           counts={rule: dict(zip(('true_detections', 'false_alarms', 'misses'),
                                                  again[:, 0, 0, r, K0, w].sum(0).tolist())) for r, rule in enumerate(RULES)})
        for w, (lo, hi) in enumerate(WINDOWS) if w > 3})
    for n in ('very fast', 'slow wave'):
        z = extra[:, names.index(n), 0, :, K0].sum(0)
        out[n] = {rule: [dict(start_s=WINDOWS[w][0], true_spikes=int(z[r, w, 0]+z[r, w, 2]),
                              misses=int(z[r, w, 2]), false_alarms=int(z[r, w, 1])) for w in (2, 3, 4, 5)]
                      for r, rule in enumerate(RULES)}
    return out


def run(seeds, starts, names=tuple(CONDITIONS)):
    # two processes at most
    with ProcessPoolExecutor(2) as pool:
        done = list(pool.map(trial, [(s, starts, names) for s in seeds]))
    return np.array([d[0] for d in done]), [d[1] for d in done]


if __name__ == '__main__':
    begin = perf_counter()
    starts = {n: calibrate(n) for n in ('steady', 'electrode')}
    starts = {n: starts['electrode' if n == 'electrode' else 'steady'] for n in TABLE}
    if sys.argv[1:] == ['pilot']:
        counts, _ = run(range(20000, 20008), starts)
        print(f'{perf_counter()-begin:.1f} s', starts['steady'], starts['electrode'], counts.shape)
        raise SystemExit
    from check_tradeoff import references
    from page import build, figure
    OUT.mkdir(exist_ok=True)
    counts, kept = run(SEEDS, starts)
    extra, _ = run(SEEDS, starts, tuple(STRESS))
    again, _ = run(REPEAT, starts, ('rise',))
    # Predictions are on disk before anything is summarised
    save('picks.csv', 'seed,condition,detector,samples',
         [(s, name, rule, ' '.join(map(str, v))) for s, q in zip(SEEDS, kept)
          for (name, cal, rule), v in q.items() if cal == 'low'])
    save('truth.csv', 'seed,rates,samples',
         [(s, '-'.join(map(str, rates)), ' '.join(map(str, spikes(rates, draws(s)[0]))))
          for s in SEEDS for rates in sorted({v[1] for v in CONDITIONS.values()})])
    save('trials.csv', 'seed,condition,calibration,detector,start_s,stop_s,true_detections,false_alarms,misses',
         [(s, n, CALS[a], RULES[r], *WINDOWS[w], *counts[i, c, a, r, K0, w])
          for i, s in enumerate(SEEDS) for c, n in enumerate(CONDITIONS)
          for a in range(2) for r in range(2) for w in range(len(WINDOWS))])
    save('sweep.csv', 'condition,calibration,detector,k,start_s,stop_s,true_detections,false_alarms,misses,recall,false_alarms_per_s',
         [(n, CALS[a], RULES[r], k, *WINDOWS[w], *z, blank(ratio(z[0], z[0]+z[2])),
           z[1]/len(SEEDS)/(WINDOWS[w][1]-WINDOWS[w][0]))
          for c, n in enumerate(CONDITIONS) for a in range(2) for r in range(2)
          for i, k in enumerate(KS) for w in range(len(WINDOWS)) for z in [counts[:, c, a, r, i, w].sum(0)]])
    rows = summarise(counts)
    save('summary.csv', SUMMARY, rows)
    half = len(BLOCKS[0])
    result = dict(
        input_class='simulated', sampling_hz=FS, published_k=4.25,
        seeds=dict(calibration=[21000, 21031], evaluation=[[b[0], b[-1]] for b in BLOCKS], resampling=BOOT_SEED),
        noise_scale_uV={n: dict(zip(CALS, starts[n])) for n in ('steady', 'electrode')},
        main=contrast(counts, 'rise', 4),
        main_by_block=[contrast(counts[:half], 'rise', 4), contrast(counts[half:], 'rise', 4)],
        contrasts={n: {f'{lo}-{hi}': contrast(counts, n, w) for w, (lo, hi) in enumerate(WINDOWS)}
                   for n in CONDITIONS},
        recall_at_one_false_alarm_per_s={n: dict(
            fourth_second=equal_cost(counts, n, starts, [4], [4]),
            whole=equal_cost(counts, n, starts, list(range(5)), list(range(6)))) for n in CONDITIONS},
        apparent_change={n: apparent_change(counts, n) for n in ('steady', 'rise', 'double', 'rise and double', 'fall and halve')},
        deceptive_windows=deceptive(counts),
        stress=stress(counts, extra, again, starts),
        checks=references(starts, counts, kept))
    (OUT/'results.json').write_text(json.dumps(result, indent=1, ensure_ascii=False)+'\n')
    figure(rows, result, counts, starts)
    build(counts, starts, kept)
    print(json.dumps(dict(main=result['main'], checks=result['checks']), indent=1))
    print(f'{perf_counter()-begin:.0f} s')
