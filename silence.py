"""Move the silent second and the noise step. Count what each detector reports. Voltages in µV.

python silence.py               full run, writes silence/, about 10 minutes, one process
python silence.py --keep DIR    the same, keeping one file per recording in DIR so that a stopped run resumes
python silence.py pilot         two development recordings, prints the run time, writes nothing
"""
import csv
import json
import math
import sys
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import numpy as np
import tradeoff as t
from drift import BLOCK, FS, circuit, spread

OUT = Path(__file__).resolve().parent/'silence'
N, SPAN, K = t.N, t.SPAN, 4.25
RULES = ['fixed', 'frozen', 'adaptive']
CALS = {'low': 40e3, 'high': 600e3}     # resistance during calibration
DEVELOPMENT = range(30000, 30008)
CALIBRATION = range(31000, 31032)
SEEDS = range(32000, 32096)
BOOT, BOOT_SEED = 10000, 34000
BUDGET = 1.                             # false alarms per second
MARGIN = 1.                             # false alarms per second
SETTLED = .10                           # part of the settled noise scale
CHANGE = .10                            # smallest relative rate change given a direction
SILENT = {'first': 0, 'middle': 2, 'last': 4}
STEPS = (.55, 2.55, 4.55)
LOUD = 15.
# resistance, spikes per second in the first two and the last two active seconds, background
SCENARIOS = {
    'steady': ('low', (20, 20), 'even'),
    'rise': ('rise', (20, 20), 'even'),
    'fall': ('fall', (20, 20), 'even'),
    'curve': ('curve', (20, 20), 'even'),
    'swell': ('low', (20, 20), 'swell'),
    'double': ('low', (20, 40), 'even'),
    'rise and double': ('rise', (20, 40), 'even'),
    'fall and halve': ('fall', (40, 20), 'even'),
    **{f'louder at {s} s': ('low', (20, 20), s) for s in STEPS},
}
CELLS = [(name, where) for name in SCENARIOS for where in SILENT]


def draws(seed):
    """Forty jitters for each of the five seconds, then noise before and after the circuit."""
    rng = np.random.default_rng(seed)
    return rng.uniform(-1, 1, (SPAN, 40)), rng.normal(size=N), rng.normal(size=N)


def rates(name, where):
    """Spikes in each of the five seconds."""
    a, b = SCENARIOS[name][1]
    out = [a, a, b, b]
    out.insert(SILENT[where], 0)
    return out


def spikes(name, where, jitter):
    """Sample numbers of pulse centres. A second keeps its jitter wherever the silence lies."""
    out = []
    for second, rate in enumerate(rates(name, where)):
        if rate:
            out.extend(np.rint((second+(np.arange(rate)+.5+.3*jitter[second, :rate])/rate)*FS).astype(int))
    return np.array(out, int)


def background(name):
    kind = SCENARIOS[name][2]
    return np.where(np.arange(N)/FS < kind, 9., LOUD) if isinstance(kind, float) else t.background(kind)


def scene(name, where, seed):
    jitter, before, after = draws(seed)
    truth = spikes(name, where, jitter)
    x = before*background(name)
    offsets = np.arange(-25, 26)
    x[truth[:, None]+offsets] -= 60*np.exp(-.5*(offsets/4)**2)
    return circuit(x, t.path(SCENARIOS[name][0]))+4*after, truth


def calibrate(seeds=CALIBRATION):
    """Mean noise scale of separate quiet seconds, by calibration resistance."""
    out = {}
    for cal, r in CALS.items():
        s = []
        for seed in seeds:
            _, before, after = draws(seed)
            s.append(spread(circuit(9*before[:FS], np.full(FS, r))+4*after[:FS]))
        out[cal] = float(np.mean(s))
    return out


def scales(x, start, rule):
    """Noise scale in force during each 100 ms block, from finished blocks only.

    fixed: the calibration throughout. frozen: the calibration, then the first block of this
    recording for good. adaptive: the calibration, then always the block before.
    """
    if rule == 'frozen':
        return np.r_[start, np.full(len(x)//BLOCK-1, spread(x[:BLOCK]))]
    if rule not in RULES:
        raise ValueError('Unknown rule')
    return t.scales(x, start, rule == 'adaptive')


def windows(name, where):
    """Label, start and stop. Seconds first, then 100 ms and the following 350 ms after each transition."""
    out = [(f'second {s+1}', float(s), s+1.) for s in range(SPAN)]
    s, kind = SILENT[where], SCENARIOS[name][2]
    at = [('recording start', 0.)]
    if s:
        at.append(('silence starts', float(s)))
    if s < SPAN-1:
        at.append(('silence ends', s+1.))
    if isinstance(kind, float):
        at.append(('noise step', kind))
    change = [2., 3., 3.][[4, 2, 0].index(s)]
    if len(set(SCENARIOS[name][1])) > 1 and change != s+1:
        at.append(('rate change', change))
    for label, a in at:
        out += [(label+', first 100 ms', a, round(a+.1, 6)), (label+', 100-450 ms', round(a+.1, 6), round(a+.45, 6))]
    return out


def outcome(pred, truth):
    """Samples of found spikes, false alarms and missed spikes. Matching covers the whole recording."""
    hits = t.pairs(pred, truth)
    found, good = np.zeros(len(truth), bool), np.zeros(len(pred), bool)
    if hits:
        i, j = np.array(hits).T
        good[i] = found[j] = True
    return truth[found], np.asarray(pred, int)[~good], truth[~found]


def count(parts, spans):
    """Rows are windows, half open. A hit or miss belongs to its spike, a false alarm to its detection."""
    return np.array([[int(((v >= round(a*FS)) & (v < round(b*FS))).sum()) for v in parts] for a, b in spans])


def settled(name):
    """Noise scale after the step at 40 kΩ, from the circuit formula and not from a recording."""
    k = 1/(1+40e3/1e7)
    a = math.exp(-1/(FS*k*40e3*1e-9))
    return math.hypot(LOUD*k*math.sqrt((1-a)/(1+a)), 4)


def lag(name, scale):
    """Seconds from the noise step to the first block whose scale is settled. NaN without a step."""
    step = SCENARIOS[name][2]
    if not isinstance(step, float):
        return math.nan
    for b in range(math.ceil(step*FS/BLOCK), len(scale)):
        if abs(scale[b]/settled(name)-1) <= SETTLED:
            return b*BLOCK/FS-step
    return math.inf


def trial(seed, start):
    """Everything kept of one seed: counts by cell, calibration and rule, picks and lags."""
    counts, picks, lags = {}, {}, {}
    for cell in CELLS:
        x, truth = scene(*cell, seed)
        spans = [w[1:] for w in windows(*cell)]
        for cal in CALS:
            for rule in RULES:
                s = scales(x, start[cal], rule)
                pred = t.detect(x, K, s)
                key = '|'.join((*cell, cal, rule))
                counts[key] = count(outcome(pred, truth), spans).tolist()
                if cal == 'low':
                    picks[key] = pred
                    lags[key] = lag(cell[0], s)
    return dict(counts=counts, picks=picks, lags=lags)


def stored(seed, start, keep):
    if keep is None:
        return trial(seed, start)
    source = b''.join((OUT.parent/f).read_bytes() for f in ('silence.py', 'tradeoff.py', 'drift.py'))
    path = Path(keep)/f'{seed}-{sha256(source+json.dumps(start).encode()).hexdigest()[:12]}.json'
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix('.part')
        part.write_text(json.dumps(trial(seed, start)))
        part.rename(path)
    return json.loads(path.read_text())


# Summaries. The recording is the unit everywhere.

def weights(n):
    return np.random.default_rng(BOOT_SEED).multinomial(n, np.full(n, 1/n), BOOT)


def limits(v, level=.05):
    v = v[np.isfinite(v)]
    return [float(q) for q in np.percentile(v, [50*level, 100-50*level])] if len(v) else [math.nan]*2


def poisson(n, level=.05):
    """Exact limits for the mean of one Poisson count."""
    def below(m, k):
        return sum(math.exp(-m+j*math.log(m)-math.lgamma(j+1)) for j in range(k+1)) if m else 1.

    def solve(f):
        lo, hi = 0., n+20+10*math.sqrt(n+1)
        for _ in range(80):
            mid = (lo+hi)/2
            lo, hi = (mid, hi) if f(mid) else (lo, mid)
        return lo
    return [solve(lambda m: 1-below(m, n-1) < level/2) if n else 0., solve(lambda m: below(m, n) > level/2)]


def alarm_limits(fp, W, seconds):
    """The wider of the resampled and the Poisson limits, per second over all recordings."""
    a, b = limits(W@fp/seconds), poisson(int(fp.sum()))
    return [min(a[0], b[0]/seconds), max(a[1], b[1]/seconds)]


def fraction(z):
    n = z[..., 0]+z[..., 2]
    return np.where(n > 0, z[..., 0]/np.maximum(n, 1), np.nan)


def decide(gain, whole, silent):
    """Improvement only with a recall gain above zero and both false alarm limits within the budget."""
    why = []
    if not gain[0] > 0:
        why.append('recall falls' if gain[1] < 0 else 'recall gain not shown')
    if whole[1] > BUDGET:
        why.append('false alarm budget not met over the recording')
    if silent[1] > BUDGET:
        why.append('false alarm budget not met in silence')
    return ('no decision', '; '.join(why)) if why else ('improvement', '')


def change(first, last, true, W):
    """Detections in the last over the first active second against the true change.

    A direction is read only when the whole interval lies beyond 10% from no change.
    """
    with np.errstate(invalid='ignore', divide='ignore'):
        ratio, ci = float(np.divide(last.sum(), first.sum())), limits((W@last)/(W@first))
    side = 1 if ci[0] > 1+CHANGE else -1 if ci[1] < 1-CHANGE else 0
    want = int(np.sign(true-1))
    if want:
        verdict = 'right' if side == want else 'wrong sign' if side else 'hidden'
    else:
        verdict = 'false change' if side else 'right' if ci[0] >= 1-CHANGE and ci[1] <= 1+CHANGE else 'unclear'
    return dict(true_ratio=true, apparent_ratio=ratio, interval=ci, verdict=verdict,
                recordings_with_wrong_sign=int((np.sign(last-first) == -want).sum()) if want else None)


def blank(v):
    return '' if v is None or not math.isfinite(v) else v


def table(name, header, rows):
    with (OUT/name).open('w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)


SUMMARY = ('scenario,silence,calibration,detector,window,start_s,stop_s,seconds,true_spikes,true_detections,misses,'
           'false_alarms,recall,recall_low,recall_high,false_alarms_per_s,fa_low,fa_high,detections_per_s,true_per_s')


def analyse(runs, start):
    n, W = len(runs), weights(len(runs))
    z = {k: np.array([r['counts'][k] for r in runs]) for k in runs[0]['counts']}   # recording, window, kind
    rows, decisions, changes, lags = [], [], [], []
    for cell in CELLS:
        spans = [('recording', 0., float(SPAN)), *windows(*cell)]
        silent = SILENT[cell[1]]
        for cal in CALS:
            both = {}
            for rule in RULES:
                q = z['|'.join((*cell, cal, rule))]
                full = np.concatenate([q[:, :SPAN].sum(1, keepdims=True), q], 1)
                both[rule] = full
                for w, (label, a, b) in enumerate(spans):
                    v = full[:, w]
                    tp, fp, fn = map(int, v.sum(0))
                    T = round(n*(b-a), 6)
                    r = limits(fraction(np.stack([W@v[:, j] for j in range(3)], -1))) if tp+fn else [math.nan]*2
                    rows.append([*cell, cal, rule, 'silent '+label if w == silent+1 else label, a, b, T, tp+fn, tp, fn, fp,
                                 blank(tp/(tp+fn) if tp+fn else None), *map(blank, r), fp/T,
                                 *alarm_limits(v[:, 1], W, T), (tp+fp)/T, (tp+fn)/T])
                active = [s for s in range(SPAN) if s != silent]
                d = q[:, :, 0]+q[:, :, 1]
                pace = rates(*cell)
                changes.append(dict(scenario=cell[0], silence=cell[1], calibration=cal, detector=rule,
                                    first_s=active[0], last_s=active[-1],
                                    **change(d[:, active[0]], d[:, active[-1]], pace[active[-1]]/pace[active[0]], W)))
            for other in ('fixed', 'frozen'):
                a, b = both['adaptive'], both[other]
                rec = [fraction(np.stack([W@v[:, 0, j] for j in range(3)], -1)) for v in (a, b)]
                gain = float(fraction(a[:, 0].sum(0))-fraction(b[:, 0].sum(0)))
                ci = limits(rec[0]-rec[1])
                fa = [alarm_limits(a[:, w, 1], W, n*T) for w, T in ((0, SPAN), (silent+1, 1))]
                verdict, why = decide(ci, *fa)
                decisions.append(dict(scenario=cell[0], silence=cell[1], calibration=cal, against=other,
                                      recall_gain=gain, interval=ci, interval_all_cells=limits(rec[0]-rec[1], .05/len(CELLS)),
                                      false_alarms_per_s=float(a[:, 0, 1].sum()/n/SPAN), false_alarm_interval=fa[0],
                                      silent_false_alarms_per_s=float(a[:, silent+1, 1].sum()/n), silent_interval=fa[1],
                                      verdict=verdict, why=why))
        for rule in RULES:
            v = np.array([r['lags']['|'.join((*cell, 'low', rule))] for r in runs], float)
            if np.isnan(v).all():
                continue
            ok = v[np.isfinite(v)]
            lags.append(dict(scenario=cell[0], silence=cell[1], detector=rule, recordings=n, settled=len(ok),
                             median_s=float(np.median(ok)) if len(ok) else None, longest_s=float(ok.max()) if len(ok) else None))
    # Same second, same noise, same circuit. Only the spikes differ.
    placed, position = [], []
    for name in SCENARIOS:
        for rule in RULES:
            fa = {w: z['|'.join((name, w, 'low', rule))][:, :SPAN, 1] for w in SILENT}
            for w, s in SILENT.items():
                other = np.mean([fa[v][:, s] for v in SILENT if v != w], 0)
                placed.append(dict(scenario=name, detector=rule, second=s+1, silent_per_s=float(fa[w][:, s].mean()),
                                   active_per_s=float(other.mean()), difference=float((fa[w][:, s]-other).mean()),
                                   interval=limits(W@(fa[w][:, s]-other)/n)))
            d = fa['last'][:, 4]-fa['first'][:, 0]
            position.append(dict(scenario=name, detector=rule, **{w+'_per_s': float(fa[w][:, s].mean()) for w, s in SILENT.items()},
                                 last_minus_first=float(d.mean()), interval=limits(W@d/n)))
    result = dict(input_class='simulated', recordings=n, seconds_each=SPAN, threshold=K, noise_scale_uV=start,
                  seeds=dict(calibration=[CALIBRATION[0], CALIBRATION[-1]], evaluation=[SEEDS[0], SEEDS[-1]], resampling=BOOT_SEED),
                  budget_per_s=BUDGET, margin_per_s=MARGIN, settled_scale_uV=settled('louder'),
                  silence_by_position=position, silent_against_active=placed, decisions=decisions,
                  apparent_change=changes, recovery=lags)
    return rows, result


def tidy(v):
    if isinstance(v, dict):
        return {k: tidy(q) for k, q in v.items()}
    if isinstance(v, (list, tuple)):
        return [tidy(q) for q in v]
    return None if isinstance(v, float) and not math.isfinite(v) else v


KIND = 'true_detections,false_alarms,misses'


def main(keep=None):
    begin = perf_counter()
    start = calibrate()
    runs = []
    for i, seed in enumerate(SEEDS):
        runs.append(stored(seed, start, keep))
        if i % 16 == 15:
            print(f'{i+1} of {len(SEEDS)} recordings, {perf_counter()-begin:.0f} s', flush=True)
    OUT.mkdir(exist_ok=True)
    lines = [(seed, *k.split('|')[:2], k.split('|')[3], ' '.join(map(str, p)))
             for seed, r in zip(SEEDS, runs) for k, p in r['picks'].items()]
    table('picks.csv', 'seed,scenario,silence,detector,samples', [q for q in lines if q[0] < SEEDS[8]])
    table('trials.csv', 'seed,scenario,silence,calibration,detector,'+','.join(f'{k}_{s+1}' for s in range(SPAN) for k in KIND.split(',')),
          [(seed, *k.split('|'), *np.ravel(v[:SPAN])) for seed, r in zip(SEEDS, runs) for k, v in r['counts'].items()])
    rows, result = analyse(runs, start)
    table('summary.csv', SUMMARY, rows)
    result['picks_sha256'] = sha256('\n'.join(','.join(map(str, q)) for q in lines).encode()).hexdigest()
    from check_silence import references
    result['checks'] = references(start)
    (OUT/'results.json').write_text(json.dumps(tidy(result), indent=1, ensure_ascii=False, allow_nan=False)+'\n')
    from silence_page import build, figure
    figure(result)
    build(start)
    print(f'{perf_counter()-begin:.0f} s')


if __name__ == '__main__':
    if sys.argv[1:] == ['pilot']:
        begin = perf_counter()
        start = calibrate(DEVELOPMENT)
        rows, result = analyse([trial(s, start) for s in DEVELOPMENT[:2]], start)
        print(f'{perf_counter()-begin:.1f} s', start, len(rows))
    else:
        main(sys.argv[2] if sys.argv[1:2] == ['--keep'] else None)
