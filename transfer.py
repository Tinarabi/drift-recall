"""Does the step-inside-silence failure hold for another pulse, other timings and rates? Voltages in µV.

python transfer.py          full run on transfer/settings.json, writes transfer/, two processes
python transfer.py pilot    repo settings on development seeds, prints only, writes nothing
"""
import csv
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
import numpy as np
import check_silence as cs
import check_tradeoff as ct
import hold
import silence as s
import tradeoff as t
import waveform
from drift import BLOCK, FS, circuit, spread

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'transfer'
N, SPAN, K = t.N, t.SPAN, s.K
RULES = s.RULES
INPUTS = ('band-limited', 'held')       # the first is the study, the second a comparison
BASE = 9.                               # background before the circuit
AFTER = 4.                              # amplifier noise
BUDGET = s.BUDGET
LAG_LIMIT = .2                          # s
TONE_LIMIT = hold.TOLERANCE
SUBSTEPS = 16                           # per sample; 8 missed the tone limit at 6 kHz in the pilot


def load_settings(path=OUT/'settings.json'):
    q = json.loads(Path(path).read_text())
    for c in [*q['conditions'], q['rate_change']]:
        if (c['noise_step_s'] is None) != (c.get('noise_multiplier') is None):
            raise ValueError('A step needs a multiplier and only a step has one')
        a = c['silence_start_s']
        if a is not None and not 0 <= a <= SPAN-1:
            raise ValueError('The silent second must lie inside the recording')
        if c['noise_step_s'] is not None and not 0 < c['noise_step_s'] < SPAN:
            raise ValueError('The step must lie inside the recording')
        t.path(c['resistance'])         # raises for an unknown profile
    return q


def pulse(p):
    """Sample offsets from the reference time and the values in µV to add there."""
    first = math.ceil(p['support_start_ms']*FS/1000-1e-9)
    last = math.floor(p['support_stop_ms']*FS/1000+1e-9)
    offsets = np.arange(first, last+1)
    return offsets, p['amplitude_uV']*waveform.shape(offsets*1000/FS, p)


def spikes(c, seed, offsets):
    """Reference samples. One jittered spike per slot; a pulse that would touch silence is left out."""
    jitter = np.random.default_rng([seed, 1]).uniform(-1, 1, 4096)
    if 'change_time_s' in c:
        pieces = [(0., c['change_time_s'], c['rate_before_hz']), (c['change_time_s'], SPAN, c['rate_after_hz'])]
    else:
        pieces = [(0., float(SPAN), c['rate_hz'])]
    centres = []
    for a, b, rate in pieces:
        u = jitter[len(centres):len(centres)+math.ceil((b-a)*rate)]
        times = a+(np.arange(len(u))+.5+.3*u)/rate
        centres.extend(times[times < b])
    q = np.rint(np.array(centres)*FS).astype(int)
    keep = (q+offsets[0] >= 0) & (q+offsets[-1] < N)
    if c['silence_start_s'] is not None:
        a = round(c['silence_start_s']*FS)
        keep &= (q+offsets[-1] < a) | (q+offsets[0] >= a+FS)
    return q[keep]


def background(c):
    """RMS before the circuit at every sample."""
    out = np.full(N, BASE)
    if c['noise_step_s'] is not None:
        out[np.arange(N) >= c['noise_step_s']*FS] *= c['noise_multiplier']
    return out


def through(resistance, x, r, kind):
    if kind == 'band-limited':
        return (hold.fine if resistance == 'electrode' else hold.fine_circuit)(x, r, substeps=SUBSTEPS)
    return (t.electrode if resistance == 'electrode' else circuit)(x, r)


def add_pulses(x, truth, offsets, values):
    """Add one pulse at every reference sample, overlaps summing.

    The index and value arrays are flattened to one length. NumPy 2.5.5 returns wrong sums from
    np.add.at when a one-dimensional pulse is broadcast over a two-dimensional index.
    """
    np.add.at(x, (truth[:, None]+offsets).ravel(), np.tile(values, len(truth)))


def scene(c, seed, wave, kind='band-limited'):
    offsets, values = wave
    _, before, after = s.draws(seed)
    truth = spikes(c, seed, offsets)
    x = before*background(c)
    add_pulses(x, truth, offsets, values)
    return through(c['resistance'], x, t.path(c['resistance']), kind)+AFTER*after, truth


def calibrate(resistance, kind, seeds=s.CALIBRATION):
    """The rule of the earlier study: mean noise scale of separate quiet seconds at the low resistance."""
    r = np.full(FS, 10e3 if resistance == 'electrode' else 40e3)
    out = []
    for seed in seeds:
        _, before, after = s.draws(seed)
        out.append(spread(through(resistance, BASE*before[:FS], r, kind)+AFTER*after[:FS]))
    return float(np.mean(out))


def reference(c, kind, seeds=s.CALIBRATION):
    """Noise scale each 100 ms block would have if the background after the step had always been there."""
    out = []
    for seed in seeds:
        _, before, after = s.draws(seed)
        y = through(c['resistance'], BASE*c['noise_multiplier']*before, t.path(c['resistance']), kind)+AFTER*after
        out.append([spread(y[i:i+BLOCK]) for i in range(0, N, BLOCK)])
    return np.mean(out, 0)


def lag(c, scale, ref):
    """Seconds from the step to the start of the first block within 10% of the reference."""
    for b in range(math.ceil(c['noise_step_s']*FS/BLOCK-1e-9), len(scale)):
        if abs(scale[b]/ref[b]-1) <= s.SETTLED:
            return b*BLOCK/FS-c['noise_step_s']
    return math.inf


def exposed(c):
    """A rise in background that happens while the neuron is silent."""
    a, step = c['silence_start_s'], c['noise_step_s']
    return a is not None and step is not None and c['noise_multiplier'] > 1 and a <= step < a+1


def variants(c):
    """The condition as given and its paired controls, which share every seed."""
    out = {'given': c}
    if c['noise_step_s'] is not None:
        out['no step'] = dict(c, noise_step_s=None, noise_multiplier=None)
        if exposed(c) and c['noise_step_s']+1.5 <= SPAN:
            out['silent later'] = dict(c, silence_start_s=round(c['noise_step_s']+.5, 6))
    return out


def regions(c):
    """Name and half-open sample range."""
    out = {'recording': (0, N)}
    if c['silence_start_s'] is not None:
        a = round(c['silence_start_s']*FS)
        out['silent'] = (a, a+FS)
    if c['noise_step_s'] is not None:
        a = round(c['noise_step_s']*FS)
        out['step, first 100 ms'] = (a, min(N, a+FS//10))
        out['step, 100-450 ms'] = (min(N, a+FS//10), min(N, a+round(.45*FS)))
    if 'change_time_s' in c:
        a = round(c['change_time_s']*FS)
        out['before change'], out['after change'] = (0, a), (a, N)
    return out


def count(parts, span):
    a, b = span
    return [int(((v >= a) & (v < b)).sum()) for v in parts]     # found, false, missed


def trial(job):
    seed, cells, wave, starts, keep = job
    out = {}
    for key, c, kind in cells:
        x, truth = scene(c, seed, wave, kind)
        for rule in RULES:
            scale = s.scales(x, starts[c['resistance'], kind], rule)
            pred = t.detect(x, K, scale)
            parts = s.outcome(pred, truth)
            q = dict(counts={n: count(parts, span) for n, span in regions(c).items()}, spikes=len(truth),
                     detections=len(pred), shortest=int(np.diff(pred).min()) if len(pred) > 1 else None,
                     scale=scale if rule == 'adaptive' and c['noise_step_s'] is not None else None)
            if keep:
                q['shown'] = dict(truth=truth.tolist(), picks=[int(p) for p in pred], level=np.round(K*scale, 3).tolist())
            out[key, rule] = q
        if keep:
            bins = x.reshape(-1, FS//250)
            out[key, 'trace'] = [np.round(f(1), 1).tolist() for f in (bins.min, bins.max)]
    return out


def cells_of(settings):
    out = {}
    for c in [*settings['conditions'], settings['rate_change']]:
        for name, q in variants(c).items():
            out[c['id'], name, INPUTS[0]] = q
        out[c['id'], 'given', INPUTS[1]] = c
    return [(key, c, key[2]) for key, c in out.items()]


def tones(resistances=(40e3, 600e3)):
    """Gain and phase error of the band-limited resistor circuit against the sinusoidal divider."""
    out = []
    for r in resistances:
        k = 1/(1+r/1e7)
        for f in hold.TONES:
            w = 2*np.pi*f
            y = hold.fine_circuit(np.cos(w*np.arange(FS)/FS), np.full(FS, r), substeps=SUBSTEPS)
            got = hold.gain(y, f, 20000)
            want = k/(1+1j*w*k*r*1e-9)
            out.append(dict(series_ohm=r, tone_Hz=f, relative_error=float(abs(got/want-1))))
    return out


def run(settings, wave, seeds, processes=2):
    cells = cells_of(settings)
    starts = {(c['resistance'], kind): calibrate(c['resistance'], kind) for _, c, kind in cells}
    jobs = [(seed, cells, wave, starts, i < 4) for i, seed in enumerate(seeds)]
    with ProcessPoolExecutor(processes) as pool:
        done = list(pool.map(trial, jobs))
    return cells, starts, done


def analyse(settings, cells, starts, done):
    n = len(done)
    W = s.weights(n)
    summary, out = [], {}
    for key, c, kind in cells:
        cid, variant, _ = key
        entry = out.setdefault(cid, {}).setdefault(f'{variant}|{kind}', dict(setting=c, detectors={}))
        for rule in RULES:
            rows = [d[key, rule] for d in done]
            q = entry['detectors'][rule] = {}
            for name, (a, b) in regions(c).items():
                z = np.array([r['counts'][name] for r in rows])
                tp, fp, fn = map(int, z.sum(0))
                seconds = (b-a)/FS
                total = n*seconds
                recall = tp/(tp+fn) if tp+fn else None
                rci = s.limits(s.fraction(np.stack([W@z[:, j] for j in range(3)], -1))) if tp+fn else [None, None]
                q[name] = dict(seconds=seconds, true_detections=tp, false_alarms=fp, misses=fn, recall=recall,
                               recall_interval=rci, false_alarms_per_s=fp/total,
                               false_alarm_interval=s.alarm_limits(z[:, 1], W, total),
                               detections_per_s=(tp+fp)/total)
                summary.append([cid, variant, kind, rule, name, a/FS, b/FS, n, tp, fp, fn,
                                '' if recall is None else recall, *('' if v is None else v for v in rci),
                                fp/total, *q[name]['false_alarm_interval'], (tp+fp)/total])
            if rule == 'adaptive' and c['noise_step_s'] is not None:
                ref = reference(c, kind)
                lags = np.array([lag(c, r['scale'], ref) for r in rows])
                ok = lags[np.isfinite(lags)]
                q['recovery'] = dict(recordings=n, settled=len(ok), median_s=float(np.median(ok)) if len(ok) else None,
                                     longest_s=float(ok.max()) if len(ok) else None,
                                     within_limit=int((ok <= LAG_LIMIT+1e-9).sum()))
    return summary, out


def verdicts(settings, cells, done, out):
    """The frozen predictions, one row each."""
    n = len(done)
    W = s.weights(n)
    rows = []

    def add(cid, name, value, interval, holds):
        rows.append(dict(condition=cid, prediction=name, value=value, interval=interval, holds=bool(holds)))

    def fa(cid, variant, region, kind=INPUTS[0]):
        return out[cid][f'{variant}|{kind}']['detectors']['adaptive'][region]

    for c in settings['conditions']:
        cid, v = c['id'], variants(c)
        if exposed(c):
            z = [np.array([d[(cid, name, INPUTS[0]), 'adaptive']['counts']['silent'][1] for d in done])
                 for name in ('given', 'no step')]
            diff = z[0]-z[1]
            ci = s.limits(W@diff/n)
            add(cid, 'step raises silent false alarms', float(diff.mean()), ci, ci[0] > 0)
            q = fa(cid, 'given', 'silent')
            add(cid, 'silent false alarms exceed the budget', q['false_alarms_per_s'], q['false_alarm_interval'],
                q['false_alarm_interval'][0] > BUDGET)
            q = fa(cid, 'given', 'recording')
            add(cid, 'five-second average stays within the budget', q['false_alarms_per_s'], q['false_alarm_interval'],
                q['false_alarm_interval'][1] <= BUDGET)
        for name in ('no step', 'silent later'):
            if name in v and v[name]['silence_start_s'] is not None:
                q = fa(cid, name, 'silent')
                add(cid, f'control {name}: silent false alarms within the budget', q['false_alarms_per_s'],
                    q['false_alarm_interval'], q['false_alarm_interval'][1] <= BUDGET)
        if c['noise_step_s'] is not None:
            r = out[cid][f'given|{INPUTS[0]}']['detectors']['adaptive']['recovery']
            add(cid, 'adaptive scale settles within 0.2 s in every recording', r['longest_s'], None,
                r['within_limit'] == n)
    c = settings['rate_change']
    change = {}
    for rule in RULES:
        d = np.array([[sum(d_[(c['id'], 'given', INPUTS[0]), rule]['counts'][w][:2])
                       for w in ('before change', 'after change')] for d_ in done], float)
        d /= np.array([c['change_time_s'], SPAN-c['change_time_s']])
        change[rule] = s.change(d[:, 0], d[:, 1], c['rate_after_hz']/c['rate_before_hz'], W)
    add(c['id'], 'adaptive reads the direction of the rate change', change['adaptive']['apparent_ratio'],
        change['adaptive']['interval'], change['adaptive']['verdict'] == 'right')
    return rows, change


def checks(settings, cells, done, wave, starts, seeds):
    """Chunk invariance, causality, refractory boundary, conservation and matching on the new traces."""
    q = dict(stream_compared=0, stream_different=0, stream_late=0, causal_comparisons=0, causal_changed=0,
             peeking_comparisons=0, peeking_changed=0, nonfinite_samples=0, conservation_broken=0, matcher_disagreements=0, silent_signal_samples=0)
    study = [(key, c) for key, c, kind in cells if kind == INPUTS[0]]
    for i, seed in enumerate(seeds[:2]):
        for j, (key, c) in enumerate(study):
            x, truth = scene(c, seed, wave)
            q['nonfinite_samples'] += int((~np.isfinite(x)).sum())
            if c['silence_start_s'] is not None:
                a = round(c['silence_start_s']*FS)
                clean = np.zeros(N)
                add_pulses(clean, truth, *wave)
                q['silent_signal_samples'] += int(np.count_nonzero(clean[a:a+FS]))
            start = starts[c['resistance'], INPUTS[0]]
            marks = [round(c[k]*FS) for k in ('silence_start_s', 'noise_step_s', 'change_time_s') if c.get(k) is not None]
            cuts = sorted({v for m in [*marks, BLOCK, 20*BLOCK] for v in (m-1, m, m+1) if 0 < v < N-2})
            for r, rule in enumerate(RULES):
                pred = t.detect(x, K, s.scales(x, start, rule))
                log = cs.stream(x, start, rule, cs.PIECES[(i+j+r) % len(cs.PIECES)])
                q['stream_compared'] += 1
                q['stream_different'] += [p for p, _ in log] != list(pred)
                q['stream_late'] += sum(m-p != 1 for p, m in log)
                q['matcher_disagreements'] += ct.most_hits(pred, truth) != len(t.pairs(pred, truth))
                if i == 0:
                    for cut in cuts:
                        y = x.copy()
                        y[cut+1:] = 1e4*np.random.default_rng(cut).normal(size=N-cut-1)
                        for name in (rule, 'peeking') if rule == 'adaptive' else (rule,):
                            f = (lambda v: ct.peeking(v, 0)) if name == 'peeking' else (lambda v: s.scales(v, start, name))
                            moved = ([p for p in t.detect(x, K, f(x)) if p < cut]
                                     != [p for p in t.detect(y, K, f(y)) if p < cut])
                            if name == 'peeking':
                                q['peeking_comparisons'] += 1
                                q['peeking_changed'] += moved
                            else:
                                q['causal_comparisons'] += 1
                                q['causal_changed'] += moved
    short = []
    for d in done:
        for key, c, kind in cells:
            for rule in RULES:
                r = d[key, rule]
                tp, fp, fn = r['counts']['recording']
                q['conservation_broken'] += tp+fn != r['spikes'] or tp+fp != r['detections']
                if 'before change' in r['counts']:
                    q['conservation_broken'] += [a+b for a, b in zip(r['counts']['before change'], r['counts']['after change'])] != [tp, fp, fn]
                if r['shortest'] is not None:
                    short.append(r['shortest'])
    q['shortest_interval_samples'] = min(short)
    q['intervals_of_38_samples'] = sum(v == 38 for v in short)
    return q


def table(name, header, rows):
    with (OUT/name).open('w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(header.split(','))
        w.writerows(rows)


SUMMARY = ('condition,variant,input,detector,region,start_s,stop_s,recordings,true_detections,false_alarms,misses,'
           'recall,recall_low,recall_high,false_alarms_per_s,fa_low,fa_high,detections_per_s')


def main(processes=2):
    begin = perf_counter()
    settings = load_settings()
    wave = pulse(settings['waveform'])
    seeds = settings['seeds']
    cells, starts, done = run(settings, wave, seeds, processes)
    print(f'{len(done)} recordings of {len(cells)} cells, {perf_counter()-begin:.0f} s', flush=True)
    table('trials.csv', 'seed,condition,variant,input,detector,region,true_detections,false_alarms,misses',
          [(seed, *key, rule, name, *v) for seed, d in zip(seeds, done) for key, c, _ in cells for rule in RULES
           for name, v in d[key, rule]['counts'].items()])
    summary, out = analyse(settings, cells, starts, done)
    table('summary.csv', SUMMARY, summary)
    predictions, change = verdicts(settings, cells, done, out)
    result = dict(input_class='simulated', study_input=INPUTS[0], recordings=len(seeds), threshold=K,
                  noise_scale_uV={f'{r}|{k}': v for (r, k), v in starts.items()},
                  calibration_seeds=[s.CALIBRATION[0], s.CALIBRATION[-1]], resampling_seed=s.BOOT_SEED,
                  resamples=s.BOOT, budget_per_s=BUDGET, tone_limit=TONE_LIMIT, tones=tones(),
                  conditions=out, rate_change=change, predictions=predictions,
                  checks=checks(settings, cells, done, wave, starts, seeds))
    (OUT/'results.json').write_text(json.dumps(s.tidy(result), indent=1, allow_nan=False)+'\n')
    # Four recordings, the first four seeds of the list, for the page
    shown = [{'|'.join((*key, rule)): d[key, rule]['shown'] for key, c, kind in cells if kind == INPUTS[0] for rule in RULES}
             | {'|'.join((*key, 'trace')): d[key, 'trace'] for key, c, kind in cells if kind == INPUTS[0]} for d in done[:4]]
    (OUT/'shown.json').write_text(json.dumps(dict(seeds=seeds[:4], recordings=shown), separators=(',', ':'))+'\n')
    for p in predictions:
        print(*p.values())
    print(result['checks'])
    print(max(v['relative_error'] for v in result['tones']), f'{perf_counter()-begin:.0f} s')


def pilot():
    """Settings the repo already used, its own Gaussian pulse, development seeds."""
    begin = perf_counter()
    offsets = np.arange(-25, 26)
    wave = offsets, -60*np.exp(-.5*(offsets/4)**2)
    base = dict(silence_start_s=2., noise_step_s=2.55, noise_multiplier=15/9, rate_hz=20, resistance='low')
    settings = dict(conditions=[dict(base, id='pilot')],
                    rate_change=dict(id='change', rate_before_hz=20, rate_after_hz=40, change_time_s=3.,
                                     noise_step_s=None, silence_start_s=None, resistance='low'))
    seeds = list(s.DEVELOPMENT)
    cells, starts, done = run(settings, wave, seeds)
    summary, out = analyse(settings, cells, starts, done)
    predictions, _ = verdicts(settings, cells, done, out)
    for p in predictions:
        print(*p.values())
    print(checks(settings, cells, done, wave, starts, seeds))
    print(tones())
    print(starts, f'{perf_counter()-begin:.0f} s')


if __name__ == '__main__':
    pilot() if sys.argv[1:] == ['pilot'] else main()
