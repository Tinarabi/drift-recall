"""How the main contrast depends on the circuit, the pulse and slow waves. Added after an independent check.

python limits.py      reads tradeoff/sweep.csv, writes tradeoff/limits.json, about 20 s
"""
import csv
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import tradeoff as t
from drift import FS, circuit, spread

K = 4.25
CASES = ([dict(kind='rise', capacitance_pF=c) for c in (1000, 500, 200, 100)]
         + [dict(kind='rise', pulse_sd_ms=s/25) for s in (2, 3, 4, 6)]
         + [dict(kind='low', wave_uV=w) for w in (0, 10, 15, 20, 30)])


def record(seed, kind, capacitance_pF=1000, pulse_sd_ms=.16, wave_uV=0):
    jitter, before, after = t.draws(seed)
    truth = t.spikes((20,)*4, jitter)
    x = 9*before+wave_uV*np.sin(16*np.pi*np.arange(t.N)/FS)
    offsets = np.arange(-25, 26)
    x[truth[:, None]+offsets] -= 60*np.exp(-.5*(offsets/(pulse_sd_ms*25))**2)
    # Only the product of sampling rate and capacitance enters the update.
    return circuit(x, t.path(kind), FS*capacitance_pF/1000)+4*after, truth


def quiet(capacitance_pF=1000):
    out = []
    for seed in t.CALIBRATION:
        _, before, after = t.draws(seed)
        out.append(spread(circuit(9*before[:FS], np.full(FS, 40e3), FS*capacitance_pF/1000)+4*after[:FS]))
    return float(np.mean(out))


def case(settings):
    start = quiet(settings.get('capacitance_pF', 1000))
    total = np.zeros((2, 3), int)
    for seed in t.SEEDS:
        x, truth = record(seed, **settings)
        for r in range(2):
            total[r] += t.tally(t.detect(x, K, t.scales(x, start, r)), truth)[4]
    return dict(settings, start_uV=start, true_spikes=int(total[0, 0]+total[0, 2]), seconds=len(t.SEEDS),
                **{rule: dict(misses=int(z[2]), false_alarms=int(z[1])) for rule, z in zip(t.RULES, total)})


def budgets(starts):
    """Recall at one false alarm per second from the stored sweep, with each start of the adaptive rule."""
    with (t.OUT/'sweep.csv').open() as stream:
        table = list(csv.DictReader(stream))

    def line(name, rule, cal, windows, quiet_too):
        out = []
        for k in t.KS:
            q = [v for v in table if (v['condition'], v['detector'], v['calibration']) == (name, rule, cal) and float(v['k']) == k]
            z = np.array([[int(v[c]) for c in ('true_detections', 'false_alarms', 'misses')] for v in q])
            s = np.array([float(v['stop_s'])-float(v['start_s']) for v in q])
            fa = windows+([5] if quiet_too else [])
            out.append((z[windows, 0].sum()/z[windows][:, [0, 2]].sum(), z[fa, 1].sum()/s[fa].sum()/len(t.SEEDS)))
        return np.array(out)

    out = {}
    for name in ('rise', 'curve', 'fall'):
        for label, windows, quiet_too in (('whole', [0, 1, 2, 3, 4], True), ('2-4 s', [3, 4], False)):
            fixed = np.concatenate([line(name, 'fixed', c, windows, quiet_too) for c in t.CALS])
            level = np.concatenate([t.KS*s for s in starts])
            row = dict(fixed=t.at_cost(level, *fixed.T))
            for c in t.CALS:
                row['adaptive_from_'+c] = t.at_cost(t.KS, *line(name, 'adaptive', c, windows, quiet_too).T)
            out.setdefault(name, {})[label] = {k: float(v) for k, v in row.items()}
    return out


def main():
    starts = list(json.loads((t.OUT/'results.json').read_text())['noise_scale_uV']['steady'].values())
    with ProcessPoolExecutor(2) as pool:
        cases = list(pool.map(case, CASES))
    result = dict(note='Added after an independent check. Fourth second, 48 recordings, k = 4.25, calibrated at 40 kΩ.',
                  cases=cases, recall_at_one_false_alarm_per_s=budgets(starts))
    (t.OUT/'limits.json').write_text(json.dumps(result, indent=1, ensure_ascii=False, allow_nan=False)+'\n')
    return result


if __name__ == '__main__':
    r = main()
    for q in r['cases']:
        print(q)
    print(json.dumps(r['recall_at_one_false_alarm_per_s'], indent=1))
