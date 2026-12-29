"""Two ways to read recall at a fixed false alarm rate, side by side. Writes silence/cost_rules.json in a second.

upward   this study. Go from the most permissive threshold to the strictest and stop where false alarms
         first fall to the target. On a plateau at the target that is its most permissive point.
         Undefined if the target already holds at the most permissive threshold, also when it is met there
         exactly, or if it never holds.
strict   the rule shared between studies. Go from the strictest threshold to the most permissive and stop
         where false alarms first reach the target. On a plateau that is its strictest point.
         Undefined if the strictest threshold is already above the target or the target is never reached.
Both interpolate linearly between neighbouring thresholds.
"""
import csv
import itertools
import json
import numpy as np
import tradeoff as t

upward = t.at_cost


def strict(level, recall, fa, target=1.):
    order = np.argsort(-np.asarray(level, float), kind='stable')
    recall, fa = np.asarray(recall, float)[order], np.asarray(fa, float)[order]
    reached = np.flatnonzero(fa >= target)
    if not len(reached):
        return np.nan
    i = reached[0]
    if fa[i] == target:
        return recall[i]
    if i == 0:
        return np.nan
    f = (target-fa[i-1])/(fa[i]-fa[i-1])
    return recall[i-1]+f*(recall[i]-recall[i-1])


# Thresholds, recall and false alarms per second, strictest first
EXAMPLES = {
    'one crossing': ([5, 4, 3], [.2, .6, .9], [0, .5, 1.5]),
    'target met only at the most permissive': ([5, 4], [.2, .6], [0, 1]),
    'plateau, three points': ([5, 4, 3], [.6, .8, .9], [1, 1, 2]),
    'plateau, four points': ([5, 4, 3, 2], [.2, .6, .8, .9], [0, 1, 1, 2]),
    'three crossings, four points': ([5, 4, 3, 2], [.2, .4, .6, .9], [0, 2, .5, 3]),
    'above at the strictest, then dips': ([5, 4, 3, 2], [.2, .4, .6, .9], [2, .5, 1.5, 3]),
    'always above': ([5, 4, 3], [.2, .6, .9], [2, 3, 4]),
    'never reached': ([5, 4, 3], [.2, .6, .9], [0, .2, .4]),
}


def smallest(rates=(0, .5, 1, 1.5, 2)):
    """For each number of thresholds, how many false alarm curves on this grid the rules read differently."""
    out = {}
    for n in (1, 2, 3):
        level, recall = np.arange(n, 0, -1), np.linspace(.2, .8, n)
        curves = list(itertools.product(rates, repeat=n))
        out[n] = dict(curves=len(curves), different=sum(
            not np.isclose(upward(level, recall, np.array(c)), strict(level, recall, c), equal_nan=True) for c in curves))
    return out


def published():
    """The stored sweep of the first drift comparison read both ways."""
    with (t.OUT/'sweep.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    noise = json.loads((t.OUT/'results.json').read_text())['noise_scale_uV']
    out = []
    for name in t.CONDITIONS:
        start = noise['electrode' if name == 'electrode' else 'steady']
        for scope, hit, fa in (('fourth second', '3', '3'), ('whole recording', '0 0.1 1 2 3', '0 0.1 1 2 3 4')):
            for rule in t.RULES:
                points = {}
                for q in rows:
                    if (q['condition'], q['detector']) != (name, rule) or (rule == 'adaptive' and q['calibration'] == 'high'):
                        continue
                    level = float(q['k'])*(start[q['calibration']] if rule == 'fixed' else 1)
                    p = points.setdefault((q['calibration'], level), [0, 0, 0, 0.])
                    if q['start_s'] in hit.split():
                        p[0] += int(q['true_detections'])
                        p[1] += int(q['misses'])
                    if q['start_s'] in fa.split():
                        p[2] += int(q['false_alarms'])
                        p[3] += float(q['stop_s'])-float(q['start_s'])
                level = np.array([k[1] for k in points])
                tp, fn, n, s = np.array(list(points.values()), float).T
                got = [float(f(level, tp/(tp+fn), n/s/len(t.SEEDS))) for f in (upward, strict)]
                out.append(dict(condition=name, scope=scope, detector=rule,
                                upward=got[0] if np.isfinite(got[0]) else None, strict=got[1] if np.isfinite(got[1]) else None))
    return out


def main():
    out = dict(target_per_s=1., rules=dict(upward='this study', strict='shared between studies'),
               examples=[dict(name=k, threshold=a, recall=b, false_alarms_per_s=c,
                              **{f.__name__ if f is strict else 'upward': None if np.isnan(v := f(np.array(a, float), np.array(b), np.array(c, float))) else round(float(v), 12)
                                 for f in (upward, strict)}) for k, (a, b, c) in EXAMPLES.items()],
               search=smallest(), published=published())
    path = t.OUT.parent/'silence'
    path.mkdir(exist_ok=True)
    (path/'cost_rules.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')
    return out


if __name__ == '__main__':
    r = main()
    for q in r['examples']+r['published']:
        print(q)
    print(r['search'])
