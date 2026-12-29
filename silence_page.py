"""Figure and offline page of the silence study, from the arrays of the main run.

python silence_page.py          rebuild both from silence/ without computing the study again, about 20 s
"""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import silence as s
import tradeoff as t
from drift import BLOCK, FS

COLORS = {'fixed': '#145e8d', 'frozen': '#4d7a3a', 'adaptive': '#bb481c'}
SHOWN = s.SEEDS[0]                      # the first evaluation seed, not chosen by its outcome
STEP = 2.55


def rows(name):
    with (s.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


def figure(result):
    plt.rcParams.update({'font.size': 11})
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 4.6), sharey=True)
    fig.subplots_adjust(left=.075, right=.985, top=.78, bottom=.13, wspace=.08)
    table = {(q['scenario'], q['silence'], q['detector']): q for q in rows('summary.csv')
             if q['calibration'] == 'low' and q['window'].startswith('silent second')}
    names = {'steady': 'Background stays at 9 µV', f'louder at {STEP} s': f'Background rises to 15 µV at {STEP} s',
             'swell': 'Background swells every second'}
    for ax, (name, title) in zip(axes, names.items()):
        for r, rule in enumerate(s.RULES):
            for i, where in enumerate(s.SILENT):
                q = table[name, where, rule]
                v, lo, hi = (float(q[k]) for k in ('false_alarms_per_s', 'fa_low', 'fa_high'))
                x = i+(r-1)*.27
                ax.bar(x, v, .24, color=COLORS[rule], label=rule if not i else None)
                ax.errorbar(x, v, [[max(0, v-lo)], [max(0, hi-v)]], color='#343a42', lw=1.2, capsize=2)
                ax.text(x, max(hi, v)*1.03+.02, f'{v:.2f}' if v < 9.95 else f'{v:.1f}', ha='center', va='bottom', size=8.5)
        ax.axhline(s.BUDGET, color='#343a42', lw=1, ls=':')
        ax.set_yscale('symlog', linthresh=1, linscale=.6)
        ax.set(ylim=(0, 160), xlim=(-.5, 2.5))
        ax.set_xticks(range(3), ['0–1 s', '2–3 s', '4–5 s'])
        ax.set_title(title, loc='left', size=11)
        ax.spines[['right', 'top']].set_visible(False)
    axes[0].set_yticks([0, .5, 1, 10, 100], ['0', '0.5', '1', '10', '100'])
    axes[0].set_ylabel('False alarms per second of silence')
    axes[1].set_xlabel('Where the silent second lies')
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, ['fixed threshold', 'noise measured once, in the first 0.1 s', 'adaptive, every 0.1 s'],
               loc='upper left', bbox_to_anchor=(.065, .94), ncol=3, frameon=False)
    fig.text(.075, .945, f'Simulated, {result["recordings"]} recordings per bar, 95% intervals. Dotted line: budget of one false alarm per second.')
    fig.savefig(s.OUT/'silence.png', dpi=150, metadata={'Software': None})
    plt.close(fig)


def replay(cell, start):
    x, truth = s.scene(*cell, SHOWN)
    out = dict(truth=truth.tolist(), rms=np.round(s.background(cell[0])[::BLOCK//4], 1).tolist(),
               ohm=np.round(t.path(s.SCENARIOS[cell[0]][0])[::BLOCK]/1e3, 1).tolist())
    bins = x.reshape(-1, FS//250)                       # 4 ms
    out['low'], out['high'] = (np.round(f(1)).astype(int).tolist() for f in (bins.min, bins.max))
    for rule in s.RULES:
        scale = s.scales(x, start['low'], rule)
        pred = t.detect(x, s.K, scale)
        kinds = np.concatenate([np.full(len(v), k) for k, v in enumerate(s.outcome(pred, truth))])
        at = np.concatenate(s.outcome(pred, truth)).astype(int)
        order = np.lexsort((kinds, at))
        out[rule] = dict(level=np.round(s.K*scale, 2).tolist(), at=at[order].tolist(), kind=kinds[order].astype(int).tolist())
    return out


def build(start):
    saved = json.loads((s.OUT/'results.json').read_text())
    pick = lambda q, *names: [q[n] for n in names]
    data = dict(recordings=saved['recordings'], seed=SHOWN, budget=s.BUDGET, silent=s.SILENT, k=s.K, cells={})
    summary, trials = rows('summary.csv'), rows('trials.csv')
    one = {(q['scenario'], q['silence'], q['detector']): q for q in trials if q['calibration'] == 'low' and q['seed'] == str(SHOWN)}
    number = lambda v: None if v == '' else float(v)
    for cell in s.CELLS:
        q = replay(cell, start)
        q['windows'] = [w for w in [['recording', 0, s.SPAN], *map(list, s.windows(*cell))]]
        q['pooled'] = {rule: [[int(v['true_detections']), int(v['false_alarms']), int(v['misses']), float(v['seconds']),
                               *(number(v[k]) for k in ('recall_low', 'recall_high', 'fa_low', 'fa_high'))]
                              for v in summary if (v['scenario'], v['silence'], v['calibration'], v['detector']) == (*cell, 'low', rule)]
                       for rule in s.RULES}
        for rule in s.RULES:                            # the drawn recording must be the counted one
            for sec in range(s.SPAN):
                want = [int(one[(*cell, rule)][f'{k}_{sec+1}']) for k in s.KIND.split(',')]
                got = [sum(k == j and sec*FS <= a < (sec+1)*FS for a, k in zip(q[rule]['at'], q[rule]['kind'])) for j in range(3)]
                assert got == want, (cell, rule, sec)
        q['decision'] = {d['against']: dict(gain=d['recall_gain'], interval=d['interval'], verdict=d['verdict'], why=d['why'])
                         for d in saved['decisions'] if (d['scenario'], d['silence'], d['calibration']) == (*cell, 'low')}
        q['change'] = {d['detector']: pick(d, 'first_s', 'last_s', 'true_ratio', 'apparent_ratio', 'interval', 'verdict')
                       for d in saved['apparent_change'] if (d['scenario'], d['silence'], d['calibration']) == (*cell, 'low')}
        q['lag'] = {d['detector']: pick(d, 'settled', 'recordings', 'median_s', 'longest_s')
                    for d in saved['recovery'] if (d['scenario'], d['silence']) == cell}
        data['cells']['|'.join(cell)] = q
    text = (Path(__file__).resolve().parent/'silence.in').read_text()
    assert text.count('/*DATA*/null') == 1
    (s.OUT/'index.html').write_text(text.replace('/*DATA*/null', json.dumps(data, separators=(',', ':'), allow_nan=False)))


if __name__ == '__main__':
    saved = json.loads((s.OUT/'results.json').read_text())
    figure(saved)
    build(saved['noise_scale_uV'])
