"""Figures of the transfer test, from the saved tables. The first one recounts condition c1 by time.

python transfer_figures.py      writes figures/, about 20 s, one process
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
import transfer as tr
from drift import BLOCK, FS

FIG = tr.ROOT/'figures'
COLORS = {'fixed': '#145e8d', 'adaptive': '#bb481c'}
QUIET = '#f6eeda'


def rows(name):
    with (tr.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


def save(fig, name):
    fig.savefig(FIG/name, dpi=150, metadata={'Software': None})
    plt.close(fig)


def timecourse():
    """False alarms per second in each 100 ms block of c1, over the 64 recordings."""
    settings = tr.load_settings()
    c = settings['conditions'][0]
    wave = tr.pulse(settings['waveform'])
    start = tr.calibrate(c['resistance'], tr.INPUTS[0])
    total = {rule: np.zeros(50) for rule in ('fixed', 'adaptive')}
    for seed in settings['seeds']:
        x, truth = tr.scene(c, seed, wave)
        for rule, v in total.items():
            false = s.outcome(t.detect(x, s.K, s.scales(x, start, rule)), truth)[1]
            v += np.bincount(false//BLOCK, minlength=50)
    per_s = {rule: v/len(settings['seeds'])/(BLOCK/FS) for rule, v in total.items()}
    with (FIG/'timecourse.csv').open('w', newline='') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow(['start_s', 'fixed_false_alarms_per_s', 'adaptive_false_alarms_per_s'])
        w.writerows([b/10, per_s['fixed'][b], per_s['adaptive'][b]] for b in range(50))
    return c, per_s


def first():
    c, per_s = timecourse()
    a, step = c['silence_start_s'], c['noise_step_s']
    fig, ax = plt.subplots(figsize=(9, 4.2))
    fig.subplots_adjust(left=.09, right=.98, top=.82, bottom=.13)
    ax.axvspan(a, a+1, color=QUIET, label='neuron silent')
    ax.axvline(step, color='#343a42', ls=':', label=f'noise × {c["noise_multiplier"]}')
    edges = np.arange(51)/10
    for rule, ls in (('fixed', '-'), ('adaptive', '--')):
        ax.stairs(per_s[rule], edges, color=COLORS[rule], lw=2, ls=ls, label=f'{rule} threshold')
    ax.set_yscale('symlog', linthresh=1)
    ax.set(xlim=(0, 5), ylim=(0, 500), xlabel='Time (s)', ylabel='False alarms per second')
    ax.set_yticks([0, 1, 10, 100], ['0', '1', '10', '100'])
    ax.spines[['right', 'top']].set_visible(False)
    fig.legend(loc='upper left', bbox_to_anchor=(.08, .93), ncol=4, frameon=False)
    fig.text(.09, .945, 'Simulated condition c1, 64 recordings, counts in 100 ms blocks')
    save(fig, 'timecourse.png')


def second():
    q = [r for r in rows('sweep.csv') if r['detector'] == 'adaptive']
    m = np.array([float(r['multiplier']) for r in q])
    fig, ax = plt.subplots(figsize=(9, 4.4))
    fig.subplots_adjust(left=.09, right=.98, top=.82, bottom=.13)
    for key, label, marker, color in (('silent', 'silent second', 'o', '#bb481c'), ('recording', 'whole 5 s average', 's', '#4d7a3a')):
        v, lo, hi = (np.array([float(r[f'{key}_{k}']) for r in q]) for k in ('per_s', 'low', 'high'))
        ax.errorbar(m, v, [np.maximum(0, v-lo), np.maximum(0, hi-v)], marker=marker, color=color, label=label, capsize=2)
    ax.axhline(1, color='#343a42', ls=':', label='budget, 1 per s')
    ax.set_yscale('log')
    ax.set(xlabel='Background after the step, multiple of 9 µV', ylabel='Adaptive false alarms per second', xlim=(.95, 2.75))
    ax.set_yticks([.2, .5, 1, 2, 5, 10, 30], ['0.2', '0.5', '1', '2', '5', '10', '30'])
    ax.spines[['right', 'top']].set_visible(False)
    fig.legend(loc='upper left', bbox_to_anchor=(.08, .93), ncol=3, frameon=False)
    fig.text(.09, .945, 'Simulated, exploratory: condition c1 at other step sizes, 95% intervals')
    save(fig, 'sweep.png')


def third():
    q = {(r['condition'], r['variant'], r['input'], r['detector'], r['region']): r for r in rows('summary.csv')}
    ids = ['c1', 'c2', 'c3', 'c4', 'c5', 'c6', 'r1']
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6), sharey=True)
    fig.subplots_adjust(left=.07, right=.98, top=.78, bottom=.12, wspace=.06)
    for ax, region, title in zip(axes, ('silent', 'recording'), ('Silent second', 'Whole 5 s')):
        for i, cid in enumerate(ids):
            for rule, dx, marker in (('fixed', -.15, 'o'), ('adaptive', .15, '^')):
                r = q.get((cid, 'given', tr.INPUTS[0], rule, region))
                if r is None:
                    continue
                v, lo, hi = (float(r[k]) for k in ('false_alarms_per_s', 'fa_low', 'fa_high'))
                ax.errorbar(i+dx, v, [[max(0, v-lo)], [max(0, hi-v)]], color=COLORS[rule], marker=marker,
                            capsize=2, label=f'{rule} threshold' if i == 0 else None)
        ax.axhline(1, color='#343a42', ls=':')
        ax.set_yscale('symlog', linthresh=1)
        ax.set(ylim=(-.05, 300), xlim=(-.5, len(ids)-.5), title=title)
        ax.set_xticks(range(len(ids)), ids)
        ax.spines[['right', 'top']].set_visible(False)
    axes[0].set_yticks([0, 1, 10, 100], ['0', '1', '10', '100'])
    axes[0].set_ylabel('False alarms per second')
    axes[0].text(5.5, .1, 'c6, r1:\nno silence', ha='center', size=8.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(.06, .93), ncol=2, frameon=False)
    fig.text(.07, .945, 'Simulated test conditions, 64 recordings each, 95% intervals')
    save(fig, 'conditions.png')


if __name__ == '__main__':
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size': 11})
    first()
    second()
    third()
