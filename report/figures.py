"""Rebuild the numerical figures from the saved simulation, from any working directory.

Report charts are numbered NN-name. Calm article figures are aNN-name and share the table or drawing of figure NN.
Only 04-trace (a replay of one seed) and 16-routes (the separate calculation) are calculated here. Nothing saved is rewritten.
"""
import csv
import json
import sys
import numpy as np
from plotstyle import HERE, RUN, MODEL, SOFT, FAINT, INK, figure, table
from hand import GREY, PALE, calm, note, pointer, ring, save, sheet, words

ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import independent
import transfer as tr


def rows(name):
    with (ROOT/name).open() as stream:
        return list(csv.DictReader(stream))


settings = tr.load_settings()
c1 = settings['conditions'][0]
result = json.loads((ROOT/'transfer/results.json').read_text())
summary = rows('transfer/summary.csv')
STEP, NEXT = c1['noise_step_s'], 1.8


def select(region, rule='adaptive', variant='given', cid='c1'):
    row, = (r for r in summary if (r['condition'], r['input'], r['variant'], r['detector'], r['region'])
            == (cid, 'band-limited', variant, rule, region))
    return row


def bounds(row, recall=False):
    key, prefix = ('recall', 'recall') if recall else ('false_alarms_per_s', 'fa')
    return tuple(float(row[k]) for k in (key, prefix+'_low', prefix+'_high'))


def point(ax, y, row, color, recall=False, label=False, shape='o', size=6, width=2.3):
    x, lo, hi = bounds(row, recall)
    ax.errorbar(x, y, xerr=[[x-lo], [hi-x]], color=color, fmt=shape, ms=size, capsize=4, lw=width)
    if label:
        ax.annotate(f'{x:.2f}', (hi, y), (8, 0), textcoords='offset points', va='center', color=color, weight='bold')


def logx(ax, ticks, low, high):
    ax.set_xscale('log')
    ax.set_xlim(low, high)
    ax.set_xticks(ticks, list(map(str, ticks)))
    ax.minorticks_off()


def trace():
    seed = settings['seeds'][0]
    v, truth = tr.scene(c1, seed, tr.pulse(settings['waveform']))
    scale = tr.s.scales(v, result['noise_scale_uV']['low|band-limited'], 'adaptive')
    false = tr.s.outcome(tr.t.detect(v, tr.K, scale), truth)[1]
    samples = np.arange(round(1.66*tr.FS), round(1.86*tr.FS))
    t = samples/tr.FS
    threshold = -tr.K*scale[samples//tr.BLOCK]
    alarm = np.isin(samples, false)
    table('04-trace', [dict(seed=seed, sample=i, time_s=f'{s:.5f}', voltage_uV=f'{v[i]:.4f}', trigger_uV=f'{k:.4f}', false_alarm=int(a))
                       for i, s, k, a in zip(samples, t, threshold, alarm)])

    fig, ax = figure(9.4, 4.6)
    ax.set_title('Noise alone crosses the line while the neuron is silent')
    ax.grid(False)
    ax.plot(t, v[samples], lw=.6, color=RUN)
    ax.plot(t, threshold, color=INK, lw=1.6, ls='--')
    ax.plot(t[alarm], v[samples[alarm]], 'x', color=MODEL, ms=9, mew=2.4, ls='none')
    for x in (STEP, NEXT):
        ax.plot([x, x], [-62, 58], color=SOFT, lw=1, ls=':')
    ax.set(xlim=(1.66, 1.86), ylim=(-84, 92), xlabel='Time (s)', ylabel='Simulated voltage (µV)')
    ax.set_yticks([-60, -30, 0, 30, 60])
    note(ax, 'quiet: rarely reached', (.15, .9), color=INK)
    note(ax, 'noise jumps\nat 1.72 s', (.4, .92), (STEP, 57), INK, bend=-.15)
    note(ax, 'next update\nat 1.8 s', (.9, .92), (NEXT, 57), INK, bend=.15)
    note(ax, 'orange crosses:\nevery one is a false alarm', (.52, .08), (t[alarm][1], v[samples[alarm]][1]-4), MODEL, bend=-.2, start=(.51, .15))
    note(ax, 'the line has moved', (.87, .08), (1.83, threshold[-1500]-2), INK, bend=.2)
    save(fig, '04-trace')

    fig, ax = calm(7.2, 3.7)
    ax.plot(t, v[samples], lw=.45, color=GREY)
    ax.plot(t, threshold, color=INK, lw=1.3)
    ax.plot(t[alarm], v[samples[alarm]], 'o', color=MODEL, ms=4.5, ls='none')
    for x, text in ((STEP, 'noise rises'), (NEXT, 'threshold updates')):
        ax.plot([x, x], [-55, 55], color=INK, lw=.6, ls=(0, (2, 3)))
        words(ax, x, 64, text)
    words(ax, 1.69, -46, 'threshold')
    words(ax, 1.762, -68, 'false alarms in a silent neuron', color=MODEL)
    ax.set(xlim=(1.66, 1.86), ylim=(-76, 70), xlabel='Time (s)', ylabel='Simulated voltage (µV)')
    ax.set_yticks([-40, 0, 40])
    save(fig, 'a04-trace')


def budget():
    data = [select(k) for k in ('silent', 'recording')]
    table('07-budget', data)
    fig, ax = figure(9.2, 3.3)
    ax.set_title('Even the five-second average is over the limit')
    ax.grid(False)
    ax.axvline(tr.BUDGET, color=INK, ls='--', lw=1.4)
    ax.set_yticks([0, 1], ['Silent second', 'All five seconds'])
    ax.set(xlim=(0, 24), ylim=(1.75, -.75), xlabel='Adaptive false alarms per second, condition c1')
    point(ax, 0, data[0], RUN, label=True)
    point(ax, 1, data[1], MODEL, label=True)
    note(ax, 'limit of one', (.11, .93), color=INK)
    note(ax, 'the prediction said this point\nwould be left of the line', (.45, .13), (3.84, 1.12), MODEL, bend=-.15, start=(.29, .12))
    save(fig, '07-budget')

    fig, ax = calm(7.2, 2.3)
    ax.axvline(tr.BUDGET, color=INK, lw=.8)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0)
    ax.set_yticks([0, 1], ['silent second', 'all five seconds'])
    ax.set(xlim=(0, 22), ylim=(1.5, -.8), xlabel='False alarms per second, simulated')
    point(ax, 0, data[0], INK, label=True, size=5, width=1.3)
    point(ax, 1, data[1], MODEL, label=True, size=5, width=1.3)
    words(ax, 1.3, -.6, 'the limit, one per second', ha='left')
    save(fig, 'a07-budget')


def records():
    pick = {(int(r['seed']), r['region']): int(r['false_alarms']) for r in rows('transfer/trials.csv')
            if (r['condition'], r['variant'], r['input'], r['detector']) == ('c1', 'given', 'band-limited', 'adaptive')}
    data = sorted((dict(seed=s, silent_second=pick[s, 'silent'], all_five_seconds=pick[s, 'recording']) for s in settings['seeds']),
                  key=lambda r: (r['all_five_seconds'], r['silent_second']))
    data = [dict(rank=i, **r) for i, r in enumerate(data, 1)]
    table('08-records', data)
    fig, ax = figure(9.4, 4.1)
    ax.set_title('All 64 recordings break the limit, each one on its own')
    ax.grid(False)
    x = [r['rank'] for r in data]
    ax.plot(x, [r['all_five_seconds'] for r in data], 'o', color=INK, mfc='white', ms=7.5, mew=1.2, ls='none')
    ax.plot(x, [r['silent_second'] for r in data], 'o', color=RUN, ms=3.8, ls='none')
    ax.axhline(5, color=INK, ls='--', lw=1.4)
    ax.set(xlim=(0, 65), ylim=(0, 34), xlabel='The 64 recordings, fewest alarms first', ylabel='False alarms in one recording')
    ax.set_xticks([1, 10, 20, 30, 40, 50, 64])
    note(ax, 'five alarms in five seconds is the most allowed', (.5, .06), color=INK)
    note(ax, 'ring: all five seconds', (.2, .86), (13, data[12]['all_five_seconds']+.9), INK, bend=-.2)
    note(ax, 'blue dot: the silent second alone', (.7, .28), (47, data[46]['silent_second']-.8), RUN, bend=.15)
    save(fig, '08-records')


def blocks():
    data = rows('figures/timecourse.csv')
    table('10-blocks', data)
    edges = np.arange(51)/10
    fig, ax = figure(9.4, 4.2)
    ax.set_title('Updating the threshold cuts the burst short')
    ax.grid(False)
    ax.axvspan(1.3, 2.3, color=FAINT, lw=0)
    ax.axvline(STEP, color=INK, lw=1, ls=':')
    for rule, color in [('fixed', SOFT), ('adaptive', RUN)]:
        ax.stairs([float(r[rule+'_false_alarms_per_s']) for r in data], edges, color=color, baseline=None, lw=1.8)
    ax.set(xlim=(0, 5), ylim=(-9, 300), xlabel='Time (s)', ylabel='False alarms per second')
    note(ax, 'grey band: silence', (.13, .9), (1.3, 245), INK, bend=.2)
    note(ax, 'fixed line: never comes down', (.74, .92), (3.4, 224), SOFT)
    note(ax, 'the adaptive rule:\none tall block', (.14, .5), (1.69, 120), RUN, bend=.2)
    note(ax, 'back near zero', (.68, .2), (3.0, 7), RUN)
    save(fig, '10-blocks')

    fig, ax = calm(7.2, 3.2)
    ax.axvspan(1.3, 2.3, color=FAINT, lw=0)
    for rule, color, lw in [('fixed', GREY, 1), ('adaptive', INK, 1.4)]:
        ax.stairs([float(r[rule+'_false_alarms_per_s']) for r in data], edges, color=color, baseline=None, lw=lw)
    ax.set(xlim=(0, 5), ylim=(-6, 270), xlabel='Time (s)', ylabel='False alarms per second')
    words(ax, 3.6, 244, 'fixed threshold', color=GREY)
    words(ax, 3.6, 22, 'adaptive threshold')
    words(ax, 1.27, 245, 'silence', ha='right')
    save(fig, 'a10-blocks')


def controls():
    variants = ['given', 'no step', 'silent later']
    data = [select('silent', variant=v) for v in variants]
    table('11-controls', data)
    fig, ax = figure(9.2, 3.5)
    ax.set_title('Take the step away, or wait, and silence is quiet again')
    ax.grid(False)
    ax.axvline(tr.BUDGET, color=INK, ls='--', lw=1.4)
    ax.set_yticks(range(3), ['Step inside silence', 'No step', 'Silence starts later'])
    logx(ax, [.1, .2, .5, 1, 2, 5, 10, 20, 50], .1, 50)
    ax.set(ylim=(2.5, -.8), xlabel='Adaptive false alarms per second of silence')
    for i, r in enumerate(data):
        point(ax, i, r, MODEL if i == 0 else RUN, label=True)
    note(ax, 'limit of one', (.47, .93), color=INK)
    note(ax, 'the same 64 noise draws\nin every row', (.8, .34), color=INK)
    save(fig, '11-controls')


CONDITIONS = [('c1', 'c1: rise inside silence'), ('c2', 'c2: rise before silence'), ('c3', 'c3: rise after silence'),
              ('c4', 'c4: fall before silence'), ('c5', 'c5: steady noise')]


def conditions():
    data = [select(region, cid=cid) for cid, _ in CONDITIONS for region in ('silent', 'recording')]
    table('12-conditions', data)
    fig, ax = figure(9.4, 4.5)
    ax.set_title('Only c1 puts the rise inside the silence')
    ax.grid(False)
    ax.axvline(tr.BUDGET, color=INK, ls='--', lw=1.4)
    ax.set_yticks(range(5), [label for _, label in CONDITIONS])
    logx(ax, [.1, .2, .5, 1, 2, 5, 10, 20, 40], .1, 40)
    ax.set(ylim=(4.6, -.7), xlabel='Adaptive false alarms per second')
    for i in range(5):
        point(ax, i-.13, data[2*i], RUN, size=6.5, width=1.6)
        point(ax, i+.13, data[2*i+1], SOFT, shape='s', size=6, width=1.6)
    note(ax, 'blue circle: silent second\ngrey square: all five seconds', (.8, .63), color=INK)
    note(ax, 'c3: its burst falls\namong real spikes', (.82, .27), (4.2, 2.3), INK, bend=-.2)
    note(ax, 'limit', (.43, .95), color=INK)
    save(fig, '12-conditions')


RULES = [('fixed', 'Fixed'), ('frozen', 'Updated once'), ('adaptive', 'Adaptive')]


def cost():
    data = [select('recording', rule) for rule, _ in RULES]
    table('13-cost', data)
    fig, axes = figure(9.4, 3.8, cols=2, sharey=True)
    fig.suptitle('Fewer false alarms, and fewer spikes found', fontproperties=__import__('hand').lettering(17))
    for i, ax in enumerate(axes):
        ax.grid(False, axis='y')
        ax.set_yticks(range(3), [label for _, label in RULES])
        ax.set(ylim=(2.5, -.6), xlabel=['False alarms per second', 'Fraction of spikes found'][i])
        ax.set_xlim(*[(-8, 165), (.83, .99)][i])
        for j, r in enumerate(data):
            point(ax, j, r, RUN if j == 2 else SOFT, recall=i)
    for j, r in enumerate(data):
        axes[0].annotate(f'{float(r["false_alarms_per_s"]):.2f}', (float(r['fa_high']), j), (0, 10), textcoords='offset points', ha='center', fontsize=10)
        axes[1].annotate(f'{float(r["recall"]):.3f}', (float(r['recall']), j), (0, 10), textcoords='offset points', ha='center', fontsize=10)
    note(axes[0], 'the gain', (.32, .14), (10, 2), RUN, bend=.15)
    note(axes[1], 'the price', (.5, .14), (.877, 2), RUN, bend=-.15)
    save(fig, '13-cost')

    fig, axes = calm(7.2, 2.5, cols=2, sharey=True)
    for i, ax in enumerate(axes):
        ax.spines['left'].set_visible(False)
        ax.tick_params(axis='y', length=0)
        ax.set_yticks(range(3), [label.lower() for _, label in RULES])
        ax.set(ylim=(2.4, -.6), xlabel=['False alarms per second', 'Fraction of spikes found'][i])
        ax.set_xlim(*[(-8, 165), (.83, .99)][i])
        for j, r in enumerate(data):
            x = bounds(r, i)[0]
            point(ax, j, r, INK if j == 2 else GREY, recall=i, size=4.5, width=1.2)
            ax.annotate(f'{x:.3f}' if i else f'{x:.2f}', (x, j), (0, 9), textcoords='offset points', ha='center', fontsize=9)
    save(fig, 'a13-cost')


def recovery():
    data = []
    for cid in ('c1', 'c2', 'c3', 'c4'):
        r = result['conditions'][cid]['given|band-limited']['detectors']['adaptive']['recovery']
        data.append(dict(condition=cid, **r))
    table('14-recovery', data)
    fig, ax = figure(9.2, 3.7)
    ax.set_title('One slow recovery breaks the rule in c1')
    ax.axvline(tr.LAG_LIMIT, ls='--', lw=1.4, color=INK)
    ax.set_yticks(range(4), [r['condition'] for r in data])
    ax.grid(False)
    ax.set(ylim=(3.5, -.8), xlim=(0, .34), xlabel='Time from the step until the noise estimate is close enough (s)')
    for i, r in enumerate(data):
        a, b = r['median_s'], r['longest_s']
        ax.plot([a, b], [i, i], color=FAINT, lw=5)
        ax.plot(b, i, 'o', color=MODEL if b > tr.LAG_LIMIT else SOFT, mfc='white', ms=13, mew=2)
        ax.plot(a, i, 'o', color=RUN, ms=5.5)
    note(ax, 'blue dot: the middle recording\nring: the slowest one', (.2, .42), color=INK)
    note(ax, 'time limit', (.68, .91), (.201, -.55), INK)
    note(ax, '0.28 s, one recording of 64', (.83, .62), (.28, .16), MODEL, bend=.2)
    save(fig, '14-recovery')


def sweep():
    data = [r for r in rows('transfer/sweep.csv') if r['detector'] == 'adaptive']
    table('15-sweep', data)

    def series(region):
        return (np.array([float(r[k]) for r in data]) for k in ('multiplier', region+'_per_s', region+'_low', region+'_high'))

    def scale(ax):
        ax.set_yscale('log')
        ticks = [.1, .2, .5, 1, 2, 5, 10, 20, 40]
        ax.set_yticks(ticks, list(map(str, ticks)))
        ax.minorticks_off()
        ax.set(xlim=(.92, 2.8), ylim=(.075, 60), xlabel='Noise after the step, as a multiple of the noise before',
               ylabel='Adaptive false alarms per second')

    fig, ax = figure(9.4, 4.8)
    ax.set_title('Exploratory: at 1.5 times the noise the average hides the burst')
    ax.grid(False)
    ax.axhline(tr.BUDGET, color=INK, ls='--', lw=1.2)
    for region, color, shape in [('silent', RUN, 'o'), ('recording', SOFT, 's')]:
        x, y, a, b = series(region)
        ax.errorbar(x, y, [y-a, b-y], fmt=shape, color=color, capsize=3, ms=6)
    scale(ax)
    ring(ax, (1.5, 1.1), .62, 1.55)
    note(ax, 'after the verdicts:\nsilence above one,\naverage below one', (.19, .78), (1.47, 3.6), INK, bend=-.2)
    note(ax, 'planned test, 2.3 times', (.6, .93), (2.29, 21), MODEL, bend=-.2)
    note(ax, 'blue circle: silent second', (.44, .8), (1.79, 8.1), RUN, bend=-.15)
    note(ax, 'grey square: all five seconds', (.78, .24), (2.3, 3.3), SOFT, bend=.2)
    note(ax, 'limit of one', (.91, .43), color=INK)
    save(fig, '15-sweep')

    fig, ax = calm(7.2, 3.6)
    ax.axhline(tr.BUDGET, color=INK, lw=.7)
    for region, color in [('silent', INK), ('recording', GREY)]:
        x, y, a, b = series(region)
        ax.errorbar(x, y, [y-a, b-y], fmt='o-', color=color, ms=4, lw=1, capsize=0)
    x, y, a, b = series('silent')
    i = list(x).index(1.5)
    for region in ('silent', 'recording'):
        q = list(series(region))
        ax.plot(1.5, q[1][i], 'o', color=MODEL, ms=6.5)
        words(ax, 1.54, q[1][i]*(1.0 if region == 'silent' else .8), f'{q[1][i]:.2f}', color=MODEL, ha='left')
    scale(ax)
    words(ax, 1.99, 24, 'silent second')
    words(ax, 2.55, 2.6, 'all five seconds', color=GREY)
    words(ax, 2.72, .78, 'limit')
    save(fig, 'a15-sweep')


def routes():
    start = independent.start_scale()
    a = round(c1['silence_start_s']*tr.FS)
    data = []
    saved = {(int(r['seed']), r['region']): int(r['false_alarms']) for r in rows('transfer/trials.csv')
             if (r['condition'], r['variant'], r['input'], r['detector']) == ('c1', 'given', 'band-limited', 'adaptive')}
    for seed in settings['seeds']:
        y, truth = independent.recording(c1, settings['waveform'], seed)
        extra = independent.false_alarms(independent.detections(y, start), truth)
        for region, count in [('silent', sum(a <= p < a+tr.FS for p in extra)), ('recording', len(extra))]:
            data.append(dict(seed=seed, region=region, saved=saved[seed, region], second=count))
    table('16-routes', data)
    fig, axes = figure(9.4, 4.3, rows=2, sharex=True)
    fig.suptitle('A second calculation: two counts differ, the total agrees', fontproperties=__import__('hand').lettering(17))
    for ax, region, title in zip(axes, ['silent', 'recording'], ['silent second', 'all five seconds']):
        d = np.array([r['second']-r['saved'] for r in data if r['region'] == region])
        x = np.arange(1, len(d)+1)
        ax.grid(False)
        ax.scatter(x[d == 0], d[d == 0], s=15, color=RUN)
        ax.scatter(x[d != 0], d[d != 0], s=60, color=MODEL)
        ax.set_title(title, loc='left', fontsize=10.5)
        ax.set(ylim=(-1.7, 1.7), xlim=(0, 65), yticks=[-1, 0, 1], xticks=[1, 10, 20, 30, 40, 50, 64])
        ax.set_yticklabels(['−1', '0', '+1'])
    axes[1].set_xlabel('Recording, in seed order')
    fig.supylabel('Difference in alarms', fontsize=11)
    note(axes[0], 'one count lower', (.25, .2), (7, -1), MODEL, bend=-.15)
    note(axes[0], 'one count higher', (.8, .8), (61, 1), MODEL, bend=-.15)
    save(fig, '16-routes')


def detector_diagram():
    """Article form of drawing 02: each block is judged by the line that the block before it set."""
    fig, ax = sheet(7.2, 2.7)
    rng = np.random.default_rng(3)
    for k, size in enumerate((1, 1, 2.2)):
        x = 3+23*k
        words(ax, x+10, 25, f'block {k+1}')
        s = np.linspace(x, x+20, 110)
        ax.plot(s, 19+rng.normal(0, .75*size, 110), color=GREY, lw=.7)
        if k:
            ax.plot([x, x+20], [7.5, 7.5], color=INK, lw=1.4)
    for k in range(2):
        x = 3+23*k
        pointer(ax, (x+13, 14.2), (x+30, 8.4), color=MODEL if k else INK)
    words(ax, 13, 10.5, 'measure the\nsize of the noise')
    words(ax, 36, 3.5, 'threshold for block 2')
    words(ax, 59, 3.5, 'threshold for block 3:\nset from quieter noise', color=MODEL)
    save(fig, 'a02-detector')


def floor_diagram():
    """Article form of drawing 09: a five-second recording may hold at most five false alarms."""
    fig, ax = sheet(7.2, 2.3)
    silent = {r['silence']+r['window']: float(r['false_alarms_per_s']) for r in rows('silence/summary.csv')
              if (r['scenario'], r['calibration'], r['detector']) == ('louder at 2.55 s', 'low', 'adaptive')}
    x0, unit = 16, 2.6
    for y, label, value, color in ((14, 'earlier simulation', silent['middlesilent second 3'], INK),
                                   (7, 'planned test', float(select('silent')['false_alarms_per_s']), MODEL)):
        ax.fill_between([x0, x0+value*unit], y-1.4, y+1.4, color=color, lw=0, alpha=.85)
        words(ax, x0-1, y, label, ha='right')
        words(ax, x0+value*unit+.8, y, f'{value:.2f}', ha='left', color=color)
    ax.plot([x0, x0], [4.5, 17], color=INK, lw=.8)
    ax.plot([x0+5*unit]*2, [4.5, 17], color=INK, lw=.8, ls=(0, (3, 3)))
    words(ax, x0+5*unit, 19.5, 'five alarms: an average of one per second')
    words(ax, x0, 2, 'mean false alarms in the silent second of one recording', ha='left')
    save(fig, 'a09-average')


if __name__ == '__main__':
    trace()
    budget()
    records()
    blocks()
    controls()
    conditions()
    cost()
    recovery()
    sweep()
    routes()
    detector_diagram()
    floor_diagram()
