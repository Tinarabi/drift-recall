"""Static figure and offline page, both from the arrays of the main run."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from drift import BLOCK, FS, pick
import tradeoff as t

BLUE, RUST, INK = '#145e8d', '#bb481c', '#343a42'
# The first evaluation seed, except where the summary lists a deceptive window
SHOWN = {'louder': 22023}


def curve(counts, name, starts, hits, extras):
    """Recall and false alarms per second for every fixed threshold and every adaptive k."""
    z = counts[:, list(t.CONDITIONS).index(name)].sum(0)
    tp, fn = z[..., hits, 0].sum(-1), z[..., hits, 2].sum(-1)
    seconds = len(counts)*sum(np.diff(t.WINDOWS[w])[0] for w in extras)
    recall, fa = tp/(tp+fn), z[..., extras, 1].sum(-1)/seconds
    order = np.argsort(np.concatenate([t.KS*s for s in starts[name]]))
    return (recall[:, 0].ravel()[order], fa[:, 0].ravel()[order]), (recall[0, 1], fa[0, 1]), (recall[0, :, t.K0], fa[0, :, t.K0])


def figure(rows, result, counts, starts):
    plt.rcParams.update({'font.size': 11, 'svg.hashsalt': 'tradeoff'})
    fig = plt.figure(figsize=(10, 7.6))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], hspace=.42, wspace=.24, left=.08, right=.98, top=.93, bottom=.1)
    a = fig.add_subplot(grid[0, :])
    seed = t.SEEDS[0]
    x, truth = t.scene('curve', seed)
    lo, hi = round(1.6*FS), round(4.6*FS)
    y = x[lo:hi].reshape(-1, 25)
    s = (lo+np.arange(len(y))*25)/FS
    a.fill_between(s, y.min(1), y.max(1), color='#a9b1ba', lw=0)
    for r, (rule, col, base) in enumerate(zip(t.RULES, (BLUE, RUST), (-78, -92))):
        scale = t.scales(x, starts['curve'][0], r)
        a.step(np.arange(51)*.1, -4.25*np.r_[scale, scale[-1]], where='post', color=col, lw=1.8)
        pred = np.array(t.detect(x, 4.25, scale))
        hit = t.pairs(pred, truth)
        good = np.zeros(len(pred), bool)
        good[[i for i, _ in hit]] = True
        missed = np.setdiff1d(np.arange(len(truth)), [j for _, j in hit])
        a.plot(pred[good]/FS, np.full(good.sum(), base), 'o', ms=4, color=col)
        a.plot(pred[~good]/FS, np.full((~good).sum(), base), '^', ms=8, color=col, mec=INK)
        a.plot(truth[missed]/FS, np.full(len(missed), base), 'x', ms=6, color=INK)
        a.text(1.59, base, rule, ha='right', va='center', color=col)
    a.axvspan(4, 4.6, color='#f3ecd9', zorder=0)
    a.text(4.3, 27, 'silent, no true spikes', ha='center', va='center')
    a.set(xlim=(1.6, 4.6), ylim=(-100, 33), xlabel='Time (s)', ylabel='Voltage (µV)', yticks=[-60, -40, -20, 0, 20])
    a.set_title(f'One simulated recording, resistance jumps from 40 to 600 kΩ near 2 s\n● true detection   ▲ false alarm   × missed spike', loc='left', size=11.5)

    b = fig.add_subplot(grid[1, 0])
    table = {(q[0], q[2], q[3]): q for q in rows if q[1] == 'low'}
    for r, (rule, col) in enumerate(zip(t.RULES, (BLUE, RUST))):
        for w, (start, stop) in enumerate(t.WINDOWS):
            q = table['curve', rule, start]
            at = w+(r-.5)*.36
            b.bar(at, q[7]/q[9], .32, color=col, label=rule if not w else None)
            b.bar(at, -10*q[8]/q[9], .32, color='white', ec=col, hatch='////')
    b.axhline(0, color=INK, lw=1)
    b.axvspan(4.5, 5.5, color='#f3ecd9', zorder=0)
    b.set(xticks=range(6), xlabel='Window (s)', ylabel='False   |   Missed   (per s)', xlim=(-.5, 5.5), ylim=(-7, 18))
    b.set_xticklabels([f'{lo}–{hi}' for lo, hi in t.WINDOWS])
    b.set_yticks([-5, 0, 5, 10, 15], ['0.5', '0', '5', '10', '15'])
    b.legend(frameon=False, loc='upper left')
    b.set_title(f'Same drift, {len(t.SEEDS)} recordings. Lower half enlarged ten times.', loc='left', size=11.5)

    c = fig.add_subplot(grid[1, 1])
    fixed, adaptive, published = curve(counts, 'curve', starts, list(range(5)), list(range(6)))
    c.plot(fixed[1], fixed[0], '-', color=BLUE, marker='o', ms=3, label='fixed, every threshold')
    c.plot(adaptive[1], adaptive[0], '--', color=RUST, marker='s', ms=3, label='adaptive, every k')
    for r, (col, m) in enumerate(((BLUE, 'o'), (RUST, 's'))):
        c.plot(published[1][r], published[0][r], m, ms=11, mfc='white', mec=col, mew=2.2)
    c.set_xscale('symlog', linthresh=.1, linscale=.5)
    c.set(xlim=(0, 200), ylim=(0, 1.04), xlabel='False alarms per second, silence included', ylabel='Recall over 0–4 s')
    c.set_xticks([0, .1, 1, 10, 100], ['0', '0.1', '1', '10', '100'])
    c.legend(frameon=False, loc='lower right', title='open marker, k = 4.25')
    c.set_title('The tradeoff over the whole recording', loc='left', size=11.5)
    for ax in (a, b, c):
        ax.spines[['right', 'top']].set_visible(False)
    fig.savefig(t.OUT/'tradeoff.png', dpi=150, metadata={'Software': None})
    plt.close(fig)


def replay(name, starts):
    """What the page needs to repeat the detection exactly for any k in the sweep."""
    seed = SHOWN.get(name, t.SEEDS[0])
    x, truth = t.scene(name, seed)
    scale = [np.round(t.scales(x, start, 1), 6) for start in starts[name]]
    lowest = np.minimum(np.minimum(*scale), min(starts[name]))
    y = x[1:-1]
    at = np.flatnonzero((y < x[:-2]) & (y <= x[2:]) & (y <= -3*np.repeat(lowest, BLOCK)[1:-1]))+1
    depth = np.round(-x[at], 4)
    # Rounding must not change any decision
    for start, adapted in zip(starts[name], scale):
        for r in range(2):
            for k in t.KS:
                level = np.repeat(k*(adapted if r else np.full(50, round(start, 6))), BLOCK)
                last, picks = -FS, []
                for j, d in zip(at, depth):
                    if d >= level[j] and j-last >= .0015*FS:
                        picks.append(int(j))
                        last = j
                assert picks == t.detect(x, k, t.scales(x, start, r)), name
    bins = x.reshape(-1, 25)
    return dict(seed=seed, scale=[s.tolist() for s in scale], start=[round(s, 6) for s in starts[name]],
                at=np.diff(at, prepend=0).tolist(), depth=depth.tolist(), truth=truth.tolist(),
                low=np.round(bins.min(1)).astype(int).tolist(), high=np.round(bins.max(1)).astype(int).tolist(),
                ohm=np.round(t.path(t.CONDITIONS[name][0])[::BLOCK]/1e3, 1).tolist(),
                rms=np.round(t.background(t.CONDITIONS[name][2])[::BLOCK//4], 1).tolist())


def build(counts, starts, kept):
    pooled = counts.sum(0)
    data = dict(windows=t.WINDOWS, k=t.KS.tolist(), trials=len(counts),
                conditions={n: dict(replay(n, starts), pooled=pooled[c].tolist()) for c, n in enumerate(t.CONDITIONS)})
    text = (Path(__file__).resolve().parent/'tradeoff.in').read_text()
    assert text.count('/*DATA*/null') == 1
    (t.OUT/'index.html').write_text(text.replace('/*DATA*/null', json.dumps(data, separators=(',', ':'))))
