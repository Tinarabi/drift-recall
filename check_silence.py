"""A second detector that reads the recording in pieces, and checks that do not use the production method."""
import numpy as np
import check_tradeoff as c
import silence as s
import tradeoff as t
from drift import FS

PIECES = (1, 7, 2499, 2500, 4096, s.N)
CUTS = (2498, 2499, 2500, 2501, 13750, 25000, 63750, 100001)


def middle(v):
    v = sorted(v)
    n = len(v)//2
    return v[n] if len(v) % 2 else (v[n-1]+v[n])/2


class Stream:
    """One sample at a time, in Python arithmetic. Holds two samples and at most one block.

    Shares the rules with production and none of its code. `log` lists pairs (sample decided on,
    sample that had arrived when it was decided).
    """

    def __init__(self, start, rule, k=s.K):
        self.rule, self.k, self.level = rule, k, max(.01, k*start)
        self.n, self.last, self.block, self.log = 0, None, [], []
        self.a = self.b = self.at = None    # the two latest samples, threshold at the later one

    def push(self, piece):
        for v in np.asarray(piece, float).tolist():
            if self.n and self.n % 2500 == 0 and self.block:
                m = middle(self.block)
                self.level = max(.01, self.k*(middle([abs(q-m) for q in self.block])/.67448975))
                self.block = []
            if self.a is not None and self.b < self.a and self.b <= v and self.b <= -self.at:
                j = self.n-1
                if self.last is None or 2*(j-self.last) >= 75:      # 1.5 ms are 37.5 samples
                    self.log.append((j, self.n))
                    self.last = j
            self.a, self.b, self.at = self.b, v, self.level
            if self.rule == 'adaptive' or self.rule == 'frozen' and self.n < 2500:
                self.block.append(v)
            self.n += 1
        return self


def stream(x, start, rule, size):
    q = Stream(start, rule)
    for i in range(0, len(x), size):
        q.push(x[i:i+size])
    return q.log


def replay(start, seeds):
    """Production picks against the stream, every setting, with the piece sizes in rotation."""
    compared = different = late = events = 0
    for i, seed in enumerate(seeds):
        for j, cell in enumerate(s.CELLS):
            x, _ = s.scene(*cell, seed)
            for r, rule in enumerate(s.RULES):
                log = stream(x, start['low'], rule, PIECES[(i+j+r) % len(PIECES)])
                compared += 1
                events += len(log)
                different += [p for p, _ in log] != t.detect(x, s.K, s.scales(x, start['low'], rule))
                late += sum(n-p != 1 for p, n in log)
    return dict(recordings=compared, decisions=events, different=different, not_one_sample_late=late)


def future(start, seed):
    """Decisions made before a cut that move when all later samples are replaced."""
    out = dict(cuts=list(CUTS), comparisons=0, changed=0, changed_by_peeking_rule=0)
    for cell in s.CELLS:
        x, _ = s.scene(*cell, seed)
        for rule in s.RULES+['peeking']:
            scale = (lambda v: c.peeking(v, 0)) if rule == 'peeking' else (lambda v: s.scales(v, start['low'], rule))
            base = t.detect(x, s.K, scale(x))
            for n in CUTS:
                y = x.copy()
                y[n+1:] = 1e4*np.random.default_rng(n).normal(size=len(x)-n-1)
                moved = [p for p in base if p < n] != [p for p in t.detect(y, s.K, scale(y)) if p < n]
                out['changed_by_peeking_rule' if rule == 'peeking' else 'changed'] += moved
                out['comparisons'] += rule != 'peeking'
    return out


def exposure(seeds):
    """Silent time counted from the true spikes alone: samples of the silent second further than 1 ms from any spike."""
    samples = 0
    for seed in seeds:
        jitter = s.draws(seed)[0]
        for name, where in s.CELLS:
            free = np.ones(s.N, bool)
            for p in s.spikes(name, where, jitter):
                free[p-25:p+26] = False
            a = s.SILENT[where]*FS
            samples += int(free[a:a+FS].sum())
    return dict(recordings=len(seeds)*len(s.CELLS), silent_s=samples/FS, expected_s=float(len(seeds)*len(s.CELLS)))


def matching(start, seeds):
    checked = wrong = 0
    for seed in seeds:
        for cell in s.CELLS:
            x, truth = s.scene(*cell, seed)
            for rule in s.RULES:
                pred = t.detect(x, s.K, s.scales(x, start['low'], rule))
                checked += 1
                wrong += c.most_hits(pred, truth) != len(t.pairs(pred, truth))
    return dict(recordings=checked, disagreements=wrong)


def nothing(start):
    """All-zero input. Every rule must stay quiet, also after its noise scale has fallen to zero."""
    x = np.zeros(s.N)
    return {rule: len(t.detect(x, s.K, s.scales(x, start['low'], rule)))+len(stream(x, start['low'], rule, 4096)) for rule in s.RULES}


def references(start, seeds=None):
    seeds = s.SEEDS if seeds is None else seeds
    return dict(stream=replay(start, seeds[:4]), future=future(start, seeds[0]), exposure=exposure(seeds),
                matching=matching(start, seeds[:2]), zero_input=nothing(start))
