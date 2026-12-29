"""How much does holding the input for one sample matter? Writes silence/hold.json, about 5 minutes, one process.

The published circuits hold each input sample for 40 µs. `fine` treats the samples as a band-limited
signal instead: it interpolates them with a Fourier series, takes eight steps per sample, each with the
input at its midpoint, and returns the voltage at the sample times. The published functions and
results stay as they are.
"""
import json
import numpy as np
import tradeoff as t
from drift import FS, circuit, spread

SUBSTEPS = 8
TONES = (300, 1000, 3000, 6000)         # Hz
LOADS = (100e-12, 200e-12, 500e-12, 1000e-12, 1500e-12)
TOLERANCE = 2e-3                        # of the steady gain


def midpoints(x, m):
    """Band-limited values at the middle of m equal parts of every sample interval, shape (len(x), m)."""
    x = np.asarray(x, float)
    n = len(x)
    F = np.fft.rfft(x)*np.exp(1j*np.pi*np.arange(n//2+1)/n/m)
    if n % 2 == 0:
        F[-1] = F[-1]/2 if m > 1 else F[-1]
    G = np.zeros(n*m//2+1, complex)
    G[:len(F)] = F
    return np.fft.irfft(G, n*m).reshape(n, m)*m


def fine(x, rs, rp=1e6, c=1e-9, rl=1e7, cl=1e-10, fs=FS, substeps=SUBSTEPS):
    """The electrode of tradeoff.py for a band-limited input. Resistance is held for one sample."""
    x, rs = np.asarray(x, float), np.asarray(rs, float)
    if x.ndim != 1 or x.shape != rs.shape or not len(x) or not np.isfinite([x, rs]).all() or np.any(rs <= 0):
        raise ValueError('Expected finite aligned samples and positive resistance')
    if substeps != int(substeps) or substeps < 1:
        raise ValueError('Expected a positive whole number of substeps')
    values, back = np.unique(rs, return_inverse=True)
    g = 1/values
    A = np.empty((len(g), 2, 2))
    A[:, 0, 0], A[:, 0, 1] = -(g+1/rp)/c, -g/c
    A[:, 1, 0], A[:, 1, 1] = -g/cl, -(g+1/rl)/cl
    root = np.sqrt([c, cl])
    w, v = np.linalg.eigh(A*root[:, None]/root)
    step = (v*np.exp(w/fs/substeps)[:, None, :])@np.swapaxes(v, 1, 2)/root[:, None]*root
    push = np.linalg.solve(A, (step-np.eye(2))@np.stack([g/c, g/cl], -1)[..., None])[back, :, 0]
    step = step[back]
    # Collapse the substeps of each sample into one matrix and one drive
    whole, drive = np.broadcast_to(np.eye(2), step.shape), np.zeros((len(x), 2))
    for u in midpoints(x, int(substeps)).T:
        drive = np.einsum('nij,nj->ni', step, drive)+push*u[:, None]
        whole = step@whole
    y = np.empty(len(x))
    p = q = 0.
    for i, ((a, b, d, e), (f, h)) in enumerate(zip(whole.reshape(-1, 4).tolist(), drive.tolist())):
        y[i] = q                        # before the interval, so at the time of sample i
        p, q = a*p+b*q+f, d*p+e*q+h
    return y


def fine_circuit(x, r, fs=FS, substeps=SUBSTEPS):
    """The resistor, 10 MΩ and 1 nF of drift.py for a band-limited input."""
    r = np.asarray(r, float)
    k = 1/(1+r/1e7)
    a = np.exp(-1/(fs*substeps*1e-9*k*r))
    drive = np.zeros(len(r))
    for u in midpoints(x, substeps).T:
        drive = a*drive+k*(1-a)*u
    y, v = np.empty(len(r)), 0.
    for i, (decay, push) in enumerate(zip((a**substeps).tolist(), drive.tolist())):
        y[i] = v
        v = decay*v+push
    return y


def divider(f, cl, rs=1e4):
    w = 2j*np.pi*f
    return 1/(1+(rs+1/(1e-6+w*1e-9))*(1e-7+w*cl))


def gain(y, f, first, n=5000):
    return 2*np.sum(y[first:first+n]*np.exp(-2j*np.pi*f*np.arange(first, first+n)/FS))/n


def tones():
    """Relative error of the settled amplitude, at 10 kΩ for every load and at 900 kΩ for the published one."""
    out = []
    for rs, cl in [(1e4, q) for q in LOADS]+[(9e5, LOADS[0])]:
        for f in TONES:
            x, r = np.cos(2*np.pi*f*np.arange(FS)/FS), np.full(FS, rs)
            want = abs(divider(f, cl, rs))
            err = lambda y, first=20000: float(abs(gain(y, f, first))/want-1)
            held = t.electrode(x, r, cl=cl)
            out.append(dict(series_ohm=rs, load_pF=round(cl*1e12), tone_Hz=f, held=err(held), held_earlier=err(held, 5000),
                            **{f'substeps_{m}': err(fine(x, r, cl=cl, substeps=m)) for m in (1, 2, 4, 8, 16)}))
    return out


def paths(cl, f=1000, rs=1e4, rp=1e6, c=1e-9, rl=1e7):
    """Why a held input reads high, without any simulation.

    The divider is the sum of a fast and a slow first-order path. At the end of a held interval the fast
    path has settled and shows no delay. The slow path has integrated the sample over the whole interval
    and leads a real tone by half a sample. The unequal leads change the size of the sum.
    """
    g = 1/rs
    w0 = 2j*np.pi*f
    b, d = (g+1/rp)*cl+(g+1/rl)*c, g*(1/rp+1/rl)+1/rp/rl
    pole = np.roots([c*cl, b, d]).real              # both negative
    part = np.array([(g*c*s+g/rp)/(c*cl*(s-q)) for s, q in zip(pole, pole[::-1])])
    true = part/(w0-pole)
    a = np.exp(pole/FS)
    held = part*(a-1)/pole/(1-a*np.exp(-w0/FS))
    out = dict(load_pF=round(cl*1e12), tone_Hz=f, predicted=float(abs(held.sum())/abs(true.sum())-1),
               divider_check=float(abs(true.sum()/divider(f, cl, rs)-1)))
    for name, i in zip(('fast', 'slow'), np.argsort(pole)):
        out[name] = dict(time_constant_us=float(-1e6/pole[i]), size=float(abs(true[i])),
                         lead_us=float(np.angle(held[i]/true[i])/(2*np.pi*f)*1e6))
    return out


def compare():
    """The published recordings and rule, low calibration, k = 4.25, through both versions of the circuit."""
    def scene(name, seed, finer):
        kind, rates, noise = t.CONDITIONS[name]
        jitter, before, after = t.draws(seed)
        truth = t.spikes(rates, jitter)
        x = before*t.background(noise)
        offsets = np.arange(-25, 26)
        x[truth[:, None]+offsets] -= 60*np.exp(-.5*(offsets/4)**2)
        return through(name, x, t.path(kind), finer)+4*after, truth

    def through(name, x, r, finer):
        if name == 'electrode':
            return (fine if finer else t.electrode)(x, r)
        return (fine_circuit if finer else circuit)(x, r)

    start = {}
    for kind, r in (('steady', 40e3), ('electrode', 10e3)):
        for finer in (False, True):
            s = []
            for seed in t.CALIBRATION:
                _, before, after = t.draws(seed)
                s.append(spread(through(kind, 9*before[:FS], np.full(FS, r), finer)+4*after[:FS]))
            start[kind, finer] = float(np.mean(s))
    out = []
    for name in t.CONDITIONS:
        total = np.zeros((2, 2, len(t.WINDOWS), 3), int)
        for seed in t.SEEDS:
            for v in range(2):
                x, truth = scene(name, seed, bool(v))
                level = start['electrode' if name == 'electrode' else 'steady', bool(v)]
                for r in range(2):
                    total[v, r] += t.tally(t.detect(x, 4.25, t.scales(x, level, r)), truth)
        for r, rule in enumerate(t.RULES):
            for w, (a, b) in enumerate(t.WINDOWS):
                out.append(dict(condition=name, detector=rule, start_s=a, stop_s=b,
                                true_spikes=int(total[0, r, w, 0]+total[0, r, w, 2]), seconds=round(len(t.SEEDS)*(b-a), 6),
                                **{f'{kind}_{label}': int(total[v, r, w, j]) for j, kind in ((2, 'misses'), (1, 'false_alarms'))
                                   for v, label in enumerate(('held', 'fine'))}))
    return {k: {'held': start[k, False], 'fine': start[k, True]} for k in ('steady', 'electrode')}, out


def main():
    noise, counts = compare()
    out = dict(input_class='simulated', substeps=SUBSTEPS, tolerance=TOLERANCE, tones=tones(),
               cause=[paths(cl) for cl in LOADS], noise_scale_uV=noise, published_counts=counts)
    path = t.OUT.parent/'silence'
    path.mkdir(exist_ok=True)
    (path/'hold.json').write_text(json.dumps(out, indent=1, allow_nan=False)+'\n')
    return out


if __name__ == '__main__':
    r = main()
    for q in r['tones']+r['cause']+r['published_counts']:
        print(*q.values())
    print(r['noise_scale_uV'])
