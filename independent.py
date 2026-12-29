"""A second calculation of the headline numbers that shares no code with the study.

It takes only the settings and the random generator calls. The circuit is solved exactly in frequency
for a band-limited periodic input, which holds for a constant resistance, and the pulse, spike train,
detector and scoring are written again here.

python independent.py     prints adaptive false alarms per second in silence and over the recording
"""
import json
import math
from pathlib import Path
import numpy as np

FS, N = 25000, 125000


def load(x, r=40e3):
    """R into 10 MΩ parallel 1 nF: H(f) = k/(1 + j 2π f k R C) with k = 1/(1 + R/10 MΩ)."""
    k = 1/(1+r/1e7)
    f = np.fft.rfftfreq(len(x), 1/FS)
    return np.fft.irfft(np.fft.rfft(x)*k/(1+2j*np.pi*f*k*r*1e-9), len(x))


def noise(seed):
    rng = np.random.default_rng(seed)
    rng.uniform(-1, 1, (5, 40))
    return rng.normal(size=N), rng.normal(size=N)


def scale(v):
    return float(np.median(np.abs(v-np.median(v)))/.67448975)


def start_scale():
    out = []
    for seed in range(31000, 31032):
        before, after = noise(seed)
        out.append(scale(load(9*before[:FS])+4*after[:FS]))
    return float(np.mean(out))


def recording(c, p, seed):
    before, after = noise(seed)
    u = np.random.default_rng([seed, 1]).uniform(-1, 1, 4096)
    t = np.array([k*1000/FS for k in range(-200, 201)])
    t = t[(t >= p['support_start_ms']-1e-9) & (t <= p['support_stop_ms']+1e-9)]
    w = [-math.exp(-.5*(q/(p['sigma_lead_ms'] if q < 0 else p['sigma_trail_ms']))**2)
         + p['after_amp']*math.exp(-.5*((q-p['after_delay_ms'])/p['after_sigma_ms'])**2) for q in t]
    w = np.array(w)/max(map(abs, w))*p['amplitude_uV']
    first = round(t[0]*FS/1000)
    silent = round(c['silence_start_s']*FS)
    x = before*9.
    if c['noise_step_s'] is not None:
        x[np.arange(N) >= c['noise_step_s']*FS] *= c['noise_multiplier']
    truth = []
    for i in range(5*c['rate_hz']):
        centre = int(np.rint((i+.5+.3*u[i])/c['rate_hz']*FS))
        a, b = centre+first, centre+first+len(w)
        if a >= 0 and b <= N and (b <= silent or a >= silent+FS):
            x[a:b] += w
            truth.append(centre)
    return load(x)+4*after, truth


def detections(y, start):
    out, last = [], -38
    for block in range(50):
        level = 4.25*(start if block == 0 else scale(y[(block-1)*2500:block*2500]))
        a, b = max(1, block*2500), min(N-1, (block+1)*2500)
        v = y[a:b]
        for j in np.flatnonzero((v < y[a-1:b-1]) & (v <= y[a+1:b+1]) & (v <= -max(.01, level)))+a:
            if j-last >= 38:
                out.append(int(j))
                last = j
    return out


def false_alarms(pred, truth):
    """Detections left after each spike, in time order, has taken the earliest free one within 1 ms."""
    free = list(pred)
    for q in truth:
        for p in free:
            if abs(p-q) <= 25:
                free.remove(p)
                break
    return free


def rates(settings, cid):
    c = next(q for q in settings['conditions'] if q['id'] == cid)
    start = start_scale()
    silent = whole = 0
    a = round(c['silence_start_s']*FS)
    for seed in settings['seeds']:
        y, truth = recording(c, settings['waveform'], seed)
        extra = false_alarms(detections(y, start), truth)
        whole += len(extra)
        silent += sum(a <= p < a+FS for p in extra)
    n = len(settings['seeds'])
    return dict(noise_scale_uV=start, silent_per_s=silent/n, recording_per_s=whole/n/5)


if __name__ == '__main__':
    q = json.loads((Path(__file__).resolve().parent/'transfer'/'settings.json').read_text())
    print(rates(q, 'c1'))
