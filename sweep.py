"""Added after the transfer test was read, and exploratory: the exposed condition at other step sizes.

python sweep.py     writes transfer/sweep.csv, two processes, under a minute
"""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import silence as s
import transfer as tr

MULTIPLIERS = (1., 1.1, 1.2, 1.3, 1.4, 1.5, 1.667, 1.8, 2., 2.3, 2.7)


def main():
    settings = tr.load_settings()
    wave = tr.pulse(settings['waveform'])
    base = next(c for c in settings['conditions'] if tr.exposed(c))
    cells = [((base['id'], m, tr.INPUTS[0]), dict(base, noise_multiplier=m), tr.INPUTS[0]) for m in MULTIPLIERS]
    starts = {(base['resistance'], tr.INPUTS[0]): tr.calibrate(base['resistance'], tr.INPUTS[0])}
    seeds = settings['seeds']
    with ProcessPoolExecutor(2) as pool:
        done = list(pool.map(tr.trial, [(seed, cells, wave, starts, False) for seed in seeds]))
    W = s.weights(len(seeds))
    rows = []
    for key, c, _ in cells:
        for rule in ('fixed', 'adaptive'):
            row = [base['id'], c['noise_multiplier'], rule]
            for region, seconds in (('silent', 1), ('recording', tr.SPAN)):
                fp = np.array([d[key, rule]['counts'][region][1] for d in done])
                row += [int(fp.sum()), fp.sum()/len(seeds)/seconds, *s.alarm_limits(fp, W, len(seeds)*seconds)]
            rows.append(row)
    tr.table('sweep.csv', 'condition,multiplier,detector,silent_false_alarms,silent_per_s,silent_low,silent_high,'
             'recording_false_alarms,recording_per_s,recording_low,recording_high', rows)
    for r in rows:
        if r[2] == 'adaptive':
            print(r[1], round(r[4], 3), round(r[8], 3), round(r[10], 3))


if __name__ == '__main__':
    main()
