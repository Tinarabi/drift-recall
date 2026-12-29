"""Offline page of the transfer test, from the saved tables.

python transfer_page.py      writes transfer/index.html
"""
import csv
import json
import transfer as tr

RULES = ('fixed', 'adaptive')


def rows(name):
    with (tr.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


def data():
    settings = tr.load_settings()
    result = json.loads((tr.OUT/'results.json').read_text())
    shown = json.loads((tr.OUT/'shown.json').read_text())
    trials = {}
    for r in rows('trials.csv'):
        if r['input'] == tr.INPUTS[0] and r['detector'] in RULES and r['region'] in ('recording', 'silent'):
            trials.setdefault((r['condition'], r['variant'], r['detector'], r['region']), []).append(
                [int(r[k]) for k in ('true_detections', 'false_alarms', 'misses')])
    cells = {}
    for c in [*settings['conditions'], settings['rate_change']]:
        for variant, setting in tr.variants(c).items():
            key = f"{c['id']}|{variant}"
            entry = result['conditions'][c['id']][f'{variant}|{tr.INPUTS[0]}']['detectors']
            cell = dict(setting=setting, rules={}, shown=[])
            for rule in RULES:
                q = entry[rule]
                cell['rules'][rule] = dict(
                    counts={w: trials[c['id'], variant, rule, w] for w in ('recording', 'silent') if w in q},
                    interval={w: q[w]['false_alarm_interval'] for w in ('recording', 'silent') if w in q},
                    recovery=q.get('recovery'))
            for rec in shown['recordings']:
                one = {rule: {k: rec[f"{key}|{tr.INPUTS[0]}|{rule}"][k] for k in ('picks', 'level')} for rule in RULES}
                one['truth'] = rec[f"{key}|{tr.INPUTS[0]}|fixed"]['truth']
                one['low'], one['high'] = rec[f"{key}|{tr.INPUTS[0]}|trace"]
                cell['shown'].append(one)
            cells[key] = cell
    sweep = [[float(r['multiplier']), float(r['silent_per_s']), float(r['silent_low']), float(r['silent_high']),
              float(r['recording_per_s']), float(r['recording_low']), float(r['recording_high'])]
             for r in rows('sweep.csv') if r['detector'] == 'adaptive']
    return dict(seeds=shown['seeds'], recordings=result['recordings'], cells=cells, sweep=sweep)


def build():
    text = (tr.ROOT/'transfer.in').read_text()
    assert text.count('/*DATA*/null') == 1
    (tr.OUT/'index.html').write_text(text.replace('/*DATA*/null', json.dumps(data(), separators=(',', ':'), allow_nan=False)))


if __name__ == '__main__':
    build()
