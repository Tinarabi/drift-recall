import csv
import json
import os
import re
import tempfile
import unittest
from pathlib import Path
from unittest import mock
import numpy as np
import check_silence as c
import cost_rules
import drift
import exchange
import hold
import silence as s
import tradeoff as t

FS, ROOT = drift.FS, Path(__file__).resolve().parent


def rows(name):
    with (s.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


def saved(name='results.json'):
    return json.loads((s.OUT/name).read_text())


def trace(*points, n=2500):
    x = np.zeros(n)
    for i, v in points:
        x[i] = v
    return x


# Written by hand from the detection rule. Threshold 4. Points, spikes, detections, (found, false, missed)
CASES = {
    'silent, all zero': ([], [], [], (0, 0, 0)),
    'silent, one false alarm': ([(700, -5)], [], [700], (0, 1, 0)),
    'exactly at the threshold': ([(500, -4)], [500], [500], (1, 0, 0)),
    'just inside the threshold': ([(500, -3.9999999)], [500], [], (0, 0, 1)),
    'flat bottom': ([(500, -6), (501, -6)], [500], [500], (1, 0, 0)),
    '37 samples apart': ([(500, -5), (537, -9)], [500, 537], [500], (1, 0, 1)),
    '38 samples apart': ([(500, -5), (538, -9)], [500, 538], [500, 538], (2, 0, 0)),
    'third after a blocked one': ([(500, -5), (530, -9), (545, -5)], [500, 545], [500, 545], (2, 0, 0)),
    '25 samples late': ([(525, -5)], [500], [525], (1, 0, 0)),
    '26 samples late': ([(526, -5)], [500], [526], (0, 1, 1)),
    '25 samples early': ([(475, -5)], [500], [475], (1, 0, 0)),
    'two spikes in reach': ([(500, -5)], [490, 510], [500], (1, 0, 1)),
    'first and last inner sample': ([(1, -5), (2498, -5)], [1, 2498], [1, 2498], (2, 0, 0)),
    'edges are never minima': ([(0, -5), (2499, -5)], [], [], (0, 0, 0)),
}


class Detector(unittest.TestCase):
    def test_hand_written_cases(self):
        for name, (points, truth, want, parts) in CASES.items():
            with self.subTest(name):
                x = trace(*points)
                pred = drift.pick(x, np.full(len(x), 4.))
                self.assertEqual(pred, want)
                self.assertEqual(tuple(map(len, s.outcome(pred, np.array(truth, int)))), parts)
                for size in (1, 499, 501, 2500):
                    q = c.Stream(4/s.K, 'fixed').push(x[:size]).push(x[size:])
                    self.assertEqual([p for p, _ in q.log], want)

    def test_stream_in_pieces(self):
        x, _ = s.scene('louder at 2.55 s', 'middle', 30000)
        for rule in s.RULES:
            want = t.detect(x, s.K, s.scales(x, 7.26, rule))
            self.assertGreater(len(want), 70)
            for size in c.PIECES:
                log = c.stream(x, 7.26, rule, size)
                self.assertEqual([p for p, _ in log], want)
                self.assertEqual({n-p for p, n in log}, {1})

    def test_later_samples_cannot_change_earlier_decisions(self):
        with mock.patch.object(s, 'CELLS', [('swell', 'first'), ('louder at 2.55 s', 'middle')]):
            q = c.future(dict(low=7.26), 30001)
        self.assertEqual((q['comparisons'], q['changed']), (48, 0))
        self.assertGreater(q['changed_by_peeking_rule'], 0)

    def test_zero_input(self):
        self.assertEqual(c.nothing(dict(low=7.26)), dict(fixed=0, frozen=0, adaptive=0))

    def test_rules(self):
        x = np.random.default_rng(5).normal(size=s.N)*np.repeat(np.arange(1, 51), 2500)
        fixed, frozen, adaptive = (s.scales(x, 9., r) for r in s.RULES)
        self.assertEqual(set(fixed), {9.})
        self.assertEqual(frozen[0], 9.)
        np.testing.assert_allclose(frozen[1:], 1, rtol=.1)
        np.testing.assert_allclose(adaptive[1:], np.arange(1, 50), rtol=.1)
        with self.assertRaises(ValueError):
            s.scales(x, 9., 'other')


class Design(unittest.TestCase):
    def test_fixed_settings(self):
        self.assertEqual((s.K, s.BUDGET, s.MARGIN, s.SETTLED, s.CHANGE, s.LOUD, s.STEPS, s.BOOT, s.BOOT_SEED),
                         (4.25, 1., 1., .1, .1, 15., (.55, 2.55, 4.55), 10000, 34000))
        self.assertEqual([(q[0], q[-1]) for q in (s.DEVELOPMENT, s.CALIBRATION, s.SEEDS)],
                         [(30000, 30007), (31000, 31031), (32000, 32095)])
        self.assertEqual((len(s.CELLS), s.SILENT, s.RULES), (33, dict(first=0, middle=2, last=4), ['fixed', 'frozen', 'adaptive']))

    def test_silence_moves_and_pairs(self):
        jitter = s.draws(30002)[0]
        a, b, z = (s.spikes('steady', w, jitter) for w in s.SILENT)
        for v, sec in ((a, 0), (b, 2), (z, 4)):
            self.assertEqual(np.histogram(v, np.arange(6)*FS)[0].tolist(), [0 if i == sec else 20 for i in range(5)])
        inside = lambda v: v[(v >= FS) & (v < 2*FS)].tolist()
        self.assertEqual(inside(a), inside(b))
        self.assertEqual(inside(a), inside(z))
        self.assertEqual(s.rates('fall and halve', 'middle'), [40, 40, 0, 20, 20])

    def test_noise_step(self):
        for at in s.STEPS:
            v = s.background(f'louder at {at} s')
            self.assertEqual((v[round(at*FS)-1], v[round(at*FS)]), (9., 15.))

    def test_windows_keep_every_event(self):
        rng = np.random.default_rng(8)
        edges = [(i, i+1) for i in range(5)]
        for _ in range(100):
            truth, pred = (np.sort(rng.choice(s.N, 60, replace=False)) for _ in range(2))
            pred[:5], truth[:5] = np.arange(5)*FS, np.arange(5)*FS-1   # on both sides of every border
            truth[0] = 3
            pred, truth = np.unique(pred), np.unique(truth)
            z = s.count(s.outcome(pred, truth), edges)
            self.assertEqual((z[:, 0]+z[:, 2]).sum(), len(truth))
            self.assertEqual((z[:, 0]+z[:, 1]).sum(), len(pred))
        z = s.count(s.outcome([FS-3], np.array([FS+2])), edges)      # a hit belongs to its spike
        self.assertEqual(z[:2].tolist(), [[0, 0, 0], [1, 0, 0]])

    def test_transitions(self):
        got = {w[0]: w[1:] for w in s.windows('louder at 2.55 s', 'middle')}
        self.assertEqual(got['noise step, first 100 ms'], (2.55, 2.65))
        self.assertEqual(got['silence starts, 100-450 ms'], (2.1, 2.45))
        self.assertEqual(got['silence ends, first 100 ms'], (3., 3.1))
        self.assertNotIn('silence ends, first 100 ms', [w[0] for w in s.windows('steady', 'last')])


class Summaries(unittest.TestCase):
    def test_no_decision_unless_both_conditions_hold(self):
        ok = [0, 1.]
        self.assertEqual(s.decide([.001, .1], ok, ok), ('improvement', ''))
        for gain, whole, silent, why in (([0., .1], ok, ok, 'not shown'), ([-.2, -.1], ok, ok, 'falls'),
                                         ([.1, .2], [0, 1.01], ok, 'recording'), ([.1, .2], ok, [0, 1.01], 'silence'),
                                         ([np.nan]*2, ok, ok, 'not shown')):
            verdict, text = s.decide(gain, whole, silent)
            self.assertEqual(verdict, 'no decision')
            self.assertIn(why, text)

    def test_poisson_limits(self):
        # Published exact limits for counts of 0, 1, 4 and 10
        for n, want in ((0, (0, 3.689)), (1, (.0253, 5.572)), (4, (1.090, 10.242)), (10, (4.795, 18.390))):
            np.testing.assert_allclose(s.poisson(n), want, atol=6e-4)

    def test_rate_change(self):
        n = 40
        W = s.weights(n)
        wave = np.tile([-1, 1], n//2)
        for last, true, want in ((40, 2, 'right'), (20, 2, 'hidden'), (10, 2, 'wrong sign'), (20, 1, 'right'), (40, 1, 'false change')):
            self.assertEqual(s.change(20+wave, last+wave[::-1], true, W)['verdict'], want)

    def test_lag(self):
        level = s.settled('louder at 2.55 s')
        scale = np.full(50, 7.)
        scale[27:] = level*1.05
        self.assertAlmostEqual(s.lag('louder at 2.55 s', scale), .15)
        self.assertEqual(s.lag('louder at 2.55 s', np.full(50, 7.)), np.inf)
        self.assertTrue(np.isnan(s.lag('steady', scale)))
        self.assertAlmostEqual(level, np.std(drift.circuit(np.random.default_rng(3).normal(0, 15, 400000), np.full(400000, 4e4))
                                             + np.random.default_rng(4).normal(0, 4, 400000)), delta=.03)


class CostRules(unittest.TestCase):
    def test_examples(self):
        want = {'one crossing': (.75, .75), 'target met only at the most permissive': (None, .6), 'plateau, three points': (.8, .6),
                'plateau, four points': (.8, .6), 'three crossings, four points': (.66, .3),
                'above at the strictest, then dips': (.5, None), 'always above': (None, None), 'never reached': (None, None)}
        got = {}
        for name, (level, recall, fa) in cost_rules.EXAMPLES.items():
            v = [f(np.array(level, float), np.array(recall), np.array(fa, float)) for f in (cost_rules.upward, cost_rules.strict)]
            got[name] = tuple(None if np.isnan(q) else round(float(q), 9) for q in v)
        self.assertEqual(got, want)
        self.assertEqual({q['name']: (q['upward'], q['strict']) for q in saved('cost_rules.json')['examples']}, want)

    def test_published_values_do_not_depend_on_the_rule(self):
        table = saved('cost_rules.json')['published']
        self.assertEqual(len(table), 44)
        old = json.loads((t.OUT/'results.json').read_text())['recall_at_one_false_alarm_per_s']
        for q in table:
            self.assertEqual(q['upward'], q['strict'])
            stored = old[q['condition']]['whole' if q['scope'] == 'whole recording' else 'fourth_second'][q['detector']]
            self.assertAlmostEqual(q['upward'], stored, places=9)


class Hold(unittest.TestCase):
    def test_tones(self):
        x, r = np.cos(2*np.pi*1000*np.arange(FS)/FS), np.full(FS, 1e4)
        for cl in (1e-10, 1.5e-9):
            want = abs(hold.divider(1000, cl))
            held, fine = (abs(hold.gain(f(x, r, cl=cl), 1000, 20000))/want-1 for f in (t.electrode, hold.fine))
            self.assertLess(abs(fine), hold.TOLERANCE)
            self.assertAlmostEqual(held, hold.paths(cl)['predicted'], delta=1e-8)
        self.assertGreater(held, .008)

    def test_stored_tones(self):
        table = saved('hold.json')['tones']
        self.assertEqual(len(table), 24)
        self.assertLess(max(abs(q['substeps_8']) for q in table), hold.TOLERANCE)
        self.assertGreater(max(abs(q['held']) for q in table), .03)

    def test_constant_input_equals_the_published_update(self):
        n = 3000
        one, r = np.ones(n), np.linspace(1e4, 9e5, n)
        np.testing.assert_allclose(hold.fine(one, r)[1:], t.electrode(one, r)[:-1], atol=1e-10)
        np.testing.assert_allclose(hold.fine_circuit(one, r)[1:], drift.circuit(one, r)[:-1], atol=1e-10)

    def test_bad_input(self):
        for r in ([0.], [np.nan], [1., 2.]):
            with self.assertRaises(ValueError):
                hold.fine([1.], r)
        for m in (0, 1.5):
            with self.assertRaises(ValueError):
                hold.fine([1.], [1e4], substeps=m)

    def test_held_counts_are_the_published_ones(self):
        with (t.OUT/'summary.csv').open() as stream:
            old = {(q['condition'], q['detector'], float(q['start_s'])): (q['misses'], q['false_alarms'])
                   for q in csv.DictReader(stream) if q['calibration'] == 'low'}
        table = saved('hold.json')['published_counts']
        self.assertEqual(len(table), 132)
        for q in table:
            self.assertEqual((str(q['misses_held']), str(q['false_alarms_held'])), old[q['condition'], q['detector'], q['start_s']])


class Exchange(unittest.TestCase):
    def test_manifest_does_not_depend_on_file_order(self):
        names = ['detections.csv', 'metrics.csv']
        here = os.getcwd()
        for order in (names, names[::-1]):
            with tempfile.TemporaryDirectory() as folder:
                try:
                    os.chdir(folder)
                    Path('bundle').mkdir()
                    for n in order:
                        Path('bundle', n).touch()
                    with mock.patch.object(Path, 'glob', lambda self, pattern: iter([self/n for n in order])):
                        exchange.static(ROOT/'source')
                    for n in names+['manifest.json']:
                        self.assertEqual(Path('bundle', n).read_bytes(), (ROOT/'bundle'/n).read_bytes(), (order, n))
                finally:
                    os.chdir(here)


class Stored(unittest.TestCase):
    def test_counts(self):
        """Every recording keeps all of its spikes, and the summary is the sum over recordings."""
        total, table = {}, rows('trials.csv')
        self.assertEqual(len(table), 96*33*2*3)
        for q in table:
            z = np.array([[int(q[f'{k}_{i+1}']) for k in s.KIND.split(',')] for i in range(5)])
            self.assertEqual((z[:, 0]+z[:, 2]).tolist(), s.rates(q['scenario'], q['silence']))
            key = q['scenario'], q['silence'], q['calibration'], q['detector']
            total.setdefault(key, []).append(z)
        for q in rows('summary.csv'):
            if re.search(r'second|^recording$', q['window']):
                z = np.array(total[q['scenario'], q['silence'], q['calibration'], q['detector']])
                self.assertEqual(len(z), 96)
                z = z.sum((0, 1)) if q['window'] == 'recording' else z.sum(0)[int(q['window'][-1])-1]
                self.assertEqual(z.tolist(), [int(q[k]) for k in ('true_detections', 'false_alarms', 'misses')])
                self.assertAlmostEqual(float(q['false_alarms_per_s']), z[1]/float(q['seconds']))

    def test_silence_has_no_recall(self):
        quiet = [q for q in rows('summary.csv') if q['window'].startswith('silent')]
        self.assertEqual(len(quiet), 33*2*3)
        for q in quiet:
            self.assertEqual((q['recall'], q['recall_low'], q['true_spikes'], q['seconds']), ('', '', '0', '96.0'))

    def test_picks_match_counts(self):
        by = {(q['seed'], q['scenario'], q['silence'], q['detector']): q for q in rows('trials.csv') if q['calibration'] == 'low'}
        table = rows('picks.csv')
        self.assertEqual(len(table), 8*33*3)
        for q in table:
            z = by[q['seed'], q['scenario'], q['silence'], q['detector']]
            n = np.histogram([int(v) for v in q['samples'].split()], np.arange(6)*FS)[0].sum()
            self.assertEqual(n, sum(int(z[f'{k}_{i+1}']) for k in ('true_detections', 'false_alarms') for i in range(5)))

    def test_one_recording_again(self):
        x, _ = s.scene('louder at 2.55 s', 'middle', 32005)
        start = saved()['noise_scale_uV']
        got = {q['detector']: q['samples'] for q in rows('picks.csv')
               if (q['seed'], q['scenario'], q['silence']) == ('32005', 'louder at 2.55 s', 'middle')}
        self.assertEqual(got, {r: ' '.join(map(str, t.detect(x, s.K, s.scales(x, start['low'], r)))) for r in s.RULES})

    def test_decisions_follow_from_the_counts(self):
        """Normal approximation over recordings, decision rule written out again."""
        z = {}
        for q in rows('trials.csv'):
            z.setdefault((q['scenario'], q['silence'], q['calibration'], q['detector']), []).append(
                [[int(q[f'{k}_{i+1}']) for k in s.KIND.split(',')] for i in range(5)])
        table = saved()['decisions']
        self.assertEqual(len(table), 33*2*2)
        for d in table:
            key = d['scenario'], d['silence'], d['calibration']
            a, b = (np.array(z[(*key, r)]) for r in ('adaptive', d['against']))
            gain = (a[:, :, 0]-b[:, :, 0]).sum(1)/(a[:, :, 0]+a[:, :, 2]).sum(1)
            self.assertAlmostEqual(d['recall_gain'], gain.mean())
            half = 1.96*gain.std(ddof=1)/96**.5
            for v, w in zip(d['interval'], (gain.mean()-half, gain.mean()+half)):
                self.assertAlmostEqual(v, w, delta=.0005+.15*half)
            self.assertAlmostEqual(d['false_alarms_per_s'], a[:, :, 1].sum()/480)
            self.assertAlmostEqual(d['silent_false_alarms_per_s'], a[:, s.SILENT[d['silence']], 1].sum()/96)
            good = d['interval'][0] > 0 and d['false_alarm_interval'][1] <= 1 and d['silent_interval'][1] <= 1
            self.assertEqual(d['verdict'], 'improvement' if good else 'no decision')
            self.assertEqual(bool(d['why']), not good)

    def test_checks(self):
        q = saved()['checks']
        self.assertEqual((q['stream']['recordings'], q['stream']['different'], q['stream']['not_one_sample_late']), (396, 0, 0))
        self.assertEqual((q['future']['comparisons'], q['future']['changed']), (792, 0))
        self.assertGreater(q['future']['changed_by_peeking_rule'], 0)
        self.assertEqual(q['exposure']['silent_s'], 96*33)
        self.assertEqual(q['matching'], dict(recordings=198, disagreements=0))
        self.assertEqual(q['zero_input'], dict(fixed=0, frozen=0, adaptive=0))

    def test_page_shows_the_stored_numbers(self):
        head, tail = (ROOT/'silence.in').read_text().split('/*DATA*/null')
        page = (s.OUT/'index.html').read_text()
        self.assertTrue(page.startswith(head) and page.endswith(tail))
        data = json.loads(page[len(head):-len(tail)])
        want = {}
        for q in rows('summary.csv'):
            if q['calibration'] == 'low':
                want.setdefault((q['scenario']+'|'+q['silence'], q['detector']), []).append(
                    [int(q['true_detections']), int(q['false_alarms']), int(q['misses']), float(q['seconds']),
                     *(None if q[k] == '' else float(q[k]) for k in ('recall_low', 'recall_high', 'fa_low', 'fa_high'))])
        self.assertEqual({(a, r): v for a, cell in data['cells'].items() for r, v in cell['pooled'].items()}, want)
        for d in saved()['decisions']:
            if d['calibration'] == 'low':
                q = data['cells'][d['scenario']+'|'+d['silence']]['decision'][d['against']]
                self.assertEqual((q['gain'], q['interval'], q['verdict'], q['why']), (d['recall_gain'], d['interval'], d['verdict'], d['why']))

    def test_readme_silence(self):
        text = (ROOT/'NOTES.md').read_text()
        summary = rows('summary.csv')
        name = 'louder at 2.55 s'
        for where, second in s.SILENT.items():
            quiet = {q['detector']: q for q in summary if q['scenario'] == name and q['silence'] == where
                     and q['calibration'] == 'low' and q['window'].startswith('silent')}
            rates = [int(quiet[r]['false_alarms'])/96 for r in ('fixed', 'frozen', 'adaptive')]
            self.assertIn(f'| {second}–{second+1} s | ' + ' | '.join(f'{v:.2f}' for v in rates)+' |', text)
        step, = [q for q in summary if (q['scenario'], q['silence'], q['window'], q['calibration'], q['detector'])
                 == (name, 'middle', 'noise step, first 100 ms', 'low', 'adaptive')]
        self.assertIn(f"{step['false_alarms']} false alarms in {step['seconds']} s", text)
        lag, = [q for q in saved()['recovery'] if q['scenario'] == name and q['silence'] == 'middle'
                and q['detector'] == 'adaptive']
        self.assertIn(f"{lag['median_s']*1000:.0f} ms to settle", text)
        swell = {q['detector']: q['middle_per_s'] for q in saved()['silence_by_position'] if q['scenario'] == 'swell'}
        self.assertIn(f"freezing gave {swell['frozen']:.2f} false alarms/s and adapting gave {swell['adaptive']:.2f}", text)

    def test_readme_decisions(self):
        text = (ROOT/'NOTES.md').read_text()
        for cal in ('low', 'high'):
            for other in ('fixed', 'frozen'):
                cases = [q for q in saved()['decisions'] if (q['calibration'], q['against']) == (cal, other)]
                count = sum(q['verdict'] == 'improvement' for q in cases)
                self.assertIn(f'**{count} of {len(cases)}** against ' + (other if cal == 'low' else 'each'), text)

    def test_readme_input_model(self):
        text = (ROOT/'NOTES.md').read_text()
        for scenario, start in [('rise', 3), ('curve', 2)]:
            parts = [q for q in saved('hold.json')['published_counts'] if q['condition'] == scenario
                     and q['detector'] == 'fixed' and start <= q['start_s'] < 4]
            old, new, n = (sum(q[k] for q in parts) for k in ('misses_held', 'misses_fine', 'true_spikes'))
            self.assertIn(f'{old} to {new} of {n}', text)
            self.assertIn(f'{new} of {n}', (ROOT/'tradeoff/README.md').read_text())

    def test_reported_step_rates_and_tone(self):
        text = (ROOT/'SILENCE.md').read_text()
        rates = sorted((float(q['start_s']), int(q['false_alarms'])/float(q['seconds']))
                       for q in rows('summary.csv') if q['window'] == 'noise step, first 100 ms'
                       and q['detector'] == 'adaptive' and q['calibration'] == 'low' and q['true_spikes'] == '0')
        a, b, d = (v for _, v in rates)
        self.assertIn(f'{a:.1f}, {b:.1f} and {d:.1f} false alarms/s', text)
        tones = saved('hold.json')['tones']
        case, = [q for q in tones if q['load_pF'] == 1500 and q['tone_Hz'] == 1000]
        self.assertIn(f"{case['held']:.2%} above", text)
        self.assertIn(f"{max(abs(q['substeps_8']) for q in tones):.3%}", text)
