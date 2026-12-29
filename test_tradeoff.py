import csv
import json
import unittest
import numpy as np
import check_tradeoff as c
import drift
import tradeoff as t

FS = drift.FS


def rows(name):
    with (t.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


class Model(unittest.TestCase):
    def test_circuits_against_references(self):
        self.assertLess(c.circuit_error(), .01)
        self.assertLess(c.electrode_error(), 1e-6)

    def test_electrode_reduces_to_resistor(self):
        # Parallel branch and amplifier capacitance removed. Series r into 10 MΩ and 1 nF
        x = np.random.default_rng(1).normal(size=2000)
        r = np.linspace(4e4, 6e5, 2000)
        got = t.electrode(x, r, rp=1e-3, c=1e-9, rl=1e7, cl=1e-9)
        np.testing.assert_allclose(got, drift.circuit(x, r), atol=1e-6)

    def test_bad_input(self):
        for r in ([0.], [-1.], [np.nan], [1., 2.]):
            with self.assertRaises(ValueError):
                t.electrode([1.], r)
        for f in (t.path, t.background):
            with self.assertRaises(ValueError):
                f('missing')

    def test_spike_counts_and_gaps(self):
        jitter = t.draws(5)[0]
        for rates in ((20, 20, 40, 40), (40, 40, 20, 20)):
            s = t.spikes(rates, jitter)
            self.assertEqual(np.histogram(s, np.arange(6)*FS)[0].tolist(), [*rates, 0])
            self.assertGreater(np.diff(s).min(), 51)
        self.assertEqual(sum(t.spikes((20,)*4, jitter) < 2500), 2)

    def test_noise_scale(self):
        for r, s in zip((4e4, 6e5), t.calibrate('steady', range(21000, 21008))):
            self.assertAlmostEqual(s/np.hypot(c.noise_rms(r)[0], 4), 1, delta=.02)


class Detector(unittest.TestCase):
    def setUp(self):
        self.x, self.truth = t.scene('rise', 20000)

    def test_same_rule_as_published(self):
        for adaptive in (False, True):
            old = drift.detect(self.x, 4.25*7.3, adaptive)
            new = t.detect(self.x, 4.25, t.scales(self.x, 7.3, adaptive))
            self.assertEqual(old, [p/FS for p in new])

    def test_published_draws_unchanged(self):
        with (t.OUT.parent/'picks.csv').open() as stream:
            stored = [float(q['time_s']) for q in csv.DictReader(stream)
                      if (q['trial_id'], q['detector']) == ('up-863', 'adaptive')]
        self.assertEqual(stored, drift.detect(drift.scene('up', 863), drift.calibration(), True))

    def test_future_cannot_move_the_past(self):
        cuts = [1000, 2499, 2500, 30001, 99999]
        self.assertEqual(c.changed_decisions(self.x, 7.3, cuts), 0)
        self.assertGreater(c.changed_decisions(self.x, 7.3, cuts, c.peeking), 0)

    def test_warm_up_is_shared(self):
        a, b = (t.detect(self.x, 4.25, t.scales(self.x, 7.3, q)) for q in (False, True))
        self.assertEqual([p for p in a if p < 2500], [p for p in b if p < 2500])


class Scoring(unittest.TestCase):
    def test_against_other_matchers(self):
        rng = np.random.default_rng(3)
        for _ in range(200):
            p, q = (np.sort(rng.choice(600, n, replace=False)) for n in rng.integers(1, 25, 2))
            n = len(t.pairs(p, q))
            self.assertEqual(n, c.most_hits(p, q))
            self.assertEqual(n, len(drift.match([v/FS for v in p], [v/FS for v in q])))

    def test_windows(self):
        # hit just across a border belongs to the spike, a false alarm to its own window
        z = t.tally([2499, 60000, 110000], np.array([2505, 30000]))
        self.assertEqual(z.tolist(), [[0, 0, 0], [1, 0, 0], [0, 0, 1], [0, 1, 0], [0, 0, 0], [0, 1, 0]])

    def test_equal_cost(self):
        level = np.array([3., 1., 2.])
        self.assertAlmostEqual(t.at_cost(level, np.array([.5, 1, .9]), np.array([0, 4., 2.])), .7)
        self.assertTrue(np.isnan(t.at_cost(level, np.ones(3), np.zeros(3))))


class Stored(unittest.TestCase):
    def test_silence_has_no_recall(self):
        for name in ('summary.csv', 'sweep.csv'):
            quiet = [q for q in rows(name) if q['start_s'] == '4']
            self.assertTrue(quiet and all(q['recall'] == '' for q in quiet))
            self.assertTrue(all(q['recall'] for q in rows(name) if q['start_s'] != '4'))

    def test_summary_from_trials(self):
        total = {}
        for q in rows('trials.csv'):
            key = q['condition'], q['calibration'], q['detector'], q['start_s']
            total.setdefault(key, []).append([int(q[k]) for k in ('true_detections', 'false_alarms', 'misses')])
        for q in rows('summary.csv'):
            z = np.array(total[q['condition'], q['calibration'], q['detector'], q['start_s']])
            self.assertEqual(len(z), 48)
            self.assertEqual(z.sum(0).tolist(), [int(q[k]) for k in ('true_detections', 'false_alarms', 'misses')])

    def test_main_contrast_from_trials(self):
        z = np.zeros((48, 2, 3))
        for q in rows('trials.csv'):
            if (q['condition'], q['calibration'], q['start_s']) == ('rise', 'low', '3'):
                z[t.SEEDS.index(int(q['seed'])), t.RULES.index(q['detector'])] = [
                    int(q[k]) for k in ('true_detections', 'false_alarms', 'misses')]
        self.assertEqual(z.sum(0).tolist(), [[817, 0, 143], [960, 4, 0]])
        main = json.loads((t.OUT/'results.json').read_text())['main']
        self.assertAlmostEqual(main['recall'], 143/960)
        self.assertAlmostEqual(main['false_alarms_per_s'], 4/48)
        # A normal approximation over recordings must land near the stored 95% limits.
        gain = (z[:, 1, 0]-z[:, 0, 0])/20
        half = 1.96*gain.std(ddof=1)/48**.5
        for got, want in zip(main['recall_interval'], (143/960-half, 143/960+half)):
            self.assertAlmostEqual(got, want, delta=.004)

    def test_limits(self):
        saved = json.loads((t.OUT/'limits.json').read_text())
        by = {(q['kind'], q.get('capacitance_pF'), q.get('pulse_sd_ms'), q.get('wave_uV')): q for q in saved['cases']}
        main = by['rise', 1000, None, None]
        self.assertEqual([main[r]['misses'] for r in t.RULES], [143, 0])
        self.assertEqual(main['adaptive']['false_alarms'], 4)
        self.assertEqual(by['rise', 100, None, None]['fixed']['misses'], 0)
        for name, q in json.loads((t.OUT/'results.json').read_text())['recall_at_one_false_alarm_per_s'].items():
            if name in saved['recall_at_one_false_alarm_per_s']:
                again = saved['recall_at_one_false_alarm_per_s'][name]['whole']
                self.assertAlmostEqual(again['fixed'], q['whole']['fixed'], places=9)
                self.assertAlmostEqual(again['adaptive_from_low'], q['whole']['adaptive'], places=9)

    def test_input_capacitance(self):
        # A held step settles as exp(-t/RC) with the 10 MΩ load in parallel.
        y = drift.circuit(np.ones(200), np.full(200, 1e5), FS*.2)
        k = 1/1.01
        np.testing.assert_allclose(y, k*(1-np.exp(-np.arange(1, 201)/FS/(k*1e5*2e-10))), rtol=1e-12)
        self.assertEqual([t.path('rise')[0], round(t.path('rise')[-1]+(560e3/t.N))], [40e3, 600e3])

    def test_one_recording_again(self):
        start = json.loads((t.OUT/'results.json').read_text())['noise_scale_uV']['electrode']['low']
        x, _ = t.scene('electrode', 23005)
        want = ' '.join(map(str, t.detect(x, 4.25, t.scales(x, start, True))))
        got = [q['samples'] for q in rows('picks.csv')
               if (q['seed'], q['condition'], q['detector']) == ('23005', 'electrode', 'adaptive')]
        self.assertEqual(got, [want])

    def test_false_alarms_follow_theory(self):
        for q in json.loads((t.OUT/'results.json').read_text())['checks']['silent_false_alarms']:
            self.assertLess(abs(q['poisson_sd']), 3)

    def test_page_is_current(self):
        head, tail = (t.OUT.parent/'tradeoff.in').read_text().split('/*DATA*/null')
        page = (t.OUT/'index.html').read_text()
        self.assertTrue(page.startswith(head) and page.endswith(tail))
