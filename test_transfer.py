import csv
import json
import math
import re
import unittest
from pathlib import Path
import numpy as np
import independent
import transfer as tr

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (tr.OUT/name).open() as stream:
        return list(csv.DictReader(stream))


RESULT = json.loads((tr.OUT/'results.json').read_text())
SETTINGS = tr.load_settings()
SUMMARY = {(r['condition'], r['variant'], r['input'], r['detector'], r['region']): r for r in rows('summary.csv')}


def q(cid, region, rule='adaptive', variant='given', kind='band-limited'):
    return SUMMARY[cid, variant, kind, rule, region]


def rate(*a, **k):
    return float(q(*a, **k)['false_alarms_per_s'])


class Inputs(unittest.TestCase):
    def test_pulses_sum_like_a_loop(self):
        offsets, values = tr.pulse(SETTINGS['waveform'])
        truth = np.array([100, 110, 400, 700, 710, 900])
        got, want = np.zeros(1000), np.zeros(1000)
        tr.add_pulses(got, truth, offsets, values)
        for c in truth:
            want[c+offsets[0]:c+offsets[-1]+1] += values
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-12)

    def test_pulse(self):
        offsets, values = tr.pulse(SETTINGS['waveform'])
        self.assertEqual((offsets[0], offsets[-1]), (-15, 40))
        self.assertEqual(values.min(), -60)
        self.assertEqual(offsets[values.argmin()], 0)
        self.assertGreater(values.max(), 15)

    def test_silent_second_holds_no_pulse_and_controls_share_spikes(self):
        offsets, _ = tr.pulse(SETTINGS['waveform'])
        for c in SETTINGS['conditions']:
            for seed in SETTINGS['seeds'][:3]:
                truth = tr.spikes(c, seed, offsets)
                if c['silence_start_s'] is None:
                    continue
                a = round(c['silence_start_s']*tr.FS)
                self.assertTrue(((truth+offsets[-1] < a) | (truth+offsets[0] >= a+tr.FS)).all())
                np.testing.assert_array_equal(truth, tr.spikes(tr.variants(c).get('no step', c), seed, offsets))

    def test_bad_settings_are_refused(self):
        import tempfile
        for key, value in [('noise_multiplier', None), ('silence_start_s', 4.5), ('noise_step_s', 5.), ('resistance', 'x')]:
            bad = json.loads(json.dumps(SETTINGS))
            bad['conditions'][0][key] = value
            with tempfile.NamedTemporaryFile('w', suffix='.json', delete_on_close=False) as f:
                json.dump(bad, f)
                f.flush()
                with self.assertRaises(ValueError):
                    tr.load_settings(f.name)


class Results(unittest.TestCase):
    def test_second_calculation_of_the_headline(self):
        got = independent.rates(json.loads((tr.OUT/'settings.json').read_text()), 'c1')
        self.assertAlmostEqual(got['silent_per_s'], rate('c1', 'silent'), delta=.05)
        self.assertAlmostEqual(got['recording_per_s'], rate('c1', 'recording'), delta=.02)
        self.assertAlmostEqual(got['noise_scale_uV'], RESULT['noise_scale_uV']['low|band-limited'], delta=.005)

    def test_verdicts(self):
        failed = [(p['condition'], p['prediction']) for p in RESULT['predictions'] if not p['holds']]
        self.assertEqual(failed, [('c1', 'five-second average stays within the budget'),
                                  ('c1', 'adaptive scale settles within 0.2 s in every recording')])
        self.assertEqual([c['id'] for c in SETTINGS['conditions'] if tr.exposed(c)], ['c1'])

    def test_checks(self):
        c = RESULT['checks']
        for key in ('stream_different', 'stream_late', 'causal_changed', 'nonfinite_samples', 'conservation_broken',
                    'matcher_disagreements', 'silent_signal_samples'):
            self.assertEqual(c[key], 0, key)
        self.assertGreater(c['peeking_changed'], 0)
        self.assertGreaterEqual(c['shortest_interval_samples'], 38)
        self.assertLess(max(t['relative_error'] for t in RESULT['tones']), tr.TONE_LIMIT)

    def test_trials_add_to_summary(self):
        total = {}
        for r in rows('trials.csv'):
            key = (r['condition'], r['variant'], r['input'], r['detector'], r['region'])
            v = np.array([int(r[k]) for k in ('true_detections', 'false_alarms', 'misses')])
            total[key] = total.get(key, 0)+v
        self.assertEqual(set(total), set(SUMMARY))
        for key, v in total.items():
            self.assertEqual(list(v), [int(SUMMARY[key][k]) for k in ('true_detections', 'false_alarms', 'misses')])
            if key[-1] == 'silent':
                self.assertEqual(SUMMARY[key]['recall'], '')


class Text(unittest.TestCase):
    def test_quoted_numbers(self):
        article = (ROOT/'article.md').read_text()
        readme = (ROOT/'README.md').read_text().split('## The earlier study')[0]
        sweep = {(float(r['multiplier']), r['detector']): r for r in rows('sweep.csv')}
        pred = {(p['condition'], p['prediction']): p for p in RESULT['predictions']}
        check = RESULT['checks']
        quoted = []

        def say(text, where=article):
            quoted.append(text)
            self.assertIn(text, where)
        silent, whole = f"{rate('c1', 'silent'):.2f}", f"{rate('c1', 'recording'):.2f}"
        say(f'**{silent} false alarms per second of silence and {whole} per second over the whole recording**', readme)
        say(f'at {silent} per second of silence')
        say(f'it was {whole} per second')
        for name, label in [('step raises silent false alarms', '+{:.2f}/s'), ('silent false alarms exceed the budget', '{:.2f}/s'),
                            ('five-second average stays within the budget', '{:.2f}/s')]:
            p = pred['c1', name]
            say(f"| {label.format(p['value'])} ({p['interval'][0]:.2f} to {p['interval'][1]:.2f}) |")
        say(f"c1 has {rate('c1', 'silent', variant='no step'):.2f} adaptive")
        say(f"silent rate is {rate('c1', 'silent', variant='silent later'):.2f}")
        say(f"average is still {rate('c1', 'recording', variant='silent later'):.2f}")
        for cid in ('c2', 'c3', 'c4', 'c5'):
            say(f"| {rate(cid, 'silent'):.2f} | {rate(cid, 'recording'):.2f} | {rate(cid, 'silent', 'fixed'):.2f} |")
        say(f"| — | {rate('c6', 'recording'):.2f} | — |")
        fixed6, adaptive6 = q('c6', 'recording', 'fixed'), q('c6', 'recording')
        say(f"misses {fixed6['misses']} of {int(fixed6['misses'])+int(fixed6['true_detections'])} spikes and the adaptive one {adaptive6['misses']}")
        say(f"reports {rate('c6', 'recording', 'frozen'):.2f} false alarms")
        self.assertEqual({v['verdict'] for v in RESULT['rate_change'].values()}, {'right'})
        change = RESULT['rate_change']['adaptive']
        say(f"ratio of {change['true_ratio']:.3f}")
        say(f"by {change['apparent_ratio']:.3f} ({change['interval'][0]:.3f} to {change['interval'][1]:.3f})")
        for rule in ('fixed', 'adaptive'):
            r = q('c1', 'recording', rule)
            say(f"recall {float(r['recall']):.3f}")
            say(r['false_alarms'])
        first = q('c1', 'step, first 100 ms')
        say(f"reports {first['false_alarms']} in 64")
        say(f"reports {rate('c1', 'step, first 100 ms', 'fixed'):.0f} false alarms per second")
        recovery = [RESULT['conditions'][c]['given|band-limited']['detectors']['adaptive']['recovery'] for c in ('c1', 'c2', 'c3', 'c4')]
        say('The medians are {:.2f}, {:.2f}, {:.2f} and {:.2f} s'.format(*(r['median_s'] for r in recovery)))
        say(f"needed {recovery[0]['longest_s']:.2f} s")
        held = RESULT['conditions']['c1']['given|held']['detectors']['adaptive']
        say(f"all 64 settled within {held['recovery']['longest_s']:.2f} s")
        say(f"gives {rate('c1', 'silent', kind='held'):.2f} silent and {rate('c1', 'recording', kind='held'):.2f} average")
        for m in (1.5, 1.667):
            r = sweep[m, 'adaptive']
            for k in ('silent', 'recording'):
                say(f"{float(r[k+'_per_s']):.2f} ({float(r[k+'_low']):.2f} to {float(r[k+'_high']):.2f})")
        r = sweep[1.4, 'adaptive']
        say(f"{float(r['silent_per_s']):.2f} ({float(r['silent_low']):.2f} to {float(r['silent_high']):.2f})")
        decided = [m for (m, rule), r in sweep.items() if rule == 'adaptive'
                   and float(r['silent_low']) > 1 and float(r['recording_high']) <= 1]
        self.assertEqual(decided, [1.5])
        say(f"all {check['stream_compared']} comparisons")
        say(f"in {check['causal_comparisons']} comparisons")
        say(f"in {check['peeking_changed']} of {check['peeking_comparisons']}")
        say(f"{check['intervals_of_38_samples']} intervals were exactly {check['shortest_interval_samples']}")
        say(f"within {100*max(t['relative_error'] for t in RESULT['tones']):.3f}%")

    def test_noise_growth_at_the_detector(self):
        c = SETTINGS['conditions'][0]
        grown = tr.reference(c, 'band-limited').mean()/RESULT['noise_scale_uV']['low|band-limited']
        article = (ROOT/'article.md').read_text()
        self.assertIn(f"m′ is {grown:.2f} rather than {c['noise_multiplier']}", article)
        self.assertIn(f'about {4.25/grown:.2f} new-noise units', article)

    def test_recovery_counts_in_the_controls(self):
        article = (ROOT/'article.md').read_text()
        late = [RESULT['conditions']['c1'][f'{v}|band-limited']['detectors']['adaptive']['recovery']
                for v in ('silent later', 'given')]
        self.assertEqual([r['recordings']-r['within_limit'] for r in late], [2, 1])
        self.assertIn('two recordings of 64 took longer than 0.2 s', article)

    def test_links(self):
        for name in ('README.md', 'article.md', 'methods.md', 'transfer-design.md'):
            for link in re.findall(r'\]\(([^)#]+)', (ROOT/name).read_text()):
                if not link.startswith('https://'):
                    self.assertTrue((ROOT/link).exists(), (name, link))


class Page(unittest.TestCase):
    def test_embedded_data_are_the_study(self):
        import transfer_page
        text = (tr.OUT/'index.html').read_text()
        data = json.loads(text.split('const D=', 1)[1].split(',$=i=>', 1)[0])
        self.assertEqual(data, json.loads(json.dumps(transfer_page.data())))
        for key, cell in data['cells'].items():
            cid, variant = key.split('|')
            for rule, v in cell['rules'].items():
                for region, counts in v['counts'].items():
                    self.assertEqual(list(np.sum(counts, 0)), [int(q(cid, region, rule, variant)[k])
                                     for k in ('true_detections', 'false_alarms', 'misses')])


if __name__ == '__main__':
    unittest.main()
