import csv
import json
import re
import subprocess
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).parent
REPORT = HERE/'report'


def rows(name):
    with (HERE/name).open() as stream:
        return list(csv.DictReader(stream))


class Report(unittest.TestCase):
    def test_numbers_follow_from_results(self):
        done = subprocess.run([sys.executable, 'report/quoted.py', '--check'], cwd=HERE, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)

    def test_headline_numbers_and_failure(self):
        saved = json.loads((REPORT/'numbers.json').read_text())['numbers']
        silent = saved['c1 given band-limited adaptive silent']['text']
        whole = saved['c1 given band-limited adaptive recording']['text']
        for name in ('README.md', 'article.md', 'report/report.md', 'report/summary.md'):
            text = (HERE/name).read_text()
            for part in (silent, whole, 'simulat'):
                self.assertIn(part, text, f'{name}: {part}')
            self.assertRegex(text.lower(), r'prediction[^.]*failed|failed[^.]*prediction', name)
            self.assertIn('exploratory', text.lower(), name)

    def test_every_recording_is_over_the_budget(self):
        data = rows('report/data/08-records.csv')
        self.assertEqual(len(data), 64)
        self.assertTrue(all(int(r['all_five_seconds']) > 5 for r in data))
        total = next(r for r in rows('transfer/summary.csv') if (r['condition'], r['variant'], r['input'], r['detector'], r['region'])
                     == ('c1', 'given', 'band-limited', 'adaptive', 'recording'))
        self.assertEqual(sum(int(r['all_five_seconds']) for r in data), int(total['false_alarms']))

    def test_trace_is_silent_and_every_mark_is_false(self):
        data = rows('report/data/04-trace.csv')
        c1 = json.loads((HERE/'transfer/settings.json').read_text())['conditions'][0]
        for r in data:
            self.assertTrue(c1['silence_start_s'] <= float(r['time_s']) < c1['silence_start_s']+1)
        self.assertGreater(sum(int(r['false_alarm']) for r in data), 0)

    def test_links_and_figures(self):
        for path in (HERE/'README.md', HERE/'article.md', HERE/'NOTES.md', *REPORT.glob('*.md'), *(REPORT/'data').glob('*.md')):
            for link in re.findall(r'\]\(([^)#]+)\)', path.read_text()):
                if not link.startswith('http'):
                    self.assertTrue((path.parent/link).exists(), f'{path.name}: {link}')

    def test_report_shows_figures_in_order(self):
        text = (REPORT/'report.md').read_text()
        shown = [int(n) for n in re.findall(r'!\[[^\]]*\]\(figures/(\d\d)-', text)]
        captions = [int(n) for n in re.findall(r'^\*Figure (\d+)\.', text, re.M)]
        self.assertEqual(shown, list(range(1, len(shown)+1)))
        self.assertEqual(captions, shown)

    def test_article_figures_share_a_table_or_drawing(self):
        shown = ''.join((HERE/name).read_text() for name in ('article.md', 'README.md', 'report/summary.md'))
        figures = list((REPORT/'figures').glob('a[0-9]*.svg'))
        self.assertGreaterEqual(len(figures), 6)
        for path in figures:
            number = path.stem[1:3]
            self.assertTrue(list((REPORT/'data').glob(number+'-*.csv')) or list((REPORT/'figures').glob(number+'-*.excalidraw')), path.name)
            self.assertIn(path.stem, shown)


if __name__ == '__main__':
    unittest.main()
