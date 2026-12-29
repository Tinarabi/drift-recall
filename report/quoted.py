"""Recompute the numbers in the documents. No simulation results are written."""
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import transfer as tr

SUMMARY = 'transfer/summary.csv'
RESULT = 'transfer/results.json'
SWEEP = 'transfer/sweep.csv'
OLD = 'silence/summary.csv'
CHECK = 'report/data/16-routes.csv'


def rows(path):
    with (ROOT/path).open() as stream:
        return list(csv.DictReader(stream))


def add(key, value, what, file=SUMMARY, fmt='.2f'):
    if key in numbers:
        raise KeyError(key)
    numbers[key] = dict(value=value, text=format(value, fmt), what=what, file=file)


numbers = {}
result = json.loads((ROOT/RESULT).read_text())
settings = tr.load_settings()
c1 = settings['conditions'][0]
n = result['recordings']
for r in rows(OLD):
    if (r['scenario'], r['silence'], r['calibration'], r['detector']) == ('louder at 2.55 s','middle','low','adaptive'):
        if r['window'] in ('silent second 3','recording'):
            add('earlier '+r['window'], float(r['false_alarms_per_s']), 'earlier adaptive false alarms/s', OLD)

for r in rows(SUMMARY):
    cid, rule, region = r['condition'], r['detector'], r['region']
    if cid == 'r1' or region not in ('silent','recording','step, first 100 ms'):
        continue
    if cid != 'c1' and (r['input'] != 'band-limited' or r['variant'] != 'given' or
                        (rule != 'adaptive' and region != 'silent' and cid != 'c6')):
        continue
    if region.startswith('step') and cid != 'c1':
        continue
    if (r['input']=='held' or r['variant']!='given') and (rule!='adaptive' or region.startswith('step')):
        continue
    key=' '.join((cid,r['variant'],r['input'],rule,region))
    rate=float(r['false_alarms_per_s'])
    add(key,rate,'false alarms/s')
    if cid=='c1' and rule=='adaptive' and r['input']=='band-limited':
        for k in ('fa_low','fa_high'):
            add(key+' '+k,float(r[k]),'false alarms/s, 95% limit')
    if cid=='c1' and r['variant']=='given' and r['input']=='band-limited':
        add(key+' count',int(r['false_alarms']),'false alarms',fmt='d')
        if region=='recording':
            for k in ('recall','recall_low','recall_high'):
                add(key+' '+k,float(r[k]),'fraction of spikes found or 95% limit',fmt='.3f')
            add(key+' percent',100*float(r['recall']),'percent of spikes found',fmt='.1f')
        if region.startswith('step') and rule=='fixed':
            add('first fixed',rate,'false alarms/s in first 100 ms',fmt='.0f')
            add('rough burst',rate*(tr.BLOCK/tr.FS-c1['noise_step_s']%(tr.BLOCK/tr.FS)),
                'approximate alarms before the next update',fmt='.0f')
    if cid in ('c1','c6') and region=='recording' and r['variant']=='given' and r['input']=='band-limited':
        add(key+' misses',int(r['misses']),'missed spikes',fmt='d')
        add(key+' truth',int(r['true_detections'])+int(r['misses']),'true spikes',fmt='d')
        add(key+' hits',int(r['true_detections']),'true detections',fmt='d')

silent=numbers['c1 given band-limited adaptive silent count']['value']
whole=numbers['c1 given band-limited adaptive recording count']['value']
add('outside',whole-silent,'false alarms outside silence',fmt='d')
add('floor',silent/(n*tr.SPAN),'minimum possible five-second average from silent counts alone')
add('exposure',n*tr.SPAN,'total recording seconds',fmt='.0f')
add('step exposure',n/10,'combined first 100 ms in seconds',fmt='.1f')
p=result['predictions'][0]
for k,v in zip(('mean','low','high'),[p['value'],*p['interval']]):
    add('paired '+k,v,'c1 minus no step in silence, false alarms/s, paired over seeds',RESULT)
for r in rows(SWEEP):
    if r['detector']=='adaptive' and float(r['multiplier']) in (1.4,1.5,1.667):
        for k in ('silent','recording'):
            for col in ('per_s','low','high'):
                field=k+'_'+col
                add('sweep '+r['multiplier']+' '+field,float(r[field]),'adaptive false alarms/s or 95% limit',SWEEP)
for cid in ('c1','c2','c3','c4'):
    for variant,block in result['conditions'][cid].items():
        rec=block['detectors']['adaptive'].get('recovery')
        if rec:
            for k in ('median_s','longest_s','within_limit'):
                add(' '.join((cid,variant,k)),rec[k],'recovery time in s or recordings within limit',RESULT,
                    'd' if k=='within_limit' else '.2f')
change=result['rate_change']['adaptive']
for k,v in zip(('true','apparent','low','high'),[change['true_ratio'],change['apparent_ratio'],*change['interval']]):
    add('rate '+k,v,'r1 after/before rate ratio or 95% limit',RESULT,'.3f')
for k,v in result['checks'].items():
    add('checks '+k,v,'check count or shortest separation in samples, see transfer.py',RESULT,'d')
add('tones',100*max(t['relative_error'] for t in result['tones']),'maximum relative complex gain error, percent',RESULT,'.3f')
add('trial rows',len(rows('transfer/trials.csv')),'trial table length','transfer/trials.csv','d')
growth=float(tr.reference(c1,'band-limited').mean()/result['noise_scale_uV']['low|band-limited'])
add('noise growth',growth,'post-step reference averaged over blocks / starting scale via transfer.reference',RESULT)
add('new units',result['threshold']/growth,'nominal old trigger in units of new noise',RESULT)
check=[r for r in rows(CHECK) if r['region']=='silent']
add('same',sum(r['saved']==r['second'] for r in check),'records with matching silent counts',CHECK,'d')
for i,r in enumerate(check,1):
    if r['saved']!=r['second']:
        for k in ('saved','second'):
            add(f'route {i} {k}',int(r[k]),'silent count for a differing seed',CHECK,'d')
for r in rows('figures/timecourse.csv'):
    if r['start_s'] in ('1.7','1.8','1.9'):
        add('block '+r['start_s'],float(r['adaptive_false_alarms_per_s']),'adaptive alarms/s by block','figures/timecourse.csv')

per=rows('report/data/08-records.csv')
whole_counts=[int(r['all_five_seconds']) for r in per]
add('records over',sum(v>5 for v in whole_counts),'c1 recordings with more than five false alarms in five seconds','report/data/08-records.csv','d')
add('record fewest',min(whole_counts),'fewest false alarms in one c1 recording','report/data/08-records.csv','d')
add('record most',max(whole_counts),'most false alarms in one c1 recording','report/data/08-records.csv','d')

# Inputs, design counts, derived timing boundaries and plotting windows only.
fixed = '0.67448975 13 14 24 17 0 1 2 3 4 5 6 8 9 10 11 15 16 25 27 31 32 33 38 40 60 64 95 96 100 300 600 1000 3000 6000 10000 0.01 0.05 0.08 0.1 0.2 0.3 0.5 0.6 0.6745 1.3 1.30 1.35 1.4 1.5 1.66 1.667 1.86 1.7 1.72 1.8 1.80 1.82 1.9 2.22 2.3 2.30 2.36 2.55 2.7 4.25'.split()
body=json.dumps(dict(note='Numbers for the publication documents. Settings are design inputs and counts.',
                     settings=fixed,numbers=numbers),ensure_ascii=False,indent=2)+'\n'
path=HERE/'numbers.json'
if '--check' in sys.argv:
    if path.read_text()!=body:
        raise SystemExit('report/numbers.json differs from its sources')
else:
    path.write_text(body)
print(len(numbers),'numbers')
