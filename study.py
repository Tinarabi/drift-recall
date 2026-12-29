"""Generate and freeze predictions before scoring the drift benchmark."""
import csv
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from drift import FS, SEEDS, CASES, calibration, scene, train, resistance, detect, score, match, circuit
from exchange import save, PRED, METRICS, static, check_rc

RULES=['fixed','adaptive']
COLORS=['#145e8d','#bb481c']


def freeze(level):
    rows=[]
    for case in CASES:
        for seed in SEEDS:
            y=scene(case,seed)
            for rule in RULES:
                picks=detect(y,level,rule=='adaptive')
                rows.extend((f'{case}-{seed}',rule,t) for t in picks)
    save(Path('picks.csv'),PRED,rows)


def window(times,s):
    return [t for t in times if s<=t<s+1]


def evaluate():
    picks={(f'{c}-{k}',r):[] for c in CASES for k in SEEDS for r in RULES}
    with open('picks.csv') as stream:
        for row in csv.DictReader(stream):
            picks[row['trial_id'],row['detector']].append(float(row['time_s']))
    labels=[]
    scores=[]
    summaries=[]
    for case in CASES:
        truth=train(case)[1]
        labels.extend((case,i,t) for i,t in enumerate(truth))
        for rule in RULES:
            for s in range(5):
                refs=window(truth,s)
                counts=[]
                for seed in SEEDS:
                    trial=f'{case}-{seed}'
                    pred=window(picks[trial,rule],s)
                    err=match(pred,refs)
                    bias=1000*np.mean(err) if err else ''
                    scores.append([trial,rule,*score(pred,refs,1),s,len(pred),len(refs),bias])
                    counts.append([len(pred),len(pred)-len(err)])
                mean,fp=np.mean(counts,axis=0)
                se=np.std(counts,axis=0,ddof=1)[0]/np.sqrt(len(counts))
                summaries.append([case,rule,s,len(refs),mean,se,fp,(mean-fp)/len(refs) if refs else ''])
    save(Path('truth.csv'),'scenario,event_id,time_s',labels)
    save(Path('windows.csv'),METRICS+',start_s,apparent_hz,true_hz,bias_ms',scores)
    save(Path('summary.csv'),'case,detector,start_s,true_hz,apparent_hz,se_hz,fp_per_s,recall',summaries)
    return summaries,picks


def draw(case,summary,picks):
    t=train(case)[1]
    fig,axes=plt.subplots(3,1,figsize=(8,5.2),sharex=True,height_ratios=[1,1.3,2])
    fig.subplots_adjust(left=.14,right=.96,bottom=.12,top=.89,hspace=.22)
    a,b,c=axes
    a.set_title('Simulated recording   /   '+case,loc='left',size=15)
    a.plot(np.arange(5*FS)/FS,resistance(case)/1000,color='#434951')
    a.set(ylabel='R (kΩ)',ylim=(0,650))
    b.eventplot([t]+[picks[f'{case}-860',r] for r in RULES],lineoffsets=[2,1,0],
                colors=['#343a42',*COLORS],linelengths=.7)
    b.set_yticks([2,1,0],['Truth','Fixed','Adaptive'])
    b.set_ylim(-.5,2.5)
    c.stairs([len(window(t,s)) for s in range(5)],np.arange(6),baseline=None,
             color='#343a42',ls='--',label='Truth')
    for r,col,dx in zip(RULES,COLORS,[-.04,.04]):
        data=np.array([[row[4],row[5]] for row in summary if row[:2]==[case,r]])
        c.errorbar(np.arange(5)+.5+dx,data[:,0],yerr=data[:,1],color=col,
                   fmt='o',label=r.capitalize(),capsize=3)
    c.set(xlim=(0,5),ylim=(-2,55),ylabel='Rate (Hz)',xlabel='Time (s)')
    c.legend(ncol=3,loc='upper center',frameon=False)
    for ax in axes:
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='x',alpha=.16)
    fig.savefig(case+'.png',dpi=150)
    plt.close(fig)


def refinement():
    x=train('up')[0]
    coarse=circuit(x,resistance('up'))
    errors=[]
    for sub in (2,4):
        fine=circuit(np.repeat(x,sub),resistance('up',sub),FS*sub)[sub-1::sub]
        errors.append(float(max(abs(fine-coarse))))
        coarse=fine
    return errors


if __name__=='__main__':
    level=calibration()
    freeze(level)
    summary,picks=evaluate()
    replay={}
    for case in CASES:
        draw(case,summary,picks)
        y=scene(case,860)
        replay[case]=dict(signal=np.round(y.reshape(-1,5).min(1),1).tolist(),
                          r=np.round(resistance(case)[::25]/1000).astype(int).tolist(),
                          rates=[[row[4] for row in summary if row[:3]==[case,r,i]][0]
                                 for i in range(5) for r in RULES])
    Path('index.html').write_text(Path('view.in').read_text().replace('DATA',json.dumps(replay,separators=(",",":"))))
    out=dict(level_uV=level,refinement_uV=refinement(),static=static(),rc_error_ohm=check_rc(),
             simulation_seeds=list(SEEDS),calibration_seeds=list(range(800,808)))
    Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
