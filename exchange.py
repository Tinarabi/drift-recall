"""Static interoperability checks, separate from the drift trials."""
import csv
import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from drift import FS, detect, score

METRICS='trial_id,detector,tp,fp,fn,duration_s,recall,fp_per_s'
PRED='trial_id,detector,time_s'


def save(path,header,rows):
    with path.open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(header.split(','))
        writer.writerows(rows)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read(path,units):
    m=json.loads((path.parent/'manifest.json').read_text())
    if (m.get('schema_version')!=1 or m.get('input_class')!='simulated'
        or m.get('sha256',{}).get(path.name)!=digest(path)
        or any(m['units'].get(k)!=v for k,v in units.items())):
        raise ValueError('Invalid version, class, checksum or units')
    with path.open() as stream:
        if stream.readline().strip()!=','.join(units):
            raise ValueError('Bad header')
        a=np.loadtxt(stream,delimiter=',',ndmin=2,comments=None)
    if a.shape[1]!=len(units) or not np.isfinite(a).all() or not len(a):
        raise ValueError('Invalid values')
    return m['parameters'],a.T


def check_rc(folder='rc'):
    params,(f,r,i)=read(Path(folder)/'impedance.csv',
                        dict(frequency_hz='Hz',z_real_ohm='ohm',z_imag_ohm='ohm'))
    lo,hi=params['support_hz']
    if not (0<f[0]<=lo<=300 and f[-1]>=hi>=6000 and np.all(np.diff(f)>0)
            and np.all(r>0) and np.all(i<=0)):
        raise ValueError('Invalid support or sign')
    w=2j*np.pi*f
    z=r+1j*i
    reference=1e4+1/(1e-6+w*1e-9)
    np.testing.assert_allclose(z,reference,rtol=1e-12)
    return float(np.max(abs(z-reference)))


def static(folder='source'):
    root=Path(folder)
    par,(t,x)=read(root/'waveform.csv',dict(time_s='s',extracellular_v='V'))
    if (par['sampling_rate_hz']!=FS or par['duration_s']!=len(x)/FS
        or par['trial_id']!='0' or not np.allclose(t,np.arange(len(x))/FS,rtol=0,atol=1e-12)):
        raise ValueError('Unsupported sampling or trial')
    pred=detect(x*1e6,1.)
    out=Path('bundle')
    out.mkdir(exist_ok=True)
    save(out/'detections.csv',PRED,[(0,'fixed',p) for p in pred])
    # Load labels only after persistence. IDs are dimensionless.
    _,(trial,ids,truth)=read(root/'events.csv',dict(trial_id=None,event_id=None,time_s='s'))
    if ((trial!=0).any() or len(set(ids))!=len(ids) or (np.diff(truth)<=0).any()
        or min(truth)<0 or max(truth)>=len(x)/FS):
        raise ValueError('Invalid events')
    result=score(pred,truth,len(x)/FS)
    save(out/'metrics.csv',METRICS,[[0,'fixed',*result]])
    m=dict(schema_version=1,project='P086',revision='development',scenario_id='sealed',
           input_class='simulated',provenance='source waveform, unchanged',seed=None,
           units=dict(time_s='s',duration_s='s',recall='1',fp_per_s='Hz',tp='1',fp='1',fn='1'),
           parameters=dict(threshold_v=-1e-6,refractory_s=.0015,match_s=.001,
                           sampling_rate_hz=FS,matcher='chronological one-to-one inclusive'),
           filter='no added filtering',sha256={p.name:digest(p) for p in sorted(out.glob('*.csv'))})
    (out/'manifest.json').write_text(json.dumps(m,indent=2)+'\n', encoding='utf-8', newline='\n')
    return result


if __name__=='__main__':
    print('RC max error (ohm)',check_rc())
    print('static scoring',static())
