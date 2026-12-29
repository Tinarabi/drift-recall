"""Simulated recording at 25 kHz. Voltages in µV unless reading a file."""
import numpy as np

FS=25000
SPAN=5
BLOCK=FS//10
CASES=['static','up','down','step']
SEEDS=range(860,872)


def circuit(x,r,fs=FS):
    """Output at end of each held input interval, initially uncharged."""
    x,r=np.asarray(x),np.asarray(r)
    if not np.isfinite(fs) or fs<=0:
        raise ValueError("Sampling rate must be finite and positive")
    if x.ndim!=1 or x.shape!=r.shape or not np.isfinite([x,r]).all() or np.any(r<=0):
        raise ValueError('Expected finite aligned samples and positive resistance')
    k=1/(1+r/1e7)
    a=np.exp(-1/(fs*1e-9*k*r))
    b=k*(1-a)*x
    y=np.empty_like(b)
    v=0
    for j,(decay,drive) in enumerate(zip(a,b)):
        v=decay*v+drive
        y[j]=v
    return y


def train(case):
    if case not in CASES:
        raise ValueError('Unknown scenario')
    t=np.concatenate([np.arange(FS//50,FS,FS//(40 if case=='step' and s>=2 else 20))+s*FS
                      for s in range(SPAN-1)])
    x=np.zeros(FS*SPAN)
    offsets=np.arange(-25,26)
    x[t[:,None]+offsets]=-60*np.exp(-.5*(offsets/4)**2)
    return x,t/FS


def resistance(case,sub=1):
    r=np.linspace(40000,600000,SPAN*FS*sub,endpoint=False)
    if case=='static':
        r[:]=40000
    if case=='down':
        r=r[::-1]
    return r


def scene(case,seed):
    rng=np.random.default_rng(seed)
    x,_=train(case)
    x+=rng.normal(0,9,size=x.shape)
    return circuit(x,resistance(case))+rng.normal(0,4,size=x.shape)


def spread(x):
    return np.median(abs(x-np.median(x)))/.67448975


def calibration():
    # Separate simulated quiet recordings at the starting resistance
    values=[]
    for seed in range(800,808):
        rng=np.random.default_rng(seed)
        y=circuit(rng.normal(0,9,FS),np.full(FS,40000))+rng.normal(0,4,FS)
        values.append(spread(y))
    return np.mean(values)*4.25


def detect(x,level,adaptive=False):
    """Commit a minimum only after the next sample arrives."""
    if not np.isfinite(x).all() or not np.isfinite(level) or level<=0:
        raise ValueError('Invalid trace or trigger')
    thresholds=np.full(len(x),level,dtype=float)
    if adaptive:
        for i in range(BLOCK,len(x),BLOCK):
            thresholds[i:i+BLOCK]=max(.01,4.25*spread(x[i-BLOCK:i]))
    return [float(j/FS) for j in pick(x,thresholds)]


def pick(x,thresholds):
    """Sample numbers of local minima at or below −threshold, 1.5 ms apart."""
    candidates=np.where((x[1:-1]<x[:-2]) & (x[1:-1]<=x[2:]) &
                        (x[1:-1]<=-thresholds[1:-1]))[0]+1
    picks=[]
    last=-FS
    for j in candidates:
        if j-last>=.0015*FS:
            picks.append(int(j))
            last=j
    return picks


def match(pred,truth):
    """One-to-one chronological matcher. Return signed errors in seconds."""
    refs=iter(sorted(truth))
    ref=next(refs,np.inf)
    errors=[]
    for p in sorted(pred):
        while p-ref>.001+1e-14:
            ref=next(refs,np.inf)
        if ref-p<=.001+1e-14:
            errors.append(p-ref)
            ref=next(refs,np.inf)
    return errors


def score(pred,truth,seconds):
    errors=match(pred,truth)
    tp=len(errors)
    fp=len(pred)-tp
    recall=tp/len(truth) if len(truth) else ''
    return [tp,fp,len(truth)-tp,seconds,recall,fp/seconds]
