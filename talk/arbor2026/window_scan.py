import sys, numpy as np, pandas as pd
from scipy.signal import butter, sosfiltfilt
import glob
files=sorted(glob.glob('../../overnight_6subject_pelthupdate_030526/overnight_6subject_pelthupdate_030526/*/*/Sync_*/*.csv.gz'))
order=['09-17-2024','09-18-2024','09-19-2024','09-20-2024','12-18-2025','12-19-2025','12-25-2025','12-26-2025','01-03-2026','12-27-2025','01-14-2026','01-15-2026']
files=sorted(files,key=lambda f:[i for i,d in enumerate(order) if d in f][0])
labels=[f'S{s}N{n}' for s in range(1,7) for n in (1,2)]
SESSION_META=[{'label':l,'csv':f} for l,f in zip(labels,files)]
fs=100
def bp(x,lo,hi): return sosfiltfilt(butter(3,[lo,hi],btype='band',fs=fs,output='sos'),x)
def maxlagcorr(a,b,maxlag):
    best=0
    for L in range(-maxlag,maxlag+1,5):
        if L>=0: r=np.corrcoef(a[L:],b[:len(b)-L])[0,1]
        else: r=np.corrcoef(a[:L],b[-L:])[0,1]
        if abs(r)>abs(best): best=r
    return best
out=[]
for i in range(12):
    m=SESSION_META[i]
    df=pd.read_csv(m['csv'],compression='gzip',usecols=['CH','CLE','CRE','Flow','ECG','aX','aY','aZ'],dtype=np.float32)
    acc=np.sqrt(df.aX**2+df.aY**2+df.aZ**2).to_numpy()
    fl=bp(df.Flow.to_numpy(),0.1,0.5); ecg=bp(df.ECG.to_numpy(),5,30)
    W=20*fs
    for ch in ['CH','CLE','CRE']:
        x=df[ch].to_numpy().astype(float)
        xr=bp(x,0.1,0.5); xc=bp(x,0.7,3)
        # ECG envelope-ish heartbeat proxy: lowpass of |ecg| band 0.7-3
        ec=bp(np.abs(ecg),0.7,3)
        for s in range(3600*fs, len(x)-W, 60*fs):  # skip first hour, every minute
            if np.ptp(acc[s:s+W])>0.05*np.median(acc[s:s+W])+1e-9 and np.std(np.diff(acc[s:s+W]))>0.01: continue
            rr=maxlagcorr(xr[s:s+W],fl[s:s+W],150); rc=maxlagcorr(xc[s:s+W],ec[s:s+W],40)
            out.append((m['label'],ch,s/fs/3600,rr,rc))
    print(m['label'],flush=True)
o=pd.DataFrame(out,columns=['sess','ch','t_hr','r_resp','r_card'])
o.to_csv('/tmp/claude-1000/s/221950477716/scratchpad/scan.csv',index=False)
o['score']=np.minimum(o.r_resp.abs(),o.r_card.abs())
print(o.groupby('ch')[['r_resp','r_card']].apply(lambda d:d.abs().median()))
print(o.sort_values('score',ascending=False).head(15))
