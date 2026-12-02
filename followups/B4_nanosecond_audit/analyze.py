"""ATLAS v0.6 B4 profile audit. Run: python analyze.py DATA_DIRECTORY OUTPUT_DIRECTORY.
Requires numpy, matplotlib. Pickled legacy arrays loaded only after published MD5 match."""
import sys, hashlib, csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
root=Path(sys.argv[1]); out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
specs=[('8us_1254-1510mhz_burst_profile.npz',8,256,'c865cee4208db33f7904d206190d395f'),('1us_1302-1478mhz_burst_profile.npy',1,176,'53d86533729edfa2f5d55b0d04746d6a'),('31.25ns_1398-1414mhz_burst_profile.npy',.03125,16,'e5060da8a781784be57d91ba57a920c7')]
rows=[]; profiles=[]; native=[]
for suffix,dt,bw,md5 in specs:
 p=root/('frb20200120e_b4_'+suffix); assert hashlib.md5(p.read_bytes()).hexdigest()==md5,p
 a=np.load(p,allow_pickle=True,encoding='latin1'); x=np.asarray(a[a.files[1]] if isinstance(a,np.lib.npyio.NpzFile) else a[0],float)
 # Align on maximum within central +/- 150 us of each published profile. Not a timing comparison.
 t=(np.arange(len(x))-len(x)//2)*dt; eligible=np.flatnonzero(abs(t)<=150); peak=eligible[np.argmax(x[eligible])]; t=t-t[peak]; native.append((dt,bw,t,x))
 # fixed on +/-100 us, background |t|>=200 us; bins fully within each region.
 for target in [d for d in [.03125,1,8,64] if d>=dt]:
  k=round(target/dt)
  for offset in range(k):
   n=(len(x)-offset)//k; v=x[offset:offset+n*k].reshape(-1,k); tt=t[offset:offset+n*k].reshape(-1,k); y=v.mean(1); tc=tt.mean(1)
   on=(tt[:,0]>=-100)&(tt[:,-1]<100); off=(tt[:,-1]<-200)|(tt[:,0]>=200)
   if on.sum()==0 or off.sum()<4:continue
   m=y[off].mean(); s=y[off].std(ddof=1); z=(y-m)/s
   # Fine-scale within-bin variance, descriptive; includes noise and amplitude-dependent noise.
   rv=((v-y[:,None])**2).mean(1); diff=rv[on].mean()-rv[off].mean()
   rows.append(dict(native_us=dt,bandwidth_MHz=bw,target_us=target,offset=offset,on_bins=int(on.sum()),off_bins=int(off.sum()),on_peak_z=z[on].max(),off_peak_z=z[off].max(),on_mean_z=z[on].mean(),within_bin_variance_excess=diff))
   if offset==0:profiles.append((dt,bw,target,tc,z))
def write(name,items):
 with (out/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
write('trials.csv',rows); summary=[]
for dt,bw,_,_ in native:
 for target in sorted({r['target_us'] for r in rows if r['native_us']==dt}):
  rr=[r for r in rows if r['native_us']==dt and r['target_us']==target]; summary.append(dict(native_us=dt,bandwidth_MHz=bw,target_us=target,phases=len(rr),median_on_peak_z=np.median([r['on_peak_z'] for r in rr]),median_off_peak_z=np.median([r['off_peak_z'] for r in rr]),on_peak_exceeds_all_off=sum(r['on_peak_z']>r['off_peak_z'] for r in rr),median_on_mean_z=np.median([r['on_mean_z'] for r in rr]),median_within_bin_variance_excess=np.median([r['within_bin_variance_excess'] for r in rr])))
write('summary.csv',summary)
for dt,bw,_,_ in native:
 fig,ax=plt.subplots(figsize=(9,4));
 for d,b,target,t,z in profiles:
  if d==dt and target<=8:
   m=abs(t)<=150; ax.plot(t[m],z[m],label=f'{target:g} us',alpha=.7 if target==dt else 1,lw=.7 if target==dt else 1.5)
 ax.set(title=f'B4 — {bw} MHz band, native {dt:g} us',xlabel='Time relative to local peak (us)',ylabel='Background-standardized intensity');ax.legend();fig.tight_layout();fig.savefig(out/f'profile_{dt:g}us.png',dpi=150);plt.close(fig)
