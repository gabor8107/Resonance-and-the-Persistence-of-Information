import numpy as np, zipfile, io, xarray as xr, sys, csv, json
from pathlib import Path
z=zipfile.ZipFile(sys.argv[1] if len(sys.argv)>1 else '/mnt/data/files/GPMTransient-main.zip')
p='GPMTransient-main/MeerKAT_polarisation/'
with xr.open_dataset(io.BytesIO(z.read(p+'1658342033_sdp_l0_GPM1839-10_polcal_scan7.ms_StokesI-kata.nc')),engine='scipy') as d:
 f=d.freq.values.copy(); t=d.time.values.copy()-(59780*86400+19*3600+11*60+53)
Q,U=[np.loadtxt(z.open(p+f'MKT_1342378934_{k}_dynamic_spectrum_dedispersed.csv')) for k in 'QU']
cal=(t>=400)&(t<800); ctrl=(t>=800)&(t<1200); a=(t>=100)&(t<=350); b=(t>=1400)&(t<=1500)
good=(f>=590e6)&(f<=1015e6)&np.all(np.isfinite(Q)&np.isfinite(U),axis=1)
P=Q[good]+1j*U[good]; P-=np.median(P[:,cal].real,axis=1)[:,None]+1j*np.median(P[:,cal].imag,axis=1)[:,None]
f=f[good]; lam=(299792458/f)**2; N=len(f); rng=np.random.default_rng(20261202)
rms=np.arange(-999,1000,4); E=np.exp(-2j*rms[:,None]*(lam[None,:]-lam.mean())).astype(np.complex64); P=P.astype(np.complex64)
def spectrum(ids,ts):
 return np.mean(np.abs(E[:,ids]@P[np.ix_(ids,ts)]/len(ids))**2,axis=1)
def measure(s):
 return int(rms[s.argmax()]),float(s.max()/np.median(s))
A=np.flatnonzero(a); B=np.flatnonzero(b); C=np.flatnonzero(ctrl); full=np.arange(N)
ref,ratio=measure(spectrum(full,A)); test=measure(spectrum(full,B)); control=measure(spectrum(full,C))
print('baseline',N,len(A),len(B),len(C),ref,ratio,test,control,flush=True)
rows=[]; detail=[]
for mode in ['random','single_retained_band']:
 for loss in [0,.25,.5,.75,.9,.95]:
  n=round(N*(1-loss)); hits=[]; neg=[]; errors=[]; ratios=[]; bw=[]
  for j in range(100):
   if mode=='random': ids=np.sort(rng.choice(N,n,replace=False))
   else:
    start=rng.integers(0,N-n+1); ids=np.arange(start,start+n)
   start=rng.integers(0,len(C)-len(B)+1); ct=C[start:start+len(B)]
   peak,r=measure(spectrum(ids,B)); cp,cr=measure(spectrum(ids,ct)); hit=abs(peak-ref)<=10 and r>=5; false=abs(cp-ref)<=10 and cr>=5
   hits.append(hit); neg.append(false); errors.append(abs(peak-ref)); ratios.append(r); bw.append((f[ids[-1]]-f[ids[0]])/1e6)
   detail.append([mode,loss,j,n,peak,r,cp,cr,int(hit),int(false),bw[-1]])
  row=dict(mode=mode,loss=loss,n=n,recovery=sum(hits),control_matches=sum(neg),median_error=float(np.median(errors)),median_ratio=float(np.median(ratios)),median_bandwidth_MHz=float(np.median(bw)));rows.append(row);print(row,flush=True)
out=Path(sys.argv[2] if len(sys.argv)>2 else '/mnt/data/atlas_work');out.mkdir(exist_ok=True,parents=True)
for name, data, header in [('summary.csv',[list(x.values()) for x in rows],list(rows[0])),('trials.csv',detail,['mode','loss','trial','channels','peak_rm','peak_median_ratio','control_rm','control_ratio','recovered','control_match','bandwidth_MHz'])]:
 with open(out/name,'w',newline='') as h: w=csv.writer(h);w.writerow(header);w.writerows(data)
(out/'baseline.json').write_text(json.dumps(dict(channels=N,train_samples=len(A),test_samples=len(B),control_samples=len(C),train_rm=ref,train_ratio=ratio,test=test,control=control,grid_step=4,seed=20261202),indent=2))
