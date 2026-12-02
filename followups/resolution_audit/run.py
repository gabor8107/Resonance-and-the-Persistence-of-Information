import numpy as np, zipfile, pathlib, sys, csv, tempfile, hashlib
import xarray as xr
base=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../files'); out=pathlib.Path(__file__).parent
E=[]
def medsig(x):
 m=np.median(x); s=1.4826*np.median(abs(x-m)); return m,s

def add(label,id,t,y,off,dt):
 E.append(dict(label=label,id=str(id),t=np.asarray(t),y=np.asarray(y),off=[np.asarray(x) for x in off],dt=dt))
for b in range(6,10):
 p=base/f'frb20200120e_b{b}_64us_burst_data.npz'; z=np.load(p,allow_pickle=False); t=z['time_ms']*1e-3; x=z['dynspec'].astype(float); mask=abs(t)>.003; y=((x-x[mask].mean(0))/x[mask].std(0)).mean(1); w=abs(t)<=.000512
 add('FRB',b,t[w],y[w],[y[t<-.003],y[t>.003]],64e-6)
with zipfile.ZipFile(base/'GPMTransient-main.zip') as z:
 prefix='GPMTransient-main/MeerKAT_polarisation/'
 with tempfile.TemporaryDirectory() as td:
  p=pathlib.Path(td)/'i.nc'; p.write_bytes(z.read(prefix+'1658342033_sdp_l0_GPM1839-10_polcal_scan7.ms_StokesI-kata.nc'))
  with xr.open_dataset(p) as d: f=d.freq.values.copy(); t=d.time.values.copy()
 t=t-(59780*86400+19*3600+11*60+53); a=np.loadtxt(z.open(prefix+'MKT_1342378934_I_dynamic_spectrum_dedispersed.csv')); a=a[(f>=590e6)&(f<=1015e6)]; masks=[(t>=400)&(t<=1200),(t>=1550)&(t<=1750)]; off=masks[0]|masks[1]; a=a-np.nanmedian(a[:,off],axis=1)[:,None]; y=np.nanmean(a,axis=0); assert np.isfinite(y).all()
 for i,(l,r) in enumerate([(100,350),(1400,1500)],1):
  w=(t>=l)&(t<=r); add('GPM',i,t[w],y[w],[y[m] for m in masks],np.median(np.diff(t)))
with zipfile.ZipFile(base/'GLEAM-X_Periodic_Transient-main.zip') as z:
 a=np.loadtxt(z.open(next(p for p in z.namelist() if p.endswith('periodogram_input.txt'))))
for i,g in enumerate(np.split(a,np.where(np.diff(a[:,0])>60)[0]+1)):
 if len(g)<128 or not np.allclose(np.diff(g[:,0]),np.median(np.diff(g[:,0])),atol=.01): continue
 t,y=g.T; k=len(y)//5; off=[y[:k],y[-k:]]; m,s=medsig(np.concatenate(off)); j=k+np.argmax(y[k:-k]); w=abs(t-t[j])<=30
 if s<=0 or (y[j]-m)/s<8 or np.where(w)[0][0]<k or np.where(w)[0][-1]>=len(y)-k: continue
 add('GLEAM',i,t[w],y[w],off,np.median(np.diff(t)))
def rebin(x,k): return x[:len(x)//k*k].reshape(-1,k).mean(1)
def extract(e,k):
 y=rebin(e['y'],k); off=np.concatenate([rebin(v,k) for v in e['off']]); m,s=medsig(off); dt=e['dt']*k; snr=(max(y)-m)/s if s>0 else 0; w=np.maximum(y-m-2*s,0); edges=np.arange(len(y)+1)*dt; c=np.r_[0,np.cumsum(w)]; q=np.full(7,np.nan)
 if c[-1]>0:
  # interpolate only over positive bins, ensuring no jumps across empty bins
  for i,p in enumerate([.05,.10,.25,.5,.75,.9,.95]):
   v=p*c[-1]; j=np.searchsorted(c,v,side='left')-1; q[i]=edges[j]+dt*(v-c[j])/w[j]
 span=q[-1]-q[0]; feat=(q[1:-1]-q[0])/span if span>0 else np.full(5,np.nan)
 return dict(label=e['label'],id=e['id'],factor=k,snr=snr,span_s=span,span_samples=span/dt,feat=feat)
R=[extract(e,k) for e in E for k in (1,2,4)]
def eligible(r,lim): return r['snr']>=5 and r['span_samples']>=lim and np.isfinite(r['feat']).all()
labels=sorted(set(e['label'] for e in E))
def classify(r,lim,duration=False):
 if not eligible(r,lim): return 'REJECT'
 active=[label for label in labels if sum(a['factor']==1 and a['label']==label and eligible(a,lim) for a in R)>=2]
 if r['label'] not in active or len(active)<2: return 'NO_TRAIN'
 ds={}
 for label in active:
  train=[a for a in R if a['factor']==1 and a['label']==label and (a['label'],a['id'])!=(r['label'],r['id']) and eligible(a,lim)]
  if not train: return 'NO_TRAIN'
  if duration: ds[label]=abs(np.log10(r['span_s'])-np.median([np.log10(a['span_s']) for a in train]))
  else: ds[label]=np.linalg.norm(r['feat']-np.median([a['feat'] for a in train],axis=0))
 return min(ds,key=ds.get)
def write(name,head,rows):
 with (out/name).open('w',newline='') as f: w=csv.writer(f);w.writerow(head);w.writerows(rows)
write('events.csv',['source','event','factor','snr','span_s','span_samples','q10','q25','q50','q75','q90','shape_pred4','duration_pred4','shape_pred6'],[[r['label'],r['id'],r['factor'],r['snr'],r['span_s'],r['span_samples'],*r['feat'],classify(r,4),classify(r,4,True),classify(r,6)] for r in R])
S=[]
for lim in (4,6):
 for k in (1,2,4):
  for l in labels:
   a=[r for r in R if r['factor']==k and r['label']==l]; pred=[classify(r,lim) for r in a]; dur=[classify(r,lim,True) for r in a]; S.append([lim,k,l,len(a),sum(eligible(r,lim) for r in a),pred.count(l),sum(p not in (l,'REJECT','NO_TRAIN') for p in pred),pred.count('REJECT'),pred.count('NO_TRAIN'),dur.count(l)])
write('summary.csv',['min_samples','factor','source','total','eligible','shape_correct','shape_wrong','rejected','no_train','duration_correct'],S)
write('input_sha256.csv',['file','sha256'],[[p.name,hashlib.sha256(p.read_bytes()).hexdigest()] for p in sorted(base.glob('*')) if p.name in ('GPMTransient-main.zip','GLEAM-X_Periodic_Transient-main.zip') or p.name.endswith('64us_burst_data.npz')]); print(*S,sep='\n')
