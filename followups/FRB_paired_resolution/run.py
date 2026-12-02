import numpy as np, pathlib, hashlib, csv, sys
base=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../files'); out=pathlib.Path(__file__).parent
md5s=['1cc793b9182a521d853f46c5f57b2236','8cdaf2db57ff377d81df0e5a00e382de','f976abf3294e66eb7b25d9a36d36f4cb','17c44ba528b8657c8e974e8bec509892','b77db2c1b73721ec04275b7cc0498330']
def medsig(x):
 m=np.median(x); return m,1.4826*np.median(abs(x-m))
def quant(w,p,dt):
 c=np.r_[0,np.cumsum(w)]; v=p*c[-1]; j=np.searchsorted(c,v,side='left')-1; return dt*(j+(v-c[j])/w[j])
def measure(t,y,dt):
 m,s=medsig(y[abs(t)>3000]); w=abs(t)<=512; q=np.maximum(y[w]-m-2*s,0); peak=max(y[w])-m; span=quant(q,.95,dt)-quant(q,.05,dt) if sum(q)>0 else np.nan
 return peak/s,span,span/dt,peak,m,s
rows=[]; profiles=[]; sources=[]
for b,md5 in enumerate(md5s,1):
 p=next(base.glob(f'frb20200120e_b{b}_8us_burst_data*.npy')); raw=p.read_bytes(); assert hashlib.md5(raw).hexdigest()==md5,'Unverified object array: refuse pickle loading'
 a=np.load(p,allow_pickle=True,encoding='latin1'); x,mask,extent,dt,_,_,_,chanmask=a; dt*=1e6; x=np.where(mask|chanmask[:,None],np.nan,x.astype(float)); t=extent[0]+(np.arange(x.shape[1])+.5)*dt; off=abs(t)>3000
 # Channel standardization from off-pulse samples only; discard channels with too little coverage.
 valid=(np.isfinite(x[:,off]).sum(1)>=off.sum()*.9)&(np.isfinite(x).sum(1)>=x.shape[1]*.9)
 x=x[valid]; x=(x-np.nanmean(x[:,off],axis=1)[:,None])/np.nanstd(x[:,off],axis=1)[:,None]; y=np.nanmean(x,axis=0); assert np.isfinite(y).all(); native=measure(t,y,dt)
 z=y-native[4]; w=abs(t)<=512
 sources.append([b,p.name,md5,hashlib.sha256(raw).hexdigest(),len(x),dt])
 # Independent channel subsets, original time series.
 even=np.nanmean(x[::2],axis=0); odd=np.nanmean(x[1::2],axis=0); split=np.corrcoef(even[w],odd[w])[0,1]
 for k in (1,2,4,8):
  for shift in range(k):
   n=(len(y)-shift)//k*k; ix=slice(shift,shift+n); tt=t[ix].reshape(-1,k).mean(1); yy=y[ix].reshape(-1,k).mean(1); sn,span,ns,peak,m,s=measure(tt,yy,dt*k)
   rec=np.full(len(y),np.nan); rec[ix]=np.repeat(yy-m,k); common=w&np.isfinite(rec); corr=np.corrcoef(z[common],rec[common])[0,1]; rows.append([b,k,shift,dt*k,sn,span,ns,int(sn>=5 and ns>=4),int(sn>=5 and ns>=6),peak/native[3],corr,split])
   if k in (1,8) and shift==0:
    profiles.extend([[b,k,ti,yi-m] for ti,yi in zip(tt[abs(tt)<=512],yy[abs(tt)<=512])])
def write(name,h,r):
 with (out/name).open('w',newline='') as f: wr=csv.writer(f); wr.writerow(h); wr.writerows(r)
write('trials.csv',['burst','factor','offset','dt_us','peak_snr','span_us','span_samples','eligible4','eligible6','peak_retention','native_corr','split_corr_native'],rows)
write('profiles.csv',['burst','factor','time_us','intensity_normalized'],profiles)
write('inputs.csv',['burst','file','md5','sha256','channels','dt_us'],sources)
print('b native snr span samples eligible4; coarse eligible4 count of 8, snr median, peak median, corr median')
for b in range(1,6):
 a=np.array([r for r in rows if r[0]==b]); n=a[a[:,1]==1][0]; c=a[a[:,1]==8]; print(b,n[4:9], c[:,7].sum(),np.median(c[:,4]),np.median(c[:,9]),np.median(c[:,10]),n[-1])
for k in (1,2,4,8):
 a=np.array([r for r in rows if r[1]==k]); print('factor',k,'pass4',a[:,7].sum(),len(a),'pass6',a[:,8].sum(),'detect',sum(a[:,4]>=5),'peak',np.median(a[:,9]),'corr',np.median(a[:,10]))
