"""ATLAS exploratory audit. Run: python atlas_audit.py --data DATA --out results.json
No network; exact-hash, restricted FRB legacy loader; no claims of extraterrestrial technology.
"""
import argparse, csv, hashlib, io, json, re, zipfile, pickle
from pathlib import Path
import numpy as np
from scipy import signal

def member(root, archive, suffix):
    p=next(iter(root.rglob(archive)))
    with zipfile.ZipFile(p) as z:
        names=[n for n in z.namelist() if n.endswith(suffix) and not n.startswith('__MACOSX/')]
        if len(names)!=1: raise ValueError(names)
        return z.read(names[0])

def corr(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return float(np.corrcoef(a,b)[0,1])

def phase_profile(t,y,period,bins=32):
    j=np.floor(np.mod(t/period,1)*bins).astype(int).clip(0,bins-1)
    return np.bincount(j,weights=y,minlength=bins)/np.maximum(1,np.bincount(j,minlength=bins))

def sat(root):
    p=next(root.rglob('*intelsat*.sigmf-data')); m=json.loads(next(root.rglob('*intelsat*.sigmf-meta')).read_text())['global']; x=np.fromfile(p,dtype='<c8'); fs=m['core:sample_rate']; assert m['core:datatype']=='cf32_le' and hashlib.sha512(p.read_bytes()).hexdigest()==m['core:sha512']; assert np.isfinite(x).all()
    y=np.abs(x[:len(x)//50*50].reshape(-1,50))**2; y=y.mean(1); t=(np.arange(len(y))+.5)*50/fs
    results=[]
    for a,b,c in [(0,180,360),(600,900,1190)]:
        tr=(t>=a)&(t<b); te=(t>=b)&(t<c); f,ps=signal.periodogram(y[tr],fs=10,nfft=131072); mask=(f>=.1)&(f<=.4); period=1/f[mask][np.argmax(ps[mask])]; profile=phase_profile(t[tr],y[tr],period); test_profile=phase_profile(t[te],y[te],period); j=np.floor(np.mod(t[te]/period,1)*32).astype(int).clip(0,31)
        results.append(dict(period_s=float(period),profile_r=corr(profile,test_profile),prediction_r=corr(profile[j],y[te]),train=[a,b],test=[b,c]))
    return dict(samples=int(len(x)),duration_s=len(x)/fs,sha512_ok=True,results=results)

def pulsar(root):
    p=next(root.rglob('*B0329+54.npy.txt')); x=np.load(p,allow_pickle=False)[:,0].astype(float); # normalize per subintegration/channel, all-phase std
    std=x.std(-1,keepdims=True); keep=np.all(np.isfinite(x),axis=(0,2))&np.all(std[:,:,0]>0,axis=0); z=(x[:,keep]-x[:,keep].mean(-1,keepdims=True))/std[:,keep]; a=z[:6].mean((0,1)); b=z[6:].mean((0,1)); return dict(shape=list(x.shape),channels=int(keep.sum()),r_1024=corr(a,b),r_32=corr(a.reshape(32,32).mean(1),b.reshape(32,32).mean(1)))

# Only the exact published FRB object files are accepted; never unpickle arbitrary inputs.
FRB_MD5=['1cc793b9182a521d853f46c5f57b2236','8cdaf2db57ff377d81df0e5a00e382de','f976abf3294e66eb7b25d9a36d36f4cb','17c44ba528b8657c8e974e8bec509892','b77db2c1b73721ec04275b7cc0498330','4f50c800227983aa999812f865ef97ff','cec0db58fb137f3522560223dc41edd6','88d2b9b35ef57a0fe53278cd2576d53c','721a896fcc40c7461caa7ea895fdaf7a']
class ArrayOnly(pickle.Unpickler):
    def find_class(self,module,name):
        if module in ('numpy.core.multiarray','numpy._core.multiarray') and name in ('_reconstruct','scalar'):
            from numpy._core import multiarray
            return getattr(multiarray,name)
        if module=='numpy' and name in ('ndarray','dtype'): return getattr(np,name)
        raise pickle.UnpicklingError('Forbidden global')
def frb(root):
    out=[]; bands=[(1254,1300),(1300,1350),(1350,1400),(1400,1450),(1450,1510)]
    for i in range(1,10):
        p=next(root.glob(f'frb20200120e_b{i}_*burst_data*')); assert hashlib.md5(p.read_bytes()).hexdigest()==FRB_MD5[i-1]
        if i<=5:
            with p.open('rb') as f0:
                assert np.lib.format.read_magic(f0)==(1,0)
                np.lib.format.read_array_header_1_0(f0); z=ArrayOnly(f0,encoding='latin1').load()
            x=z[0].T.astype(float); mask=z[1].T; x[mask]=np.nan; ext=z[2]; t=np.linspace(ext[0],ext[1],x.shape[0],endpoint=False)/1000+z[3]*500; f=np.linspace(ext[2],ext[3],x.shape[1],endpoint=False)+(ext[3]-ext[2])/x.shape[1]/2; good=~z[7]
        else:
            with np.load(p,allow_pickle=False) as z: x=z['dynspec'].astype(float); t=z['time_ms']; f=z['freq']; good=np.ones(x.shape[1],bool)
        on=np.abs(t)<=.256; off=np.abs(t)>=2; sd=np.nanstd(x[off],0); good=good&(sd>0)&np.isfinite(x[on]).all(0)&np.isfinite(x[off]).all(0); spec=((np.nanmean(x[on],0)-np.nanmean(x[off],0))/np.where(good,sd,1)); vals=[float(spec[good&(f>=lo)&(f<hi)].mean()) for lo,hi in bands]; out.append(dict(file=p.name,n=int(x.size),valid_channels=int(good.sum()),bands=vals,dominant_band=list(bands[np.argmax(vals)])))
    return out

def gleam(root):
    t,y=np.loadtxt(io.BytesIO(member(root,'GLEAM-X_Periodic_Transient-main.zip','/burst_periodicity/periodogram_input.txt'))).T
    order=np.argsort(t); t,y=t[order],y[order]; keep=np.isfinite(t)&np.isfinite(y); t,y=t[keep],y[keep]; t=t-t[0]; period=1091.169
    # Separate contiguous runs at gaps > 60 s. Train/test chronology split at run boundary.
    edges=np.r_[0,np.flatnonzero(np.diff(t)>60)+1,len(t)]; blocks=[np.arange(a,b) for a,b in zip(edges[:-1],edges[1:]) if b-a>=32]; cut=len(blocks)//2
    # remove block median; fit 32-bin reference template on first half only
    y=y.copy()
    for j in blocks: y[j]-=np.median(y[j])
    tr=np.concatenate(blocks[:cut]); te=np.concatenate(blocks[cut:]); prof=phase_profile(t[tr],y[tr],period); other=phase_profile(t[te],y[te],period); idx=np.floor(np.mod(t/period,1)*32).astype(int).clip(0,31); res=y-prof[idx]
    # Exploratory fixed grid of secondary periods, excludes neighborhoods of primary harmonics.
    f=np.linspace(1/500,1/20,1200); f=f[np.abs(f*period-np.rint(f*period))>.05]
    def powers(ii):
        vals=[]
        for k in ii:
            if np.std(res[k])<=0: continue
            r=(res[k]-res[k].mean())/res[k].std(); tt=t[k]-t[k][0]; vals.append(signal.lombscargle(tt,r,2*np.pi*f,normalize=True,precenter=False))
        return np.mean(vals,axis=0)
    a,b=powers(blocks[:cut]),powers(blocks[cut:]); i=int(np.argmax(a)); rank=int((b>=b[i]).sum()); return dict(samples=len(t),blocks=len(blocks),train_blocks=cut,test_blocks=len(blocks)-cut,primary_profile_r=corr(prof,other),secondary_train_period_s=float(1/f[i]),test_rank=rank,grid_size=len(f),test_best_period_s=float(1/f[np.argmax(b)]),train_power=float(a[i]),test_power=float(b[i]))

def gpm(root):
    raw=member(root,'GPMTransient-main.zip','/MKT_1342378934_I_dynamic_spectrum_dedispersed.csv'); x=np.loadtxt(io.BytesIO(raw)); # published plotting script: rows freq, columns time
    # The published figures specify pulse intervals 100-350 s and 1400-1500 s.
    y=[]; fs=.5; t=np.arange(x.shape[1])/fs
    for a,b in [(100,350),(1400,1500)]:
        sel=(t>=a)&(t<b); xx=x[:,sel]; # require finite coverage at all samples
        good=np.isfinite(xx).all(1)&(np.nanstd(xx,axis=1)>0); q=xx[good]; q=q-q.mean(1,keepdims=True); q=q/np.std(q,axis=1,keepdims=True); lo,hi=np.array_split(q,2); s1=signal.detrend(lo.mean(0)); s2=signal.detrend(hi.mean(0)); f=np.linspace(.01,.24,461); w=np.hanning(len(s1)); ph=np.exp(-2j*np.pi*f[:,None]*t[sel]); a1=ph@(s1*w); a2=ph@(s2*w); cross=np.real(a1*np.conj(a2)); cross=cross/np.maximum(np.sqrt(np.sum(np.abs(a1)**2)*np.sum(np.abs(a2)**2)),1e-30); y.append((cross,int(good.sum()),int(sel.sum())))
    a,b=y; i=int(np.argmax(a[0])); return dict(shape=list(x.shape),dt_s=2,nyquist_hz=.25,train_period_s=float(1/f[i]),test_best_period_s=float(1/f[np.argmax(b[0])]),test_rank=int((b[0]>=b[0][i]).sum()),grid_size=len(f),channels=[a[1],b[1]],samples=[a[2],b[2]],test_cross=float(b[0][i]),train_cross=float(a[0][i]))

def askap(root):
    p=next(root.rglob('ASKAP_folded.zip')); profiles=[]; names=[]
    with zipfile.ZipFile(p) as z:
        for n in sorted(z.namelist()):
            if n.endswith('.npz'):
                a=np.load(io.BytesIO(z.read(n)),allow_pickle=False)['I']; profiles.append((a-a.mean())/a.std()); names.append(re.search(r'SB\d+',n).group())
    r=[corr(np.mean([v for j,v in enumerate(profiles) if j!=i],0),v) for i,v in enumerate(profiles)]
    # Chandra photon times, fixed published radio frequency, no re-barycentring.
    a=np.loadtxt(io.BytesIO(member(root,'Chandra.zip','/chandra_J1832_photons.txt'))); f0=.0003764718329934308
    ep=[]
    for k in np.unique(a[:,2]):
        t=a[a[:,2]==k,0]; z=np.mean(np.exp(2j*np.pi*(t-t.min())*f0)); ep.append(dict(obsid=int(k),photons=len(t),rayleigh_Z2_1=float(2*len(t)*abs(z)**2)))
    return dict(profiles=names,leave_one_out_r=r,median_r=float(np.median(r)),chandra=ep,radio_period_s=1/f0)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--data',type=Path,required=True); p.add_argument('--out',type=Path,default=Path('results.json')); a=p.parse_args(); r={}
    for fn in [sat,pulsar,frb,gleam,gpm,askap]:
        try: r[fn.__name__]=fn(a.data)
        except Exception as e: r[fn.__name__]={'error':f'{type(e).__name__}: {e}'}
    r['drake_example']={'n':1327,'perfect_completeness_upper95':1-.05**(1/1327),'c_0_1_upper95':(1-.05**(1/1327))/.1,'assumptions':'identical independent stars, zero confirmed detections, fixed signal class, illustrative completeness only'}
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)); print(json.dumps(r,indent=2))
if __name__=='__main__': main()
