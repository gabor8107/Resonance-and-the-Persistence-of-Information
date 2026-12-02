"""ATLAS v0.6 exploratory GW151226 audit; no origin inference."""
import argparse,csv,hashlib,json
from pathlib import Path
import h5py,numpy as np
from scipy.signal.windows import hann
from scipy.fft import rfft
GPS=1135136228; D=4096; LINE=147.8; EX=(112,134)
# Partial documented line catalogue and O1 injected pulsar frequency interval.
LINES=[120,128,136,144,152,160,168,176,180,144.4,144.9,145.4,147.3,147.8,148.3,150.7,153.1,153.6,154.1,156.5,152.64688]
def hashfile(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def flags(h,group,mask,names):
 v=h[group+'/'+mask][:]; assert len(v)==D
 return {k.decode():(v&(1<<i))!=0 for i,k in enumerate(h[group+'/'+names][:])}
def coh(a,b):
 return abs((a*b.conj()).sum(0))**2/((abs(a)**2).sum(0)*(abs(b)**2).sum(0))
def main(data,out,window_lengths=(16,32,256)):
 out.mkdir(exist_ok=True,parents=True); paths={}; md=[]; dq={}; inj={}
 for fs,rate in [(4096,4),(16384,16)]:
  for det in ['H1','L1']:
   p=data/f'{det[0]}-{det}_LOSC_{rate}_V2-{GPS}-4096.hdf5'; paths[det,fs]=p
   with h5py.File(p) as h:
    x=h['strain/Strain']; assert len(x)==D*fs and x.attrs['Xstart']==GPS and x.attrs['Xspacing']==1/fs and h['meta/Detector'][()].decode()==det
    q=flags(h,'quality/simple','DQmask','DQShortnames'); i=flags(h,'quality/injections','Injmask','InjShortnames');dq[det,fs]=q;inj[det,fs]=i
    md.append(dict(file=p.name,sha256=hashfile(p),fs=fs,samples=len(x),gps=GPS,utc=h['meta/UTCstart'][()].decode(),dq_false_seconds={k:int((~v).sum()) for k,v in q.items()},inj_false_seconds={k:int((~v).sum()) for k,v in i.items()}))
 for det in ['H1','L1']:
  for a,b in [(dq[det,4096],dq[det,16384]),(inj[det,4096],inj[det,16384])]:assert a.keys()==b.keys() and all(np.array_equal(a[k],b[k]) for k in a)
 results=[]
 for T in window_lengths:
  starts=[s for s in range(0,D,T) if not(s<EX[1] and s+T>EX[0]) and all(dq[d,4096]['DATA'][s:s+T].all() for d in ['H1','L1'])];f=np.arange(120*T,180*T+1)/T; target=(f>=145)&(f<=155)
  row=dict(window_s=T,resolution_hz=1/T,segments=len(starts),seconds_analyzed=len(starts)*T,rates={},resampling={});aa={}
  for fs in [4096,16384]:
   n=fs*T; w=hann(n,sym=False);scale=np.sqrt(2/(fs*np.dot(w,w))); ab=[]
   for det in ['H1','L1']:
    zz=[]
    with h5py.File(paths[det,fs]) as h:
     for s in starts:
      x=h['strain/Strain'][s*fs:(s+T)*fs]*1e23; assert np.isfinite(x).all();x-=x.mean();x*=w;zz.append(rfft(x,workers=2)[120*T:180*T+1]*scale)
    ab.append(np.array(zz))
   a,b=ab; aa[fs]=ab; pa,pb=[(abs(v)**2).mean(0) for v in ab];c=coh(a,b); r={}
   for name,m in [('lower',f<145),('target',target),('upper',f>155)]:
    j=np.flatnonzero(m)[np.argmax(c[m])];r[name]=dict(max_coherence=float(c[j]),frequency_hz=float(f[j]))
   for det,p in [('H1',pa),('L1',pb)]:
    m=abs(f-LINE)<=.125;j=np.flatnonzero(m)[np.argmax(p[m])];base=(abs(f-LINE)>=.15)&(abs(f-LINE)<=.30);jj=np.flatnonzero(target)[np.argmax(p[target])]
    r[det]=dict(local_peak_hz=float(f[j]),local_peak_psd_over_nearby_median=float(p[j]/np.median(p[base])),coherence_at_local_peak=float(c[j]),target_max_psd_hz=float(f[jj]),target_max_psd_over_target_median=float(p[jj]/np.median(p[target])),target_median_psd_over_control_median=float(np.median(p[target])/np.median(p[~target])))
   k=np.argmin(abs(f-LINE));r['nearest_147_8']=dict(frequency_hz=float(f[k]),coherence=float(c[k]),H1_asd=float(np.sqrt(pa[k])*1e-23),L1_asd=float(np.sqrt(pb[k])*1e-23));row['rates'][str(fs)]=r
   with (out/f'spectrum_{T}s_{fs}.csv').open('w',newline='') as h:
    wr=csv.writer(h);wr.writerow(['frequency_hz','H1_psd_strain2_per_hz','L1_psd_strain2_per_hz','coherence']);wr.writerows(zip(f,pa*1e-46,pb*1e-46,c))
  for i,det in enumerate(['H1','L1']):
   a,b=aa[4096][i],aa[16384][i];row['resampling'][det]=dict(relative_complex_spectral_rms_difference=float(np.linalg.norm(a-b)/np.linalg.norm(b)),complex_correlation_abs=float(abs(np.vdot(a,b))/(np.linalg.norm(a)*np.linalg.norm(b))),max_relative_mean_psd_diff=float(np.max(abs((abs(a)**2).mean(0)/(abs(b)**2).mean(0)-1))))
  if T==32:
   a,b=aa[4096];z=a*b.conj();den=(abs(a)**2).sum(0)*(abs(b)**2).sum(0);c=coh(a,b);rng=np.random.default_rng(20261202);n=4096;signs=rng.choice([-1.,1.],size=(n,len(a)));nul=[];clean=[];mask=np.ones(len(f),bool)
   for line in LINES:mask &= abs(f-line)>2/T
   mask &= ~((f>=146.11-2/T)&(f<=146.21+2/T))
   for i in range(0,n,128):
    zz=abs(signs[i:i+128]@z)**2/den;nul.extend(zz.max(1));clean.extend(zz[:,mask].max(1))
   row['randomization']={}
   for name,m in [('lower',f<145),('target',target),('upper',f>155),('partial_mask_target',target&mask)]:
    j=np.flatnonzero(m)[np.argmax(c[m])];v=c[j];null=np.array(clean if name=='partial_mask_target' else nul);row['randomization'][name]=dict(frequency_hz=float(f[j]),coherence=float(v),p_global_scan=float((1+(null>=v).sum())/(n+1)),remaining_bins=int(m.sum()))
   half=np.array(starts)<2048;ca=coh(a[half],b[half]);cb=coh(a[~half],b[~half]);j=np.flatnonzero(target)[np.argmax(ca[target])];k=np.argmin(abs(f-LINE));row['half_check']=dict(first_half_best_target_hz=float(f[j]),first_half_coherence=float(ca[j]),second_half_same_bin_coherence=float(cb[j]),line_first=float(ca[k]),line_second=float(cb[k]))
   good=np.array([all(dq[d,4096]['BURST_CAT3'][s:s+T].all() for d in ['H1','L1']) for s in starts]);cg=coh(a[good],b[good]);j=np.flatnonzero(target)[np.argmax(cg[target])];row['cat3_sensitivity']=dict(segments=int(good.sum()),peak_hz=float(f[j]),max_target_coherence=float(cg[j]),line_coherence=float(cg[k]))
  results.append(row); print(T,json.dumps(row),flush=True)
  (out/'audit.json').write_text(json.dumps(dict(metadata=md,interval_gps=[GPS,GPS+D],event_exclusion_relative_s=EX,results=results,status='HOLD_CW_INJECTION_ENV_UNASSESSED',independent_of_GW150914=True,independent_of_prior_GW151226_preflight=False,technology_claim=False,limitations=['same measurement at both sampling rates','partial catalogue only','conditional sign-flip p-values with 4096 draws','exploratory follow-up, not blinded','no natural-waveform subtraction or COVERT validation']),indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--data',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--windows',nargs='+',type=int,choices=[16,32,256],default=[16,32,256]);a=p.parse_args();main(a.data,a.out,a.windows)
