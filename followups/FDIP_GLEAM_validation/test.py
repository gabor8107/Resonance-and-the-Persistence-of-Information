import numpy as np, zipfile, sys, pathlib, csv, json
z=zipfile.ZipFile(sys.argv[1]); p=next(x for x in z.namelist() if x.endswith('/scripts/transient_1205009272.txt'))
a=np.loadtxt(z.open(p)); a=a[np.argsort(a[:,0])]; a=a[np.isfinite(a[:,[0,2,3,5,6]]).all(1)&(a[:,5]>0)&(a[:,6]>0)]
f=a[:,0]; l=(299792458/f)**2; P=a[:,2]+1j*a[:,3]; rm=np.arange(-1000,1000.01,.25); E=np.exp(-2j*rm[:,None]*(l-l.mean())); rng=np.random.default_rng(20261203)
tr=np.arange(0,len(f),2); te=np.arange(1,len(f),2)
def calc(ids,signal):
 s=np.abs(E[:,ids]@signal/len(ids))**2; return float(rm[s.argmax()]),float(s.max()/np.median(s))
r,rr=calc(tr,P[tr]); t,rt=calc(te,P[te]); base={'n':len(f),'frequency_MHz':[float(f.min()/1e6),float(f.max()/1e6)],'training_n':len(tr),'test_n':len(te),'reference_rm':r,'reference_ratio':rr,'test_rm':t,'test_ratio':rt,'baseline_pass':abs(t-r)<=1 and rt>=5}; print(base,flush=True)
rows=[]; detail=[]
for n in [24,12,8,4]:
 if n>len(te):continue
 for mode in ['random','contiguous']:
  ds=[]
  for j in range(200):
   ids=np.sort(rng.choice(te,n,replace=False)) if mode=='random' else te[(k:=rng.integers(len(te)-n+1)):k+n]
   peak,ratio=calc(ids,P[ids]); cp,cr=calc(ids,np.abs(P[ids])*np.exp(1j*rng.uniform(-np.pi,np.pi,n))); hit=int(abs(peak-r)<=1 and ratio>=5); hit10=int(abs(peak-r)<=10 and ratio>=5); false=int(abs(cp-r)<=1 and cr>=5); d=[n,mode,j,peak,ratio,hit,hit10,cp,cr,false,float(np.std(l[ids]))]; detail.append(d);ds.append(d)
  b=np.array([v[3:] for v in ds]); row={'n':n,'mode':mode,'success_1':int(b[:,2].sum()),'success_10':int(b[:,3].sum()),'surrogate_matches':int(b[:,6].sum()),'median_abs_error':float(np.median(abs(b[:,0]-r))),'median_lambda2_std':float(np.median(b[:,7]))};rows.append(row);print(row,flush=True)
out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
(out/'baseline.json').write_text(json.dumps(base,indent=2));
with open(out/'summary.csv','w') as h: w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with open(out/'trials.csv','w') as h:w=csv.writer(h);w.writerow(['n','mode','trial','peak_rm','peak_median_ratio','hit_1','hit_10','surrogate_rm','surrogate_ratio','surrogate_match','lambda2_std']);w.writerows(detail)
