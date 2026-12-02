"""ATLAS-SOR conditional decoder, synthetic messages on catalogue snapshots."""
import argparse,csv,hashlib,json,re,zipfile,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.spatial.transform import Rotation
from scipy.stats import beta
C=299792.458; YR=31557600.; PC=3.261563777; SA=np.deg2rad(.01); SF=1e-4; SEED=20261129
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def rows(path):
 with zipfile.ZipFile(path) as z:
  ss=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
  for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('s:sheetData/s:row',NS):
   d={}
   for c in row:
    v=c.find('s:v',NS)
    if v is not None:d[re.match('[A-Z]+',c.get('r')).group()]=ss[int(v.text)] if c.get('t')=='s' else v.text
   yield d
def num(x):
 try:return float(x)
 except (ValueError,TypeError):return np.nan
def sex(x,ra=False):
 a=x.split('(')[0].strip().replace(':',' ').split();return (-1 if a[0].startswith('-') else 1)*sum(abs(float(y))/60**i for i,y in enumerate(a))*(15 if ra else 1)
def xyz(ra,dec,d):
 a,b=np.deg2rad([ra,dec]);return d*np.array([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
def load(radio,optical):
 allr=[d['A'].split() for d in rows(radio) if re.match(r'^\d+\s',d.get('A',''))]; rr=[]
 for r in allr:
  f,pd,d=num(r[7]),num(r[6]),num(r[10])*1000*PC
  if not(np.isfinite(f) and f>0 and np.isfinite(d) and d>0):continue
  try:q=xyz(sex(r[3],True),sex(r[4]),d)
  except (ValueError,IndexError):continue
  rr.append((r[2],f,pd,q))
 oo=[]; a=list(rows(optical))
 for i,r in enumerate(a):
  if r.get('B')!='Parameter' or r.get('D')!='Gaia EDR3':continue
  fields={}
  for t in a[i+1:]:
   if t.get('B')=='Parameter' or t.get('B','').startswith('All names:'):break
   if t.get('B') in ('Right ascension','Declination','Distance'):fields[t['B']]=t.get('D')
  if not all(fields.get(k) for k in ('Right ascension','Declination','Distance')):continue
  m=re.match(r'\s*([\d.]+)\s*\(([\d.]+)\)',fields['Distance'])
  if not m:continue
  d,e=map(float,m.groups());oo.append((a[i-2]['B'],xyz(sex(fields['Right ascension'],True),sex(fields['Declination']),d*PC),e/d))
 return allr,rr,oo
def unit(a):return a/np.linalg.norm(a,axis=-1,keepdims=True)
def angle(u,v):return np.arctan2(np.linalg.norm(np.cross(u,v),axis=-1),np.sum(u*v,axis=-1))
def noisy(u,rng):return unit(u+rng.normal(0,SA,u.shape))
def freq(f,pd,pos,x,age,v):
 d=np.linalg.norm(pos,axis=-1); ds=np.linalg.norm(pos-x,axis=-1);dt=(-age+d-ds)*YR
 return f/np.sqrt(np.maximum(1+2*pd*f*dt,1e-12))*(1+unit(pos-x)@v/C)
def fit_opt(pos,obs):
 a,b=np.triu_indices(len(pos),1); target=angle(obs[a],obs[b])
 def fun(x):
  u=unit(pos-x);return (angle(u[a],u[b])-target)/SA
 res=[least_squares(fun,x0,bounds=(-350,350),max_nfev=100) for x0 in [np.zeros(3),[180.,0.,0.],[-180.,0.,0.]]]
 x=min(res,key=lambda r:np.sum(r.fun**2)).x;rot,_=Rotation.align_vectors(obs,unit(pos-x));return x,rot
def run(radio,optical,out,n=100,snapshot=None):
 if snapshot:
  snap=json.loads(Path(snapshot).read_text()); allr=[None]*snap["catalogue_rows"]; rr=[(a,b,float("nan") if c is None else c,np.array(d)) for a,b,c,d in snap["radio"]];oo=[(a,np.array(b),c) for a,b,c in snap["optical"]]; hashes=snap["input_sha256"]
 else:
  allr,rr,oo=load(radio,optical);hashes={k:hashlib.sha256(Path(p).read_bytes()).hexdigest() for k,p in [("radio",radio),("optical",optical)]}
 names=np.array([r[0] for r in rr]); F=np.array([r[1] for r in rr]); PD=np.array([r[2] for r in rr]); R=np.array([r[3] for r in rr]); D=np.linalg.norm(R,axis=1); O=np.array([r[1] for r in oo]); E=np.array([r[2] for r in oo]);
 fast=np.flatnonzero((F>50)&(D>600)&(D<12000)); young=np.flatnonzero((F<=50)&(PD>0)&(PD*F>1e-13)&(2*PD*F*YR*1100<1)&(D>600)); PD=np.where(np.isfinite(PD),PD,0.);PD[F>50]=0
 rng=np.random.default_rng(SEED); hold=rng.choice(fast,max(1,len(fast)//10),False); mask=np.ones(len(R),bool);mask[hold]=False; bank=[np.flatnonzero(mask&(F>50)),young];fast=np.setdiff1d(fast,hold)
 records=[]
 for case in ['full','erasure','shuffled','heldout','spin_mismatch']:
  for t in range(n):
   x=300*unit(rng.normal(size=3));v=300*unit(rng.normal(size=3));age=rng.uniform(310,550);rot=Rotation.random(random_state=rng)
   ids=np.r_[rng.choice(fast,8,False),rng.choice(young,5,False)];typ=np.r_[np.zeros(8,int),np.ones(5,int)];oi=rng.choice(len(O),5,False)
   if case=='erasure':keep=np.r_[rng.choice(8,6,False),8+rng.choice(5,3,False)];ids=ids[keep];typ=typ[keep];oi=oi[:3]
   if case=='heldout':ids[0]=rng.choice(hold)
   rc=R*(1.05*(1+rng.normal(0,.01,len(R))))[:,None];oc=O[oi]*(1+rng.normal(0,E[oi]))[:,None];u=noisy(rot.apply(unit(R[ids]-x)),rng);w=noisy(rot.apply(unit(O[oi]-x)),rng)
   pd=PD[ids].copy()
   if case=='spin_mismatch':pd[typ==1]*=1.2
   f=freq(F[ids],pd,R[ids],x,age,v)*np.exp(rng.normal(0,SF,len(ids)))
   if case=='shuffled':f[:8]=np.roll(f[:8],1)
   xo,ro=fit_opt(oc,w);u0=ro.inv().apply(u);found=[]
   for ob,fo,k in zip(u0,f,typ):
    b=bank[k];p=rc[b];pred=unit(p-xo);ang=angle(pred,ob)
    tol=np.maximum(np.deg2rad(.15),4*(.06*np.linalg.norm(np.cross(pred,p),axis=1)+3)/np.linalg.norm(p-xo,axis=1))
    if k==0:ok=np.abs(np.log(fo/F[b]))<.0016
    else:
     f1=freq(F[b],PD[b],p,xo,250,np.zeros(3));f2=freq(F[b],PD[b],p,xo,650,np.zeros(3));ok=(fo>=np.minimum(f1,f2)*.998)&(fo<=np.maximum(f1,f2)*1.002)
    s=ang/tol;ix=np.flatnonzero(ok&(s<1));ix=ix[np.argsort(s[ix])]
    if len(ix)==0 or (len(ix)>1 and s[ix[1]]-s[ix[0]]<.10):break
    found.append(b[ix[0]])
   row={'case':case,'trial':t,'accepted':0,'correct_identity':0,'optical_error_ly':float(np.linalg.norm(xo-x)),'position_error_ly':None,'age_error_year':None,'velocity_error_kms':None,'scale_error':None,'reason':'no unique candidate'}
   if len(found)==len(ids) and len(set(found))==len(found):
    ii=np.array(found);row['correct_identity']=int(np.array_equal(ii,ids));rp=rc[ii]
    def geom(q):
     xx=q[:3];scale=q[6];rr0=Rotation.from_rotvec(q[3:6]);pp=rp/scale;ur=unit(pp-xx);uw=unit(oc-xx)
     sr=np.hypot(SA,.01*np.linalg.norm(np.cross(ur,pp),axis=1)/np.linalg.norm(pp-xx,axis=1));sw=np.hypot(SA,E[oi]*np.linalg.norm(np.cross(uw,oc),axis=1)/np.linalg.norm(oc-xx,axis=1))
     return np.r_[((rr0.apply(ur)-u)/sr[:,None]).ravel(),((rr0.apply(uw)-w)/sw[:,None]).ravel()]
    g=least_squares(geom,np.r_[xo,ro.as_rotvec(),1.],bounds=([-350]*3+[-7]*3+[.85],[350]*3+[7]*3+[1.25]),max_nfev=100);xx=g.x[:3];sc=g.x[6];p=rp/sc
    def temporal(q):return (np.log(freq(F[ii],PD[ii],p,xx,q[0],q[1:]))-np.log(f))/SF
    h=least_squares(temporal,[430,0,0,0],bounds=([250,-600,-600,-600],[650,600,600,600]),max_nfev=100)
    if g.success and h.success and np.sqrt(np.mean(g.fun**2))<=3 and np.sqrt(np.mean(h.fun**2))<=3 and np.linalg.norm(xx)<=350:
     row.update(accepted=1,reason='accepted',position_error_ly=float(np.linalg.norm(xx-x)),age_error_year=float(abs(h.x[0]-age)),velocity_error_kms=float(np.linalg.norm(h.x[1:]-v)),scale_error=float(abs(sc-1.05)))
    else:row['reason']='physical residual gate'
   records.append(row)
  print('completed',case,flush=True)
 out.mkdir(parents=True,exist_ok=True)
 with (out/'trials.csv').open('w',newline='') as h:w=csv.DictWriter(h,fieldnames=records[0]);w.writeheader();w.writerows(records)
 def summary(case):
  a=[r for r in records if r['case']==case];b=[r for r in a if r['accepted']];c=[r for r in b if r['correct_identity']];k=len(b);N=len(a)
  return {'n':N,'accepted':k,'correct_accepted':len(c),'wrong_accepted':k-len(c),'acceptance_95ci':[float(beta.ppf(.025,k,N-k+1)) if k else 0.,float(beta.ppf(.975,k+1,N-k)) if k<N else 1.],'median_optical_error_ly':float(np.median([r['optical_error_ly'] for r in a])),**{key+'_median':float(np.median([r[key] for r in c])) if c else None for key in ['position_error_ly','age_error_year','velocity_error_kms','scale_error']}}
 s={'catalogue_rows':len(allr),'usable_radio':len(rr),'unique_radio_names':len(set(names)),'optical':len(oo),'fast_pool_before_holdout':len(fast)+len(hold),'young_pool':len(young),'heldout_fast':len(hold),'seed':SEED,'n_per_case':n,'input_sha256':hashes,'cases':{c:summary(c) for c in dict.fromkeys(r['case'] for r in records)}}
 (out/'summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--radio');p.add_argument('--optical');p.add_argument('--snapshot');p.add_argument('--out',type=Path,default=Path('results'));p.add_argument('--n',type=int,default=100);a=p.parse_args();
 if not a.snapshot and not (a.radio and a.optical):p.error("provide --radio and --optical, or --snapshot")
 run(a.radio,a.optical,a.out,a.n,a.snapshot)
