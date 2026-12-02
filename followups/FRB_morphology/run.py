import numpy as np, csv, pathlib, sys, itertools, hashlib
base=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../files'); out=pathlib.Path(__file__).parent

def unit(a):
 a=a-a.mean(); return a/np.linalg.norm(a) if np.linalg.norm(a)>0 else np.full(a.shape,np.nan)
def corr(a,b): return float(unit(a)@unit(b))
def features(y,ix,kind,parity=None):
 if kind=='time': return y[ix,:][:,slice(parity,None,2) if parity is not None else slice(None)].mean(1)
 a=y[ix,:].reshape(len(ix),16,32)
 if parity is not None: a=a[:,:,parity::2]
 return a.mean((0,2))
def write(name,rows):
 with open(out/name,'w',newline='') as f:
  w=csv.writer(f); w.writerows(rows)
data={}; rows=[['burst','channels','peak_snr','time_split_r','spectral_split_r','sha256']]; featureset={}
for b in range(6,10):
 p=base/f'frb20200120e_b{b}_64us_burst_data.npz'; z=np.load(p,allow_pickle=False); t=z['time_ms']; x=z['dynspec'].astype(float); assert x.shape==(256,512) and np.isfinite(x).all(); assert np.allclose(np.diff(t),.064); off=abs(t)>3; y=(x-x[off].mean(0))/x[off].std(0); assert np.isfinite(y).all(); it=np.where(abs(t)<=.512)[0]; isp=np.where((t>=-.128)&(t<=.256))[0]; prof=y.mean(1); data[b]=(t,y,off,it,isp)
 ft=[features(y,it,'time',p) for p in (None,0,1)]; fs=[features(y,isp,'spec',p) for p in (None,0,1)]; featureset[b]={'time':ft[0],'spec':fs[0]}; rows.append([b,512,prof[it].max()/prof[off].std(),corr(*ft[1:]),corr(*fs[1:]),hashlib.sha256(p.read_bytes()).hexdigest()])
write('burst_metrics.csv',rows)
pairs=[['burst_a','burst_b','time_r','spectral_r']]
for a,b in itertools.combinations(data,2): pairs.append([a,b,*[corr(featureset[a][k],featureset[b][k]) for k in ('time','spec')]])
write('pairwise.csv',pairs)
t,y,off,it,isp=data[9]; tests=[['feature','B9_template_r','off_windows','off_max_r','off_ge_B9']]; controls=[['feature','start_ms','r']]
for kind,ix in [('time',it),('spec',isp)]:
 template=np.mean([unit(featureset[b][kind]) for b in (6,7,8)],axis=0); score=corr(template,featureset[9][kind]); n=len(ix); vals=[]
 for side in (np.where(t< -3)[0],np.where(t>3)[0]):
  for start in range(0,len(side)-n+1,n):
   j=side[start:start+n]; v=corr(template,features(y,j,kind)); vals.append(v); controls.append([kind,t[j[0]],v])
 tests.append([kind,score,len(vals),max(vals),sum(v>=score for v in vals)])
write('heldout.csv',tests);write('controls.csv',controls)
for r in (rows,pairs,tests): print(*r,sep='\n')
