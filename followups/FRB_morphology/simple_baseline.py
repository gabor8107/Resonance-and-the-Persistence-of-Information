import numpy as np, pathlib, sys, csv
base=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else '../files'); out=pathlib.Path(__file__).parent
p=base/'frb20200120e_b9_64us_burst_data.npz'; z=np.load(p,allow_pickle=False); t=z['time_ms']; x=z['dynspec'].astype(float); off=abs(t)>3; y=(x-x[off].mean(0))/x[off].std(0); it=abs(t)<=.512; t=t[it]; v=y[it].mean(1)
# Post-hoc generic comparators, centered at provided event reference t=0; no fitted parameters.
rows=[['template','r']]
for name,w in [('one_sample',0),('gaussian_sigma_64us',.064),('gaussian_sigma_128us',.128)]:
 a=(t==0).astype(float) if w==0 else np.exp(-.5*(t/w)**2); rows.append([name,float(np.corrcoef(a,v)[0,1])])
with open(out/'simple_baseline.csv','w',newline='') as f:csv.writer(f).writerows(rows)
print(rows)
