"""Synthetic-only benchmark; no telescope downloads. Fixed seed and thresholds."""
import json, argparse
import numpy as np
from scipy.ndimage import gaussian_filter1d
from atlas_localization import C, geometric_delays, localize, angular_error_deg
FS=200_000.; N=32768; ACTIVE=8192; TRIALS=100; SEED=20261128
# Idealized spherical Earth positions; not actual observatories.
LATLON=np.array([[0,0],[20,10],[-12,25],[35,-30],[-25,-40],[45,25]])
lat,lon=np.radians(LATLON).T
R=6371000.*np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

def make_waveforms(rng, delays, snr_db, noise_only=False):
    burst=gaussian_filter1d(rng.standard_normal(ACTIVE),1.2)*np.hanning(ACTIVE)
    burst/=np.sqrt(np.mean(burst**2)); base=np.zeros(N); j=(N-ACTIVE)//2; base[j:j+ACTIVE]=burst
    f=np.fft.rfftfreq(N,d=1/FS); F=np.fft.rfft(base)
    # FFT shifts with large zero guards; wrap of active burst excluded by geometry.
    x=np.array([np.fft.irfft(F*np.exp(-2j*np.pi*f*d),n=N) for d in np.r_[0,delays]])
    return (0 if noise_only else x)+rng.normal(size=x.shape)*10**(-snr_db/20)

def run():
    rng=np.random.default_rng(SEED); cases=[]
    for label,snr in [('far_field',10),('far_field',0),('far_field',-5),('far_field',-10),('noise_only',0),('near_field',10),('clock_error',10),('coherent_clock_bias',10)]:
        errors=[]; accepted_errors=[]; residual=[]; accepted=0
        for _ in range(TRIALS):
            v=np.r_[1.,rng.uniform(-.35,.35,2)]; v/=np.linalg.norm(v)
            d=geometric_delays(R,v)
            if label=='near_field':
                point=R[0]+rng.uniform(1e5,1e6)*v
                dist=np.linalg.norm(R-point,axis=1); d=(dist[1:]-dist[0])/C
            elif label=='clock_error':
                d=d.copy(); d[-1]+=15/FS
            elif label=='coherent_clock_bias':
                biased=v+np.array([0,.01,0]); biased/=np.linalg.norm(biased)
                d=geometric_delays(R,biased)  # equivalent to coordinated clock offsets
            x=make_waveforms(rng,d,snr,label=='noise_only'); fit=localize(R,x,FS)
            residual.append(fit['rms_delay_s']*1e6); accepted+=fit['accepted']
            if label not in ('noise_only','near_field'):
                e=angular_error_deg(v,fit['direction']); errors.append(e)
                if fit['accepted']: accepted_errors.append(e)
        def stats(vals):
            return {'median':float(np.median(vals)), 'p95':float(np.quantile(vals,.95))} if vals else None
        cases.append(dict(case=label,active_snr_db=snr,trials=TRIALS,accepted=int(accepted),error_deg_all=stats(errors),error_deg_accepted=stats(accepted_errors),residual_us=stats(residual)))
    return dict(seed=SEED,fs_hz=FS,record_samples=N,active_samples=ACTIVE,stations_m=R.tolist(),condition=float(np.linalg.cond(R[1:]-R[0])),thresholds=dict(min_correlation=.08,max_norm_error=.02,max_residual_samples=3,max_condition=100),cases=cases,scope='synthetic only; correlated broadband waveform; fixed delays; no telescope data, dispersion, actual calibration, phase ambiguity or visibility model')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--out',default='localization_results.json'); args=p.parse_args()
    result=run(); open(args.out,'w').write(json.dumps(result,indent=2)+'\n'); print(json.dumps(result['cases'],indent=2))
