"""ATLAS-SL: exploratory far-field delay localization; SI units.
Inputs are synchronized, calibrated, comparable real-valued waveform channels.
No astronomical coordinate transformation, hardware calibration or origin classifier.
"""
import numpy as np
from scipy.signal import correlate, correlation_lags
C = 299792458.0


def geometric_delays(stations_m, source_unit):
    """t_i - t_0 = -(r_i-r_0) dot s / c; s points TOWARD source."""
    r = np.asarray(stations_m, float); s = np.asarray(source_unit, float)
    if r.ndim != 2 or r.shape[1] != 3 or s.shape != (3,) or not np.isclose(np.linalg.norm(s), 1):
        raise ValueError('station positions (N,3) and unit source vector required')
    return -(r[1:] - r[0]) @ s / C


def estimate_delay(reference, channel, fs, max_delay):
    """Normalized linear correlation; parabolic peak interpolation, no periodic wrap."""
    x = np.asarray(reference, float); y = np.asarray(channel, float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 3 or fs <= 0 or max_delay < 0 or not np.all(np.isfinite([x,y])):
        raise ValueError('finite equal-length 1D waveforms and valid sampling required')
    x = x - x.mean(); y = y - y.mean()
    norm = np.linalg.norm(x)*np.linalg.norm(y)
    if norm <= 0: raise ValueError('zero variance')
    v = correlate(y, x, mode='full', method='fft')/norm
    l = correlation_lags(len(y),len(x),mode='full')
    mask = np.abs(l) <= np.ceil(max_delay*fs)
    idx = np.flatnonzero(mask); k = idx[np.argmax(v[idx])]
    frac = 0.
    if k > idx[0] and k < idx[-1]:
        a,b,d = v[k-1:k+2]; denom = a-2*b+d
        if denom < 0: frac = np.clip(.5*(a-d)/denom,-.5,.5)
    return float((l[k]+frac)/fs), float(v[k])


def solve_direction(stations_m, delays_s):
    """Unweighted least squares, then unit normalization; diagnostic residuals.
    Requires rank 3; no formal confidence region is claimed.
    """
    r=np.asarray(stations_m,float); t=np.asarray(delays_s,float)
    if r.ndim!=2 or r.shape[1]!=3 or len(r)<4 or t.shape!=(len(r)-1,) or not np.all(np.isfinite(r)) or not np.all(np.isfinite(t)):
        raise ValueError('>=4 finite station positions and N-1 delays required')
    A=-(r[1:]-r[0])/C
    if np.linalg.matrix_rank(A)<3: raise ValueError('rank-deficient geometry')
    u=np.linalg.lstsq(A,t,rcond=None)[0]; n=np.linalg.norm(u)
    if n < 1e-12: raise ValueError('zero direction estimate')
    s=u/n
    return {'direction':s, 'unit_norm_error':float(abs(n-1)), 'rms_delay_s':float(np.sqrt(np.mean((A@s-t)**2))), 'condition':float(np.linalg.cond(A))}


def localize(stations_m, waveforms, fs, *, min_correlation=.08, max_norm_error=.02, max_residual_samples=3., max_condition=100.):
    """Abstain on selected diagnostics; thresholds are exploratory, not calibrated."""
    r=np.asarray(stations_m,float); x=np.asarray(waveforms,float)
    if x.ndim!=2 or len(r)!=len(x): raise ValueError('one waveform per station required')
    delays=[]; peaks=[]
    for i in range(1,len(r)):
        d,p=estimate_delay(x[0],x[i],fs,np.linalg.norm(r[i]-r[0])/C)
        delays.append(d); peaks.append(p)
    fit=solve_direction(r,delays)
    fit.update(delays_s=np.array(delays), peak_correlations=np.array(peaks))
    fit['accepted']=bool(min(peaks)>=min_correlation and fit['unit_norm_error']<=max_norm_error and fit['rms_delay_s']*fs<=max_residual_samples and fit['condition']<=max_condition)
    return fit


def angular_error_deg(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    return float(np.degrees(np.arctan2(np.linalg.norm(np.cross(a,b)),np.dot(a,b))))
