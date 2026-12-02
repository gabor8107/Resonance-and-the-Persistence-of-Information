"""Survey-dependent extensions, not replacement physical laws."""
import math
import numpy as np
from scipy.optimize import brentq

def drake(R, fp, ne, fl, fi, fc, L):
    if R<0 or ne<0 or L<0 or any(not 0<=f<=1 for f in (fp,fl,fi,fc)):
        raise ValueError('invalid population parameter')
    return R*fp*ne*fl*fi*fc*L

def union_completeness_independent(c):
    """Conditional independence for a FIXED source state, not marginal surveys."""
    c=np.asarray(c,dtype=float)
    if np.any(~np.isfinite(c)) or np.any((c<0)|(c>1)): raise ValueError('probability')
    return float(1-np.prod(1-c))

def expected_detections(N, weights, c):
    """weights = normalized population-state probabilities; c = union completeness."""
    weights,c=np.asarray(weights,float),np.asarray(c,float)
    if N<0 or weights.shape!=c.shape or np.any(weights<0) or not np.isclose(weights.sum(),1) or np.any((c<0)|(c>1)) or not np.all(np.isfinite(c)): raise ValueError('invalid population')
    return float(N*np.dot(weights,c))

def p_upper_zero(c, alpha=.05):
    """Independent targets; perfect specificity after confirmation; fixed class."""
    c=np.asarray(c,dtype=float)
    if np.any((c<0)|(c>1)) or not np.all(np.isfinite(c)) or not 0<alpha<1: raise ValueError('invalid completeness/alpha')
    def p0(p): return np.prod(1-p*c)
    return 1. if p0(1.)>=alpha else float(brentq(lambda p:p0(p)-alpha,0.,1.))

def kardashev_sagan(power_w):
    if power_w<=0: raise ValueError('positive watts required')
    return (math.log10(power_w)-6)/10

def eirp_w(flux_density_jy, bandwidth_hz, distance_m):
    """Flat spectrum approximation, isotropic equivalent, not total civilisation power."""
    if min(flux_density_jy,bandwidth_hz,distance_m)<0: raise ValueError('nonnegative inputs')
    return 4*math.pi*distance_m**2*flux_density_jy*1e-26*bandwidth_hz

def dispersion_delay_s(dm,low_mhz,high_mhz):
    if not 0<low_mhz<=high_mhz or dm<0: raise ValueError('invalid dispersion inputs')
    return 4148.808*dm*(low_mhz**-2-high_mhz**-2)
