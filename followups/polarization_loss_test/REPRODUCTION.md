# RM information-loss pilot
Run in a fresh directory, with explicit paths:

```sh
python loss.py /absolute/path/GPMTransient-main.zip /absolute/path/results
python loss_extreme.py /absolute/path/GPMTransient-main.zip /absolute/path/results/extreme
```

Dependencies: NumPy, xarray, SciPy (NetCDF backend). Inputs from https://github.com/nhurleywalker/GPMTransient and https://doi.org/10.1038/s41586-023-06202-5. The supplied archive itself is not included. The two output locations must differ. The methods use two pulse windows and reused background controls, not independent observations. See the final public report for the tolerances, outcomes and calibration limitations. No general source-identity or intelligence claim.
