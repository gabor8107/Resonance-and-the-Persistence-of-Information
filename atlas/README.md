# ATLAS — Extended Civilizational Detection Framework
**Research release v0.2 (candidate), 2026-11-28 | P. Gabor**

ATLAS is an exploratory framework for distinguishing signal detection from source attribution. It is not a validated extraterrestrial intelligence detector. No new credible technosignature was found in the analyses reported here. This research framework is unrelated to the interstellar comet 3I/ATLAS.

## Reproduction
Python 3.11+ (the recorded run used Python 3.13); install `requirements.txt`. Keep the original data files in one directory (ZIP archives may be in a subdirectory). See `data_manifest.csv` for filenames, checksums and sources. Original observations are not redistributed. The FRB legacy loader accepts only files with the exact archived MD5 and a restricted NumPy-only unpickler. Do not enable arbitrary pickle loading. The `.npy.txt` file is binary; its suffix reflects the original mobile download.

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python atlas_audit.py --data /path/to/data --out reproduced.json
```

Compare `reproduced.json` with `results.json` (small numeric differences across platforms are possible). Any `error` entry means the corresponding test did not run. The script does not automatically download data or upload anything. The four ASKAP folded profiles and Chandra photon tables were analyzed; the raw timing fit and event FITS were not independently rebuilt. The GPM secondary search uses the 2 s published cadence. The GLEAM secondary search uses chronological observation blocks and a fixed training-selected frequency. All analyses are exploratory, including choices inherited from prior investigation. A grid rank is not a p-value. No calibrated completeness or ETI false-positive rate is claimed.

## Files
- `ATLAS_Public_Preprint_v0.2_EN.pdf`: report and references.
- `atlas_audit.py`: measured-data audit and results.
- `atlas_model.py`: proposed Drake/survey and Kardashev helpers; no astrophysical inference from these functions alone.
- `test_atlas_model.py`: analytic unit tests.
- `results.json`: actual output, not synthetic.
- `data_manifest.csv`: original source pointers, hashes for the local bytes.
- `candidate_register.csv`: literature-based prioritization, not discovery or calibrated score.
- `CITATION.cff`: draft citation metadata; no DOI invented.

Public candidate package for author review; no live repository or Zenodo record was changed. The earlier conceptual work is cited as supplied (DOI 10.5281/zenodo.17579967); no new DOI or patent claim is made. Copyright and license for original code/publication remain for the author to confirm. Third-party data remain subject to their own terms.

## ATLAS-SL (v0.2)
New source localization addendum; original v0.1 report retained as the baseline. Synthetic benchmark only, using conventional delay estimation. No actual ASKAP localization or comparative advantage established.

```sh
python -m unittest -v
python benchmark_localization.py --out localization_results.json
```

`atlas_localization.py` is the direction estimator; `benchmark_localization.py` runs 800 synthetic trials; `test_atlas_localization.py` adds six unit tests. `localization_results.json` records all scenario outcomes and settings. The coherent clock-bias case passes despite a wrong direction. No raw third-party data are bundled.
