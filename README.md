# ATLAS v0.6 — final research consolidation

**P. Gabor | 2 December 2026 | Public author-review edition**

[Research paper](docs/ATLAS_Public_v0.6_Final_EN.pdf) · [Repository documentation](docs/ATLAS_Public_GitHub_v0.6_Documentation_EN.pdf)

ATLAS investigates what remains of source information after measurement and partial loss. This release consolidates the optical source-identity baseline, conditional catalogue reconstruction, radio and GW controls, and the final follow-up experiments. It distinguishes detecting a signal from recovering its structure and attributing its origin.

The work does not establish a new physical law, a new astronomical class, extraterrestrial technology or faster-than-light propagation. The 90% fixed-threshold cross-instrument forecast failed. The revised method improved recovery on held-out windows from the same observation. This is an exploratory prototype, not a fully validated observatory.

## Start here

1. Read the current paper and repository guide in `docs/`.
2. On a clean extraction run `python verify_manifest.py`.
3. See `release/results_register.csv` for evidence status and public/restricted disclosure.
4. Use the original module READMEs and the guide for reproduction. Some scripts overwrite outputs, so work on copies and supply explicit external data paths.

## Repository contents

- `atlas/`: original radio audit and synthetic waveform direction benchmark.
- `origin_reconstruction/`: conditional astronomical-reference decoder and archived outputs; the exact original catalogue inputs are external.
- `gw151226/`: measured-strain audit and numerical outputs; raw strain files are external.
- `resonance_v0.5/`: earlier public optical QC and outcome ledgers; not the withheld full classifier.
- `followups/`: six selected standard-method studies, with original scripts and results. The remaining experimental code and full trial ledgers are retained in the restricted record; only aggregate results are disclosed here.
- `history/`: a note on the superseded root documentation, retained in the restricted historical archive.
- `release/`: evidence register and source/reproduction notes.

The companion guide lists commands. Original data are not newly redistributed. Legacy NPY files with pickled objects should be loaded only when they are the trusted original files with matching expected hashes. Public release does not imply a public code license. See LICENSE_STATUS.md.

## Scientific limits

The catalogue and injection experiments use synthetic messages/targets. Multiple masks, offsets, surrogates and repeated backgrounds are not independent observations. FDIP is a limited operational hypothesis and REG an eligibility screen. The final real-signal search accepted no new class; the CHIME magnetar measurement was unavailable and is literature-only. The closing audit checked selected results and archive integrity, not a fresh execution of every historical experiment.

## Citation and release

P. Gabor, *Resonance and the Persistence of Information: An Exploratory Framework for Source Identity, Pattern Recognition and Information Loss in Oscillatory Systems (ATLAS)*, v0.6, 2 December 2026. **Current DOI pending.** The earlier v0.5 DOI is retained in the historical record and is not the DOI of this release. No external publication has been performed. Author approval of disclosure and rights is required.
