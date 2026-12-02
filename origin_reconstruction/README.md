# Astronomical reference reconstruction — ATLAS v0.6

The experiment asks how much of a message's origin can be recovered when the message contains astronomical references. It assumes parsed fields, known optical identities and a known physical frequency unit. Radio identities and orientation are withheld. The input positions and frequencies come from supplied catalogue exports; the messages themselves are simulated.

## Run

```sh
python -m pip install -r requirements.txt
python benchmark.py --radio "ATNF Pulsar Catalogue.xlsx" --optical "A fehér törpék (1).xlsx" --out reproduced --n 100
python -m unittest discover -s tests -v
```

Use the exact original inputs listed in `PROVENANCE.md`; they are not redistributed. The complete ledger and summary are in `results/`. The public files can be rerun with those inputs, not with the ZIP alone. The reference environment used Python 3.13.5, NumPy 2.3.5 and SciPy 1.17.0. Numeric differences across platforms may occur.

## Results

31/100 intact and 12/100 erased messages were accepted with correct radio identities. One intact case was accepted with a wrong identity. Neither of the two 100-trial negative control families yielded an acceptance. A common +20% spin-derivative mismatch yielded 21 accepted correctly identified cases, with a median reference-epoch error of 104.88 years. Errors are conditional on accepted correct identities. The 500 trials are synthetic and do not test raw-signal detection, unknown protocol decoding or extraterrestrial attribution. A repeat run from the normalized snapshot gave identical output; it is not another independent trial set.

The candidate stage is greedy, with three local optical starts, and the model assumes a common catalogue epoch, approximate directional error weights and simplified spin evolution. See the main preprint for the physical model and limitations.
