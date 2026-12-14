# Local integration pilots

The numerical example is in the sibling pilot directory. This is an external, version-specific adapter. It does not register a problem, open an account or load an online dataset.

## EngiBench 0.3.0

Tested with the actual [EngiBench 0.3.0 API](https://pypi.org/project/engibench/0.3.0/), Gymnasium 1.2.3, Datasets 3.6.0 and PyArrow 21.0.0. Use an appropriately provisioned isolated local interpreter with those packages, NumPy and SciPy. Run from the parent directory.

```sh
python -I -B integrations/check_engibench.py
```

For an interactive Python session started in that same parent directory, use the following small call. The module sets the Hugging Face environment variables for offline operation inside the process. Use a fresh local process with network access disabled.

```python
import sys
sys.path.insert(0, "integrations")
from engibench_case import ParallelPlate, pack, DESIGNS

p = ParallelPlate(seed=113)
x = pack(DESIGNS["A8"])
print(p.objectives_keys)
print(p.check_constraints(x, {}))
print(p.simulate(x))
detailed = p.simulate_verbose(x, {"level": 1})
print(detailed.report["candidate"]["C4"])
```

- A `(14,3)` array of signed 64-bit integers contains the ordered triples in **micrometres** with trailing zero rows. The core benchmark also admits continuous dimensions. This adapter can represent only the integer-micrometre subset. It rejects rounding. The Gymnasium box describes storage. Use `check_constraints` to enforce geometry and exact area. Sampling the raw storage box almost never produces a valid plate.
- The overhead of doing no shape search is deliberate. `random_design()` samples one of five controls and returns its index. The local `dataset["train"]` is an API fixture with level-zero estimates. It has no test split, no remote ID, no truth labels and no independent training set. A duplicate or reflected geometry must stay with its source in any later split.
- The physical loads never change. The optional `level` changes only the numerical resolution. The RGB cross-section is a schematic. `optimize` is an optional unimplemented API entry. This check covers direct API use only. It does not test plugin discovery, a leaderboard, every dependency combination or upstream CI.

The bundled test compares all fixture rows, checks reset behaviour, rendering and constraints, changes mesh level and evaluates a design absent from the sample. This exercises the real inherited `simulate` path and actual local dataset object. Existing project datasets are neither required nor included.

## Licence

This directory is offered under GNU GPL version 3 only. See [COPYING](COPYING) and the [licence scope](../LICENSE). The fixture was generated locally using the sibling numerical example. No external training data are included.
