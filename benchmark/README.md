# Parallel Plate v0

**Can a solver conserve heat and still mislead a design decision?** Compare two finite-volume treatments of a water-cooled plate on matching grid lines. Then check whether a small change in duct width gives the same apparent improvement when the cell counts are held fixed.

For thermal engineers, start with the **uniform inlet comparison**. For optimization researchers, start with **mesh sensitivity**. The [two-page brief](brief.pdf) shows the results. For an independent prediction, use only the [physical specification](pilot/MODEL.md), [input data](pilot/case.json) and [geometries](pilot/designs.json) until you record your own result.

## Run locally

Use an isolated Python 3.12 environment. The input check needs only the standard library. The numerical examples require NumPy and SciPy. [Requirements](requirements.txt) lists the versions exercised on Windows x64. If needed, provision the environment with `python -m pip install -r requirements.txt`. That optional installation connects to a package index. The calculations themselves are local.

```sh
python -I -B -S pilot/check_inputs.py
python -I -B pilot/crosscheck.py
python -I -B pilot/uniform_check.py --fine
python -I -B pilot/vertex_check.py --fine
python -I -B pilot/mesh_sensitivity.py
```

Run from the `benchmark` directory, one command at a time. Omit `--fine` for a smaller grid sequence. The larger examples each used less than 0.8 GB of peak process memory in the original environment. Other systems may require more. See the [regression criteria](REGRESSION.md).

## Apply it

| Task | What to compare |
|---|---|
| Numerical verification | Keep heat input, flow and mesh lines fixed. Compare the heated-face mean, integrated conductive inlet loss, outlet heat and free-equation residual. Treat the inlet discrepancy as unresolved. |
| Engineering optimization | Re-evaluate the selected design and the reference with matched meshing rules. Keep one design across all five loads. Report the worst paired mean, peak and hydraulic power ratios. |
| Cooling manufacturing | Use the case for an internal simulation check before prototype testing. Product validation still requires measurements under the applicable test conditions. |
| Assisted design | Ask for the physical model, numerical observations and justified conclusions separately. An unsuccessful search cannot prove impossibility. |

## Optional EngiBench interface

The external [adapter](integrations/README.md) implements a problem for EngiBench 0.3.0. It uses five local controls and a restricted integer-micrometre encoding. There is no official registration, external dataset or leaderboard. With the optional dependencies provisioned from [this requirements file](integrations/requirements.txt), run `python -I -B integrations/check_engibench.py`.

## Interpretation

The [evidence note](RESULTS.md) separates simulation results from the [complete mathematical proof](../verification/paper.pdf). The [reproduction guide](../verification/README.md) includes the verifier instructions, numerical witnesses and [all 56 bounds](../verification/bounds.csv). Both numerical schemes miss the necessary interval for the uniform reference. The cause remains unresolved. OpenAI ChatGPT and Codex contributed to this work. There has been no external peer review or independent human verification.

The examples use a synthetic channel core with fully developed flow. They do not measure a cooling product, certify a safety margin or predict savings for any installation. The illustration has no product qualification or organizational endorsement. [Full instructions](pilot/README.md) · [Study protocol](pilot/TASKS.md) · [Licence scope](LICENSE)
