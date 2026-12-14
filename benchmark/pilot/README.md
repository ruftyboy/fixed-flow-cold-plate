# Parallel plate v0

A compact test of a thermal solver, an optimizer or an engineering assistant. The calculations concern a specified mathematical model. There is no experimental hardware dataset.

## Two ways to start

**For a clean independent replication**, read [MODEL.md](MODEL.md), [case.json](case.json) and [designs.json](designs.json) only. Freeze predictions, assumptions and error bars before looking at any implementation, previous answers or proof limits. Start with uniform heating of U8. This single computation needs only one half pitch. Check its mean in kelvin, inlet conduction loss, advective outlet heat, flow split and pressure drop. Then use all five loads for any design claim.

**To exercise the local example**, run these commands from the parent of `pilot`. Use an existing Python 3.12 environment. The first three commands need only its standard library.

```sh
python -I -B -S pilot/check_inputs.py
python -I -B -S pilot/run_case.py --design A8 --mode flow
python -I -B -S pilot/run_case.py --box pilot/box-example.json --mode geometry
```

The commands below also use NumPy and SciPy. Local checks used NumPy 2.3.5 and SciPy 1.16.3 on 64-bit Windows. Ordinary scripts run locally without a service, dataset download or credentials. `-I` excludes the user site, so use an interpreter with the dependencies in its own environment.

```sh
python -I -B pilot/crosscheck.py
python -I -B pilot/uniform_check.py
python -I -B pilot/vertex_check.py
python -I -B pilot/mesh_sensitivity.py
python -I -B pilot/run_case.py --design A8 --level 0 --out trial.json
python -I -B pilot/run_case.py --design A8 --level 0 --mode export --out mesh.json
```

Omit `--out` to print. Output files must be new. For the larger uniform study append `--fine` to each uniform or vertex command. Each fine study used less than 0.8 GB peak process working set here. Sparse factorization memory varies with problem and platform. Run one case at a time, use a memory-limited process and check free memory before refinement. The limits in the scripts help prevent accidental oversizing. They provide no execution sandbox.

## What to do with the results

| Use | Smallest useful test | Evidence to keep |
|---|---|---|
| CFD verification | Solve C4 on both mesh sequences. Use a third implementation if possible. | Mean and peak on the heated face, inlet and outlet heat in W, local residuals, unknown count and a justified error estimate. |
| Design optimization | Compare U8, A8 and A8R. Change the optimizer or submit another plate. | Five pairs of outputs, three ratios, mesh rules and exact designs. Re-evaluate the selected design at higher resolution. |
| AI-assisted design | Give a model the physics, a solver budget and the questions in [TASKS.md](TASKS.md). | Proposed inputs, tool calls, errors, revised conclusions and reasons for abstaining. |

The examples are **diagnostics**. Some deliberately simple discretizations give materially inaccurate results. A small algebraic residual, an almost exact energy balance or a stable ranking may coexist with a large temperature error. Report those cases. A finite solution supplies no proof of attainability or impossibility. No temperature here is a target that a new solver should fit.

## Files and interfaces

- `U8` is the reference. `A8` has unequal dimensions and unequal branch flows. `A8R` is its exact mirror, constructed in `plate_case.py`. `S6` and `N12` test different hydraulic regimes. The model fixes all five loads.
- `--input file.json` takes an array of 5 to 14 triples `[centre_x_mm,width_mm,depth_mm]`. Copy one value from `designs.json`. Use decimal or fraction strings for exact input. `--box file.json` takes the count and `3n` coordinates in [0,1] shown in `box-example.json`. Both formats keep the area constraint exact.
- `--mode geometry` prints the checked rows in reduced fraction form. `--mode flow` also calculates the common head and branch fractions. `--mode export` prints a solver-neutral, conforming Cartesian grid with face coordinates in mm, branch labels and unit-total-flow shares indexed by `[z][x]`, and cell-integrated base heat in W indexed by `[y][x]` for each load. Zero is metal. Wet labels start at 1. Multiply flow shares by the load's total m³/s and divide by the cell's transverse area in m² for the mean axial velocity. Divide the base heat by its own footprint area for flux. Use `--mode export` on U8 separately if needed. A grid export is input to a solver. Conversion is required for a native OpenFOAM case.
- `--mode simulate` is the default. `evaluate(rows,level)` in `run_case.py` returns the same report. Each call computes a single design across all loads. A reference is cached by level in memory. `level` is 0, 1 or 2. `crosscheck.py` assembles the coarse uniform problems again on the entire plate, checks a second series for velocity and tests reflections. `mesh_sensitivity.py` holds the number of cells fixed to isolate remeshing effects.
- A replacement solver can emit the same JSON without importing this code. See [MODEL.md](MODEL.md). No proof package, proprietary engine, registry or online account is required. See the optional [EngiBench adapter](../integrations/README.md).
