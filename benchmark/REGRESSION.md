# Reproduction and regression checks

The numerical examples use Python 3.12, NumPy 2.3.5 and SciPy 1.16.3. Run from the `benchmark` directory. These checks cover known inputs. Passing them means the implementation reproduces the example calculations. It establishes no continuum accuracy.

| Command | Expected result |
|---|---|
| `python -I -B -S pilot/check_inputs.py` | Five controls, 320 feasible coordinate round trips, ten malformed inputs rejected, paired-ratio arithmetic passes. |
| `python -I -B pilot/crosscheck.py` | Both coarse full-plate assemblies agree with their respective half-pitch systems within 0.0000001 K on mean and peak. The vertex inlet reaction also agrees within 0.0000001 W. Includes the independent velocity-series and reflected-load checks. |
| `python -I -B pilot/uniform_check.py --fine` | Last grid of 64,512 cells, mean about 17.08595 K, full-plate inlet loss about 0.04346 W. |
| `python -I -B pilot/vertex_check.py --fine` | Same grid lines. Last grid has 69,550 free vertices, mean about 11.78336 K and full-plate inlet loss about 8.51339 W. |
| `python -I -B pilot/mesh_sensitivity.py` | The four mean ratios in [RESULTS.md](RESULTS.md) distinguish a mesh change from a width change. |
| `python -I -B integrations/check_engibench.py` | With optional dependencies, checks all five controls against stored level-zero estimates within $10^{-8}$, seed replay, rendering, an unlisted design, a level override and four invalid inputs. |

The first two and last commands contain explicit assertions or exception checks. The other three print diagnostic records. For the printed quantities listed to five decimals, a suggested cross-machine regression tolerance is 0.00002 in the stated units. For the printed ratios use 0.000002. These allowances are for reproducing rounded numerical outputs. They are neither physical tolerances nor certified error bars. Failures merit checking software versions, grid dimensions, units and pressure normalization before changing the criteria.

The full-plate controls retain the same constitutive assumptions but assemble the equations by separate loops and use a double-sine velocity expansion. They test coarse-grid implementation consistency. An independent research replication should choose its own solver, document its inlet treatment and preserve the original outputs before comparing them to these values.
